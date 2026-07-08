# Metropolized Hit-and-Run over a convex outer relaxation ("relax kernel").
#
# Idea (Issues #1/#2): instead of reconstructing the feasible subset of each
# sampled line by an expensive power-flow scan, draw the proposal from the
# chord of a cheap CONVEX outer set R ⊇ S (closed-form ratio test — zero
# oracle calls), then apply ONE true-oracle feasibility check as a Metropolis
# accept-or-stay decision:
#
#     y ~ Unif(R ∩ line(x, d)),   accept y iff y ∈ S, else stay at x.
#
# Correctness: R is convex, so R ∩ line is a single interval that is the SAME
# object for every point of the line; with a symmetric direction density the
# proposal density is symmetric in (x, y), and the acceptance indicator 1_S(y)
# is exactly the Metropolis ratio for the uniform target on S. Hence uniform
# on S (more precisely on S ∩ R) is stationary. Rejected proposals MUST count
# as "stay" moves — retrying the proposal until acceptance would bias the
# chain (stay probability depends on x). Direction retries are allowed only
# for degenerate chords, which carry no acceptance information.
#
# Compared to the scan kernel: one oracle probe per proposal instead of
# O(line/h) probes per move, and proposals can jump across disconnected
# components whenever the R-chord spans them. The price is a rejection rate
# equal to one minus the average |S ∩ line| / |R ∩ line| ratio, so the kernel
# lives or dies by how tightly R hugs S.
#
# The relaxation used here is a data-driven polytope:
#     R = (interval hull of the pilot OPF cloud, widened per coordinate by
#          `slack_margin` times the cloud's coordinate range, clipped to the
#          physical control box)
#         ∩ { s_lo ≤ Σ (active-power controls) ≤ s_hi }
# where the Σ-slab bounds come from the pilot cloud's dispatch totals, again
# widened by `slack_margin` (the slack generator absorbs the power imbalance,
# so total controlled dispatch is confined to a slab of width ≈ slack-unit
# capacity + loss variation).
#
# CAVEAT (documented on purpose): R is an *estimated* outer set. If S extends
# beyond R, the chain samples uniform on S ∩ R, not S. `slack_margin` is
# deliberately generous (default 5x the observed cloud range per constraint)
# and `slack_margin = Inf` disables all data-driven tightening (pure box).

"""
    _build_polytope_relaxation(oracle, bounds, pilot_points; slack_margin=5.0)

Builds the polytope relaxation `R = (; lo, hi, a, s_lo, s_hi)` described in
this file's header: per-coordinate interval hull of the pilot cloud widened by
`slack_margin` x (cloud coordinate range) and clipped to `bounds`, plus a slab
`s_lo ≤ a·u ≤ s_hi` on the sum of active-power controls (`a` is the 0/1
indicator of P coordinates). `slack_margin = Inf` returns the plain control
box with no slab.
"""
function _build_polytope_relaxation(oracle, bounds::Vector{Tuple{Float64, Float64}},
        pilot_points::Vector{Vector{Float64}}; slack_margin::Float64=5.0)
    case_data = oracle.case_data
    n = case_data.qc_data.n
    ind_u = case_data.ind_u
    dim = length(bounds)
    a = Float64[idx <= n ? 1.0 : 0.0 for idx in ind_u]
    lo = Float64[b[1] for b in bounds]
    hi = Float64[b[2] for b in bounds]
    s_lo, s_hi = -Inf, Inf

    if isfinite(slack_margin) && length(pilot_points) >= 2
        for i in 1:dim
            cvals = [p[i] for p in pilot_points]
            cmin, cmax = minimum(cvals), maximum(cvals)
            r = max(cmax - cmin, 0.02 * max(abs(cmin), abs(cmax), 1e-3))
            lo[i] = max(lo[i], cmin - slack_margin * r)
            hi[i] = min(hi[i], cmax + slack_margin * r)
        end
        if any(a .> 0)
            sums = [dot(a, p) for p in pilot_points]
            smin, smax = minimum(sums), maximum(sums)
            r = max(smax - smin, 0.02 * max(abs(smin), abs(smax), 1e-3))
            s_lo = smin - slack_margin * r
            s_hi = smax + slack_margin * r
        end
    end
    return (; lo, hi, a, s_lo, s_hi)
end

# Chord of the polytope along `point + t * direction`: closed-form ratio test.
function _polytope_chord(R, point::Vector{Float64}, direction::Vector{Float64};
        tol::Float64=1e-12)
    t_min, t_max = -Inf, Inf
    for i in eachindex(direction)
        di = direction[i]
        if abs(di) <= tol
            (point[i] < R.lo[i] - 1e-9 || point[i] > R.hi[i] + 1e-9) &&
                return 0.0, 0.0, false
            continue
        end
        t1 = (R.lo[i] - point[i]) / di
        t2 = (R.hi[i] - point[i]) / di
        t_min = max(t_min, min(t1, t2))
        t_max = min(t_max, max(t1, t2))
    end
    ad = dot(R.a, direction)
    ax = dot(R.a, point)
    if abs(ad) <= tol
        (ax < R.s_lo - 1e-9 || ax > R.s_hi + 1e-9) && return 0.0, 0.0, false
    elseif isfinite(R.s_lo) || isfinite(R.s_hi)
        t1 = (R.s_lo - ax) / ad
        t2 = (R.s_hi - ax) / ad
        t_min = max(t_min, min(t1, t2))
        t_max = min(t_max, max(t1, t2))
    end
    (isfinite(t_min) && isfinite(t_max) && (t_max - t_min) > 1e-10) ||
        return 0.0, 0.0, false
    return t_min, t_max, true
end

"""
    next_sample_relax(current_point, R, probe; precond, rng, max_dir_tries)
        -> (new_point, info)

One Metropolized relax-kernel update (see file header). `info` mirrors the
scan kernel's fields (`step`, `tries`, `found`, `same_interval`, `probes`,
`n_intervals`, `feasible_measure`, `lost`) plus `accepted::Bool`. A rejected
proposal is a legitimate stay move (`found=true, accepted=false`);
`found=false` only means no non-degenerate chord was found in
`max_dir_tries` direction draws. `same_interval` is `true` only for stays:
an accepted move carries no segment-feasibility evidence (only the endpoint
was probed), so it must not feed the connectivity ledger.
"""
function next_sample_relax(current_point::Vector{Float64}, R, probe::Function;
        precond::Union{Nothing, AbstractMatrix}=nothing,
        rng::AbstractRNG=Random.default_rng(),
        max_dir_tries::Int=25, tol::Float64=1e-8)
    dim = length(current_point)
    free_coordinates = findall(i -> (R.hi[i] - R.lo[i]) > tol, 1:dim)
    if isempty(free_coordinates)
        return copy(current_point), (; step=0.0, tries=0, found=false,
            same_interval=true, probes=0, n_intervals=0, feasible_measure=0.0,
            lost=false, accepted=false)
    end

    for tries in 1:max_dir_tries
        direction = HitAndRun._random_direction(rng, dim, precond)
        if length(free_coordinates) < dim
            for i in 1:dim
                (i in free_coordinates) || (direction[i] = 0.0)
            end
            dir_norm = norm(direction)
            dir_norm < tol && continue
            direction ./= dir_norm
        end

        t_min, t_max, ok = _polytope_chord(R, current_point, direction)
        ok || continue

        t_new = t_min + rand(rng) * (t_max - t_min)
        proposal = current_point .+ t_new .* direction
        feasible, _ = probe(proposal, nothing)
        if feasible
            return proposal, (; step=abs(t_new), tries, found=true,
                same_interval=false, probes=1, n_intervals=1,
                feasible_measure=t_max - t_min, lost=false, accepted=true)
        end
        # Metropolis stay: one true-oracle proposal per kernel invocation.
        return copy(current_point), (; step=0.0, tries, found=true,
            same_interval=true, probes=1, n_intervals=1,
            feasible_measure=t_max - t_min, lost=false, accepted=false)
    end

    return copy(current_point), (; step=0.0, tries=max_dir_tries, found=false,
        same_interval=true, probes=0, n_intervals=0, feasible_measure=0.0,
        lost=false, accepted=false)
end
