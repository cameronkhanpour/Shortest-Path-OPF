module HitAndRun

using LinearAlgebra, Random, Printf

# ============================================================================
# Full-line interval-union Hit-and-Run kernel.
#
# Stationarity. `next_sample` draws a random direction (optionally shaped by a
# full-rank preconditioner), reconstructs the FULL feasible subset of the line
# through the current point, and samples the new point uniformly from the 1-D
# Lebesgue measure of that union. Because the feasible line set is the same
# object for every point on the same line, the transition density
# p(x → y) ∝ ν(d_xy) / (λ(Λ_line) · ‖x−y‖^{n−1}) is symmetric in (x, y)
# whenever the direction density ν on the sphere is symmetric (ν(d) = ν(−d)).
# Detailed balance with respect to the uniform distribution on S therefore
# holds for ANY symmetric, full-support direction law: Unif(S^{d−1}) (the
# draft's Algorithm 2) and the preconditioned Gaussian directions used here
# (an angular central Gaussian, obtained from a full-rank symmetric factor L)
# are both valid — see the direction-choice conditions of Bélisle/Romeijn/
# Smith. The preconditioner affects mixing speed only, never the target law.
#
# Resolution caveat. The line scan evaluates feasibility on a grid of spacing
# `max_step` and bisects label changes, so feasible components thinner than
# `max_step` that fall entirely between grid points are MISSED (locked in by
# the thin-slab test in convexity_validation.jl). The component containing
# t = 0 always has its boundaries resolved because t = 0 is forced into the
# grid. Consequently the kernel targets uniformity on the max_step-resolvable
# part of S; results should quote max_step alongside any estimate.
# ============================================================================

"""
    _random_direction(rng, dim, precond)

Generates a random unit vector in `dim` dimensions. If `precond` is provided it
is a *full-rank* shaping factor `L` (the feasible set's estimated covariance
factor): the raw Gaussian is multiplied by `L` so that proposed directions track
the set's natural anisotropy, `d = L * randn`. Crucially `L` is never rank
truncated, so every ambient direction keeps positive probability and the sampler
stays full-dimensional (no manifold collapse). Multiplying by a symmetric factor
keeps the direction distribution symmetric, which preserves the uniform
stationary distribution of Hit-and-Run (see module header).
"""
function _random_direction(rng::AbstractRNG, dim::Int,
        precond::Union{Nothing, AbstractMatrix}=nothing)
    if isnothing(precond)
        direction = randn(rng, dim)
    else
        direction = precond * randn(rng, size(precond, 2))
        if norm(direction) < 1e-12
            direction = randn(rng, dim)
        end
    end
    return direction / norm(direction)
end

"""
    _line_box_parameter_range(direction, point, box; tol)

Finds the parameter interval `[t_min, t_max]` for which the line
`point + t * direction` stays inside the hyper-rectangle `box`.
"""
function _line_box_parameter_range(direction::Vector{Float64},
        point::Vector{Float64},
        box::Vector{Tuple{Float64, Float64}};
        tol::Float64=1e-8)
    t_min = -Inf
    t_max = Inf

    for i in eachindex(direction)
        dir_i = direction[i]
        lo_i, hi_i = box[i]

        if abs(dir_i) <= tol
            if point[i] < lo_i - tol || point[i] > hi_i + tol
                return 0.0, 0.0, false
            end
            continue
        end

        t1 = (lo_i - point[i]) / dir_i
        t2 = (hi_i - point[i]) / dir_i
        t_lo = min(t1, t2)
        t_hi = max(t1, t2)
        t_min = max(t_min, t_lo)
        t_max = min(t_max, t_hi)

        if t_min > t_max + tol
            return 0.0, 0.0, false
        end
    end

    if !isfinite(t_min) || !isfinite(t_max) || (t_max - t_min) <= tol
        return 0.0, 0.0, false
    end

    return t_min, t_max, true
end

"""
    _locate_feasibility_transition(pred, t_left, left_flag, t_right, right_flag; tol, max_iter)

Refines, by bisection, a transition point between a feasible and an infeasible
endpoint on the same line. `pred(t)::Bool` is the feasibility predicate along the
line.
"""
function _locate_feasibility_transition(pred::Function,
        t_left::Float64, left_flag::Bool,
        t_right::Float64, right_flag::Bool;
        tol::Float64=1e-8, max_iter::Int=60)
    left_flag == right_flag &&
        error("Transition refinement requires endpoints with different feasibility labels.")

    lo = t_left
    hi = t_right
    lo_flag = left_flag

    for _ in 1:max_iter
        mid = (lo + hi) / 2.0
        mid_flag = pred(mid)
        if mid_flag == lo_flag
            lo = mid
        else
            hi = mid
        end
        abs(hi - lo) < tol && break
    end

    return (lo + hi) / 2.0
end

# Last non-`nothing` entry of `states[1:k]`, or `nothing`.
function _last_state(states::AbstractVector, k::Int)
    for i in k:-1:1
        isnothing(states[i]) || return states[i]
    end
    return nothing
end

"""
    _feasible_intervals_along_line(current_point, direction, t_min, t_max, probe;
        max_step, tol, max_iter, boundary_tol, scan_mode, coarse_factor)

Approximates the full set `S ∩ {current_point + t * direction : t ∈ [t_min, t_max]}`
as a union of feasible parameter intervals. `probe(u, warm_start) -> (Bool, x)`
is the feasibility oracle; the converged power-flow state of each grid point is
recorded and reused as the warm start for its neighbour, which keeps Newton on a
consistent solution branch and reduces false infeasibility labels. Each
feasible/infeasible transition is refined by bisection whose predicate
warm-starts from the *local* bracketing grid states (never from the far end of
the line), and chains its own converged states as it narrows the bracket.

Keywords:
- `max_step`: scan resolution. Thin components below this scale that fall
  between grid points are missed; the component containing `t = 0` is always
  resolved because `0` is forced into the grid.
- `boundary_tol`: bisection convergence tolerance for transition points.
  Defaults to `max(tol, 1e-6 * (t_max - t_min))` — relative to the line range,
  which saves ~10 oracle calls per transition versus the absolute `tol`.
- `scan_mode`: `:uniform` (default) scans the whole range at `max_step`.
  `:two_scale` first scans at `coarse_factor * max_step` and re-scans at
  `max_step` only inside coarse cells whose endpoints disagree. This cuts the
  probe count roughly `coarse_factor`-fold on long lines but WORSENS thin-
  component detection in the far field: a component smaller than the coarse
  step lying between two same-label coarse points is missed even if it is
  wider than `max_step`. Boundaries of the `t = 0` component are still
  resolved at `max_step` resolution (its bracketing cells are mixed-label and
  therefore refined).
"""
function _feasible_intervals_along_line(current_point::Vector{Float64},
        direction::Vector{Float64},
        t_min::Float64,
        t_max::Float64,
        probe::Function;
        max_step::Float64=0.02,
        tol::Float64=1e-8,
        max_iter::Int=60,
        boundary_tol::Union{Nothing, Float64}=nothing,
        scan_mode::Symbol=:uniform,
        coarse_factor::Int=4)
    if (t_max - t_min) <= tol
        return Tuple{Float64, Float64}[]
    end
    btol = isnothing(boundary_tol) ?
        max(tol, 1e-6 * (t_max - t_min)) : max(tol, boundary_tol)

    scan_step = if scan_mode === :two_scale
        coarse_factor * max_step
    elseif scan_mode === :uniform
        max_step
    else
        error("Unknown scan_mode $(scan_mode); use :uniform or :two_scale.")
    end

    n_steps = max(1, ceil(Int, (t_max - t_min) / scan_step))
    grid = collect(range(t_min, t_max; length=n_steps + 1))
    if !any(abs(t) <= tol for t in grid) && t_min < 0.0 < t_max
        push!(grid, 0.0)
        sort!(grid)
    end

    # Evaluate feasibility over the grid, chaining the converged PF state of
    # each point as the warm start for the next so Newton stays on one branch;
    # record every point's own converged state for local bisection seeding.
    flags = Vector{Bool}(undef, length(grid))
    states = Vector{Any}(undef, length(grid))
    warm = nothing
    for (idx, t) in enumerate(grid)
        feasible, x = probe(current_point .+ t .* direction, warm)
        flags[idx] = feasible
        states[idx] = x
        if !isnothing(x)
            warm = x
        end
    end

    # Two-scale refinement: re-scan mixed-label coarse cells at max_step,
    # warm-starting from the cell's left state.
    if scan_mode === :two_scale
        fine_grid = Float64[]
        fine_flags = Bool[]
        fine_states = Any[]
        for k in 1:(length(grid) - 1)
            push!(fine_grid, grid[k])
            push!(fine_flags, flags[k])
            push!(fine_states, states[k])
            flags[k] == flags[k + 1] && continue
            warm_fine = isnothing(states[k]) ? _last_state(states, k) : states[k]
            t = grid[k] + max_step
            while t < grid[k + 1] - tol
                feasible, x = probe(current_point .+ t .* direction, warm_fine)
                push!(fine_grid, t)
                push!(fine_flags, feasible)
                push!(fine_states, x)
                if !isnothing(x)
                    warm_fine = x
                end
                t += max_step
            end
        end
        push!(fine_grid, grid[end])
        push!(fine_flags, flags[end])
        push!(fine_states, states[end])
        grid, flags, states = fine_grid, fine_flags, fine_states
    end

    intervals = Tuple{Float64, Float64}[]
    current_start = nothing

    for k in 1:(length(grid) - 1)
        t_left = grid[k]
        t_right = grid[k + 1]
        left_flag = flags[k]
        right_flag = flags[k + 1]

        if left_flag && isnothing(current_start)
            current_start = t_left
        end

        if left_flag != right_flag
            # Bisection predicate seeded with the *local* bracketing state (not
            # the end-of-scan warm state), chaining its own states as it goes.
            seed = !isnothing(states[k]) ? states[k] :
                (!isnothing(states[k + 1]) ? states[k + 1] : _last_state(states, k))
            warm_local = Ref{Any}(seed)
            pred = (t) -> begin
                flag, x = probe(current_point .+ t .* direction, warm_local[])
                if !isnothing(x)
                    warm_local[] = x
                end
                return flag
            end
            boundary = _locate_feasibility_transition(pred, t_left, left_flag,
                t_right, right_flag; tol=btol, max_iter)

            if left_flag
                push!(intervals, (current_start, boundary))
                current_start = nothing
            else
                current_start = boundary
            end
        elseif left_flag && right_flag && k == length(grid) - 1
            push!(intervals, (current_start, t_right))
            current_start = nothing
        end
    end

    # Guard: a feasible run that opened at the final edge (isolated feasible end
    # node) would otherwise be dropped. Close it at the last grid point.
    if !isnothing(current_start)
        push!(intervals, (current_start, grid[end]))
    end

    if !isempty(intervals)
        merged = Tuple{Float64, Float64}[intervals[1]]
        for interval in intervals[2:end]
            prev_lo, prev_hi = merged[end]
            lo, hi = interval
            if lo <= prev_hi + tol
                merged[end] = (prev_lo, max(prev_hi, hi))
            else
                push!(merged, interval)
            end
        end
        return merged
    end

    return intervals
end

"""
    _sample_from_interval_union(rng, intervals; tol)

Samples uniformly from the one-dimensional measure of a union of intervals.
"""
function _sample_from_interval_union(rng::AbstractRNG,
        intervals::Vector{Tuple{Float64, Float64}};
        tol::Float64=1e-8)
    lengths = [max(0.0, hi - lo) for (lo, hi) in intervals]
    total_length = sum(lengths)
    total_length <= tol && return nothing

    target = rand(rng) * total_length
    cumulative = 0.0
    for (interval, length) in zip(intervals, lengths)
        cumulative += length
        if target <= cumulative
            lo, hi = interval
            return lo + rand(rng) * (hi - lo)
        end
    end

    lo, hi = intervals[end]
    return lo + rand(rng) * (hi - lo)
end

"""
    next_sample(current_point, box, probe; max_step, tol, max_iter, precond, rng,
        max_tries, boundary_tol, scan_mode, coarse_factor)

Generates the next sample using a full-line, preconditioned Hit-and-Run update.
A random direction (shaped by `precond` if given) is drawn, the resolved feasible
intervals of the line through `current_point` are reconstructed, and a new point
is sampled uniformly from their union. `probe(u, warm_start) -> (Bool, x)` is the
feasibility oracle returning the converged PF state for warm-starting.

At most `max_tries` directions are attempted; on exhaustion the current point is
returned unchanged as a "stay" move with `found=false` (the standard fallback —
retrying forever risks an infinite loop when the oracle mislabels the current
point). `lost=true` in that case flags that the current point itself no longer
labels feasible, which distinguishes oracle drift from mere unlucky directions.

Returns `(new_point, info)` with fields:
- `step`: Euclidean step length (directions are unit norm).
- `tries`: number of directions attempted.
- `found`: whether a move was made.
- `same_interval`: `true` iff the sampled parameter lies in the same feasible
  interval as `t = 0` — a *proof* that old and new point are in one
  path-connected component (the segment between them is feasible). `false`
  means "no such proof" (the move jumped intervals), never "disconnected".
  Stay moves report `true`.
- `probes`: total number of oracle calls consumed by this update.
- `n_intervals`: number of feasible intervals resolved on the accepted line.
- `feasible_measure`: total 1-D measure of those intervals.
- `lost`: see above.

Note: the box-clamp some callers apply afterwards is a floating-point snap (the
sampled `t` is already confined to the box's parameter range), not a projection
that could bias the stationary law.
"""
function next_sample(current_point::Vector{Float64}, box::Vector{Tuple{Float64, Float64}},
        probe::Function; max_step::Float64=0.02, tol::Float64=1e-8,
        max_iter::Int=60, precond::Union{Nothing, AbstractMatrix}=nothing,
        rng::AbstractRNG=Random.default_rng(),
        max_tries::Int=25,
        boundary_tol::Union{Nothing, Float64}=nothing,
        scan_mode::Symbol=:uniform,
        coarse_factor::Int=4)
    dim = length(current_point)
    probe_count = Ref(0)
    counted_probe = (u, warm) -> begin
        probe_count[] += 1
        return probe(u, warm)
    end

    free_coordinates = findall(i -> (box[i][2] - box[i][1]) > tol, eachindex(box))
    if isempty(free_coordinates)
        return copy(current_point), (; step=0.0, tries=0, found=false,
            same_interval=true, probes=probe_count[], n_intervals=0,
            feasible_measure=0.0, lost=false)
    end

    for tries in 1:max_tries
        direction = _random_direction(rng, dim, precond)
        # Never propose motion along effectively-fixed coordinates.
        if length(free_coordinates) < dim
            for i in eachindex(box)
                if !(i in free_coordinates)
                    direction[i] = 0.0
                end
            end
            dir_norm = norm(direction)
            dir_norm < tol && continue
            direction ./= dir_norm
        end

        t_min_box, t_max_box, success = _line_box_parameter_range(direction, current_point, box; tol)
        if !success
            continue
        end

        intervals = _feasible_intervals_along_line(current_point, direction,
            t_min_box, t_max_box, counted_probe;
            max_step, tol, max_iter, boundary_tol, scan_mode, coarse_factor)
        isempty(intervals) && continue

        t_new = _sample_from_interval_union(rng, intervals; tol)
        isnothing(t_new) && continue

        new_point = current_point .+ t_new .* direction
        feasible, _ = counted_probe(new_point, nothing)
        feasible || continue

        idx_zero = findfirst(iv -> iv[1] - tol <= 0.0 <= iv[2] + tol, intervals)
        idx_new = findfirst(iv -> iv[1] - tol <= t_new <= iv[2] + tol, intervals)
        same_interval = !isnothing(idx_zero) && idx_zero == idx_new
        feasible_measure = sum(hi - lo for (lo, hi) in intervals)

        return new_point, (; step=abs(t_new), tries, found=true,
            same_interval, probes=probe_count[], n_intervals=length(intervals),
            feasible_measure, lost=false)
    end

    lost = !counted_probe(current_point, nothing)[1]
    return copy(current_point), (; step=0.0, tries=max_tries, found=false,
        same_interval=true, probes=probe_count[], n_intervals=0,
        feasible_measure=0.0, lost)
end

"""
    scan_segment(x, y, probe; max_step, tol, max_iter, boundary_tol, scan_mode,
        coarse_factor) -> Vector{Tuple{Float64, Float64}}

Resolves the feasible subset of the straight segment `[x, y]` as a union of
sub-intervals expressed in the normalized parameter `t ∈ [0, 1]`
(`u(t) = x + t*(y - x)`). This is the computational core of the draft's
segment-containment kernel `r(x, y)`: the summed length of the returned
intervals is the Lebesgue fraction of the segment inside `S`.

`max_step` is the scan resolution in *ambient* (u-space) units, the same
semantics as in `next_sample` — features of the segment thinner than
`max_step` may be missed. Degenerate segments (`‖y − x‖ ≤ tol`) return
`[(0.0, 1.0)]`, matching the convention `r(x, x) = 1`.
"""
function scan_segment(x::Vector{Float64}, y::Vector{Float64}, probe::Function;
        max_step::Float64=0.02, tol::Float64=1e-8, max_iter::Int=60,
        boundary_tol::Union{Nothing, Float64}=nothing,
        scan_mode::Symbol=:uniform, coarse_factor::Int=4)
    displacement = y .- x
    len = norm(displacement)
    len <= tol && return Tuple{Float64, Float64}[(0.0, 1.0)]
    direction = displacement ./ len
    intervals = _feasible_intervals_along_line(x, direction, 0.0, len, probe;
        max_step, tol, max_iter, boundary_tol, scan_mode, coarse_factor)
    return [(lo / len, hi / len) for (lo, hi) in intervals]
end

export next_sample, scan_segment

end
