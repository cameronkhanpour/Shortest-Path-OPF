# Sampling support for the AC-OPF convexity metric.
#
# This file is `include`d into `module ConvexityMetric`, so it shares that
# module's imports (QC, SP, HitAndRun, PM, Ipopt, LinearAlgebra, Statistics,
# Random). It builds the feasibility oracle from the existing shortest-path /
# power-flow machinery (QC.*, SP.*), defines the control-space bounding box, the
# full-rank Hit-and-Run preconditioner, the interior seed search, and the
# single-chain and multi-chain Hit-and-Run sampling drivers.


# --- Feasibility oracle ---------------------------------------------------

"""
    _create_feasibility_oracle(case_file; ind_u, u0_override)

Builds the feasibility oracle for the AC-OPF feasible set in control space,
reusing `QC.compute_qc`, `SP.load_case`, `SP.make_functions` and the power-flow
solver `case_data.pf_solver`. Returns a NamedTuple with:

- `is_feasible(u)::Bool` — feasibility of control point `u` (for plotting/metric).
- `probe_feasible(u, warm_start)::(Bool, x)` — sampler-facing variant that
  warm-starts the power flow from `warm_start` and returns the converged state
  `x` (returned even when OPF-infeasible, so neighbouring line points can reuse
  it and stay on a single Newton branch).
- `make_probe(; use_shared_seed=true)` — probe *factory*: each call returns
  `(; probe, stats)` with its own private warm-seed and failure counters, so
  concurrent chains never share mutable state. With `use_shared_seed=false`
  the probe is *deterministic*: its label depends only on `(u, warm_start)`
  (base PF seed, then flat start), never on call history — required for
  reproducible references (grid ground truth, rejection sampling).
- `case_data`, `case_functions`, `mpc`, `u0_ref`.
- `diagnostics()` — `(; pf_fail, opf_infeas)` counters of the default probe,
  distinguishing power-flow non-convergence from genuine OPF-constraint
  infeasibility.

Note: the returned feasibility label is branch-dependent — `u` is declared
feasible if *some* power-flow solution branch reachable from the tried seeds
satisfies the constraints. A stateful (shared-seed) probe can therefore label a
point differently depending on history; the deterministic variant removes that
history-dependence at the cost of more false negatives far from the base point.
"""
function _create_feasibility_oracle(case_file::String;
        ind_u::Union{Vector{Int64}, UnitRange{Int64}, Nothing}=nothing,
        u0_override=nothing)
    mpc = QC.load_case(case_file)
    case_qc = QC.compute_qc(mpc, false)
    if occursin("case9dongchan", case_file) && isnothing(ind_u)
        case_data = SP.load_case(case_file, case_qc, 2:3)
    else
        case_data = SP.load_case(case_file, case_qc, ind_u)
    end

    u0_ref = isnothing(u0_override) ? case_data.qc_data.u0 : u0_override
    tol_pf, iter_max_pf = 1e-8, 20
    tol_con = 1e-6
    case_functions = SP.make_functions(case_data, tol_con, tol_pf, iter_max_pf, u0_ref)

    base_pf_seed = deepcopy(case_data.qc_data.x0)

    function make_probe(; use_shared_seed::Bool=true)
        last_seed = Ref(deepcopy(base_pf_seed))
        pf_fail_count = Ref(0)
        opf_infeas_count = Ref(0)

        function probe(u::Vector{Float64}, warm_start=nothing)
            seeds = if use_shared_seed
                isnothing(warm_start) ?
                    (last_seed[], base_pf_seed, nothing) :
                    (warm_start, last_seed[], base_pf_seed, nothing)
            else
                isnothing(warm_start) ?
                    (base_pf_seed, nothing) :
                    (warm_start, base_pf_seed, nothing)
            end
            converged_x = nothing
            for pf_seed in seeds
                x, flag = case_data.pf_solver(u, u0_ref, tol_pf, iter_max_pf, pf_seed)
                flag == 0 && continue
                converged_x = x
                cons, pf_cons = case_functions.point_oracle(case_functions, u, x)
                if maximum(cons, init=-Inf) <= tol_con &&
                        maximum(abs.(pf_cons), init=0.0) <= tol_pf
                    use_shared_seed && (last_seed[] = copy(x))
                    return true, x
                end
            end
            isnothing(converged_x) ? (pf_fail_count[] += 1) : (opf_infeas_count[] += 1)
            return false, converged_x
        end

        stats() = (; pf_fail=pf_fail_count[], opf_infeas=opf_infeas_count[])
        return (; probe, stats)
    end

    default_probe = make_probe()
    probe_feasible = default_probe.probe
    is_feasible(u::Vector{Float64}) = probe_feasible(u)[1]
    diagnostics() = default_probe.stats()

    return (; is_feasible, probe_feasible, make_probe, case_data, case_functions,
        mpc, u0_ref, diagnostics)
end


# --- Control-space bounding box -------------------------------------------

"""
    get_u_bounds(mpc, ind_u)

Bounding box for the selected control coordinates, consistent with the
constraints `is_feasible` enforces:

- Active-power controls (`u_idx ≤ n`): per-bus *summed* generator limits
  `(Σ pmin, Σ pmax)`, matching the generator merging in `QC.parse_case`.
- PV-bus voltage controls (`u_idx > n`, non-slack): `(vmin², vmax²)` because the
  control is `V²`.
- Slack-bus voltage control: `(vmin, vmax)` because the slack control is the real
  voltage `V` (`rect_pf` uses `fx[n+vd]=x[vd]`), not `V²`.
"""
function get_u_bounds(mpc::Dict{String, Any},
        ind_u::Union{Vector{Int64}, UnitRange{Int64}})
    n = length(mpc["bus"])
    dim_u = length(ind_u)
    bounds = Vector{Tuple{Float64, Float64}}(undef, dim_u)

    # Per-bus summed generator limits (mirrors QC.parse_case merging).
    pmin_bus = Dict{Int, Float64}()
    pmax_bus = Dict{Int, Float64}()
    for (_, gen) in mpc["gen"]
        b = gen["gen_bus"]
        pmin_bus[b] = get(pmin_bus, b, 0.0) + gen["pmin"]
        pmax_bus[b] = get(pmax_bus, b, 0.0) + gen["pmax"]
    end

    # Slack bus (bus_type 3) — its voltage control is V, not V².
    slack_bus = nothing
    for (_, bus) in mpc["bus"]
        if bus["bus_type"] == 3
            slack_bus = bus["bus_i"]
        end
    end

    for (i, u_idx) in enumerate(ind_u)
        if u_idx <= n
            b = u_idx
            bounds[i] = haskey(pmax_bus, b) ? (pmin_bus[b], pmax_bus[b]) : (-Inf, Inf)
        else
            b = u_idx - n
            bus = mpc["bus"]["$(b)"]
            if b == slack_bus
                bounds[i] = (bus["vmin"], bus["vmax"])
            else
                bounds[i] = (bus["vmin"]^2, bus["vmax"]^2)
            end
        end
    end
    return bounds
end


# --- Small geometric / statistical helpers --------------------------------

function _project_to_box(point::Vector{Float64}, bounds::Vector{Tuple{Float64, Float64}})
    projected = copy(point)
    for i in eachindex(projected)
        projected[i] = clamp(projected[i], bounds[i][1], bounds[i][2])
    end
    return projected
end

function _active_box_bound_count(point::Vector{Float64},
        bounds::Vector{Tuple{Float64, Float64}};
        tol::Float64=1e-5)
    count = 0
    for i in eachindex(point)
        (bounds[i][2] - bounds[i][1]) <= tol && continue
        if (point[i] - bounds[i][1]) <= tol || (bounds[i][2] - point[i]) <= tol
            count += 1
        end
    end
    return count
end

function _max_pairwise_distance(points::Vector{Vector{Float64}})
    length(points) < 2 && return 0.0
    best = 0.0
    for i in 1:length(points), j in (i + 1):length(points)
        best = max(best, norm(points[i] - points[j]))
    end
    return best
end


# --- Full-rank Hit-and-Run preconditioner ---------------------------------

# Symmetric PSD square root via eigendecomposition. Tolerates zero (fixed)
# directions, unlike Cholesky, so the result can have exactly-zero columns.
function _psd_sqrt(A::AbstractMatrix)
    F = eigen(Symmetric(Matrix(A)))
    return F.vectors * Diagonal(sqrt.(max.(F.values, 0.0)))
end

"""
    _pilot_preconditioner(points, bounds; ε)

Returns a full-rank shaping factor `L` (`L*Lᵀ = Σreg`) for preconditioned
Hit-and-Run. `Σ` is the covariance of the pilot OPF cloud — an estimate of the
feasible set's own shape — and `Σreg = Σ + ε·diag(width²)` floors every free
coordinate's variance proportional to its box width. This keeps `L` full rank
(every direction has positive probability ⇒ the sample stays full-dimensional)
while still concentrating proposals along the directions the feasible set
actually extends. Fixed coordinates (zero box width) are forced to zero so they
are never proposed. Unlike a rank-truncated SVD basis, no direction is dropped.
"""
function _pilot_preconditioner(points::Vector{Vector{Float64}},
        bounds::Vector{Tuple{Float64, Float64}}; ε::Float64=1e-2)
    dim = length(bounds)
    widths = Float64[hi - lo for (lo, hi) in bounds]
    free = [isfinite(w) && w > 1e-12 for w in widths]
    floor_var = [free[i] ? widths[i]^2 : 0.0 for i in 1:dim]

    Σ = zeros(Float64, dim, dim)
    if length(points) >= 2
        M = reduce(hcat, points)               # dim × m
        Σ = Matrix(Statistics.cov(M; dims=2))
    end
    # Never move fixed coordinates.
    Σ[.!free, :] .= 0.0
    Σ[:, .!free] .= 0.0
    Σreg = Σ + ε .* Diagonal(floor_var)
    return _psd_sqrt(Σreg)
end


# --- Pilot OPF cloud ------------------------------------------------------

function _opf_point_from_solution(case_data, opf_bus_solution)
    n = case_data.qc_data.n
    opf_x = zeros(Float64, 2 * n)
    for (bus, vir) in opf_bus_solution
        k = parse(Int, bus)
        opf_x[k] = vir["vr"]
        opf_x[n + k] = vir["vi"]
    end
    opf_u = (case_data.J_c + 0.5 .* sum(map((k) ->
        case_data.J_k[k] * opf_x[k], 1:(2 * n)))) * opf_x
    return opf_u[case_data.ind_u] .+ case_data.PdQd[case_data.ind_u]
end

"""
    _randomized_opf_point_cloud(case_data, mpc; trials, rng)

Solves AC-OPF with random *interior* generator targets to obtain a cloud of
feasible points whose spread/covariance estimates the feasible set's extent and
shape. Each generator is given a strictly convex cost `(Pg − ps)²` toward a
random setpoint `ps ∈ [pmin, pmax]`. Linear costs (the previous approach) drive
every generator to a P limit, producing vertices jammed against many box bounds —
useless as interior seeds and a poor covariance estimate of the set's body;
random targets give interior, well-spread points instead.
"""
function _randomized_opf_point_cloud(case_data, mpc;
        trials::Int=16, rng::AbstractRNG=Random.MersenneTwister(1))
    solver = PM.optimizer_with_attributes(Ipopt.Optimizer,
        "print_level" => 0,
        "constr_viol_tol" => 1e-6,
        "acceptable_constr_viol_tol" => 1e-6)

    points = Vector{Vector{Float64}}()
    for _ in 1:trials
        mpc_mod = deepcopy(mpc)
        for (_, gen) in mpc_mod["gen"]
            ps = gen["pmin"] + rand(rng) * (gen["pmax"] - gen["pmin"])
            # Force a polynomial quadratic cost so the override is honored
            # regardless of the case's original cost model.
            gen["model"] = 2
            gen["ncost"] = 3
            gen["cost"] = [1.0; -2.0 * ps; ps^2]
        end

        jump_model = PM.instantiate_model(mpc_mod, PM.ACRPowerModel, PM.build_opf;
            ref_extensions=[])
        result = PM.optimize_model!(jump_model,
            relax_integrality=false,
            optimizer=solver,
            solution_processors=[])

        if !haskey(result, "solution") || !haskey(result["solution"], "bus")
            continue
        end
        push!(points, _opf_point_from_solution(case_data, result["solution"]["bus"]))
    end
    return points
end


# --- Interior seed search -------------------------------------------------

# Constraint margin of a feasible control point: larger ⇒ deeper interior.
function _seed_margin(oracle, u::Vector{Float64})
    feasible, x = oracle.probe_feasible(u, nothing)
    feasible || return -Inf
    cons = oracle.case_functions.point_oracle(oracle.case_functions, u, x)[1]
    return -maximum(cons; init=-Inf)
end

function _default_initial_point(oracle)
    case_data = oracle.case_data
    ind_u = case_data.ind_u
    u_start_full, _, u_end_full, _ = SP.get_endpoints(oracle.mpc, case_data, 1e-6,
        Random.MersenneTwister())
    u_start = u_start_full[ind_u] .+ case_data.PdQd[ind_u]
    u_end = u_end_full[ind_u] .+ case_data.PdQd[ind_u]
    for candidate in (0.5 .* (u_start .+ u_end), u_end, u_start)
        oracle.is_feasible(candidate) && return candidate
    end
    error("Could not find an initial feasible point for sampling.")
end

"""
    _find_sampling_seed(oracle, bounds, pilot_points)

Picks the most-interior feasible point among the pilot OPF cloud, its pairwise
midpoints, and (for small clouds) triple centroids, scored by constraint margin
via `case_functions.point_oracle`. Falls back to `_default_initial_point`.
"""
function _find_sampling_seed(oracle, bounds::Vector{Tuple{Float64, Float64}},
        pilot_points::Vector{Vector{Float64}})
    # The constraint margin saturates at the relaxation tolerance for every
    # OPF-derived point, so it is useless as the primary selector; the number of
    # active *box* bounds is the real signal — a vertex jammed against many
    # bounds has a tiny local feasible cone and freezes the walk. Prefer the
    # fewest active box bounds, breaking ties by the larger margin. (Refs, not
    # rebound closure locals, so the nested `consider` mutates without boxing.)
    best_point = Ref{Union{Nothing, Vector{Float64}}}(nothing)
    best_ab = Ref(typemax(Int))
    best_margin = Ref(-Inf)
    function consider(candidate)
        projected = _project_to_box(candidate, bounds)
        m = _seed_margin(oracle, projected)
        m == -Inf && return  # infeasible candidate
        ab = _active_box_bound_count(projected, bounds)
        if ab < best_ab[] || (ab == best_ab[] && m > best_margin[])
            best_ab[] = ab
            best_margin[] = m
            best_point[] = projected
        end
        return
    end

    np = length(pilot_points)
    for p in pilot_points
        consider(p)
    end
    for i in 1:np, j in (i + 1):np
        consider(0.5 .* (pilot_points[i] .+ pilot_points[j]))
    end
    if np <= 14
        for i in 1:np, j in (i + 1):np, k in (j + 1):np
            consider((pilot_points[i] .+ pilot_points[j] .+ pilot_points[k]) ./ 3.0)
        end
    end

    if !isnothing(best_point[])
        @info "Interior sampling seed: $(best_ab[]) active box bounds, " *
            "constraint margin $(round(best_margin[], sigdigits=3))."
        return best_point[]
    end
    return _project_to_box(_default_initial_point(oracle), bounds)
end

"""
    _select_chain_seeds(oracle, bounds, pilot_points, n_chains;
        rng, extra_rejection_trials) -> Vector{Vector{Float64}}

Selects `n_chains` feasible, interior, mutually well-separated starting points
for multi-chain sampling. The candidate pool is the feasible subset of the
pilot OPF cloud, its pairwise midpoints, and (optionally) a small budget of
uniform-box rejection probes (`extra_rejection_trials`; usually 0 hits in
high dimension — it exists to give components not reachable by the pilot OPF
runs *some* chance of being discovered). Candidates sitting on more than
(min + 2) active box bounds are discarded (near-vertex seeds freeze the walk);
the rest are picked greedily by farthest-point (k-center) traversal starting
from the most-interior candidate. If fewer distinct candidates than chains
exist, seeds are reused cyclically (chains then differ only by RNG).

Honest limitation: all pilot points come from Ipopt runs, which may converge
into a single basin/component — seed diversity here does NOT guarantee
coverage of all disconnected components, so downstream component counts are
lower bounds.
"""
function _select_chain_seeds(oracle, bounds::Vector{Tuple{Float64, Float64}},
        pilot_points::Vector{Vector{Float64}}, n_chains::Int;
        rng::AbstractRNG=Random.default_rng(), extra_rejection_trials::Int=0)
    candidates = Vector{Vector{Float64}}()
    ab_counts = Int[]
    function consider(candidate)
        projected = _project_to_box(candidate, bounds)
        any(norm(projected .- c) <= 1e-10 for c in candidates) && return
        oracle.probe_feasible(projected, nothing)[1] || return
        push!(candidates, projected)
        push!(ab_counts, _active_box_bound_count(projected, bounds))
        return
    end

    np = length(pilot_points)
    for p in pilot_points
        consider(p)
    end
    for i in 1:np, j in (i + 1):np
        consider(0.5 .* (pilot_points[i] .+ pilot_points[j]))
    end
    if extra_rejection_trials > 0 &&
            all(isfinite(lo) && isfinite(hi) for (lo, hi) in bounds)
        for _ in 1:extra_rejection_trials
            consider([lo + rand(rng) * (hi - lo) for (lo, hi) in bounds])
        end
    end

    if isempty(candidates)
        fallback = _project_to_box(_default_initial_point(oracle), bounds)
        return [copy(fallback) for _ in 1:n_chains]
    end

    min_ab = minimum(ab_counts)
    pool_idx = [i for i in eachindex(candidates) if ab_counts[i] <= min_ab + 2]
    pool = candidates[pool_idx]
    pool_ab = ab_counts[pool_idx]

    # Greedy k-center: start at the most-interior candidate, then repeatedly
    # add the pool point farthest from the already-selected set.
    seeds = [pool[argmin(pool_ab)]]
    while length(seeds) < min(n_chains, length(pool))
        best_i, best_d = 0, -1.0
        for (i, c) in enumerate(pool)
            d = minimum(norm(c .- s) for s in seeds)
            if d > best_d
                best_d, best_i = d, i
            end
        end
        best_d <= 1e-10 && break
        push!(seeds, pool[best_i])
    end
    n_distinct = length(seeds)
    cycle = 1
    while length(seeds) < n_chains
        push!(seeds, copy(seeds[mod1(cycle, n_distinct)]))
        cycle += 1
    end
    return seeds
end


# --- Hit-and-Run sampling drivers ------------------------------------------

"""
    _run_single_chain(probe, seed_point, bounds, num_samples; kwargs...)
        -> (points, connected_to_prev, chain_diag)

Runs one Hit-and-Run chain: `burn_in_samples` discarded updates from
`seed_point`, then `num_samples` retained points separated by
`thinning_factor` updates each.

`connected_to_prev[m]` is the *connectivity ledger*: `true` iff every kernel
update between retained samples m-1 and m stayed inside the feasible interval
containing its start (`info.same_interval`), which proves by transitivity that
the two retained samples lie in the same path-connected component. `false`
means "no proof" (some update jumped intervals) — never "disconnected".
`connected_to_prev[1]` is always `false` (no predecessor).
"""
function _run_single_chain(probe::Function, seed_point::Vector{Float64},
        bounds::Vector{Tuple{Float64, Float64}}, num_samples::Int;
        burn_in_samples::Int=500, thinning_factor::Int=20,
        max_step::Float64=0.02, precond::Union{Nothing, AbstractMatrix}=nothing,
        rng::AbstractRNG=Random.default_rng(), max_tries::Int=25,
        scan_mode::Symbol=:uniform, coarse_factor::Int=4,
        kernel::Symbol=:scan, relax=nothing)
    step_fn = if kernel === :scan
        x -> HitAndRun.next_sample(x, bounds, probe;
            max_step, precond, rng, max_tries, scan_mode, coarse_factor)
    elseif kernel === :relax
        isnothing(relax) &&
            error("kernel=:relax requires a relaxation object (see _build_polytope_relaxation).")
        x -> next_sample_relax(x, relax, probe;
            precond, rng, max_dir_tries=max_tries)
    else
        error("Unknown kernel $(kernel); use :scan or :relax.")
    end

    current_point = copy(seed_point)
    for _ in 1:burn_in_samples
        current_point, _ = step_fn(current_point)
        current_point = _project_to_box(current_point, bounds)
    end

    points = [copy(current_point)]
    connected_to_prev = [false]
    step_lengths = Float64[]
    total_tries = 0
    total_probes = 0
    moves = 0
    stay_moves = 0
    lost_events = 0
    proposals = 0
    accepts = 0
    for _ in 1:(num_samples - 1)
        block_connected = true
        for _ in 1:thinning_factor
            current_point, info = step_fn(current_point)
            current_point = _project_to_box(current_point, bounds)
            push!(step_lengths, info.step)
            total_tries += info.tries
            total_probes += info.probes
            moves += 1
            info.found || (stay_moves += 1)
            info.lost && (lost_events += 1)
            if hasproperty(info, :accepted) && info.found
                proposals += 1
                info.accepted && (accepts += 1)
            end
            block_connected &= info.same_interval
        end
        push!(points, copy(current_point))
        push!(connected_to_prev, block_connected)
    end

    chain_diag = (;
        spread = _max_pairwise_distance(points),
        mean_step = isempty(step_lengths) ? 0.0 : Statistics.mean(step_lengths),
        direction_efficiency = total_tries == 0 ? NaN : moves / total_tries,
        probes = total_probes,
        stay_moves,
        lost_events,
        accept_rate = proposals == 0 ? NaN : accepts / proposals,
        n_samples = length(points))
    return points, connected_to_prev, chain_diag
end

"""
    sample_nonconvex_space(oracle, num_samples; kwargs...)

Preconditioned full-line Hit-and-Run sampler over the feasible control set
(single chain). Returns `(sampled_points, diag)` where `diag = (; spread,
mean_step, direction_efficiency, n_samples)` are movement diagnostics used to
judge whether the chain mixed well enough to trust a convexity metric. For
multiple chains with convergence diagnostics and the connectivity ledger, use
[`sample_nonconvex_space_multichain`](@ref).

Keywords: `burn_in_samples`, `thinning_factor`, `initial_point`, `bounds`,
`max_step`, `precond` (full-rank shaping factor; built from the pilot cloud if
omitted), `pilot_points`, `rng`, `max_tries`, `scan_mode`, `coarse_factor`,
`verbose`.
"""
function sample_nonconvex_space(oracle::NamedTuple, num_samples::Int;
        burn_in_samples::Int=500, thinning_factor::Int=20,
        initial_point=nothing, bounds=nothing, max_step::Float64=0.02,
        precond::Union{Nothing, AbstractMatrix}=nothing,
        pilot_points::Union{Nothing, Vector{Vector{Float64}}}=nothing,
        rng::AbstractRNG=Random.default_rng(), max_tries::Int=25,
        scan_mode::Symbol=:uniform, coarse_factor::Int=4, verbose::Bool=true)
    case_data = oracle.case_data
    mpc = oracle.mpc
    ind_u = case_data.ind_u
    probe = oracle.probe_feasible
    bounding_box = isnothing(bounds) ? get_u_bounds(mpc, ind_u) : bounds

    cloud = pilot_points  # pilot OPF cloud, computed lazily below if needed

    # Choose the starting point.
    if !isnothing(initial_point)
        current_point = _project_to_box(initial_point, bounding_box)
    elseif !isnothing(case_data.Q) && !isnothing(case_data.u_center)
        current_point = zeros(size(case_data.Q, 2))
    elseif occursin("case9dongchan", case_data.case_dir) && length(ind_u) == 2
        current_point = _project_to_box([0.5, 0.5], bounding_box)
    else
        if isnothing(cloud)
            cloud = _randomized_opf_point_cloud(case_data, mpc;
                trials=max(16, 2 * length(ind_u)), rng)
        end
        current_point = _find_sampling_seed(oracle, bounding_box, cloud)
    end
    current_point = _project_to_box(current_point, bounding_box)
    oracle.is_feasible(current_point) ||
        error("Could not find an initial feasible point for sampling.")

    # Build the preconditioner if not supplied.
    if isnothing(precond)
        if isnothing(cloud)
            cloud = _randomized_opf_point_cloud(case_data, mpc;
                trials=max(16, 2 * length(ind_u)), rng)
        end
        precond = _pilot_preconditioner(cloud, bounding_box)
    end

    if verbose
        println("Sampling: dim=$(length(ind_u)), seed active box bounds=",
            "$(_active_box_bound_count(current_point, bounding_box))/$(length(ind_u)).")
        println("Burn-in: $(burn_in_samples) steps, then $(num_samples) samples " *
            "(thinning $(thinning_factor))...")
    end
    sampled_points, _, chain_diag = _run_single_chain(probe, current_point,
        bounding_box, num_samples; burn_in_samples, thinning_factor, max_step,
        precond, rng, max_tries, scan_mode, coarse_factor)

    diag = (;
        spread = chain_diag.spread,
        mean_step = chain_diag.mean_step,
        direction_efficiency = chain_diag.direction_efficiency,
        n_samples = chain_diag.n_samples)
    if verbose
        println("Sampling done: spread=$(round(diag.spread, sigdigits=4)), " *
            "mean step=$(round(diag.mean_step, sigdigits=4)), " *
            "dir. efficiency=$(round(diag.direction_efficiency, sigdigits=3)).")
    end
    return sampled_points, diag
end

# Convenience wrapper: loads the case internally (slower for repeated calls).
function sample_nonconvex_space(case_file::String, num_samples::Int; kwargs...)
    oracle = _create_feasibility_oracle(case_file)
    return sample_nonconvex_space(oracle, num_samples; kwargs...)
end

"""
    sample_nonconvex_space_multichain(oracle, samples_per_chain; kwargs...)

Multi-chain preconditioned Hit-and-Run over the feasible control set:
`n_chains` chains from feasible, interior, mutually well-separated seeds
(`_select_chain_seeds`), each with its own probe instance (private warm-seed
state — thread-safe) and its own RNG. Chains run in parallel over threads when
`threaded=true` and Julia has more than one thread.

Returns a NamedTuple:
- `points` — pooled samples (chain-major order).
- `chain_ids` — chain index of each pooled sample.
- `chains` — per-chain sample vectors (input format of `mcmc_diagnostics`).
- `connected_to_prev` — pooled connectivity ledger (see `_run_single_chain`);
  `false` at each chain start.
- `seeds`, `per_chain_diag`, and pooled `diag` (includes total `pf_fail` /
  `opf_infeas` across chain probes and `min_seed_separation`).

Statistical caveat: pooling chains weights disconnected components by chain
allocation, NOT by their volumes. When the chains do land in multiple
components, per-component quantities (and the component count) are the
trustworthy outputs; any pooled average over components is biased.
"""
function sample_nonconvex_space_multichain(oracle::NamedTuple, samples_per_chain::Int;
        n_chains::Int=4, burn_in_samples::Int=400, thinning_factor::Int=10,
        max_step::Float64=0.02, precond::Union{Nothing, AbstractMatrix}=nothing,
        pilot_points::Union{Nothing, Vector{Vector{Float64}}}=nothing,
        bounds=nothing, rng::AbstractRNG=Random.MersenneTwister(0),
        threaded::Bool=true, max_tries::Int=25, scan_mode::Symbol=:uniform,
        coarse_factor::Int=4, extra_rejection_trials::Int=0,
        kernel::Symbol=:scan, relax=nothing, slack_margin::Float64=5.0,
        seeds::Union{Nothing, Vector{Vector{Float64}}}=nothing,
        verbose::Bool=true)
    case_data = oracle.case_data
    if !isnothing(case_data.Q) && !isnothing(case_data.u_center)
        error("Multichain sampling does not support the reduced-subspace " *
            "(Q/u_center) mode; bounds semantics differ. Use sample_nonconvex_space.")
    end
    mpc = oracle.mpc
    ind_u = case_data.ind_u
    bounding_box = isnothing(bounds) ? get_u_bounds(mpc, ind_u) : bounds

    cloud = pilot_points
    if isnothing(cloud)
        cloud = _randomized_opf_point_cloud(case_data, mpc;
            trials=max(16, 2 * length(ind_u)), rng)
    end
    if isnothing(precond)
        precond = _pilot_preconditioner(cloud, bounding_box)
    end
    if kernel === :relax && isnothing(relax)
        relax = _build_polytope_relaxation(oracle, bounding_box, cloud; slack_margin)
    end

    # Explicit seeds override the k-center selection (used e.g. by adaptive-
    # preconditioner rounds to continue chains from their previous end states).
    if isnothing(seeds)
        seeds = _select_chain_seeds(oracle, bounding_box, cloud, n_chains;
            rng, extra_rejection_trials)
    elseif length(seeds) != n_chains
        error("Got $(length(seeds)) seeds for $(n_chains) chains.")
    end
    min_seed_separation = length(seeds) < 2 ? 0.0 :
        minimum(norm(seeds[i] .- seeds[j])
            for i in 1:length(seeds), j in 1:length(seeds) if i < j)

    if verbose
        println("Multichain sampling: dim=$(length(ind_u)), $(n_chains) chains, " *
            "$(samples_per_chain) samples/chain (burn-in $(burn_in_samples), " *
            "thinning $(thinning_factor)), threaded=$(threaded && Threads.nthreads() > 1).")
        println("Seed separation: min $(round(min_seed_separation, sigdigits=3)); " *
            "seed active box bounds: " *
            "$([_active_box_bound_count(s, bounding_box) for s in seeds]).")
    end

    # Chain-local RNGs and probes, constructed serially BEFORE any threading.
    chain_rngs = [Random.MersenneTwister(rand(rng, UInt32)) for _ in 1:n_chains]
    chain_probes = [oracle.make_probe() for _ in 1:n_chains]
    chains = Vector{Vector{Vector{Float64}}}(undef, n_chains)
    ledgers = Vector{Vector{Bool}}(undef, n_chains)
    per_chain_diag = Vector{NamedTuple}(undef, n_chains)

    run_one! = (c::Int) -> begin
        pts, ledger, dg = _run_single_chain(chain_probes[c].probe, seeds[c],
            bounding_box, samples_per_chain; burn_in_samples, thinning_factor,
            max_step, precond, rng=chain_rngs[c], max_tries, scan_mode,
            coarse_factor, kernel, relax)
        chains[c] = pts
        ledgers[c] = ledger
        per_chain_diag[c] = dg
        return
    end

    if threaded && Threads.nthreads() > 1
        Threads.@threads for c in 1:n_chains
            run_one!(c)
        end
    else
        for c in 1:n_chains
            run_one!(c)
        end
    end

    points = Vector{Vector{Float64}}()
    chain_ids = Int[]
    connected_to_prev = Bool[]
    for c in 1:n_chains
        append!(points, chains[c])
        append!(chain_ids, fill(c, length(chains[c])))
        append!(connected_to_prev, ledgers[c])
    end

    pf_fail = sum(p.stats().pf_fail for p in chain_probes)
    opf_infeas = sum(p.stats().opf_infeas for p in chain_probes)
    diag = (;
        spread = _max_pairwise_distance(points),
        mean_step = Statistics.mean([d.mean_step for d in per_chain_diag]),
        direction_efficiency = Statistics.mean(
            [d.direction_efficiency for d in per_chain_diag]),
        n_samples = length(points),
        probes = sum(d.probes for d in per_chain_diag),
        stay_moves = sum(d.stay_moves for d in per_chain_diag),
        lost_events = sum(d.lost_events for d in per_chain_diag),
        accept_rate = Statistics.mean([d.accept_rate for d in per_chain_diag]),
        min_seed_separation,
        pf_fail,
        opf_infeas)

    if verbose
        println("Multichain done: pooled spread=$(round(diag.spread, sigdigits=4)), " *
            "mean step=$(round(diag.mean_step, sigdigits=4)), " *
            "probes=$(diag.probes), stay moves=$(diag.stay_moves), " *
            "lost events=$(diag.lost_events).")
    end
    return (; points, chain_ids, chains, connected_to_prev, seeds,
        per_chain_diag, diag)
end
