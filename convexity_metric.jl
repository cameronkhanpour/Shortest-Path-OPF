module ConvexityMetric

using Memento
using PowerModels
import PowerModels as PM
import Ipopt
Memento.setlevel!(getlogger(PowerModels), "error")

import Plots as plt
import ColorSchemes as CS
using LaTeXStrings
using Dates

include("power_flow_rect_qc.jl")
import .PowerFlowRectQC as QC
include("shortest_path_v2.jl")
import .ShortestPathOPF as SP

include("hit_and_run.jl")
import .HitAndRun

using LinearAlgebra
using Statistics
using Random

# Support files by concern; all are plain includes sharing this module's scope.
# Order: diagnostics first (pure stats), then sampling (oracle/drivers), the
# segment kernel, plotting, and the validation harness last (uses everything).
include("convexity_diagnostics.jl")
include("convexity_relax_sampler.jl")
include("convexity_sampling.jl")
include("convexity_segment.jl")
include("convexity_metric_plots.jl")
include("convexity_validation.jl")

export sample_nonconvex_space, sample_nonconvex_space_multichain
export compute_ratio, compute_convexity_metric, compute_segment_ratio
export mcmc_diagnostics, sampling_verdict, compare_samples
export plot_feasible_space, plot_shortest_path, _create_feasibility_oracle, get_u_bounds
export analyze_case, analyze_cases
export run_hitandrun_validation, run_diagnostics_selftest
export run_dongchan_validation, run_uniformity_validation


# --- Convexity-metric core ------------------------------------------------

"""
    compute_ratio(start_point, end_point, case_data, case_functions; K, u0_ref)
        -> (ratio::Float64, status::Symbol)

Computes the convexity ratio ρ(x, y) = ‖x − y‖ / d_S(x, y) for a pair of points
using pre-built case infrastructure. Because the shortest path is solved on a
K-segment discretisation, this is an empirical approximation to the
continuous-space ratio, and the discrete path length upper-bounds d_S, so the
returned ratio (and any C(S) built from it) is biased *downward* within
components — the safe direction.

Statuses:
- `:line_feasible` — the straight segment was already feasible; ρ = 1 exactly.
  Also returned for coincident points (ρ(x, x) = 1 by convention).
- `:ok` — a feasible path was found and optimised; ρ ∈ (0, 1].
- `:no_path` — the relaxation parameter β could not be driven below tolerance:
  no feasible path was FOUND. This is *evidence* of disconnection between the
  endpoints, not proof — the continuation can also stall on connected pairs.
  ρ = NaN; the caller decides how to score it.
- `:solver_failure` — a numerical/solver error; ρ = NaN, pair carries no
  geometric information and should be excluded (and counted).
"""
function compute_ratio(start_point::Vector{Float64}, end_point::Vector{Float64},
        case_data, case_functions; K::Int=19, u0_ref=case_data.qc_data.u0)
    try
        dim_u = length(start_point)
        n = case_data.qc_data.n
        dim_p = dim_u + 2 * n
        tol_inner = 1e-6
        tol_pf = 1e-8
        iter_max_pf = 20
        nu_0 = 1e-6
        mu = 1e-5

        norm(end_point .- start_point) < 1e-12 && return 1.0, :line_feasible

        dt = 1.0 / (K + 1)
        tvec = collect(0.0:dt:1.0)
        n_points = length(tvec)

        # Phase 1: find a feasible path.
        v0, beta, _, _, path_data, _ = SP.get_feasible_path(case_data, start_point, end_point,
            tvec, 1e-3, tol_inner, tol_pf, 100, iter_max_pf, 0.0125, nu_0, u0_ref, false)

        beta >= tol_inner && return NaN, :no_path

        if isnothing(path_data)
            # The straight line is already feasible, so the ratio is exactly 1.
            return 1.0, :line_feasible
        end

        # Shift gI values to match tol_inner, following barrier_case_time_v2.jl.
        if length(path_data) > 2
            for k in 1:(n_points - 2)
                path_data[1][k] .-= tol_inner
            end
        end

        # Phase 2: optimise to the shortest feasible path on the current discretisation.
        v, _, _, _, _ = SP.get_shortest_path(case_functions, tvec, v0;
            tol_outer=1e-3, iter_max=100, μ=mu, nu_0, path_data)

        path_points = [v[((k-1)*dim_p+1):((k-1)*dim_p+dim_u)] for k in 1:n_points]
        pl = sum(norm(path_points[i+1] - path_points[i]) for i in 1:(n_points-1))
        pl0 = norm(end_point - start_point)

        pl < 1e-12 && return NaN, :solver_failure
        return clamp(pl0 / pl, 0.0, 1.0), :ok
    catch e
        # Surface genuine programming errors; only treat numerical/solver failures
        # as a failed pair.
        if e isa MethodError || e isa UndefVarError || e isa BoundsError
            rethrow(e)
        end
        @warn "compute_ratio failed for a point pair: $e. Returning NaN."
        return NaN, :solver_failure
    end
end


# --- Union-find (component evidence aggregation) ----------------------------

mutable struct _UnionFind
    parent::Vector{Int}
    size::Vector{Int}
end
_UnionFind(n::Int) = _UnionFind(collect(1:n), ones(Int, n))

function _find!(uf::_UnionFind, i::Int)
    while uf.parent[i] != i
        uf.parent[i] = uf.parent[uf.parent[i]]  # path halving
        i = uf.parent[i]
    end
    return i
end

function _union!(uf::_UnionFind, i::Int, j::Int)
    ri, rj = _find!(uf, i), _find!(uf, j)
    ri == rj && return
    if uf.size[ri] < uf.size[rj]
        ri, rj = rj, ri
    end
    uf.parent[rj] = ri
    uf.size[ri] += uf.size[rj]
    return
end


"""
    compute_convexity_metric(sampled_points, case_data, case_functions;
        K, u0_ref, pair_budget, rng, connected_to_prev, chain_ids, probe,
        segment_max_step, verbose) -> NamedTuple

Disconnection-aware empirical convexity metric over sampled points.

Pair selection: all `binomial(N, 2)` pairs, or — when `pair_budget` is given
and smaller — that many pairs uniformly without replacement (an incomplete
U-statistic; unbiased for the same target, see the draft's Algorithm 1).

Component identification: samples are grouped by *positive connectivity
evidence* via union-find. Edges come from (a) the sampler's connectivity
ledger (`connected_to_prev` + `chain_ids` from
`sample_nonconvex_space_multichain`: consecutive retained samples whose
intermediate kernel updates provably stayed in one feasible interval), (b)
pairs whose straight segment or shortest path was feasible, and (c) pairs
whose segment-containment ratio is 1. A `:no_path` pair whose endpoints are
nevertheless connected by other evidence is *reconciled* to
`:path_search_failure` — a stall of the path continuation, not disconnection —
and excluded from the connectivity denominator (its count is reported loudly;
if its segment ratio is 1 it is flagged as a phase-1 false negative).

Returned NamedTuple:
- `C_within`   — mean ρ over connected (`:ok`/`:line_feasible`) pairs; the
  legacy C(S) semantics (within-component convexity).
- `C_total`    — mean over connected AND `:no_path` pairs with `:no_path`
  scored as ρ = 0 (its limiting value as d_S → ∞). A *lower bound* style
  summary: `C_total = p_connected_pairs * C_within` when statuses partition.
- `p_connected_pairs` — fraction of evaluated pairs with a feasible path,
  among (connected + no-path) pairs.
- `p_same_component`  — probability two distinct samples share an
  evidence-based component label.
- `C2_total`, `C2_within` — segment-containment kernel means (draft's C₂) on
  the same pair set (`within` restricts to same-component pairs). NaN unless
  `probe` is supplied.
- counts (`n_ok`, `n_line_feasible`, `n_no_path`, `n_solver_failure`,
  `n_path_search_failure`, `n_phase1_false_negatives`, `n_pairs_evaluated`),
  `component_labels`, `n_components`, `per_component` (size + within-component
  C_k per component, largest first), `components_caveat`, and the full `pairs`
  audit trail.

Honesty caveats (also printed): (1) `n_components` counts evidence-based
groups among the *samples*: missing evidence can split one true component into
several groups, while components never visited by any sample are invisible —
so it is neither a strict lower nor upper bound of the true component count;
report it together with `p_connected_pairs`. (2) When `n_components > 1`,
pooled multi-chain samples weight components by chain allocation, NOT by
volume, so pooled averages (`C_total`, `C2_total`, `p_same_component`) are
biased; the per-component `C_k` and the counts are the trustworthy outputs.
"""
function compute_convexity_metric(sampled_points::Vector{Vector{Float64}},
        case_data, case_functions; K::Int=19, u0_ref=case_data.qc_data.u0,
        pair_budget::Union{Nothing, Int}=nothing,
        rng::AbstractRNG=Random.MersenneTwister(0),
        connected_to_prev::Union{Nothing, Vector{Bool}}=nothing,
        chain_ids::Union{Nothing, Vector{Int}}=nothing,
        probe::Union{Nothing, Function}=nothing,
        segment_max_step::Float64=0.02,
        verbose::Bool=true)
    N = length(sampled_points)
    N < 2 && error("compute_convexity_metric needs at least two sampled points.")

    all_pairs = [(i, j) for i in 1:(N - 1) for j in (i + 1):N]
    pairs_sel = if isnothing(pair_budget) || pair_budget >= length(all_pairs)
        all_pairs
    else
        all_pairs[Random.randperm(rng, length(all_pairs))[1:pair_budget]]
    end
    verbose && println("Computing convexity metric over $(length(pairs_sel)) " *
        "of $(length(all_pairs)) pairs" *
        (isnothing(probe) ? "" : " (with segment kernel C2)") * "...")

    results = Vector{NamedTuple}(undef, length(pairs_sel))
    for (idx, (i, j)) in enumerate(pairs_sel)
        verbose && print("\r  Pair $(idx)/$(length(pairs_sel))...")
        ratio, status = compute_ratio(sampled_points[i], sampled_points[j],
            case_data, case_functions; K, u0_ref)
        r_seg = NaN
        if !isnothing(probe)
            r_seg, seg_status = compute_segment_ratio(sampled_points[i],
                sampled_points[j], probe; max_step=segment_max_step)
            seg_status === :ok || (r_seg = NaN)
        end
        results[idx] = (; i, j, ratio, status, r_segment=r_seg)
    end
    verbose && println()

    # --- Component evidence (union-find) ---
    uf = _UnionFind(N)
    if !isnothing(connected_to_prev) && length(connected_to_prev) == N
        for m in 2:N
            same_chain = isnothing(chain_ids) || chain_ids[m] == chain_ids[m - 1]
            (connected_to_prev[m] && same_chain) && _union!(uf, m - 1, m)
        end
    end
    for r in results
        if r.status === :ok || r.status === :line_feasible ||
                (!isnan(r.r_segment) && r.r_segment >= 1.0 - 1e-9)
            _union!(uf, r.i, r.j)
        end
    end
    roots = [_find!(uf, i) for i in 1:N]
    root_ids = Dict{Int, Int}()
    component_labels = Vector{Int}(undef, N)
    for (i, root) in enumerate(roots)
        component_labels[i] = get!(root_ids, root, length(root_ids) + 1)
    end
    n_components = length(root_ids)

    # --- Reconciliation of :no_path against connectivity evidence ---
    for idx in eachindex(results)
        r = results[idx]
        if r.status === :no_path &&
                component_labels[r.i] == component_labels[r.j]
            results[idx] = (; r.i, r.j, r.ratio, status=:path_search_failure,
                r.r_segment)
        end
    end

    # --- Aggregates ---
    connected = [r for r in results if r.status === :ok || r.status === :line_feasible]
    n_ok = count(r -> r.status === :ok, results)
    n_line_feasible = count(r -> r.status === :line_feasible, results)
    n_no_path = count(r -> r.status === :no_path, results)
    n_solver_failure = count(r -> r.status === :solver_failure, results)
    n_path_search_failure = count(r -> r.status === :path_search_failure, results)
    n_phase1_false_negatives = count(r -> r.status === :path_search_failure &&
        !isnan(r.r_segment) && r.r_segment >= 1.0 - 1e-9, results)

    C_within = isempty(connected) ? NaN : mean(r.ratio for r in connected)
    denom = length(connected) + n_no_path
    C_total = denom == 0 ? NaN :
        sum(r.ratio for r in connected; init=0.0) / denom
    p_connected_pairs = denom == 0 ? NaN : length(connected) / denom

    comp_sizes = [count(==(k), component_labels) for k in 1:n_components]
    p_same_component = N < 2 ? NaN :
        sum(s * (s - 1) for s in comp_sizes) / (N * (N - 1))

    seg_vals = [(r.i, r.j, r.r_segment) for r in results if !isnan(r.r_segment)]
    C2_total = isempty(seg_vals) ? NaN : mean(v[3] for v in seg_vals)
    seg_within = [v[3] for v in seg_vals
        if component_labels[v[1]] == component_labels[v[2]]]
    C2_within = isempty(seg_within) ? NaN : mean(seg_within)

    order = sortperm(comp_sizes; rev=true)
    per_component = NamedTuple[]
    for k in order
        vals = [r.ratio for r in connected
            if component_labels[r.i] == k && component_labels[r.j] == k]
        push!(per_component, (; label=k, size=comp_sizes[k],
            C_k=isempty(vals) ? NaN : mean(vals), n_pairs=length(vals)))
    end

    components_caveat = n_components > 1

    if verbose
        println("Pair statuses: ok=$(n_ok), line_feasible=$(n_line_feasible), " *
            "no_path=$(n_no_path), path_search_failure=$(n_path_search_failure), " *
            "solver_failure=$(n_solver_failure).")
    end
    if n_path_search_failure > 0
        @warn "$(n_path_search_failure) pair(s) had no feasible path found although " *
            "their endpoints are provably in the same component — the path " *
            "continuation stalled (NOT disconnection). " *
            "$(n_phase1_false_negatives) of them even have a fully feasible " *
            "straight segment (phase-1 false negatives)."
    end
    if n_solver_failure > 0
        @warn "$(n_solver_failure) pair(s) failed numerically and were excluded " *
            "from all averages."
    end
    if components_caveat
        @warn "Samples split into $(n_components) evidence-based components. " *
            "Pooled averages weight components by chain allocation, not volume: " *
            "trust the per-component C_k values and the counts, not C_total alone."
    end

    return (; C_total, C_within, p_connected_pairs, p_same_component,
        C2_total, C2_within,
        n_pairs_evaluated=length(results), n_ok, n_line_feasible, n_no_path,
        n_solver_failure, n_path_search_failure, n_phase1_false_negatives,
        component_labels, n_components, per_component, components_caveat,
        pairs=results)
end


# --- Analysis workflow ----------------------------------------------------

"""
    analyze_case(case_file; kwargs...)

Full-space analysis of one case: build the oracle, estimate the feasible set's
scale/shape from a pilot OPF cloud, run multi-chain preconditioned Hit-and-Run,
compute quantitative MCMC diagnostics (rank-normalized split-R-hat, ESS) and a
trust verdict, and — unless the verdict is `:untrustworthy` — compute the
disconnection-aware convexity metrics (C_within, C_total, p_connected, C2).

Keywords: `full_num_samples` (per chain), `n_chains`, `burn_in_samples`,
`thinning_factor`, `max_step`, `pair_budget` (incomplete-U-statistic budget;
`nothing` = all pairs), `compute_c2`, `threaded`, `rng`, `precond_mode`
(`:cov` uses the pilot covariance, `:diag` box widths only), `trust_rel`,
`scan_mode` (`:uniform` or `:two_scale`), `extra_rejection_trials`.
"""
function analyze_case(case_file::String;
        full_num_samples::Int=12,
        n_chains::Int=3,
        burn_in_samples::Int=300,
        thinning_factor::Int=10,
        max_step::Float64=0.02,
        pair_budget::Union{Nothing, Int}=200,
        compute_c2::Bool=true,
        threaded::Bool=true,
        rng::AbstractRNG=Random.MersenneTwister(0),
        precond_mode::Symbol=:cov,
        trust_rel::Float64=1e-3,
        scan_mode::Symbol=:uniform,
        extra_rejection_trials::Int=0,
        kernel::Symbol=:scan,
        slack_margin::Float64=5.0,
        force_metric::Bool=false)
    case_name = splitext(basename(case_file))[1]
    println("\n=== $(case_name) ===")

    println("Loading full-space case context...")
    oracle = _create_feasibility_oracle(case_file)
    case_data = oracle.case_data
    mpc = oracle.mpc
    ind_u = case_data.ind_u
    full_dim = length(ind_u)
    bounds = get_u_bounds(mpc, ind_u)
    println("Control-space dimension: $(full_dim)")

    # Pilot OPF cloud: feasible-set scale (for the trust verdict), the
    # preconditioner, and the chain seeds all come from it.
    pilot = _randomized_opf_point_cloud(case_data, mpc; trials=max(16, 2 * full_dim), rng)
    cloud_scale = _max_pairwise_distance(pilot)
    println("Pilot OPF cloud: $(length(pilot)) points, scale ≈ $(round(cloud_scale, sigdigits=4)).")

    precond = precond_mode === :cov ?
        _pilot_preconditioner(pilot, bounds) :
        _pilot_preconditioner(Vector{Vector{Float64}}(), bounds)

    println("\n--- Full-Space Sampling ($(n_chains) chains) ---")
    mc = sample_nonconvex_space_multichain(oracle, full_num_samples;
        n_chains, burn_in_samples, thinning_factor, max_step, precond,
        pilot_points=pilot, bounds, rng, threaded, scan_mode,
        extra_rejection_trials, kernel, slack_margin)
    samples = mc.points

    all_feasible = all(oracle.is_feasible.(samples))
    d = mcmc_diagnostics(mc.chains)
    verdict = sampling_verdict(d; spread=mc.diag.spread, cloud_scale, trust_rel)

    println("Sample diagnostics:")
    println("  all sampled points feasible:   $(all_feasible)")
    println("  pooled sample spread:          $(round(mc.diag.spread, sigdigits=6))")
    println("  mean accepted step:            $(round(mc.diag.mean_step, sigdigits=6))")
    println("  direction efficiency:          $(round(mc.diag.direction_efficiency, sigdigits=3))")
    println("  oracle probes / stay / lost:   $(mc.diag.probes) / $(mc.diag.stay_moves) / $(mc.diag.lost_events)")
    isnan(mc.diag.accept_rate) ||
        println("  relax-kernel accept rate:      $(round(mc.diag.accept_rate, digits=3))")
    println("  PF failures / OPF-infeasible:  $(mc.diag.pf_fail) / $(mc.diag.opf_infeas)")
    println("  max rank-norm. split-R-hat:    $(round(d.max_rhat, digits=3))")
    println("  min bulk / tail ESS:           $(round(d.min_ess_bulk, digits=1)) / $(round(d.min_ess_tail, digits=1))")
    println("  verdict:                       $(verdict.grade)" *
        (isempty(verdict.reasons) ? "" : "  [" * join(verdict.reasons, " | ") * "]"))

    metric = nothing
    if verdict.ok || force_metric
        println("\n--- Full-Space Metric ---")
        verdict.ok || @warn "Computing the metric despite an :untrustworthy sampling " *
            "verdict (force_metric=true) — treat the values as provisional and report " *
            "them together with the verdict."
        metric_probe = compute_c2 ? oracle.make_probe(use_shared_seed=true).probe : nothing
        metric = compute_convexity_metric(samples, case_data, oracle.case_functions;
            u0_ref=oracle.u0_ref, pair_budget, rng,
            connected_to_prev=mc.connected_to_prev, chain_ids=mc.chain_ids,
            probe=metric_probe, segment_max_step=max_step)
        println("C_within (mean rho, connected pairs) = $(round(metric.C_within, digits=4))")
        isnan(metric.C_total) ||
            println("C_total (no-path pairs as rho=0)     = $(round(metric.C_total, digits=4))")
        isnan(metric.C2_total) ||
            println("C2 (segment kernel, all/within)      = " *
                "$(round(metric.C2_total, digits=4)) / $(round(metric.C2_within, digits=4))")
        println("p_connected_pairs = $(round(metric.p_connected_pairs, digits=4)), " *
            "components = $(metric.n_components)")
    else
        @warn "Sampling verdict is :untrustworthy — C(S) is skipped. " *
            join(verdict.reasons, " | ")
    end

    return (
        case_file=case_file,
        full_dim=full_dim,
        full_metric=isnothing(metric) ? NaN : metric.C_within,  # legacy field
        C_total=isnothing(metric) ? NaN : metric.C_total,
        C_within=isnothing(metric) ? NaN : metric.C_within,
        C2_total=isnothing(metric) ? NaN : metric.C2_total,
        C2_within=isnothing(metric) ? NaN : metric.C2_within,
        p_connected_pairs=isnothing(metric) ? NaN : metric.p_connected_pairs,
        p_same_component=isnothing(metric) ? NaN : metric.p_same_component,
        n_components=isnothing(metric) ? 0 : metric.n_components,
        n_no_path=isnothing(metric) ? 0 : metric.n_no_path,
        n_path_search_failure=isnothing(metric) ? 0 : metric.n_path_search_failure,
        n_solver_failure=isnothing(metric) ? 0 : metric.n_solver_failure,
        full_num_samples=full_num_samples,
        n_chains=n_chains,
        all_samples_feasible=all_feasible,
        sample_spread=mc.diag.spread,
        mean_step=mc.diag.mean_step,
        direction_efficiency=mc.diag.direction_efficiency,
        cloud_scale=cloud_scale,
        pf_fail=mc.diag.pf_fail,
        opf_infeas=mc.diag.opf_infeas,
        max_rhat=d.max_rhat,
        min_ess_bulk=d.min_ess_bulk,
        min_ess_tail=d.min_ess_tail,
        verdict_grade=verdict.grade,
        verdict_reasons=verdict.reasons,
        trustworthy=verdict.ok,
        metric=metric,
    )
end

function analyze_cases(case_files::Vector{String}; kwargs...)
    results = NamedTuple[]
    for case_file in case_files
        push!(results, analyze_case(case_file; kwargs...))
    end
    return results
end

end  # module ConvexityMetric


# --- Main Execution -------------------------------------------------------
using .ConvexityMetric

function main(;
        case_files::Vector{String}=[
            "MATPOWER/case9dongchan.m",
            "MATPOWER/pglib_opf_case14_ieee.m",
        ],
        full_num_samples::Int=12,
        n_chains::Int=3,
        burn_in_samples::Int=300,
        thinning_factor::Int=10,
        max_step::Float64=0.02,
        pair_budget::Union{Nothing, Int}=200,
        precond_mode::Symbol=:cov,
        scan_mode::Symbol=:uniform,
        threaded::Bool=true)
    println("=== Convexity Metric Batch ===")
    println("Settings: samples/chain=$(full_num_samples), chains=$(n_chains), " *
        "burn-in=$(burn_in_samples), thinning=$(thinning_factor), " *
        "max_step=$(max_step), pair budget=$(pair_budget), " *
        "precond=$(precond_mode), scan=$(scan_mode), threads=$(Threads.nthreads())")

    results = ConvexityMetric.analyze_cases(case_files;
        full_num_samples,
        n_chains,
        burn_in_samples,
        thinning_factor,
        max_step,
        pair_budget,
        precond_mode,
        scan_mode,
        threaded)

    println("\n=== Summary ===")
    _fmt(x) = isnan(x) ? "skipped" : string(round(x, digits=4))
    for result in results
        println(splitext(basename(result.case_file))[1])
        println("  control-space dimension:   $(result.full_dim)")
        println("  pilot OPF cloud scale:     $(round(result.cloud_scale, sigdigits=4))")
        println("  pooled sample spread:      $(round(result.sample_spread, sigdigits=6))")
        println("  all sampled points feasible: $(result.all_samples_feasible)")
        println("  max R-hat / min ESS:       $(round(result.max_rhat, digits=3)) / " *
            "$(round(result.min_ess_bulk, digits=1))")
        println("  verdict:                   $(result.verdict_grade)")
        println("  C_within / C_total:        $(_fmt(result.C_within)) / $(_fmt(result.C_total))")
        println("  C2_total / C2_within:      $(_fmt(result.C2_total)) / $(_fmt(result.C2_within))")
        println("  p_connected / components:  $(_fmt(result.p_connected_pairs)) / " *
            "$(result.n_components)")
        if result.n_path_search_failure > 0 || result.n_solver_failure > 0
            println("  path-search failures / solver failures: " *
                "$(result.n_path_search_failure) / $(result.n_solver_failure)")
        end
    end
    return results
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
