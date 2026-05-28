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

# Sampling support (oracle, bounds, preconditioner, seed, sampler) and plotting
# live in their own files for modularity; both are plain includes that share this
# module's scope.
include("convexity_sampling.jl")
include("convexity_metric_plots.jl")

export sample_nonconvex_space, compute_ratio, compute_convexity_metric
export plot_feasible_space, plot_shortest_path, _create_feasibility_oracle, get_u_bounds
export analyze_case, analyze_cases


# --- Convexity-metric core ------------------------------------------------

"""
    compute_ratio(start_point, end_point, case_data, case_functions; K, u0_ref)

Computes the convexity ratio ρ(x, y) = ‖x − y‖ / d_S(x, y) for a pair of points
using pre-built case infrastructure. Because the shortest path is solved on a
K-segment discretisation, this is an empirical approximation to the
continuous-space ratio. Returns `NaN` when no feasible path is found (a strong
nonconvexity / possible disconnection signal that the caller reports separately).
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

        dt = 1.0 / (K + 1)
        tvec = collect(0.0:dt:1.0)
        n_points = length(tvec)

        # Phase 1: find a feasible path.
        v0, beta, _, _, path_data, _ = SP.get_feasible_path(case_data, start_point, end_point,
            tvec, 1e-3, tol_inner, tol_pf, 100, iter_max_pf, 0.0125, nu_0, u0_ref, false)

        beta >= tol_inner && return NaN

        if isnothing(path_data)
            # The straight line is already feasible, so the ratio is exactly 1.
            return 1.0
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

        (pl < 1e-12 || pl0 < 1e-12) && return NaN
        return clamp(pl0 / pl, 0.0, 1.0)
    catch e
        # Surface genuine programming errors; only treat numerical/solver failures
        # as a skipped pair.
        if e isa MethodError || e isa UndefVarError || e isa BoundsError
            rethrow(e)
        end
        @warn "compute_ratio failed for a point pair: $e. Returning NaN."
        return NaN
    end
end

"""
    compute_convexity_metric(sampled_points, case_data, case_functions; K, u0_ref)

Computes the empirical convexity metric C(S) = mean_{i<j} ρ(xᵢ, xⱼ). Any pair for
which the ratio cannot be computed is skipped and reported explicitly so the
returned average is honest about solver failures.
"""
function compute_convexity_metric(sampled_points::Vector{Vector{Float64}},
        case_data, case_functions; K::Int=19, u0_ref=case_data.qc_data.u0)
    num_points = length(sampled_points)
    num_points < 2 && return NaN

    total_pairs = div(num_points * (num_points - 1), 2)
    println("Computing convexity metric over $(total_pairs) pairs...")
    ratios = Float64[]
    skipped_pairs = 0

    pair_count = 0
    for i in 1:(num_points - 1), j in (i + 1):num_points
        pair_count += 1
        print("\r  Pair $(pair_count)/$(total_pairs)...")
        ratio = compute_ratio(sampled_points[i], sampled_points[j], case_data, case_functions;
            K, u0_ref)
        if isnan(ratio)
            skipped_pairs += 1
        else
            push!(ratios, ratio)
        end
    end
    println()

    isempty(ratios) && return NaN
    if skipped_pairs > 0
        @warn "Skipped $(skipped_pairs) of $(total_pairs) pairs while computing C(S). " *
            "The reported value uses only successful pair evaluations."
    end
    println("Used $(length(ratios)) of $(total_pairs) pairs in the empirical average.")
    return mean(ratios)
end


# --- Analysis workflow ----------------------------------------------------

"""
    analyze_case(case_file; kwargs...)

Full-space analysis of one case: build the oracle, estimate the feasible set's
scale/shape from a pilot OPF cloud, run preconditioned Hit-and-Run, gate on
movement diagnostics, and (only if the chain mixed) compute C(S).

Keywords: `full_num_samples`, `burn_in_samples`, `thinning_factor`, `max_step`,
`rng`, `precond_mode` (`:cov` uses the pilot covariance, `:diag` uses box-width
scaling only), `trust_rel` (spread/cloud-scale ratio below which C(S) is refused).
"""
function analyze_case(case_file::String;
        full_num_samples::Int=10,
        burn_in_samples::Int=400,
        thinning_factor::Int=10,
        max_step::Float64=0.02,
        rng::AbstractRNG=Random.MersenneTwister(0),
        precond_mode::Symbol=:cov,
        trust_rel::Float64=1e-3)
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

    # Pilot OPF cloud: feasible-set scale (for the trust gate), the
    # preconditioner, and the interior seed all come from it.
    pilot = _randomized_opf_point_cloud(case_data, mpc; trials=max(16, 2 * full_dim), rng)
    cloud_scale = _max_pairwise_distance(pilot)
    println("Pilot OPF cloud: $(length(pilot)) points, scale ≈ $(round(cloud_scale, sigdigits=4)).")

    precond = precond_mode === :cov ?
        _pilot_preconditioner(pilot, bounds) :
        _pilot_preconditioner(Vector{Vector{Float64}}(), bounds)

    println("\n--- Full-Space Sampling ---")
    samples, diag = sample_nonconvex_space(oracle, full_num_samples;
        burn_in_samples, thinning_factor, max_step, precond, pilot_points=pilot, bounds, rng)

    all_feasible = all(oracle.is_feasible.(samples))
    pf_fail, opf_infeas = oracle.diagnostics()
    trustworthy = diag.spread > trust_rel * max(cloud_scale, 1e-12) && diag.spread > 1e-4

    println("Sample diagnostics:")
    println("  all sampled points feasible:   $(all_feasible)")
    println("  sample spread:                 $(round(diag.spread, sigdigits=6))")
    println("  mean accepted step:            $(round(diag.mean_step, sigdigits=6))")
    println("  direction efficiency:          $(round(diag.direction_efficiency, sigdigits=3))")
    println("  PF failures / OPF-infeasible:  $(pf_fail) / $(opf_infeas)")
    if !trustworthy
        @warn "Chain barely moved (spread $(round(diag.spread, sigdigits=4)) vs cloud scale " *
            "$(round(cloud_scale, sigdigits=4))); C(S) is NOT trustworthy and will be skipped. " *
            "Increase burn-in/samples, raise max_step, or revisit the model."
    end

    full_metric = NaN
    if trustworthy
        println("\n--- Full-Space Metric ---")
        full_metric = compute_convexity_metric(samples, case_data, oracle.case_functions;
            u0_ref=oracle.u0_ref)
        isnan(full_metric) || println("Full-space C(S) = $(round(full_metric, digits=4))")
    end

    return (
        case_file=case_file,
        full_dim=full_dim,
        full_metric=full_metric,
        full_num_samples=full_num_samples,
        all_samples_feasible=all_feasible,
        sample_spread=diag.spread,
        mean_step=diag.mean_step,
        direction_efficiency=diag.direction_efficiency,
        cloud_scale=cloud_scale,
        pf_fail=pf_fail,
        opf_infeas=opf_infeas,
        trustworthy=trustworthy,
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
            "MATPOWER/pglib_opf_case14_ieee.m",
            "MATPOWER/pglib_opf_case30_ieee.m",
            "MATPOWER/pglib_opf_case39_epri.m",
        ],
        full_num_samples::Int=10,
        burn_in_samples::Int=250,
        thinning_factor::Int=10,
        max_step::Float64=0.02,
        precond_mode::Symbol=:cov)
    println("=== Convexity Metric Batch ===")
    println("Settings: full-space samples=$(full_num_samples), burn-in=$(burn_in_samples), " *
        "thinning=$(thinning_factor), max_step=$(max_step), precond=$(precond_mode)")

    results = ConvexityMetric.analyze_cases(case_files;
        full_num_samples,
        burn_in_samples,
        thinning_factor,
        max_step,
        precond_mode)

    println("\n=== Summary ===")
    for result in results
        println(splitext(basename(result.case_file))[1])
        println("  control-space dimension:   $(result.full_dim)")
        println("  pilot OPF cloud scale:     $(round(result.cloud_scale, sigdigits=4))")
        println("  sample spread:             $(round(result.sample_spread, sigdigits=6))")
        println("  mean accepted step:        $(round(result.mean_step, sigdigits=6))")
        println("  all sampled points feasible: $(result.all_samples_feasible)")
        println("  trustworthy chain:         $(result.trustworthy)")
        println("  full-space C(S):           " *
            "$(isnan(result.full_metric) ? "skipped" : string(round(result.full_metric, digits=4)))")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
