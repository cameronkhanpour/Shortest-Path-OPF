# Final certification push with the relaxation kernel:
#  (a) case73 at 4x the previous relax budget (plain longer run);
#  (b) case118 with ADAPTIVE PRECONDITIONER ROUNDS: three adaptation rounds
#      (run relax chains -> re-estimate the covariance preconditioner from the
#      pooled samples -> continue chains from their end states with the new,
#      frozen L), then one long inference round whose samples alone feed the
#      diagnostics and the metric. Adaptation between rounds with a frozen
#      kernel within each round keeps the final round a homogeneous Markov
#      chain; earlier rounds act as informed burn-in.
#
# Appends to convexity_batch_results.csv per case (same columns; the "scan"
# column records the kernel: relax / relax-adapt).
#
#   julia --project=. -t 8 scripts/convexity_batch_push.jl

include(joinpath(@__DIR__, "..", "convexity_metric.jl"))
using .ConvexityMetric
using Dates, Random, Statistics, LinearAlgebra

const OUT = joinpath(@__DIR__, "..", "results", "convexity_batch_results.csv")

function _append_line(line::String)
    open(OUT, "a") do io
        println(io, line)
        flush(io)
    end
    return
end

_r3(x) = isnan(x) ? "NaN" : string(round(x, digits=3))
_r4(x) = isnan(x) ? "NaN" : string(round(x, digits=4))

function _already_done(case_name::String, burn::Int, thin::Int)
    isfile(OUT) || return false
    for line in eachline(OUT)
        startswith(line, "#") && continue
        cols = split(line, ",")
        length(cols) < 5 && continue
        if cols[1] == case_name && cols[4] == string(burn) &&
                cols[5] == string(thin) && !occursin("ERROR", line)
            return true
        end
    end
    return false
end

function run_case73_push()
    if _already_done("pglib_opf_case73_ieee_rts", 400000, 6000)
        println("[push] case73 @ burn=400000/thin=6000: already done, skipping.")
        flush(stdout)
        return
    end
    println("[push] case73: relax kernel, burn=400000, thin=6000, 60x4 samples")
    flush(stdout)
    t0 = time()
    r = analyze_case("MATPOWER/pglib_opf_case73_ieee_rts.m";
        full_num_samples=60, n_chains=4,
        burn_in_samples=400000, thinning_factor=6000,
        pair_budget=200, kernel=:relax, slack_margin=5.0,
        force_metric=true)
    m = r.metric
    secs = round(time() - t0, digits=1)
    _append_line(join(["pglib_opf_case73_ieee_rts", r.full_dim, 240, 400000, 6000,
        "relax", r.verdict_grade, _r3(r.max_rhat), _r3(r.min_ess_bulk),
        _r4(r.C_within), _r4(r.C_total), _r4(r.C2_total), _r4(r.C2_within),
        _r4(r.p_connected_pairs), _r4(r.p_same_component), r.n_components,
        isnothing(m) ? 0 : m.n_ok, isnothing(m) ? 0 : m.n_line_feasible,
        r.n_no_path, r.n_path_search_failure, r.n_solver_failure,
        _r4(r.cloud_scale), _r4(r.sample_spread), secs], ","))
    println("[push] case73 row written after $(secs)s.")
    flush(stdout)
    return
end

function run_case118_adaptive()
    if _already_done("pglib_opf_case118_ieee", 50000, 2000)
        println("[push] case118 adaptive @ final burn=50000/thin=2000: already done, skipping.")
        flush(stdout)
        return
    end
    println("[push] case118: adaptive preconditioner rounds (relax kernel)")
    flush(stdout)
    t0 = time()
    oracle = ConvexityMetric._create_feasibility_oracle("MATPOWER/pglib_opf_case118_ieee.m")
    bounds = ConvexityMetric.get_u_bounds(oracle.mpc, oracle.case_data.ind_u)
    rng = Random.MersenneTwister(0)
    pilot = ConvexityMetric._randomized_opf_point_cloud(oracle.case_data, oracle.mpc;
        trials=max(16, 2 * length(oracle.case_data.ind_u)), rng)
    cloud_scale = ConvexityMetric._max_pairwise_distance(pilot)
    precond = ConvexityMetric._pilot_preconditioner(pilot, bounds)

    seeds = nothing
    for adapt_round in 1:3  # NB: do not name this `round` — it would shadow Base.round
        mc = sample_nonconvex_space_multichain(oracle, 40;
            n_chains=4, burn_in_samples=20000, thinning_factor=500,
            precond, pilot_points=pilot, bounds, rng, kernel=:relax,
            slack_margin=5.0, seeds, verbose=false)
        seeds = [chain[end] for chain in mc.chains]
        precond = ConvexityMetric._pilot_preconditioner(mc.points, bounds)
        println("[push] adapt round $(adapt_round): spread=$(round(mc.diag.spread, digits=3)) " *
            "accept=$(round(mc.diag.accept_rate, digits=3)) " *
            "mean_step=$(round(mc.diag.mean_step, digits=4))")
        flush(stdout)
    end

    # Inference round: frozen preconditioner, chains continue from end states.
    mc = sample_nonconvex_space_multichain(oracle, 50;
        n_chains=4, burn_in_samples=50000, thinning_factor=2000,
        precond, pilot_points=pilot, bounds, rng, kernel=:relax,
        slack_margin=5.0, seeds, verbose=false)
    d = mcmc_diagnostics(mc.chains)
    v = sampling_verdict(d; spread=mc.diag.spread, cloud_scale)
    println("[push] case118 final: rhat=$(_r3(d.max_rhat)) ess=$(_r3(d.min_ess_bulk)) " *
        "accept=$(round(mc.diag.accept_rate, digits=3)) verdict=$(v.grade)")
    flush(stdout)
    metric = compute_convexity_metric(mc.points, oracle.case_data, oracle.case_functions;
        u0_ref=oracle.u0_ref, pair_budget=150, rng,
        connected_to_prev=mc.connected_to_prev, chain_ids=mc.chain_ids,
        probe=oracle.make_probe().probe, verbose=true)
    secs = round(time() - t0, digits=1)
    _append_line(join(["pglib_opf_case118_ieee", length(oracle.case_data.ind_u), 200,
        50000, 2000, "relax-adapt", v.grade, _r3(d.max_rhat), _r3(d.min_ess_bulk),
        _r4(metric.C_within), _r4(metric.C_total), _r4(metric.C2_total),
        _r4(metric.C2_within), _r4(metric.p_connected_pairs),
        _r4(metric.p_same_component), metric.n_components, metric.n_ok,
        metric.n_line_feasible, metric.n_no_path, metric.n_path_search_failure,
        metric.n_solver_failure, _r4(cloud_scale), _r4(mc.diag.spread), secs], ","))
    println("[push] case118 row written after $(secs)s.")
    flush(stdout)
    return
end

_append_line("# push batch started $(Dates.now())  threads=$(Threads.nthreads())")
run_case73_push()
run_case118_adaptive()
_append_line("# PUSH BATCH COMPLETE $(Dates.now())")
println("[push] PUSH BATCH COMPLETE")
flush(stdout)
