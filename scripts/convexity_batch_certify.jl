# Certification rerun for the high-dimensional cases: much heavier burn-in AND
# thinning than convexity_batch.jl, plus a fourth chain (chains run in
# parallel, so wall time is set by the per-chain step count).
#
# Appends to the same convexity_batch_results.csv (one row per case per
# settings, flushed immediately). Resume: a case is skipped only if a
# non-ERROR row with the SAME burn/thin already exists, so these rows never
# collide with the earlier thin=120 rows.
#
#   julia --project=. -t 8 scripts/convexity_batch_certify.jl

include(joinpath(@__DIR__, "..", "convexity_metric.jl"))
using .ConvexityMetric
using Dates

const OUT = joinpath(@__DIR__, "..", "results", "convexity_batch_results.csv")

const CASES = [
    (file="MATPOWER/pglib_opf_case73_ieee_rts.m", burn=25000, thin=400, n=60, chains=4, budget=200, scan=:two_scale),
    (file="MATPOWER/pglib_opf_case118_ieee.m",    burn=35000, thin=400, n=50, chains=4, budget=150, scan=:two_scale),
]

function _append_line(line::String)
    open(OUT, "a") do io
        println(io, line)
        flush(io)
    end
    return
end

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

_r3(x) = isnan(x) ? "NaN" : string(round(x, digits=3))
_r4(x) = isnan(x) ? "NaN" : string(round(x, digits=4))

function run_certify()
    _append_line("# certification batch started $(Dates.now())  threads=$(Threads.nthreads())")
    for c in CASES
        case_name = splitext(basename(c.file))[1]
        if _already_done(case_name, c.burn, c.thin)
            println("[certify] $(case_name) @ burn=$(c.burn)/thin=$(c.thin): already done, skipping.")
            flush(stdout)
            continue
        end
        println("[certify] $(case_name): starting (burn=$(c.burn), thin=$(c.thin), " *
            "n=$(c.n)x$(c.chains), budget=$(c.budget), scan=$(c.scan))")
        flush(stdout)
        t0 = time()
        line = try
            r = analyze_case(c.file;
                full_num_samples=c.n, n_chains=c.chains,
                burn_in_samples=c.burn, thinning_factor=c.thin,
                pair_budget=c.budget, scan_mode=c.scan,
                force_metric=true)
            m = r.metric
            secs = round(time() - t0, digits=1)
            join([case_name, r.full_dim, c.n * c.chains, c.burn, c.thin, c.scan,
                r.verdict_grade, _r3(r.max_rhat), _r3(r.min_ess_bulk),
                _r4(r.C_within), _r4(r.C_total), _r4(r.C2_total), _r4(r.C2_within),
                _r4(r.p_connected_pairs), _r4(r.p_same_component),
                r.n_components,
                isnothing(m) ? 0 : m.n_ok,
                isnothing(m) ? 0 : m.n_line_feasible,
                r.n_no_path, r.n_path_search_failure, r.n_solver_failure,
                _r4(r.cloud_scale), _r4(r.sample_spread), secs], ",")
        catch e
            secs = round(time() - t0, digits=1)
            msg = replace(first(sprint(showerror, e), 200), "," => ";", "\n" => " ")
            "$(case_name),ERROR after $(secs)s: $(msg)"
        end
        _append_line(line)
        println("[certify] $(case_name): row written after $(round(time() - t0, digits=1))s.")
        flush(stdout)
    end
    _append_line("# CERTIFY COMPLETE $(Dates.now())")
    println("[certify] CERTIFY COMPLETE")
    flush(stdout)
    return
end

run_certify()
