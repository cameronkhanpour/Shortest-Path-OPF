# Long-running batch: C (shortest-feasible-path kernel) and C2 (segment-
# containment kernel) on the paper's case list, with heavy burn-in/thinning.
#
# Results are APPENDED to convexity_batch_results.csv immediately after each
# case finishes (file opened, written, flushed, closed per row), so the batch
# can be killed at any time without losing completed cases. On restart, cases
# that already have a non-ERROR row in the CSV are skipped (resume support).
#
#   julia --project=. -t 8 scripts/convexity_batch.jl
#
# The final line "# BATCH COMPLETE <timestamp>" marks a full run.

include(joinpath(@__DIR__, "..", "convexity_metric.jl"))
using .ConvexityMetric
using Dates

const OUT = joinpath(@__DIR__, "..", "results", "convexity_batch_results.csv")

const CASES = [
    (file="MATPOWER/case9dongchan.m",             burn=2000, thin=40,  n=20, chains=3, budget=200, scan=:uniform),
    (file="MATPOWER/pglib_opf_case14_ieee.m",     burn=5000, thin=120, n=20, chains=3, budget=200, scan=:two_scale),
    (file="MATPOWER/pglib_opf_case30_ieee.m",     burn=5000, thin=120, n=20, chains=3, budget=200, scan=:two_scale),
    (file="MATPOWER/pglib_opf_case57_ieee.m",     burn=5000, thin=120, n=20, chains=3, budget=200, scan=:two_scale),
    (file="MATPOWER/pglib_opf_case73_ieee_rts.m", burn=5000, thin=120, n=20, chains=3, budget=200, scan=:two_scale),
    (file="MATPOWER/pglib_opf_case118_ieee.m",    burn=6000, thin=120, n=15, chains=3, budget=150, scan=:two_scale),
]

const HEADER = "case,dim,n_samples,burn,thin,scan,verdict,max_rhat,min_ess_bulk," *
    "C_within,C_total,C2_total,C2_within,p_connected,p_same_component," *
    "n_components,n_ok,n_line_feasible,n_no_path,n_path_stall,n_solver_fail," *
    "cloud_scale,spread,seconds"

function _append_line(line::String)
    open(OUT, "a") do io
        println(io, line)
        flush(io)
    end
    return
end

function _already_done(case_name::String)
    isfile(OUT) || return false
    for line in eachline(OUT)
        startswith(line, "#") && continue
        cols = split(line, ",")
        isempty(cols) && continue
        if cols[1] == case_name && !occursin("ERROR", line)
            return true
        end
    end
    return false
end

_r3(x) = isnan(x) ? "NaN" : string(round(x, digits=3))
_r4(x) = isnan(x) ? "NaN" : string(round(x, digits=4))

function run_batch()
    if !isfile(OUT)
        _append_line("# convexity batch results (iterative append; safe to kill)")
        _append_line(HEADER)
    end
    _append_line("# batch started $(Dates.now())  threads=$(Threads.nthreads())")

    for c in CASES
        case_name = splitext(basename(c.file))[1]
        if _already_done(case_name)
            println("[batch] $(case_name): already in $(OUT), skipping.")
            flush(stdout)
            continue
        end
        println("[batch] $(case_name): starting (burn=$(c.burn), thin=$(c.thin), " *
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
        println("[batch] $(case_name): row written after $(round(time() - t0, digits=1))s.")
        flush(stdout)
    end

    _append_line("# BATCH COMPLETE $(Dates.now())")
    println("[batch] BATCH COMPLETE")
    flush(stdout)
    return
end

run_batch()
