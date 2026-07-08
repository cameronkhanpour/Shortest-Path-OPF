# Validation harness for the convexity-metric pipeline.
#
# This file is `include`d into `module ConvexityMetric` (sharing its imports:
# HitAndRun, LinearAlgebra, Statistics, Random, Printf). It can also be run
# standalone against the kernel only:
#
#   julia --project=. -e "include(\"hit_and_run.jl\"); using .HitAndRun;
#       using Statistics, Random, LinearAlgebra, Printf;
#       include(\"convexity_validation.jl\");
#       exit(run_hitandrun_validation() ? 0 : 1)"
#
# Part A (`run_hitandrun_validation`) is fully synthetic: it exercises the
# Hit-and-Run kernel against analytic indicator sets with known geometry, so
# kernel bugs are observable without any power-flow noise. Parts B and C
# (OPF-dependent ground truth and uniformity references on case9dongchan) are
# defined further below and require the full ConvexityMetric module scope.


# --- Tiny check accumulator (no Test.jl dependency) -------------------------

mutable struct _CheckSet
    passed::Int
    failed::Int
    names_failed::Vector{String}
end
_CheckSet() = _CheckSet(0, 0, String[])

function _check!(cs::_CheckSet, name::String, cond::Bool; verbose::Bool=true)
    if cond
        cs.passed += 1
        verbose && println("  [PASS] $name")
    else
        cs.failed += 1
        push!(cs.names_failed, name)
        verbose && println("  [FAIL] $name")
    end
    return cond
end

function _report!(cs::_CheckSet; verbose::Bool=true)
    verbose && println("Checks: $(cs.passed) passed, $(cs.failed) failed" *
        (cs.failed > 0 ? " -> " * join(cs.names_failed, "; ") : ""))
    return cs.failed == 0
end


# --- Synthetic probes and chain runner ---------------------------------------

# Stateless analytic oracle with the kernel's `probe(u, warm) -> (Bool, x)`
# signature. The returned "state" is `nothing` (no warm-start information).
_synthetic_probe(indicator::Function) = (u, warm=nothing) -> (indicator(u), nothing)

# Runs a bare chain of `nsteps` kernel updates, retaining every `thinning`-th
# point after `burn_in`. Returns retained points and ALL step infos (aligned to
# steps, not retained points).
function _run_synthetic_chain(indicator::Function, x0::Vector{Float64},
        box::Vector{Tuple{Float64, Float64}}, nsteps::Int;
        burn_in::Int=0, thinning::Int=1, max_step::Float64=0.02,
        precond::Union{Nothing, AbstractMatrix}=nothing,
        rng::AbstractRNG=Random.MersenneTwister(1))
    probe = _synthetic_probe(indicator)
    x = copy(x0)
    points = Vector{Vector{Float64}}()
    infos = Vector{Any}()
    for k in 1:nsteps
        x, info = HitAndRun.next_sample(x, box, probe; max_step, precond, rng)
        push!(infos, info)
        if k > burn_in && (k - burn_in) % thinning == 0
            push!(points, copy(x))
        end
    end
    return points, infos
end

# Chi-square statistic of observed counts against equal expected counts over a
# selected subset of grid cells. `points` outside the selected cells are ignored.
function _va_chi_square(points::Vector{Vector{Float64}},
        xedges::AbstractVector, yedges::AbstractVector,
        cell_selected::AbstractMatrix{Bool})
    nx, ny = length(xedges) - 1, length(yedges) - 1
    counts = zeros(Int, nx, ny)
    for p in points
        i = clamp(searchsortedlast(xedges, p[1]), 1, nx)
        j = clamp(searchsortedlast(yedges, p[2]), 1, ny)
        counts[i, j] += 1
    end
    total = sum(counts[cell_selected])
    k = count(cell_selected)
    k == 0 && return NaN, 0
    expected = total / k
    chi2 = sum((counts[i, j] - expected)^2 / expected
        for i in 1:nx, j in 1:ny if cell_selected[i, j])
    return chi2, k
end

_va_match_intervals(found, expected; tol::Float64) =
    length(found) == length(expected) &&
    all(abs(f[1] - e[1]) <= tol && abs(f[2] - e[2]) <= tol
        for (f, e) in zip(found, expected))


# --- Part A test cases --------------------------------------------------------

# A1. The line scan must recover a known union of intervals (stateless oracle).
function _test_interval_scan!(cs::_CheckSet; verbose::Bool)
    point = [0.0, 0.0]
    direction = [1.0, 0.0]
    indicator = u -> (-1.0 <= u[1] <= -0.6) || (-0.25 <= u[1] <= 0.3) ||
        (0.5 <= u[1] <= 0.8)
    probe = _synthetic_probe(indicator)
    intervals = HitAndRun._feasible_intervals_along_line(point, direction,
        -1.0, 1.0, probe; max_step=0.02)
    expected = [(-1.0, -0.6), (-0.25, 0.3), (0.5, 0.8)]
    _check!(cs, "A1 interval scan recovers analytic union",
        _va_match_intervals(intervals, expected; tol=1e-3); verbose)
end

# A2. Boundary bisection must query the oracle with a *locally* consistent warm
# state. This probe mimics Newton power-flow branch behaviour: the feasibility
# label is only trustworthy when the warm start is near the queried point
# (far warm starts "fail to converge" and label the point infeasible). The
# grid scan chains warm states point-to-point, so scan labels are correct; a
# bisection that warm-starts from the end-of-line state mislabels interior
# points and pins the recovered boundary to the wrong bracket end.
function _test_stateful_bisection!(cs::_CheckSet; verbose::Bool)
    point = [0.0, 0.0]
    direction = [1.0, 0.0]
    indicator = u -> (-0.31 <= u[1] <= 0.415)  # boundaries off the 0.02 grid
    probe = (u, warm) -> begin
        ok = indicator(u) && (warm === nothing || norm(warm .- u) <= 0.1)
        return ok, copy(u)
    end
    intervals = HitAndRun._feasible_intervals_along_line(point, direction,
        -1.0, 1.0, probe; max_step=0.02)
    expected = [(-0.31, 0.415)]
    _check!(cs, "A2 bisection warm-starts from local bracket state",
        _va_match_intervals(intervals, expected; tol=5e-3); verbose)
end

# A3/A4. Uniformity on the unit box (isotropic and preconditioned directions):
# chi-square over a 5x5 grid must stay below the 99% quantile of chi2(24).
function _test_box_uniformity!(cs::_CheckSet; verbose::Bool, rng::AbstractRNG,
        precond::Union{Nothing, AbstractMatrix}=nothing, label::String)
    box = [(0.0, 1.0), (0.0, 1.0)]
    indicator = u -> true
    points, _ = _run_synthetic_chain(indicator, [0.3, 0.7], box, 6200;
        burn_in=200, thinning=3, rng, precond)
    edges = collect(range(0.0, 1.0; length=6))
    chi2, k = _va_chi_square(points, edges, edges, trues(5, 5))
    _check!(cs, "A3 uniform on box ($label): chi2=$(round(chi2, digits=1)) " *
        "< 42.98 [df=$(k - 1)]", chi2 < 42.9798; verbose)
end

# A5. Box-minus-ball: no sample may land in the excluded ball, and the law must
# be uniform over the cells that lie fully inside the feasible region.
function _test_box_minus_ball!(cs::_CheckSet; verbose::Bool, rng::AbstractRNG)
    box = [(-1.0, 1.0), (-1.0, 1.0)]
    r = 0.5
    indicator = u -> norm(u) >= r
    points, _ = _run_synthetic_chain(indicator, [0.75, 0.0], box, 4700;
        burn_in=200, thinning=3, rng)
    _check!(cs, "A5a no sample inside the excluded ball",
        all(norm(p) >= r - 1e-4 for p in points); verbose)

    edges = collect(range(-1.0, 1.0; length=7))
    nx = length(edges) - 1
    selected = falses(nx, nx)
    for i in 1:nx, j in 1:nx
        # Minimum distance from the origin to the closed cell.
        cx = clamp(0.0, edges[i], edges[i + 1])
        cy = clamp(0.0, edges[j], edges[j + 1])
        selected[i, j] = hypot(cx, cy) >= r
    end
    chi2, k = _va_chi_square(points, edges, edges, selected)
    # 99% quantiles of chi2 for the plausible df here (k-1 = 27): 46.96.
    _check!(cs, "A5b uniform outside ball: chi2=$(round(chi2, digits=1)) " *
        "< 46.96 [df=$(k - 1)]", chi2 < 46.96; verbose)
end

# A6. Two disjoint boxes: the union kernel must jump between components lying
# on the same line, the long-run mass must split ~50/50 (equal volumes), and
# every cross-component move must be flagged `same_interval=false` (the
# connectivity ledger's correctness condition).
function _test_two_boxes!(cs::_CheckSet; verbose::Bool, rng::AbstractRNG)
    box = [(0.0, 3.0), (0.0, 1.0)]
    in_left(u) = 0.0 <= u[1] <= 1.0
    in_right(u) = 2.0 <= u[1] <= 3.0
    indicator = u -> in_left(u) || in_right(u)

    probe = _synthetic_probe(indicator)
    x = [0.5, 0.5]
    n_right = 0
    n_kept = 0
    n_jumps = 0
    ledger_ok = true
    ledger_available = true
    for k in 1:6000
        x_prev = x
        x, info = HitAndRun.next_sample(x, box, probe; max_step=0.02, rng)
        jumped = in_right(x) != in_right(x_prev)
        n_jumps += jumped
        if hasproperty(info, :same_interval)
            # A jump between the disjoint boxes cannot happen inside one
            # feasible interval of the sampled line.
            jumped && info.same_interval && (ledger_ok = false)
        else
            ledger_available = false
        end
        if k > 500
            n_kept += 1
            n_right += in_right(x)
        end
    end
    frac_right = n_right / n_kept
    _check!(cs, "A6a chain jumps between disjoint components (jumps=$(n_jumps))",
        n_jumps >= 20; verbose)
    _check!(cs, "A6b long-run mass ratio 0.5 +/- 0.05 " *
        "(got $(round(frac_right, digits=3)))",
        abs(frac_right - 0.5) <= 0.05; verbose)
    _check!(cs, "A6c cross-component moves flagged same_interval=false",
        ledger_available && ledger_ok; verbose)
end

# A7. Thin-component resolution limit (documented behaviour lock-in): a slab
# thinner than max_step that dodges the scan grid is missed at coarse
# resolution and found at fine resolution. Deterministic (kernel-level).
function _test_thin_slab!(cs::_CheckSet; verbose::Bool)
    point = [0.5, 0.5]
    direction = [1.0, 0.0]
    # Grid points along x sit at 0.0 + k*0.02, so [2.0018, 2.0068] dodges them.
    indicator = u -> (0.0 <= u[1] <= 1.0) || (2.0018 <= u[1] <= 2.0068)
    probe = _synthetic_probe(indicator)

    coarse = HitAndRun._feasible_intervals_along_line(point, direction,
        -0.5, 3.5, probe; max_step=0.02)
    len_coarse = sum(hi - lo for (lo, hi) in coarse; init=0.0)
    _check!(cs, "A7a slab thinner than max_step is missed (documented limit)",
        length(coarse) == 1 && abs(len_coarse - 1.0) < 1e-2; verbose)

    fine = HitAndRun._feasible_intervals_along_line(point, direction,
        -0.5, 3.5, probe; max_step=0.001)
    slab_found = any(lo >= 1.5 for (lo, hi) in fine)
    len_fine = sum(hi - lo for (lo, hi) in fine; init=0.0)
    _check!(cs, "A7b slab resolved when max_step < slab width",
        slab_found && abs(len_fine - 1.005) < 1e-2; verbose)
end

# A9. The two-scale scan must agree with the uniform scan whenever every
# feasible component is wider than the coarse step (its refinement only kicks
# in around transitions; far-field components thinner than the coarse step are
# the documented exception).
function _test_two_scale_consistency!(cs::_CheckSet; verbose::Bool)
    point = [0.0, 0.0]
    direction = [1.0, 0.0]
    indicator = u -> (-1.0 <= u[1] <= -0.6) || (-0.25 <= u[1] <= 0.3) ||
        (0.5 <= u[1] <= 0.8)
    probe = _synthetic_probe(indicator)
    ok = false
    try
        uniform = HitAndRun._feasible_intervals_along_line(point, direction,
            -1.0, 1.0, probe; max_step=0.02, scan_mode=:uniform)
        two_scale = HitAndRun._feasible_intervals_along_line(point, direction,
            -1.0, 1.0, probe; max_step=0.02, scan_mode=:two_scale, coarse_factor=4)
        ok = _va_match_intervals(two_scale, uniform; tol=1e-3)
    catch err
        err isa MethodError || rethrow(err)
        ok = false  # kernel does not support scan_mode yet
    end
    _check!(cs, "A9 two-scale scan matches uniform scan on wide components",
        ok; verbose)
end

# A10. The Metropolized relax kernel (proposal from a convex polytope chord,
# accept-or-stay against the true oracle) must also target uniform on S and
# jump between disconnected components lying inside the polytope.
function _test_relax_kernel!(cs::_CheckSet; verbose::Bool, rng::AbstractRNG)
    if !isdefined(@__MODULE__, :next_sample_relax)
        _check!(cs, "A10 relax kernel available", false; verbose)
        return
    end
    # Uniformity on box-minus-ball with R = the plain box.
    box_R = (; lo=[-1.0, -1.0], hi=[1.0, 1.0], a=[0.0, 0.0], s_lo=-Inf, s_hi=Inf)
    r = 0.5
    probe = _synthetic_probe(u -> norm(u) >= r)
    x = [0.75, 0.0]
    pts = Vector{Vector{Float64}}()
    for k in 1:15000
        x, _ = next_sample_relax(x, box_R, probe; rng)
        k > 500 && k % 3 == 0 && push!(pts, copy(x))
    end
    _check!(cs, "A10a relax: no sample inside the excluded ball",
        all(norm(p) >= r - 1e-9 for p in pts); verbose)
    edges = collect(range(-1.0, 1.0; length=7))
    nx = length(edges) - 1
    selected = falses(nx, nx)
    for i in 1:nx, j in 1:nx
        cx = clamp(0.0, edges[i], edges[i + 1])
        cy = clamp(0.0, edges[j], edges[j + 1])
        selected[i, j] = hypot(cx, cy) >= r
    end
    chi2, k = _va_chi_square(pts, edges, edges, selected)
    _check!(cs, "A10b relax: uniform outside ball: chi2=$(round(chi2, digits=1)) " *
        "< 46.96 [df=$(k - 1)]", chi2 < 46.96; verbose)

    # Two disjoint boxes: cross-component jumps + 50/50 long-run mass.
    two_R = (; lo=[0.0, 0.0], hi=[3.0, 1.0], a=[0.0, 0.0], s_lo=-Inf, s_hi=Inf)
    in_right(u) = 2.0 <= u[1] <= 3.0
    probe2 = _synthetic_probe(u -> (0.0 <= u[1] <= 1.0) || in_right(u))
    x = [0.5, 0.5]
    n_right = 0
    n_kept = 0
    n_jumps = 0
    for k in 1:20000
        x_prev = x
        x, _ = next_sample_relax(x, two_R, probe2; rng)
        n_jumps += in_right(x) != in_right(x_prev)
        if k > 1000
            n_kept += 1
            n_right += in_right(x)
        end
    end
    frac = n_right / n_kept
    _check!(cs, "A10c relax: jumps across components (jumps=$(n_jumps)), " *
        "mass 0.5 +/- 0.05 (got $(round(frac, digits=3)))",
        n_jumps >= 20 && abs(frac - 0.5) <= 0.05; verbose)
end

# A8. The kernel must terminate (found=false) when no move is possible instead
# of retrying directions forever.
function _test_max_tries!(cs::_CheckSet; verbose::Bool, rng::AbstractRNG)
    point = [0.5, 0.5]
    box = [(0.0, 1.0), (0.0, 1.0)]
    probe = _synthetic_probe(u -> norm(u .- [0.5, 0.5]) <= 1e-9)
    ok = false
    try
        x, info = HitAndRun.next_sample(point, box, probe;
            max_step=0.02, rng, max_tries=3)
        ok = info.found == false && x == point
    catch err
        err isa MethodError || rethrow(err)
        ok = false  # kernel does not support max_tries yet
    end
    _check!(cs, "A8 next_sample terminates via max_tries with found=false",
        ok; verbose)
end


"""
    run_hitandrun_validation(; rng_seed=1, verbose=true) -> Bool

Part A of the validation harness: synthetic, analytic-geometry tests of the
Hit-and-Run kernel (`hit_and_run.jl`) with no OPF dependency. Returns `true`
iff every check passes. See the individual `_test_*!` functions for what each
check certifies.
"""
function run_hitandrun_validation(; rng_seed::Int=1, verbose::Bool=true)
    verbose && println("=== Hit-and-Run kernel validation (synthetic) ===")
    cs = _CheckSet()
    rng = Random.MersenneTwister(rng_seed)
    _test_interval_scan!(cs; verbose)
    _test_stateful_bisection!(cs; verbose)
    _test_box_uniformity!(cs; verbose, rng, precond=nothing, label="isotropic")
    _test_box_uniformity!(cs; verbose, rng,
        precond=[1.5 0.5; 0.5 1.0], label="preconditioned")
    _test_box_minus_ball!(cs; verbose, rng)
    _test_two_boxes!(cs; verbose, rng)
    _test_thin_slab!(cs; verbose)
    _test_two_scale_consistency!(cs; verbose)
    _test_max_tries!(cs; verbose, rng)
    _test_relax_kernel!(cs; verbose, rng)
    return _report!(cs; verbose)
end


# ============================================================================
# Part B — grid ground truth on case9dongchan (2-D, real OPF oracle).
#
# Everything the pipeline estimates (C, p_connected, segment ratios) is
# recomputed by an INDEPENDENT method: a dense occupancy grid of the control
# box (deterministic probe), flood-fill components, and Dijkstra shortest
# paths with a 16-neighbour stencil (metric distortion <= ~2.8%). Agreement
# validates the whole pipeline end-to-end on a case where exact computation
# is possible.
# ============================================================================

# Minimal binary min-heap of (priority, payload...) tuples.
function _heap_push!(heap::Vector{T}, item::T) where {T}
    push!(heap, item)
    k = length(heap)
    while k > 1
        parent = k >>> 1
        heap[parent][1] <= heap[k][1] && break
        heap[parent], heap[k] = heap[k], heap[parent]
        k = parent
    end
    return heap
end

function _heap_pop!(heap::Vector{T}) where {T}
    top = heap[1]
    last_item = pop!(heap)
    if !isempty(heap)
        heap[1] = last_item
        k = 1
        n = length(heap)
        while true
            l, r, m = 2k, 2k + 1, k
            l <= n && heap[l][1] < heap[m][1] && (m = l)
            r <= n && heap[r][1] < heap[m][1] && (m = r)
            m == k && break
            heap[k], heap[m] = heap[m], heap[k]
            k = m
        end
    end
    return top
end

# 16-neighbour stencil (rook + diagonal + knight moves).
const _GRID_MOVES = [(1, 0), (0, 1), (-1, 0), (0, -1),
    (1, 1), (1, -1), (-1, 1), (-1, -1),
    (1, 2), (2, 1), (1, -2), (2, -1), (-1, 2), (-2, 1), (-1, -2), (-2, -1)]

# Corner-cutting guard: a move may not slip between infeasible nodes.
function _move_clear(feas::BitMatrix, i::Int, j::Int, di::Int, dj::Int)
    if abs(di) == 1 && abs(dj) == 1
        return feas[i + di, j] || feas[i, j + dj]
    elseif abs(di) + abs(dj) == 3  # knight move
        if abs(di) == 1
            return feas[i, j + sign(dj)] && feas[i + di, j + sign(dj)]
        else
            return feas[i + sign(di), j] && feas[i + sign(di), j + dj]
        end
    end
    return true  # rook moves
end

function _dijkstra_grid(feas::BitMatrix, dx::Float64, dy::Float64,
        src::Tuple{Int, Int})
    nx, ny = size(feas)
    dist = fill(Inf, nx, ny)
    feas[src...] || return dist
    dist[src...] = 0.0
    heap = [(0.0, src[1], src[2])]
    while !isempty(heap)
        d, i, j = _heap_pop!(heap)
        d > dist[i, j] + 1e-15 && continue
        for (di, dj) in _GRID_MOVES
            ii, jj = i + di, j + dj
            (1 <= ii <= nx && 1 <= jj <= ny) || continue
            feas[ii, jj] || continue
            _move_clear(feas, i, j, di, dj) || continue
            nd = d + hypot(di * dx, dj * dy)
            if nd < dist[ii, jj] - 1e-15
                dist[ii, jj] = nd
                _heap_push!(heap, (nd, ii, jj))
            end
        end
    end
    return dist
end

# 8-connected flood-fill component labels of the feasible nodes.
function _grid_components(feas::BitMatrix)
    nx, ny = size(feas)
    labels = zeros(Int, nx, ny)
    n_comp = 0
    stack = Tuple{Int, Int}[]
    for i0 in 1:nx, j0 in 1:ny
        (feas[i0, j0] && labels[i0, j0] == 0) || continue
        n_comp += 1
        push!(stack, (i0, j0))
        labels[i0, j0] = n_comp
        while !isempty(stack)
            i, j = pop!(stack)
            for di in -1:1, dj in -1:1
                (di == 0 && dj == 0) && continue
                ii, jj = i + di, j + dj
                (1 <= ii <= nx && 1 <= jj <= ny) || continue
                if feas[ii, jj] && labels[ii, jj] == 0
                    labels[ii, jj] = n_comp
                    push!(stack, (ii, jj))
                end
            end
        end
    end
    return labels, n_comp
end

# Snaps a control point to the nearest feasible grid node (searching outward
# up to `max_ring` rings). Returns nothing if none found.
function _snap_to_feasible(feas::BitMatrix, xs::AbstractVector, ys::AbstractVector,
        u::Vector{Float64}; max_ring::Int=3)
    nx, ny = size(feas)
    i0 = clamp(searchsortedlast(xs, u[1]), 1, nx)
    i0 < nx && abs(xs[i0 + 1] - u[1]) < abs(xs[i0] - u[1]) && (i0 += 1)
    j0 = clamp(searchsortedlast(ys, u[2]), 1, ny)
    j0 < ny && abs(ys[j0 + 1] - u[2]) < abs(ys[j0] - u[2]) && (j0 += 1)
    for ring in 0:max_ring
        best = nothing
        best_d = Inf
        for di in -ring:ring, dj in -ring:ring
            max(abs(di), abs(dj)) == ring || continue
            ii, jj = i0 + di, j0 + dj
            (1 <= ii <= nx && 1 <= jj <= ny) || continue
            feas[ii, jj] || continue
            d = hypot(xs[ii] - u[1], ys[jj] - u[2])
            d < best_d && (best_d = d; best = (ii, jj))
        end
        isnothing(best) || return best
    end
    return nothing
end

"""
    run_dongchan_validation(; kwargs...) -> NamedTuple

Part B: end-to-end validation of the pipeline on `case9dongchan` (2-D control
space with an artificial hole) against an independent grid ground truth.

Runs the standard pipeline (pilot cloud -> multichain HR -> disconnection-aware
metric with segment kernel), then recomputes, on a `grid_points^2` occupancy
grid built with the *deterministic* probe: connected components (flood fill),
shortest paths (Dijkstra, 16-neighbour stencil), and segment feasibility
fractions. Checks:

- `|C_grid - C_total| <= 0.05` over the same evaluated pairs,
- p_connected agreement within 0.15,
- mean |r_segment(pipeline) - r_segment(grid)| <= 0.05 on spot-checked pairs.

Returns `(; ok, C_total_pipeline, C_grid, p_connected_pipeline,
p_connected_grid, n_components_grid, ...)`.
"""
function run_dongchan_validation(; case_file::String="MATPOWER/case9dongchan.m",
        grid_points::Int=121, samples_per_chain::Int=4, n_chains::Int=3,
        burn_in_samples::Int=250, thinning_factor::Int=8,
        pair_budget::Union{Nothing, Int}=40,
        rng::AbstractRNG=Random.MersenneTwister(0), verbose::Bool=true)
    verbose && println("=== Dongchan grid ground-truth validation ===")
    cs = _CheckSet()

    oracle = _create_feasibility_oracle(case_file)
    bounds = get_u_bounds(oracle.mpc, oracle.case_data.ind_u)
    length(bounds) == 2 || error("run_dongchan_validation expects a 2-D control space.")

    # --- Pipeline run ---
    mc = sample_nonconvex_space_multichain(oracle, samples_per_chain;
        n_chains, burn_in_samples, thinning_factor, rng, verbose)
    metric = compute_convexity_metric(mc.points, oracle.case_data,
        oracle.case_functions; u0_ref=oracle.u0_ref, pair_budget, rng,
        connected_to_prev=mc.connected_to_prev, chain_ids=mc.chain_ids,
        probe=oracle.make_probe().probe, verbose)

    # --- Grid ground truth (deterministic probe) ---
    det_probe = oracle.make_probe(use_shared_seed=false).probe
    xs = collect(range(bounds[1][1], bounds[1][2]; length=grid_points))
    ys = collect(range(bounds[2][1], bounds[2][2]; length=grid_points))
    dx = xs[2] - xs[1]
    dy = ys[2] - ys[1]
    verbose && println("Building $(grid_points)x$(grid_points) occupancy grid...")
    feas = BitMatrix(undef, grid_points, grid_points)
    for (i, x) in enumerate(xs), (j, y) in enumerate(ys)
        feas[i, j] = det_probe([x, y], nothing)[1]
    end
    labels, n_components_grid = _grid_components(feas)
    verbose && println("Grid: $(count(feas)) of $(length(feas)) nodes feasible, " *
        "$(n_components_grid) component(s).")

    # --- Grid versions of the SAME evaluated pairs ---
    snapped = Dict{Int, Union{Nothing, Tuple{Int, Int}}}()
    for r in metric.pairs
        for idx in (r.i, r.j)
            haskey(snapped, idx) ||
                (snapped[idx] = _snap_to_feasible(feas, xs, ys, mc.points[idx]))
        end
    end
    dists = Dict{Int, Matrix{Float64}}()
    for (idx, node) in snapped
        isnothing(node) && continue
        haskey(dists, idx) || (dists[idx] = _dijkstra_grid(feas, dx, dy, node))
    end

    rho_grid = Float64[]
    n_grid_connected = 0
    n_grid_disconnected = 0
    n_skipped = 0
    seg_diffs = Float64[]
    for r in metric.pairs
        a, b = snapped[r.i], snapped[r.j]
        if isnothing(a) || isnothing(b)
            n_skipped += 1
            continue
        end
        euclid = hypot(xs[a[1]] - xs[b[1]], ys[a[2]] - ys[b[2]])
        d = dists[r.i][b...]
        if isinf(d)
            n_grid_disconnected += 1
            push!(rho_grid, 0.0)
        else
            n_grid_connected += 1
            push!(rho_grid, euclid < 1e-12 ? 1.0 : min(euclid / d, 1.0))
        end
        # Segment spot check by grid rasterization.
        if !isnan(r.r_segment) && length(seg_diffs) < 10
            pa = mc.points[r.i]
            pb = mc.points[r.j]
            n_sub = 400
            n_feas = 0
            for t in range(0.0, 1.0; length=n_sub)
                u = pa .+ t .* (pb .- pa)
                ii = clamp(round(Int, (u[1] - xs[1]) / dx) + 1, 1, grid_points)
                jj = clamp(round(Int, (u[2] - ys[1]) / dy) + 1, 1, grid_points)
                n_feas += feas[ii, jj]
            end
            push!(seg_diffs, abs(r.r_segment - n_feas / n_sub))
        end
    end
    C_grid = isempty(rho_grid) ? NaN : Statistics.mean(rho_grid)
    p_connected_grid = (n_grid_connected + n_grid_disconnected) == 0 ? NaN :
        n_grid_connected / (n_grid_connected + n_grid_disconnected)

    C_total_pipeline = metric.C_total
    p_connected_pipeline = metric.p_connected_pairs

    verbose && println("Pipeline: C_total=$(round(C_total_pipeline, digits=4)), " *
        "p_connected=$(round(p_connected_pipeline, digits=4)); " *
        "Grid: C=$(round(C_grid, digits=4)), " *
        "p_connected=$(round(p_connected_grid, digits=4)) " *
        "($(n_skipped) pair(s) unsnappable).")

    _check!(cs, "B1 |C_grid - C_total| <= 0.05 " *
        "(got $(round(abs(C_grid - C_total_pipeline), digits=4)))",
        !isnan(C_grid) && !isnan(C_total_pipeline) &&
        abs(C_grid - C_total_pipeline) <= 0.05; verbose)
    _check!(cs, "B2 p_connected agreement within 0.15 " *
        "(pipeline $(round(p_connected_pipeline, digits=3)) vs grid " *
        "$(round(p_connected_grid, digits=3)))",
        !isnan(p_connected_grid) && !isnan(p_connected_pipeline) &&
        abs(p_connected_grid - p_connected_pipeline) <= 0.15; verbose)
    mean_seg_diff = isempty(seg_diffs) ? NaN : Statistics.mean(seg_diffs)
    _check!(cs, "B3 segment kernel matches grid rasterization " *
        "(mean |diff| $(round(mean_seg_diff, digits=4)) <= 0.05)",
        !isnan(mean_seg_diff) && mean_seg_diff <= 0.05; verbose)

    ok = _report!(cs; verbose)
    return (; ok, C_total_pipeline, C_grid,
        C_within_pipeline=metric.C_within,
        p_connected_pipeline, p_connected_grid,
        n_components_grid, n_components_pipeline=metric.n_components,
        mean_seg_diff, n_skipped, metric)
end


# ============================================================================
# Part C — uniformity of Hit-and-Run vs an exact rejection-sampling reference
# (feasible in 2-D), plus the oracle-determinism experiment.
# ============================================================================

"""
    run_uniformity_validation(; kwargs...) -> NamedTuple

Part C: draws an exact uniform reference sample on the dongchan feasible set
by rejection sampling from the control box (budgeted — only viable in low
dimension), runs pooled multichain Hit-and-Run, and compares the two samples
with per-coordinate KS statistics and the energy distance permutation test.
Also relabels every HR sample with the *deterministic* probe and reports the
disagreement rate — a direct measurement of how history-dependent the
feasibility oracle's labels are (Issue #1 concern).

Checks: energy-distance permutation p-value > 0.01 (uniformity not rejected),
KS max below 0.15, oracle label disagreement <= 5%.
"""
function run_uniformity_validation(; case_file::String="MATPOWER/case9dongchan.m",
        n_ref::Int=600, max_probes::Int=30000,
        samples_per_chain::Int=80, n_chains::Int=3,
        burn_in_samples::Int=250, thinning_factor::Int=4,
        rng::AbstractRNG=Random.MersenneTwister(0), verbose::Bool=true)
    verbose && println("=== Uniformity validation vs rejection reference ===")
    cs = _CheckSet()

    oracle = _create_feasibility_oracle(case_file)
    bounds = get_u_bounds(oracle.mpc, oracle.case_data.ind_u)
    all(isfinite(lo) && isfinite(hi) for (lo, hi) in bounds) ||
        error("run_uniformity_validation needs a finite control box.")

    # Exact uniform reference by rejection sampling (deterministic probe).
    det_probe = oracle.make_probe(use_shared_seed=false).probe
    reference = Vector{Vector{Float64}}()
    probes_used = 0
    while length(reference) < n_ref && probes_used < max_probes
        u = [lo + rand(rng) * (hi - lo) for (lo, hi) in bounds]
        probes_used += 1
        det_probe(u, nothing)[1] && push!(reference, u)
    end
    acceptance = length(reference) / max(probes_used, 1)
    verbose && println("Rejection reference: $(length(reference)) points from " *
        "$(probes_used) probes (acceptance $(round(acceptance, digits=3))).")
    if length(reference) < min(n_ref, 100)
        @warn "Rejection sampling exhausted its budget with too few points; " *
            "uniformity comparison is not meaningful for this case/dimension."
        return (; ok=false, acceptance, n_reference=length(reference))
    end

    # Pooled multichain HR sample.
    mc = sample_nonconvex_space_multichain(oracle, samples_per_chain;
        n_chains, burn_in_samples, thinning_factor, rng, verbose)

    cmp = compare_samples(mc.points, reference; rng)
    verbose && println("KS per coordinate: " *
        "$(round.(cmp.ks_per_coord, digits=3)); energy p-value: " *
        "$(round(cmp.energy_pval, digits=3)).")

    _check!(cs, "C1 energy permutation p-value > 0.01 " *
        "(got $(round(cmp.energy_pval, digits=3)))", cmp.energy_pval > 0.01; verbose)
    _check!(cs, "C2 max per-coordinate KS < 0.15 " *
        "(got $(round(cmp.ks_max, digits=3)))", cmp.ks_max < 0.15; verbose)

    # Oracle-determinism experiment: relabel HR samples deterministically.
    n_disagree = count(p -> !det_probe(p, nothing)[1], mc.points)
    disagreement_rate = n_disagree / length(mc.points)
    _check!(cs, "C3 deterministic-probe label disagreement <= 5% " *
        "(got $(round(100 * disagreement_rate, digits=2))%)",
        disagreement_rate <= 0.05; verbose)

    ok = _report!(cs; verbose)
    return (; ok, acceptance, n_reference=length(reference),
        ks_per_coord=cmp.ks_per_coord, ks_max=cmp.ks_max,
        energy=cmp.energy, energy_pval=cmp.energy_pval, disagreement_rate)
end
