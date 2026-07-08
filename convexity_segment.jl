# Segment-containment kernel — the draft's second convexity kernel.
#
# This file is `include`d into `module ConvexityMetric` (shares HitAndRun,
# LinearAlgebra, Statistics). It implements
#
#     r(x, y) = Lebesgue fraction of the straight segment [x, y] inside S,
#
# (draft, "Segment Containment Kernel"), whose expectation over uniform pairs
# is the second global convexity metric C2(S). Unlike the shortest-path ratio
# rho, r needs only the feasibility oracle along one segment (~ |x−y|/max_step
# probes, roughly 100x cheaper than a shortest-path solve), can be 0 even on
# connected sets, and is automatically < 1 for pairs in different connected
# components — which makes it both an independent cross-check on C(S) ≈ 1
# results and a disconnection detector that needs no path solver.

"""
    compute_segment_ratio(x, y, probe; max_step=0.02, tol=1e-8, max_iter=60,
        boundary_tol=nothing) -> (r::Float64, status::Symbol)

Computes r(x, y): the fraction of the segment `[x, y]` that lies in the
feasible set, via `HitAndRun.scan_segment` (grid scan at `max_step` ambient
resolution + bisection of feasibility transitions). Degenerate pairs
(`x ≈ y`) return `(1.0, :ok)` matching the convention r(x, x) = 1.

Status is `:ok`, or `:solver_failure` if the underlying scan threw a
numerical/solver error (`r = NaN` in that case).

Resolution caveat: features of the segment thinner than `max_step` (holes or
slivers) may be missed, biasing r toward the dominant label of the
neighbourhood; quote `max_step` with results.
"""
function compute_segment_ratio(x::Vector{Float64}, y::Vector{Float64},
        probe::Function; max_step::Float64=0.02, tol::Float64=1e-8,
        max_iter::Int=60, boundary_tol::Union{Nothing, Float64}=nothing)
    try
        intervals = HitAndRun.scan_segment(x, y, probe;
            max_step, tol, max_iter, boundary_tol)
        r = sum(hi - lo for (lo, hi) in intervals; init=0.0)
        return clamp(r, 0.0, 1.0), :ok
    catch e
        if e isa MethodError || e isa UndefVarError || e isa BoundsError
            rethrow(e)
        end
        @warn "compute_segment_ratio failed for a point pair: $e. Returning NaN."
        return NaN, :solver_failure
    end
end
