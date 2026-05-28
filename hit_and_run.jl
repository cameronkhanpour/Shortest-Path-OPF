module HitAndRun

using LinearAlgebra, Random, Printf

"""
    _random_direction(rng, dim, precond)

Generates a random unit vector in `dim` dimensions. If `precond` is provided it
is a *full-rank* shaping factor `L` (the feasible set's estimated covariance
factor): the raw Gaussian is multiplied by `L` so that proposed directions track
the set's natural anisotropy, `d = L * randn`. Crucially `L` is never rank
truncated, so every ambient direction keeps positive probability and the sampler
stays full-dimensional (no manifold collapse). Multiplying by a symmetric factor
keeps the direction distribution symmetric, which preserves the uniform
stationary distribution of Hit-and-Run.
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

"""
    _feasible_intervals_along_line(current_point, direction, t_min, t_max, probe; max_step, tol, max_iter)

Approximates the full set `S ∩ {current_point + t * direction : t ∈ [t_min, t_max]}`
as a union of feasible parameter intervals. The scan resolution is controlled by
`max_step`, so thin disconnected components or holes smaller than that scale may
be missed (the component containing `t = 0` is always resolved because `0` is
forced into the grid). `probe(u, warm_start) -> (Bool, x)` is the feasibility
oracle; the converged power-flow state of each grid point is reused as the warm
start for its neighbour, which keeps Newton on a consistent solution branch and
reduces false infeasibility labels.
"""
function _feasible_intervals_along_line(current_point::Vector{Float64},
        direction::Vector{Float64},
        t_min::Float64,
        t_max::Float64,
        probe::Function;
        max_step::Float64=0.02,
        tol::Float64=1e-8,
        max_iter::Int=60)
    if (t_max - t_min) <= tol
        return Tuple{Float64, Float64}[]
    end

    n_steps = max(1, ceil(Int, (t_max - t_min) / max_step))
    grid = collect(range(t_min, t_max; length=n_steps + 1))
    if !any(abs(t) <= tol for t in grid) && t_min < 0.0 < t_max
        push!(grid, 0.0)
        sort!(grid)
    end

    # Evaluate feasibility over the grid, chaining the converged PF state of each
    # point as the warm start for the next so Newton stays on one branch.
    flags = Vector{Bool}(undef, length(grid))
    warm = nothing
    for (idx, t) in enumerate(grid)
        feasible, x = probe(current_point .+ t .* direction, warm)
        flags[idx] = feasible
        if !isnothing(x)
            warm = x
        end
    end

    # Predicate used only for the bisection refinement of transitions.
    pred = (t) -> probe(current_point .+ t .* direction, warm)[1]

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
            boundary = _locate_feasibility_transition(pred, t_left, left_flag,
                t_right, right_flag; tol, max_iter)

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
    next_sample(current_point, box, probe; max_step, tol, max_iter, precond, rng)

Generates the next sample using a full-line, preconditioned Hit-and-Run update.
A random direction (shaped by `precond` if given) is drawn, the resolved feasible
intervals of the line through `current_point` are reconstructed, and a new point
is sampled uniformly from their union. `probe(u, warm_start) -> (Bool, x)` is the
feasibility oracle returning the converged PF state for warm-starting.

Returns `(new_point, info)` where `info = (; step, tries, found)`: the Euclidean
step length (directions are unit norm), the number of directions attempted, and
whether a nontrivial feasible interval was found.
"""
function next_sample(current_point::Vector{Float64}, box::Vector{Tuple{Float64, Float64}},
        probe::Function; max_step::Float64=0.02, tol::Float64=1e-8,
        max_iter::Int=60, precond::Union{Nothing, AbstractMatrix}=nothing,
        rng::AbstractRNG=Random.default_rng())
    dim = length(current_point)
    free_coordinates = findall(i -> (box[i][2] - box[i][1]) > tol, eachindex(box))
    isempty(free_coordinates) && return copy(current_point), (; step=0.0, tries=0, found=false)

    tries = 0
    while true
        tries += 1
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
            t_min_box, t_max_box, probe; max_step, tol, max_iter)
        isempty(intervals) && continue

        t_new = _sample_from_interval_union(rng, intervals; tol)
        isnothing(t_new) && continue

        new_point = current_point .+ t_new .* direction
        feasible, _ = probe(new_point, nothing)
        feasible || continue
        return new_point, (; step=abs(t_new), tries=tries, found=true)
    end
end

export next_sample

end
