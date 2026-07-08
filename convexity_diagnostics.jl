# Quantitative MCMC diagnostics for the convexity-metric sampler.
#
# This file is `include`d into `module ConvexityMetric` (sharing its imports:
# LinearAlgebra, Statistics, Random). It implements the rank-normalized
# split-R-hat and effective-sample-size diagnostics of Vehtari, Gelman,
# Simpson, Carpenter & Buerkner (2021), "Rank-normalization, folding, and
# localization: An improved R-hat for assessing convergence of MCMC",
# plus two-sample comparators (Kolmogorov-Smirnov, energy distance) used by
# the validation harness to compare Hit-and-Run output against an exact
# uniform reference. Pure statistics — no OPF dependency. Standalone use:
#
#   julia --project=. -e "using Statistics, Random, LinearAlgebra;
#       import SpecialFunctions; include(\"convexity_diagnostics.jl\");
#       exit(run_diagnostics_selftest() ? 0 : 1)"

import SpecialFunctions

# Standard normal quantile function via erfinv.
_phi_inv(p::Float64) = sqrt(2.0) * SpecialFunctions.erfinv(2.0 * p - 1.0)


# --- Chain-matrix utilities -------------------------------------------------
# Chains are handled per coordinate as `draws x chains` matrices.

# Splits each chain into halves (first n/2 and last n/2 draws), doubling the
# chain count. Detects within-chain drift that plain R-hat misses.
function _split_chains(x::Matrix{Float64})
    n_half = div(size(x, 1), 2)
    m = size(x, 2)
    n_half < 1 && return x
    out = Matrix{Float64}(undef, n_half, 2 * m)
    for j in 1:m
        out[:, 2j - 1] = x[1:n_half, j]
        out[:, 2j] = x[(end - n_half + 1):end, j]
    end
    return out
end

# Fractional-rank normalization: replaces values by Phi^{-1}((rank - 3/8) /
# (S + 1/4)) with average ranks for ties. Makes R-hat/ESS robust to heavy
# tails and invariant under monotone transformations.
function _rank_normalize(x::Matrix{Float64})
    S = length(x)
    flat = vec(x)
    order = sortperm(flat)
    ranks = Vector{Float64}(undef, S)
    i = 1
    while i <= S
        j = i
        while j < S && flat[order[j + 1]] == flat[order[i]]
            j += 1
        end
        avg_rank = (i + j) / 2.0
        for k in i:j
            ranks[order[k]] = avg_rank
        end
        i = j + 1
    end
    z = [_phi_inv((ranks[k] - 0.375) / (S + 0.25)) for k in 1:S]
    return reshape(z, size(x))
end

# Basic (split-agnostic) potential scale reduction factor.
function _rhat_basic(x::Matrix{Float64})
    n, m = size(x)
    (n < 3 || m < 2) && return NaN
    chain_means = vec(Statistics.mean(x; dims=1))
    chain_vars = vec(Statistics.var(x; dims=1))
    W = Statistics.mean(chain_vars)
    B = n * Statistics.var(chain_means)
    W <= 0 && return NaN
    return sqrt(((n - 1) / n * W + B / n) / W)
end

"""
    rhat(x::Matrix{Float64}) -> Float64

Rank-normalized split-R-hat of one scalar quantity: the maximum of the bulk
statistic (rank-normalized draws) and the folded statistic (rank-normalized
|x - median|, sensitive to scale disagreement). Values close to 1 indicate the
chains agree; > 1.05 is conventionally "not yet converged". Input is a
`draws x chains` matrix; a single chain is split into halves, so within-chain
drift is still (weakly) detectable.
"""
function rhat(x::Matrix{Float64})
    xs = _split_chains(x)
    bulk = _rhat_basic(_rank_normalize(xs))
    folded = _rhat_basic(_rank_normalize(abs.(xs .- Statistics.median(xs))))
    return max(bulk, folded)
end

# ESS of the mean of x (a draws x chains matrix, already split as desired),
# using multi-chain autocorrelations combined Stan-style and Geyer's initial
# monotone positive sequence truncation.
function _ess_mean(x::Matrix{Float64})
    n, m = size(x)
    n < 4 && return NaN
    chain_means = vec(Statistics.mean(x; dims=1))
    chain_vars = vec(Statistics.var(x; dims=1))
    W = Statistics.mean(chain_vars)
    B = m > 1 ? n * Statistics.var(chain_means) : 0.0
    var_plus = (n - 1) / n * W + B / n
    var_plus <= 0 && return NaN

    # Per-chain biased autocovariances, averaged across chains.
    acov = zeros(Float64, n, m)
    for c in 1:m
        xc = x[:, c] .- chain_means[c]
        for t in 0:(n - 1)
            s = 0.0
            @inbounds for i in 1:(n - t)
                s += xc[i] * xc[i + t]
            end
            acov[t + 1, c] = s / n
        end
    end

    rho = Vector{Float64}(undef, n)
    rho[1] = 1.0
    for t in 1:(n - 1)
        rho[t + 1] = 1.0 - (W - Statistics.mean(view(acov, t + 1, :))) / var_plus
    end

    # Geyer: sum consecutive-lag pairs while positive, enforce monotonicity.
    pair_sums = Float64[]
    t = 0
    while t + 1 <= n - 1
        p = rho[t + 1] + rho[t + 2]
        p <= 0 && break
        push!(pair_sums, p)
        t += 2
    end
    for k in 2:length(pair_sums)
        pair_sums[k] = min(pair_sums[k], pair_sums[k - 1])
    end
    tau = max(-1.0 + 2.0 * sum(pair_sums; init=0.0), 1e-12)
    return n * m / tau
end

"""
    ess_bulk(x::Matrix{Float64}) -> Float64

Bulk effective sample size of a `draws x chains` matrix: ESS of the mean of
the rank-normalized split chains. Roughly, "how many independent draws is this
correlated sample worth" for estimating central quantities.
"""
ess_bulk(x::Matrix{Float64}) = _ess_mean(_rank_normalize(_split_chains(x)))

"""
    ess_tail(x::Matrix{Float64}) -> Float64

Tail effective sample size: the minimum ESS of the 5% and 95% quantile
indicator functions. Low values mean the chains have not resolved the tails
(relevant here: the near-boundary regions of the feasible set).
"""
function ess_tail(x::Matrix{Float64})
    xs = _split_chains(x)
    q05 = Statistics.quantile(vec(xs), 0.05)
    q95 = Statistics.quantile(vec(xs), 0.95)
    e05 = _ess_mean(Float64.(xs .<= q05))
    e95 = _ess_mean(Float64.(xs .<= q95))
    return min(e05, e95)
end

"""
    mcmc_diagnostics(chains) -> NamedTuple

Per-coordinate rank-normalized split-R-hat and bulk/tail ESS for
`chains::Vector{Vector{Vector{Float64}}}` (n_chains of n_draws of dim).
Chains are truncated to the shortest length. Returns per-coordinate vectors
plus scalar summaries `(max_rhat, min_ess_bulk, min_ess_tail, n_chains,
n_draws)`. NaN entries mean "not enough draws to estimate".
"""
function mcmc_diagnostics(chains::Vector{Vector{Vector{Float64}}})
    n_chains = length(chains)
    n_chains == 0 && error("mcmc_diagnostics needs at least one chain.")
    n_draws = minimum(length(c) for c in chains)
    n_draws < 2 && error("mcmc_diagnostics needs at least 2 draws per chain.")
    dim = length(chains[1][1])

    rhats = Vector{Float64}(undef, dim)
    ebulk = Vector{Float64}(undef, dim)
    etail = Vector{Float64}(undef, dim)
    x = Matrix{Float64}(undef, n_draws, n_chains)
    for d in 1:dim
        for c in 1:n_chains, i in 1:n_draws
            x[i, c] = chains[c][i][d]
        end
        # Degenerate (fixed) coordinates carry no convergence information.
        if maximum(x) - minimum(x) <= 1e-12
            rhats[d], ebulk[d], etail[d] = 1.0, Float64(n_draws * n_chains), Float64(n_draws * n_chains)
        else
            rhats[d] = rhat(x)
            ebulk[d] = ess_bulk(x)
            etail[d] = ess_tail(x)
        end
    end

    _nanmax(v) = (w = filter(!isnan, v); isempty(w) ? NaN : maximum(w))
    _nanmin(v) = (w = filter(!isnan, v); isempty(w) ? NaN : minimum(w))
    return (; rhat=rhats, ess_bulk=ebulk, ess_tail=etail,
        max_rhat=_nanmax(rhats), min_ess_bulk=_nanmin(ebulk),
        min_ess_tail=_nanmin(etail), n_chains, n_draws)
end

"""
    sampling_verdict(d; rhat_tol=1.05, ess_min=50.0, spread=NaN,
        cloud_scale=NaN, trust_rel=1e-3) -> NamedTuple

Turns `mcmc_diagnostics` output `d` (plus the legacy movement diagnostics)
into an explicit trust verdict for the sample set:

- `:good` — multiple chains, R-hat within `rhat_tol`, ESS above `ess_min`,
  chain moved on the scale of the pilot cloud.
- `:marginal` — usable with caveats (listed in `reasons`): e.g. single chain,
  modest R-hat excess, small ESS, or too few draws to estimate ESS reliably.
- `:untrustworthy` — evidence the sample does not represent the target
  (chains disagree strongly, or the walk never moved). C(S) should not be
  reported from such a sample.

`ok` is `grade != :untrustworthy`. This replaces the bare spread/cloud-scale
gate; that ratio still participates via `spread`/`cloud_scale`/`trust_rel`.
"""
function sampling_verdict(d;
        rhat_tol::Float64=1.05, ess_min::Float64=50.0,
        spread::Float64=NaN, cloud_scale::Float64=NaN, trust_rel::Float64=1e-3)
    reasons = String[]
    grade = :good

    _degrade!(g) = (grade = (g === :untrustworthy || grade === :untrustworthy) ?
        :untrustworthy : (g === :marginal && grade === :good ? :marginal : grade))

    if !isnan(spread) && !isnan(cloud_scale) &&
            (spread < trust_rel * max(cloud_scale, 1e-12) || spread < 1e-4)
        push!(reasons, "chain barely moved: spread $(round(spread, sigdigits=3)) " *
            "vs cloud scale $(round(cloud_scale, sigdigits=3))")
        _degrade!(:untrustworthy)
    end
    if isnan(d.max_rhat)
        push!(reasons, "R-hat not estimable (too few draws/chains)")
        _degrade!(:marginal)
    elseif d.max_rhat > 1.2
        push!(reasons, "max R-hat $(round(d.max_rhat, digits=3)) > 1.2: " *
            "chains disagree (unmixed, or seeded in different components)")
        _degrade!(:untrustworthy)
    elseif d.max_rhat > rhat_tol
        push!(reasons, "max R-hat $(round(d.max_rhat, digits=3)) > $(rhat_tol)")
        _degrade!(:marginal)
    end
    if isnan(d.min_ess_bulk)
        push!(reasons, "ESS not estimable (too few draws)")
        _degrade!(:marginal)
    elseif d.min_ess_bulk < 10.0
        push!(reasons, "min bulk ESS $(round(d.min_ess_bulk, digits=1)) < 10")
        _degrade!(:untrustworthy)
    elseif d.min_ess_bulk < ess_min
        push!(reasons, "min bulk ESS $(round(d.min_ess_bulk, digits=1)) < $(ess_min)")
        _degrade!(:marginal)
    end
    if d.n_chains < 2
        push!(reasons, "single chain: R-hat has little power to detect " *
            "non-convergence or missed components")
        _degrade!(:marginal)
    end
    if d.n_draws < 20
        push!(reasons, "only $(d.n_draws) draws per chain: diagnostics are noisy")
        _degrade!(:marginal)
    end

    return (; ok=grade !== :untrustworthy, grade, reasons)
end


# --- Two-sample comparators (used by the validation harness) -----------------

"""
    ks_statistic(a, b) -> Float64

Two-sample Kolmogorov-Smirnov statistic sup_t |F_a(t) - F_b(t)|.
"""
function ks_statistic(a::Vector{Float64}, b::Vector{Float64})
    sa, sb = sort(a), sort(b)
    na, nb = length(sa), length(sb)
    (na == 0 || nb == 0) && return NaN
    i = j = 0
    d = 0.0
    while i < na && j < nb
        if sa[i + 1] <= sb[j + 1]
            i += 1
        else
            j += 1
        end
        d = max(d, abs(i / na - j / nb))
    end
    return d
end

function _energy_stat(A::Vector{Vector{Float64}}, B::Vector{Vector{Float64}})
    na, nb = length(A), length(B)
    sab = 0.0
    for a in A, b in B
        sab += norm(a .- b)
    end
    saa = 0.0
    for i in 1:na, j in (i + 1):na
        saa += norm(A[i] .- A[j])
    end
    sbb = 0.0
    for i in 1:nb, j in (i + 1):nb
        sbb += norm(B[i] .- B[j])
    end
    return 2.0 * sab / (na * nb) - 2.0 * saa / (na * na) - 2.0 * sbb / (nb * nb)
end

"""
    compare_samples(A, B; n_perm=200, max_points=500, rng) -> NamedTuple

Compares two multivariate samples: per-coordinate KS statistics and the energy
distance with a permutation p-value (labels reshuffled `n_perm` times; groups
subsampled to at most `max_points` each to bound the O(n^2) cost). A small
`energy_pval` (< 0.05) rejects "same distribution".
"""
function compare_samples(A::Vector{Vector{Float64}}, B::Vector{Vector{Float64}};
        n_perm::Int=200, max_points::Int=500,
        rng::AbstractRNG=Random.MersenneTwister(1))
    dim = length(A[1])
    ks_per_coord = [ks_statistic([p[d] for p in A], [p[d] for p in B])
        for d in 1:dim]

    As = length(A) > max_points ? A[Random.randperm(rng, length(A))[1:max_points]] : A
    Bs = length(B) > max_points ? B[Random.randperm(rng, length(B))[1:max_points]] : B
    observed = _energy_stat(As, Bs)

    pool = vcat(As, Bs)
    na = length(As)
    n_extreme = 0
    for _ in 1:n_perm
        perm = Random.randperm(rng, length(pool))
        PA = pool[perm[1:na]]
        PB = pool[perm[(na + 1):end]]
        _energy_stat(PA, PB) >= observed && (n_extreme += 1)
    end
    energy_pval = (n_extreme + 1) / (n_perm + 1)

    return (; ks_per_coord, ks_max=maximum(ks_per_coord), energy=observed,
        energy_pval)
end


# --- Self-test ----------------------------------------------------------------

"""
    run_diagnostics_selftest(; verbose=true) -> Bool

Verifies the diagnostics against cases with known answers: iid chains
(R-hat ~ 1, ESS ~ N), an AR(1) chain with known autocorrelation
(ESS/N ~ (1-phi)/(1+phi)), chains with shifted means (R-hat >> 1), and the
two-sample comparators on identical vs shifted distributions.
"""
function run_diagnostics_selftest(; verbose::Bool=true)
    verbose && println("=== MCMC diagnostics self-test ===")
    cs = _CheckSet()
    rng = Random.MersenneTwister(7)

    # iid chains.
    iid = [[ [randn(rng)] for _ in 1:1000] for _ in 1:4]
    d = mcmc_diagnostics(iid)
    _check!(cs, "iid: R-hat ~ 1 (got $(round(d.max_rhat, digits=3)))",
        0.99 <= d.max_rhat <= 1.02; verbose)
    _check!(cs, "iid: ESS ~ N (got $(round(d.min_ess_bulk, digits=0)) of 4000)",
        0.7 * 4000 <= d.min_ess_bulk <= 1.3 * 4000; verbose)

    # AR(1) with phi = 0.9: ESS/N ~ (1-phi)/(1+phi) ~ 0.0526.
    phi = 0.9
    ar_chains = Vector{Vector{Vector{Float64}}}()
    for _ in 1:4
        x = 0.0
        chain = Vector{Vector{Float64}}()
        for _ in 1:2000
            x = phi * x + sqrt(1 - phi^2) * randn(rng)
            push!(chain, [x])
        end
        push!(ar_chains, chain)
    end
    d = mcmc_diagnostics(ar_chains)
    ratio = d.min_ess_bulk / 8000
    _check!(cs, "AR(1) phi=0.9: ESS/N in [0.026, 0.105] (got $(round(ratio, digits=4)))",
        0.026 <= ratio <= 0.105; verbose)

    # Shifted chains must be flagged.
    shifted = [[ [randn(rng)] for _ in 1:500],
               [[3.0 + randn(rng)] for _ in 1:500]]
    d = mcmc_diagnostics(shifted)
    _check!(cs, "shifted chains: R-hat > 1.2 (got $(round(d.max_rhat, digits=2)))",
        d.max_rhat > 1.2; verbose)
    v = sampling_verdict(d)
    _check!(cs, "shifted chains: verdict :untrustworthy",
        v.grade === :untrustworthy; verbose)

    # Comparators.
    A = [randn(rng, 2) for _ in 1:400]
    B = [randn(rng, 2) for _ in 1:400]
    C = [randn(rng, 2) .+ [0.5, 0.0] for _ in 1:400]
    same = compare_samples(A, B; rng)
    diff = compare_samples(A, C; rng)
    _check!(cs, "energy p-value: same dist > 0.05 (got $(round(same.energy_pval, digits=3)))",
        same.energy_pval > 0.05; verbose)
    _check!(cs, "energy p-value: shifted dist < 0.05 (got $(round(diff.energy_pval, digits=3)))",
        diff.energy_pval < 0.05; verbose)
    _check!(cs, "KS: shifted > same (got $(round(diff.ks_max, digits=3)) vs " *
        "$(round(same.ks_max, digits=3)))", diff.ks_max > same.ks_max; verbose)

    return _report!(cs; verbose)
end
