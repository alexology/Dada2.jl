# Error estimation functions for `learnErrors` and pseudo-pooled `dada`:
# DADA2's `loessErrfun` (default) and `makeBinnedQualErrfun`.

"""
    makeBinnedQualErrfun(binnedQ)

Error estimation function for binned quality scores, as R dada2
`makeBinnedQualErrfun`. Typical for Illumina NovaSeq, NextSeq 2000 and
other RTA3 instruments (often `[2, 12, 23, 37]`; check your data). Pass it
to `learnErrors(...; errorEstimationFunction=makeBinnedQualErrfun(bins))`.

For each substitution, the observed proportion `errors/exposure` is taken
only at the binned qualities. Between consecutive bins it is interpolated
linearly; below the first and above the last estimated bin it is kept
constant. Rates are clamped to [1e-7, 0.25], and the rates of
self-transitions are one minus the substitutions. LOESS is not used, and
the rates are not forced to decrease with quality.

The function is an error, as in R, when the data contain qualities above
or below the bins, or when a bin inside the estimated range has no
exposure. R's warnings for an observed minimum or maximum outside the bins
are not emitted (`learnErrors` suppresses them in R as well).
"""
function makeBinnedQualErrfun(binnedQ)
    bins = collect(binnedQ)
    isempty(bins) && throw(ArgumentError("The quality scores used in your data must be provided."))
    all(q -> q isa Real && isinteger(q) && q >= 0, bins) ||
        throw(ArgumentError("Binned quality scores must be non-negative integers"))
    # R accepts a single or unsorted bin and fails or interpolates wrongly.
    bins = Int.(bins)
    length(bins) >= 2 && all(>(0), diff(bins)) ||
        throw(ArgumentError("At least two binned quality scores, strictly increasing, are required"))
    BinnedQualErrfun(bins)
end

"Error estimation function built by `makeBinnedQualErrfun`; call it on 16 × Q transition counts."
struct BinnedQualErrfun
    binnedQ::Vector{Int}
end

Base.show(io::IO, f::BinnedQualErrfun) = print(io, "makeBinnedQualErrfun(", f.binnedQ, ")")

# R seq(from, to, length.out=n) for doubles.
function r_seq(from::Float64, to::Float64, n::Int)
    n <= 2 && return [from, to][1:n]
    from == to && return fill(from, n)
    n1 = n - 1
    step = (to - from) / n1
    [from; [from + k * step for k in 1:n-2]; to]
end

function (f::BinnedQualErrfun)(trans::AbstractMatrix{<:Integer})
    size(trans, 1) == 16 && all(>=(0), trans) || throw(ArgumentError("Invalid transition counts"))
    nq = size(trans, 2)
    bins = f.binnedQ
    seen = findall(>(0), vec(sum(trans; dims=1))) .- 1
    isempty(seen) && throw(ArgumentError("Error rates could not be estimated: no transitions"))
    last(seen) > last(bins) &&
        throw(ArgumentError("Input data contains a higher quality score than the provided binned values."))
    first(seen) < first(bins) &&
        throw(ArgumentError("Input data contains a lower quality score than the provided binned values."))
    rates = zeros(16, nq)
    for from in 1:4
        rows = 4(from-1)+1:4from
        totals = vec(sum(@view(trans[rows, :]); dims=1))
        alternatives = [4(from-1)+to for to in 1:4 if to != from]
        for row in alternatives
            p = [totals[i] > 0 ? trans[row, i] / totals[i] : NaN for i in 1:nq]
            pred = fill(NaN, nq)
            for i in 1:length(bins)-1
                lo, hi = bins[i], bins[i+1]
                hi + 1 <= nq || continue  # in R, a bin beyond the matrix reads NA
                loP, hiP = p[lo+1], p[hi+1]
                (isnan(loP) || isnan(hiP)) && continue
                pred[lo+1:hi+1] .= r_seq(loP, hiP, hi - lo + 1)
            end
            defined = findall(!isnan, pred)
            name = string("ACGT"[from], "2", "ACGT"[row-4(from-1)])
            isempty(defined) && throw(ArgumentError(
                "Error rates could not be estimated for $name: no two consecutive bins with exposure"))
            pred[1:first(defined)-1] .= pred[first(defined)]
            pred[last(defined)+1:end] .= pred[last(defined)]
            any(isnan, pred) && throw(ArgumentError(
                "Error rates could not be estimated for $name: a bin inside the observed range has no exposure"))
            rates[row, :] .= clamp.(pred, 1e-7, 0.25)
        end
        for q in 1:nq
            rates[4(from-1)+from, q] = 1 - long_double_sum(rates[row, q] for row in alternatives)
        end
    end
    ErrorModel(rates)
end

"""
Error model from the transitions of a round. `nothing` is DADA2's
`loessErrfun` with `span`; otherwise `errfun(trans)` must return an
`ErrorModel` or a 16 × Q matrix of rates in [0, 1], Q the columns of `trans`.
"""
function estimate_errors(errfun, trans::Matrix{Int}; span=0.75)
    errfun === nothing && return r_loess_errors(trans, nothing; span)
    out = errfun(trans)
    rates = out isa ErrorModel ? out.rates : out
    rates isa AbstractMatrix{<:Real} && size(rates) == size(trans) || throw(ArgumentError(
        "errorEstimationFunction must return an ErrorModel or a 16 × $(size(trans, 2)) matrix"))
    all(x -> isfinite(x) && 0 <= x <= 1, rates) ||
        throw(ArgumentError("errorEstimationFunction returned rates outside [0, 1]"))
    out isa ErrorModel ? out : ErrorModel(Matrix{Float64}(rates), Val(:unchecked))
end
