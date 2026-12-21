# Sequence-table utilities of R dada2: mergeSequenceTables, collapseNoMismatch
# and the nwhamming distance they rely on.

"""
    nwhamming(s1, s2; match=5, mismatch=-4, gap=-8, homo_gap=gap, band=-1, endsfree=true, vec=false)

Port of R `nwhamming`: mismatches plus indels of the Needleman–Wunsch
alignment of `s1` and `s2` (R `nwalign` with the same options), not counting
gaps at the ends. `vec=true` uses the vectorized aligner (no homopolymer
penalty), `band=-1` disables banding.
"""
function nwhamming(s1::DNAInput, s2::DNAInput; match::Integer=5, mismatch::Integer=-4, gap::Integer=-8,
                   homo_gap::Integer=gap, band::Integer=-1, endsfree::Bool=true, vec::Bool=false)
    a = encode_dna(validated_dna(s1)); b = encode_dna(validated_dna(s2))
    al = if vec
        homo_gap == gap || throw(ArgumentError("Homopolymer gap penalties are not implemented in the vectorized aligner."))
        nwalign_vectorized(a, b, match, mismatch, gap, endsfree ? 0 : gap, band)
    else
        nwalign_endsfree(a, b, match, mismatch, gap, band; homo_gap, endsfree)
    end
    eval_pair_distance(al)
end

# Upstream C_eval_pair: mismatches + indels between the first and the last
# column where both rows have a base.
function eval_pair_distance(al::PairAlignment)
    a, b = al.al0, al.al1
    n = length(a)
    start = max(something(findfirst(!iszero, a), n + 1), something(findfirst(!iszero, b), n + 1))
    stop = min(something(findlast(!iszero, a), 0), something(findlast(!iszero, b), 0))
    d = 0
    for i in start:stop
        d += (a[i] == 0 || b[i] == 0) ? 1 : a[i] != b[i]
    end
    d
end

# R order(..., decreasing=TRUE) with the radix method: stable for ties.
decreasing_order(x) = sortperm(x; by=-, alg=Base.Sort.DEFAULT_STABLE)

function order_columns(counts::Matrix{Int}, orderBy)
    orderBy === nothing && return collect(1:size(counts, 2))
    orderBy == :abundance && return decreasing_order(vec(sum(counts; dims=1)))
    orderBy == :nsamples && return decreasing_order(vec(sum(>(0), counts; dims=1)))
    throw(ArgumentError("orderBy must be :abundance, :nsamples or nothing"))
end

"""
    collapseNoMismatch(table::SequenceTable; minOverlap=20, orderBy=:abundance,
                       identicalOnly=false, vec=true, band=-1)

Port of R `collapseNoMismatch`: merge sequences that are identical up to
shifts or length variation. In decreasing order of total abundance, each
sequence is added to the first more abundant kept sequence that contains its
first `minOverlap` bases, or whose first `minOverlap` bases it contains, and
that aligns to it without mismatches or internal indels (`nwhamming` with
`vec` and `band`); otherwise it is kept. Kept sequences carry the name of
the most abundant member. Columns follow `orderBy` (`:abundance`,
`:nsamples` or `nothing`), then decreasing abundance, as in R.
`identicalOnly=true` returns the table unchanged: a `SequenceTable` has no
duplicate sequences.
"""
function collapseNoMismatch(table::SequenceTable; minOverlap::Integer=20, orderBy=:abundance,
                            identicalOnly::Bool=false, vec::Bool=true, band::Integer=-1)
    minOverlap >= 1 || throw(ArgumentError("minOverlap must be positive"))
    orderBy in (:abundance, :nsamples, nothing) || throw(ArgumentError("orderBy must be :abundance, :nsamples or nothing"))
    identicalOnly && return table
    counts = table.counts; seqs = table.sequences
    collapsed = zeros(Int, size(counts))
    kept = Int[]  # columns kept, in the order they were kept
    for j in decreasing_order(dropdims(sum(counts; dims=1); dims=1))
        query = seqs[j]
        prefix = query[1:min(minOverlap, ncodeunits(query))]
        target = 0
        for k in kept
            ref = seqs[k]
            if occursin(prefix, ref) || occursin(ref[1:min(minOverlap, ncodeunits(ref))], query)
                if nwhamming(query, ref; vec, band) == 0
                    target = k; break
                end
            end
        end
        if target == 0
            collapsed[:, j] .= @view counts[:, j]
            push!(kept, j)
        else
            collapsed[:, target] .+= @view counts[:, j]
        end
    end
    columns = sort(kept)  # table order, as R's logical subset
    result = collapsed[:, columns]
    first_order = order_columns(result, orderBy)
    result = result[:, first_order]; columns = columns[first_order]
    final = decreasing_order(dropdims(sum(result; dims=1); dims=1))
    SequenceTable(table.samples, seqs[columns[final]], result[:, final])
end

"""
    mergeSequenceTables(tables...; repeats=:error, orderBy=:abundance, tryRC=false)
    mergeSequenceTables(tables::AbstractVector{SequenceTable}; ...)

Port of R `mergeSequenceTables`: one table with the samples and sequences of
all tables, e.g. from different runs. Sequences appear in order of first
appearance, then by `orderBy` (`:abundance`, `:nsamples` or `nothing`).
Sample names shared by several tables are an error with `repeats=:error`;
with `repeats=:sum` their counts are added (R: any other value of
`repeats`). With `tryRC`, a sequence whose reverse complement appeared
earlier is reverse complemented and merged with it.
"""
mergeSequenceTables(t1::SequenceTable, t2::SequenceTable, more::SequenceTable...; kwargs...) =
    mergeSequenceTables(SequenceTable[t1, t2, more...]; kwargs...)

function mergeSequenceTables(tables::AbstractVector{SequenceTable}; repeats=:error, orderBy=:abundance,
                             tryRC::Bool=false)
    length(tables) >= 2 || throw(ArgumentError("At least two sequence tables are expected"))
    repeats in (:error, :sum) || throw(ArgumentError("repeats must be :error or :sum"))
    orderBy in (:abundance, :nsamples, nothing) || throw(ArgumentError("orderBy must be :abundance, :nsamples or nothing"))
    names = [s for t in tables for s in t.samples]
    if repeats == :error && !allunique(names)
        seen = Set{String}()
        dups = unique([s for s in names if !(s in seen) ? (push!(seen, s); false) : true])
        throw(ArgumentError("Duplicated sample names detected in the sequence table row names: " * join(dups, ", ")))
    end
    samples = unique(names)
    seqs = unique([s for t in tables for s in t.sequences])
    flipped = Set{String}()
    if tryRC && length(seqs) > 1
        seen = Set{String}([seqs[1]])
        for s in seqs[2:end]
            reverseComplement(s) in seen && push!(flipped, s)
            push!(seen, s)
        end
        filter!(s -> !(s in flipped), seqs)
    end
    row = Dict(s => i for (i, s) in enumerate(samples))
    col = Dict(s => j for (j, s) in enumerate(seqs))
    counts = zeros(Int, length(samples), length(seqs))
    for t in tables, (j, s) in enumerate(t.sequences)
        c = col[s in flipped ? reverseComplement(s) : s]
        for (i, sample) in enumerate(t.samples)
            counts[row[sample], c] += t.counts[i, j]
        end
    end
    order = order_columns(counts, orderBy)
    SequenceTable(samples, seqs[order], counts[:, order])
end
