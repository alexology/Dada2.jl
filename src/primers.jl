# Port of R dada2 removePrimers (primer detection with Biostrings
# vmatchPattern, without indels).

# IUPAC codes as bit sets of A, C, G, T.
const IUPAC_BITS = let t = zeros(UInt8, 256)
    for (c, m) in zip("ACGTRYSWKMBDHVN", (1, 2, 4, 8, 5, 10, 6, 9, 12, 3, 14, 13, 11, 7, 15))
        t[UInt8(c)+1] = m
    end
    t
end

"""
Starts of the matches of `primer` in `read` with at most `maxMismatch`
mismatches and no indels, as Biostrings `vmatchPattern`: positions beyond
either end of the read count as mismatches (matches may be "out of limits").
`fixed=true` compares letters; otherwise IUPAC codes match when their bases
overlap, in the primer and in the read (an `N` in the read matches anything).
"""
function primer_matches(primer::Vector{UInt8}, read::AbstractVector{UInt8}, maxMismatch::Int, fixed::Bool)
    m = length(primer); L = length(read)
    starts = Int[]
    for s in 1-maxMismatch:L-m+1+maxMismatch
        mm = 0
        for k in 1:m
            i = s + k - 1
            ok = 1 <= i <= L && (fixed ? primer[k] == read[i] :
                                 IUPAC_BITS[primer[k]+1] & IUPAC_BITS[read[i]+1] != 0)
            ok || (mm += 1; mm > maxMismatch && break)
        end
        mm <= maxMismatch && push!(starts, s)
    end
    starts
end

"""
    removePrimers(inputs, outputs, primerFwd; primerRev=nothing, maxMismatch=2,
                  allowIndels=false, trimFwd=true, trimRev=true, orient=true)

Port of R `removePrimers` (typically for PacBio full-length amplicons). For
each FASTQ file, reads must contain `primerFwd` and, if given, `primerRev`
(as it appears in the read: the reverse complement of the reverse primer),
with at most `maxMismatch` mismatches; IUPAC codes are allowed. With
`orient`, reads containing the forward primer only on the other strand are
reverse complemented (qualities reversed). The first match of the forward
primer and the last match of the reverse primer are used; with `trimFwd` and
`trimRev` the read is cut after and before them, and reads left with fewer
than two bases are discarded (as R). Returns one `FilterStats` per file.

As in R, a file in which no read contains the forward primer in its given
orientation (or none the reverse primer) produces no output. Outputs are
never overwritten. `allowIndels=true` is not supported.
"""
function removePrimers(inputs::AbstractVector{<:AbstractString}, outputs::AbstractVector{<:AbstractString},
                       primerFwd::AbstractString; primerRev=nothing, maxMismatch::Integer=2,
                       allowIndels::Bool=false, trimFwd::Bool=true, trimRev::Bool=true, orient::Bool=true)
    length(inputs) == length(outputs) ||
        throw(ArgumentError("Every input file must have a corresponding output file."))
    allowIndels && throw(ArgumentError("allowIndels=true is not supported"))
    fwd = codeunits(validated_dna(primerFwd; iupac=true))
    rev = primerRev === nothing ? nothing : codeunits(validated_dna(primerRev; iupac=true))
    for p in (fwd, rev)
        p === nothing && continue
        !isempty(p) && 0 <= maxMismatch < length(p) ||
            throw(ArgumentError("maxMismatch must be in 0:(primer length - 1)"))
    end
    check_paths(inputs, outputs)
    fixed(p) = all(in(codeunits("ACGT")), p)
    pf = collect(fwd); ff = fixed(pf)
    pr = rev === nothing ? nothing : collect(rev); fr = pr === nothing || fixed(pr)
    mm = Int(maxMismatch)
    stats = FilterStats[]
    for (input, output) in zip(inputs, outputs)
        reader = FastqReader(input)
        reads = try
            collect(reader)
        finally
            close(reader)
        end
        hf = [primer_matches(pf, codeunits(r.sequence), mm, ff) for r in reads]
        hr = pr === nothing ? nothing : [primer_matches(pr, codeunits(r.sequence), mm, fr) for r in reads]
        if all(isempty, hf) || (hr !== nothing && all(isempty, hr))
            push!(stats, FilterStats(length(reads), 0))  # R skips the file
            continue
        end
        if orient
            for i in eachindex(reads)
                isempty(hf[i]) || continue
                c = reverse_record(reads[i])
                h = primer_matches(pf, codeunits(c.sequence), mm, ff)
                isempty(h) && continue
                reads[i] = c; hf[i] = h
                hr === nothing || (hr[i] = primer_matches(pr, codeunits(c.sequence), mm, fr))
            end
        end
        tmp = temp_output(output)
        kept = 0
        try
            out = open_sequence(tmp, "w"; gzip=endswith(lowercase(output), ".gz"))
            try
                for (i, r) in enumerate(reads)
                    isempty(hf[i]) && continue
                    hr === nothing || !isempty(hr[i]) || continue
                    first = trimFwd ? hf[i][1] + length(pf) : 1
                    last = hr !== nothing && trimRev ? hr[i][end] - 1 : length(r.quality)
                    last > first || continue
                    write_record(out, FastqRecord(r.id, r.sequence[first:last], r.quality[first:last]))
                    kept += 1
                end
            finally
                close(out)
            end
            publish_outputs([tmp], [output])
        catch
            discard(tmp)
            rethrow()
        end
        push!(stats, FilterStats(length(reads), kept))
    end
    stats
end
removePrimers(input::AbstractString, output::AbstractString, primerFwd::AbstractString; kwargs...) =
    only(removePrimers([input], [output], primerFwd; kwargs...))
