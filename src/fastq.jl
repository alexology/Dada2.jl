"Streaming four-line FASTQ reader (FASTX.jl); caller owns and closes the reader."
mutable struct FastqReader
    reader::FASTX.FASTQ.Reader
    record::Int
end
function open_sequence(path::AbstractString, mode::AbstractString; gzip=endswith(lowercase(path), ".gz"))
    raw = open(path, mode)
    if gzip
        try
            return mode == "r" ? GzipDecompressorStream(raw) : GzipCompressorStream(raw)
        catch
            close(raw)
            rethrow()
        end
    end
    raw
end
FastqReader(path::AbstractString) = FastqReader(FASTX.FASTQReader(open_sequence(path, "r"); copy=false), 0)
Base.close(r::FastqReader) = close(r.reader)
Base.IteratorSize(::Type{FastqReader}) = Base.SizeUnknown()
Base.eltype(::Type{FastqReader}) = FastqRecord
function Base.iterate(r::FastqReader, state=nothing)
    next = try
        iterate(r.reader)
    catch e
        e isa ErrorException || e isa EOFError || rethrow()
        throw(ArgumentError("Invalid FASTQ after record $(r.record): $(sprint(showerror, e))"))
    end
    next === nothing && return nothing
    rec = first(next)
    r.record += 1
    qual = [Int(c)-33 for c in codeunits(FASTX.quality(rec))]
    (FastqRecord(FASTX.description(rec), FASTX.sequence(String, rec), qual), nothing)
end
function write_record(io::IO, r::FastqRecord)
    println(io, '@', r.id)
    println(io, r.sequence)
    println(io, '+')
    for q in r.quality
        write(io, q + UInt8(33))
    end
    write(io, UInt8(10))
end
const PHRED_PROB = [10.0^(-q/10) for q in 0:93]
"""
    expectedErrors(quality)
    expectedErrors(record::FastqRecord)

Expected number of errors of a read: the sum of `10^(-q/10)` over its Phred
scores.
"""
expectedErrors(q::AbstractVector{<:Integer}) = sum(x -> PHRED_PROB[Int(x)+1], q; init=0.0)
expectedErrors(r::FastqRecord) = expectedErrors(r.quality)
function check_options(o::FilterOptions)
    o.trimLeft >= 0 && o.trimRight >= 0 && o.truncLen >= 0 && 0 <= o.truncQ <= 93 && o.maxN >= 0 &&
        o.minQ >= 0 && o.maxEE >= 0 && o.minLen >= 1 && o.maxLen >= o.minLen || throw(ArgumentError("Invalid filter options"))
end
# Same order as R `fastqFilter`: maxLen on the raw read, trimLeft, trimRight,
# truncQ on the bases kept, then truncLen (measured on the raw read; R
# ignores it when it does not exceed trimLeft), minLen, maxN, minQ, maxEE.
function filtered(r::FastqRecord, o::FilterOptions)
    last = length(r.quality)
    last <= o.maxLen || return nothing
    first = o.trimLeft + 1
    last >= first || return nothing
    if o.trimRight > 0
        last - first + 1 > o.trimRight || return nothing
        last -= o.trimRight
    end
    low = findfirst(q -> q <= o.truncQ, @view r.quality[first:last])
    low !== nothing && (last = first + low - 2)
    if o.truncLen >= first
        last < o.truncLen && return nothing
        last = o.truncLen
    end
    last-first+1 >= o.minLen || return nothing
    seq = r.sequence[first:last]
    count(==('N'), seq) <= o.maxN || return nothing
    q = @view r.quality[first:last]
    # R tests minQ only above truncQ, where it can matter; strictly greater.
    o.minQ > o.truncQ && minimum(q) <= o.minQ && return nothing
    expectedErrors(q) <= o.maxEE || return nothing
    o.rmPhix && is_phix(seq) && return nothing
    FastqRecord(r.id, seq, q)
end
# On a case-insensitive file system (Windows, macOS by default) names that
# differ only in letter case are the same file; probed on the directory itself.
function case_insensitive(dir)
    up, low = uppercase(dir), lowercase(dir)
    up != low && ispath(up) && ispath(low) && samefile(up, low)
end
function path_key(p)
    dir = realpath(dirname(abspath(p)))
    key = joinpath(dir, basename(p))
    case_insensitive(dir) ? lowercase(key) : key
end
function check_paths(inputs, outputs)
    for p in inputs
        isfile(p) || throw(ArgumentError("Input file not found: $p"))
    end
    for p in outputs
        dir = dirname(abspath(p))
        isdir(dir) || throw(ArgumentError("Output directory does not exist: $dir"))
    end
    ins = path_key.(realpath.(inputs))
    outs = path_key.(outputs)
    length(unique(outs)) == length(outs) || throw(ArgumentError("Outputs must differ"))
    any(p -> p in ins, outs) && throw(ArgumentError("Output would overwrite input"))
    any(isfile, outputs) && throw(ArgumentError("Output already exists"))
end
"""
    filterAndTrim(input, output; options=FilterOptions(), orientFwd=nothing, n=100_000)
    filterAndTrim(forward, reverse, outF, outR; optionsF=FilterOptions(), optionsR=FilterOptions(),
                  orientFwd=nothing, n=100_000)

Port of R `filterAndTrim`: filter and trim reads with `FilterOptions` and
write the passing ones (gzip if the output name ends in `.gz`). Paired files
must list reads in the same order with matching identifiers; a pair is kept
only if both reads pass. Outputs are never overwritten. Returns
`FilterStats`.

`orientFwd` (R `orient.fwd`, A/C/G/T only) keeps only reads that start with
it, before any other filter: single-end reads that do not are reverse
complemented and kept if they then do; for pairs, the forward and reverse
reads are swapped when the reverse read starts with it. As in R, within each
block of `n` reads the reads already in orientation are written first, then
the reoriented ones. Reads shorter than `orientFwd` are discarded (R stops
with an error).
"""
function filterAndTrim(input::AbstractString, output::AbstractString; options=FilterOptions(),
                       orientFwd=nothing, n::Integer=100_000)
    check_options(options)
    orient = checked_orient(orientFwd); n >= 1 || throw(ArgumentError("n must be positive"))
    check_paths([input], [output])
    reader = FastqReader(input)
    total = 0; kept = Ref(0)  # Ref: updated inside the closures below
    tmp = nothing
    try
        tmp = temp_output(output)
        out = open_sequence(tmp, "w"; gzip=endswith(lowercase(output), ".gz"))
        try
            function emit(r)
                f = filtered(r, options)
                f === nothing && return
                write_record(out, f)
                kept[] += 1
            end
            block = FastqRecord[]
            function flush_block()
                rc = FastqRecord[]
                for r in block
                    if startswith(r.sequence, orient)
                        emit(r)
                    else
                        c = reverse_record(r)
                        startswith(c.sequence, orient) && push!(rc, c)
                    end
                end
                foreach(emit, rc); empty!(block)
            end
            for r in reader
                total += 1
                if orient === nothing
                    emit(r)
                else
                    push!(block, r); length(block) == n && flush_block()
                end
            end
            orient === nothing || flush_block()
        finally
            close(out)
        end
        publish_outputs([tmp], [output])
    catch
        tmp === nothing || discard(tmp)
        rethrow()
    finally
        close(reader)
    end
    FilterStats(total, kept[])
end
function checked_orient(o)
    o === nothing && return nothing
    s = String(o)
    !isempty(s) && all(in(codeunits("ACGT")), codeunits(s)) ||
        throw(ArgumentError("Non-ACGT characters detected in orientFwd"))
    s
end
"Reverse complement of a read, with its qualities reversed (ShortRead `reverseComplement`)."
reverse_record(r::FastqRecord) = FastqRecord(r.id, reverseComplement(r.sequence), reverse(r.quality))
# Outputs are written to temporary files in the destination directory and
# renamed into place only after the whole run succeeded, so a failure never
# leaves a partial file under the requested name.
function temp_output(path)
    tmp, io = mktemp(dirname(abspath(path)); cleanup=false)
    close(io)
    tmp
end
# Renames are not a transaction: if a later one fails, the outputs already
# published by this call are removed again. A single rename either publishes
# the whole file or leaves the destination untouched; `mv` would fall back to
# copying and then fail, leaving the output in place despite the error.
function publish_outputs(tmps, outputs)
    done = String[]
    try
        for (t, o) in zip(tmps, outputs)
            # Never overwrite a file that appeared after `check_paths`.
            ispath(o) && throw(ArgumentError("Output already exists: $o"))
            # Julia 1.10's Filesystem.rename falls back to copying on failure.
            err = ccall(:jl_fs_rename, Int32, (Cstring, Cstring), t, o)
            err < 0 && Base.uv_error("rename($(repr(t)), $(repr(o)))", err)
            push!(done, o)
        end
    catch
        foreach(discard, done)
        rethrow()
    end
end
# Best-effort removal during cleanup: a failure here must not hide the
# original error.
function discard(path)
    try
        rm(path; force=true)
    catch e
        @warn "Could not remove $path" exception=e
    end
end
pair_id(id) = replace(first(split(id)), r"/[12]$" => "")
function filterAndTrim(forward::AbstractString, reverse::AbstractString, outF::AbstractString, outR::AbstractString;
                       optionsF=FilterOptions(), optionsR=FilterOptions(), orientFwd=nothing, n::Integer=100_000)
    check_options(optionsF); check_options(optionsR)
    orient = checked_orient(orientFwd); n >= 1 || throw(ArgumentError("n must be positive"))
    check_paths([forward, reverse], [outF, outR])
    resources = IO[]
    readers = FastqReader[]
    total = 0; kept = Ref(0)
    tmps = String[]
    try
        push!(readers, FastqReader(forward)); push!(readers, FastqReader(reverse))
        for o in (outF, outR)
            push!(tmps, temp_output(o))
            push!(resources, open_sequence(tmps[end], "w"; gzip=endswith(lowercase(o), ".gz")))
        end
        function emit(f, r)
            ff = filtered(f, optionsF); rr = filtered(r, optionsR)
            (ff === nothing || rr === nothing) && return
            write_record(resources[1], ff); write_record(resources[2], rr)
            kept[] += 1
        end
        block = Tuple{FastqRecord,FastqRecord}[]
        function flush_block()
            swapped = Tuple{FastqRecord,FastqRecord}[]
            for (f, r) in block
                if startswith(f.sequence, orient)
                    emit(f, r)
                elseif startswith(r.sequence, orient)
                    push!(swapped, (r, f))
                end
            end
            foreach(p -> emit(p...), swapped); empty!(block)
        end
        while true
            f = iterate(readers[1]); r = iterate(readers[2])
            f === nothing && r === nothing && break
            (f === nothing || r === nothing) && throw(ArgumentError("Paired FASTQ lengths differ"))
            pair_id(f[1].id) == pair_id(r[1].id) || throw(ArgumentError("Paired read IDs differ"))
            total += 1
            if orient === nothing
                emit(f[1], r[1])
            else
                push!(block, (f[1], r[1])); length(block) == n && flush_block()
            end
        end
        orient === nothing || flush_block()
        foreach(close, resources); empty!(resources)
        publish_outputs(tmps, [outF, outR])
    catch
        foreach(close, resources); empty!(resources)
        foreach(discard, tmps)
        rethrow()
    finally
        foreach(close, resources); foreach(close, readers)
    end
    FilterStats(total, kept[])
end
mutable struct DerepBuilder
    index::Dict{String,Int}
    sequences::Vector{String}
    counts::Vector{Int}
    quality_sums::Vector{QualitySum}  # exact integer sums
    first_read::Vector{Int}  # read number of the first occurrence
    mapping::Vector{Int}
    keepmap::Bool
    reads::Int
    chunk::Int
end
DerepBuilder(;keepmap=true, n=1_000_000) =
    DerepBuilder(Dict{String,Int}(), String[], Int[], QualitySum[], Int[], Int[], keepmap, 0, n)

function add_read!(builder::DerepBuilder, read::FastqRecord)
    seq = validated_dna(read.sequence)
    builder.reads += 1
    i = get(builder.index, seq, 0)
    if i == 0
        push!(builder.sequences, seq)
        push!(builder.counts, 0)
        push!(builder.quality_sums, UInt8[])
        push!(builder.first_read, builder.reads)
        i = length(builder.sequences)
        builder.index[seq] = i
    end
    builder.counts[i] += 1
    count = builder.counts[i]
    if count == 1
        builder.quality_sums[i] = copy(read.quality)  # one read: its own qualities
    else
        sums = builder.quality_sums[i]
        sums isa Vector{UInt8} && (sums = builder.quality_sums[i] = UInt32.(sums))
        # Qualities are at most 93: UInt32 sums are safe up to this count (DD11).
        sums isa Vector{UInt32} && count > typemax(UInt32) ÷ 93 &&
            (sums = builder.quality_sums[i] = UInt64.(sums))
        sums .+= read.quality
    end
    builder.keepmap && push!(builder.mapping, i)
    builder
end

"""
Uniques in the order of R `derepFastq`: decreasing abundance; ties in order of
the chunk of `n` reads where the sequence first appears, then alphabetically
(each chunk is tabulated sorted by sequence). The read map follows the order.
"""
function finish(builder::DerepBuilder)
    order = sortperm(eachindex(builder.sequences);
        by=i -> (-builder.counts[i], (builder.first_read[i]-1) ÷ builder.chunk, builder.sequences[i]))
    rank = invperm(order)
    qualities = MeanQualities(builder.quality_sums[order], builder.counts[order])
    Derep(builder.sequences[order], builder.counts[order], qualities, rank[builder.mapping])
end

"""
    dereplicate(records; keepmap=true, n=1_000_000)

Unique sequences with counts, mean qualities and, with `keepmap`, the unique
of each read; ordered as R `derepFastq` with chunks of `n` reads.
"""
function dereplicate(records; keepmap=true, n=1_000_000)
    n >= 1 || throw(ArgumentError("n must be positive"))
    builder = DerepBuilder(;keepmap, n)
    foreach(read -> add_read!(builder,read), records)
    finish(builder)
end

"""
    derepFastq(path; keepmap=true, n=1_000_000)

Port of R `derepFastq`: unique sequences of a FASTQ file (plain or gzip) with
counts and mean qualities, in R's order (decreasing abundance, then by block
of `n` reads of first appearance, then sequence). `keepmap` keeps the
read-to-unique map, which `mergePairs` needs. Returns a `Derep`.
"""
function derepFastq(path::AbstractString; keepmap=true, n=1_000_000)
    reader = FastqReader(path)
    try
        dereplicate(reader; keepmap, n)
    finally
        close(reader)
    end
end
"""
    reverseComplement(sequence)

Reverse complement of a DNA sequence; IUPAC codes are complemented.
"""
function reverseComplement(s::AbstractString)
    bytes = codeunits(validated_dna(s; iupac=true))
    source = codeunits("ACGTRYSWKMBDHVN"); target = codeunits("TGCAYRSWMKVHDBN")
    String([target[findfirst(==(b),source)] for b in reverse(bytes)])
end
reverseComplement(s::BioSequences.NucSeq)=BioSequences.reverse_complement(s)
