# Port of the DADA2 1.36.0 C++ inference core: Rmain.cpp, cluster.cpp,
# containers.cpp, pval.cpp, kmers.cpp, nwalign_endsfree.cpp and
# nwalign_vectorized.cpp. Iteration order, tie-breaking and the order of
# floating-point operations follow upstream, so that partitions are identical
# to R for the same error model. Indices are 1-based; sequences are encoded as
# A=1, C=2, G=3, T=4 and gaps as 0.

const KMER_SIZE = 5
const MAX_SHUFFLE = 10
const TAIL_APPROX_CUTOFF = 1e-7

encode_base(b::UInt8) = baseindex(b) % UInt8
encode_dna(s::AbstractString) = UInt8[encode_base(b) for b in codeunits(s)]

# ---------------------------------------------------------------------------
# Alignment (nwalign_endsfree.cpp, nwalign_vectorized.cpp)

"Alignment rows of the reference and query; zero marks a gap."
struct PairAlignment
    al0::Vector{UInt8}
    al1::Vector{UInt8}
end

"Reusable buffers for one task; an alignment returned from them is valid until the next call."
struct AlignScratch
    d::Vector{Int16}
    d32::Vector{Int32}
    p::Vector{UInt8}
    reversed::Vector{UInt8}  # first sequence reversed: anti-diagonals read it forwards
    al0::Vector{UInt8}
    al1::Vector{UInt8}
end
AlignScratch() = AlignScratch(Int16[], Int32[], UInt8[], UInt8[], UInt8[], UInt8[])
score_buffer(s::AlignScratch, ::Type{Int16}) = s.d
score_buffer(s::AlignScratch, ::Type{Int32}) = s.d32

function traceback_full(p, s1, s2, len1, len2)
    ncol = len2 + 1
    al0 = UInt8[]; al1 = UInt8[]
    i = len1; j = len2
    @inbounds while i > 0 || j > 0
        move = p[i*ncol+j+1]
        if move == 1
            i -= 1; j -= 1; push!(al0, s1[i+1]); push!(al1, s2[j+1])
        elseif move == 2
            j -= 1; push!(al0, 0x00); push!(al1, s2[j+1])
        elseif move == 3
            i -= 1; push!(al0, s1[i+1]); push!(al1, 0x00)
        else
            error("N-W Align out of range.")
        end
    end
    PairAlignment(reverse!(al0), reverse!(al1))
end

# Homopolymer flags: runs of at least three identical bases.
function homopolymer_flags(s)
    flags = falses(length(s))
    i = 1
    for j in eachindex(s)
        if j == length(s) || s[j] != s[j+1]
            j - i >= 2 && (flags[i:j] .= true)
            i = j + 1
        end
    end
    flags
end

"""
Banded ends-free Needleman–Wunsch on the full matrix (`nwalign_endsfree` and,
with `homo_gap != gap`, `nwalign_endsfree_homo`). `endsfree=false` gives the
global variant (`nwalign`). Ties prefer up, then left, then the diagonal.
"""
function nwalign_endsfree(s1, s2, match::Integer, mismatch::Integer, gap::Integer, band::Integer;
                          homo_gap::Integer=gap, endsfree::Bool=true)
    len1 = length(s1); len2 = length(s2)
    ncol = len2 + 1
    d = zeros(Int, (len1+1)*ncol); p = zeros(Int8, (len1+1)*ncol)
    homo = homo_gap != gap
    h1 = homo ? homopolymer_flags(s1) : falses(0)
    h2 = homo ? homopolymer_flags(s2) : falses(0)
    @inbounds for i in 0:len1
        d[i*ncol+1] = endsfree ? 0 : i*gap; p[i*ncol+1] = 3
    end
    @inbounds for j in 0:len2
        d[j+1] = endsfree ? 0 : j*gap; p[j+1] = 2
    end
    lband, rband = len2 > len1 ? (band, band+len2-len1) :
                   len1 > len2 ? (band+len1-len2, band) : (band, band)
    if band >= 0 && (band < len1 || band < len2)
        @inbounds for i in 0:len1
            i-lband-1 >= 0 && (d[i*ncol+i-lband-1+1] = -9999)
            i+rband+1 <= len2 && (d[i*ncol+i+rband+1+1] = -9999)
        end
    end
    @inbounds for i in 1:len1
        l, r = band >= 0 ? (max(1, i-lband), min(len2, i+rband)) : (1, len2)
        for j in l:r
            left = d[i*ncol+j] + (endsfree && i == len1 ? 0 : homo && h2[j] ? homo_gap : gap)
            up = d[(i-1)*ncol+j+1] + (endsfree && j == len2 ? 0 : homo && h1[i] ? homo_gap : gap)
            diag = d[(i-1)*ncol+j] + (s1[i] == s2[j] ? match : mismatch)
            if up >= diag && up >= left
                d[i*ncol+j+1] = up; p[i*ncol+j+1] = 3
            elseif left >= diag
                d[i*ncol+j+1] = left; p[i*ncol+j+1] = 2
            else
                d[i*ncol+j+1] = diag; p[i*ncol+j+1] = 1
            end
        end
    end
    traceback_full(p, s1, s2, len1, len2)
end

"Gapless alignment: positions paired from the start, the longer tail gapped."
function nwalign_gapless(s1, s2)
    n = max(length(s1), length(s2))
    PairAlignment(UInt8[i <= length(s1) ? s1[i] : 0x00 for i in 1:n],
                  UInt8[i <= length(s2) ? s2[i] : 0x00 for i in 1:n])
end

"""
Anti-diagonal banded aligner of upstream `nwalign_vectorized2`, translated
statement by statement. The shorter sequence is aligned as the first one;
`end_gap=0` makes the alignment ends-free.

Upstream scores in Int16, which overflows for long sequences (from about
6,500 identical bases with match 5; DD5): the traceback then loses pairs.
Int16 is kept whenever every score is bounded well inside its range, which
gives upstream's results; otherwise the same algorithm runs in Int32. The
two agree whenever Int16 does not overflow.
"""
function nwalign_vectorized(s1, s2, match::Integer, mismatch::Integer, gap::Integer, end_gap::Integer,
                            band::Integer; scratch::AlignScratch=AlignScratch(), compact::Val=Val(false))
    # Two static calls rather than a type chosen at run time (no dynamic dispatch).
    int16_scores(length(s1), length(s2), match, mismatch, gap, end_gap) ?
        nwalign_vectorized(s1, s2, Int16(match), Int16(mismatch), Int16(gap), Int16(end_gap), Int(band), scratch, compact) :
        nwalign_vectorized(s1, s2, Int32(match), Int32(mismatch), Int32(gap), Int32(end_gap), Int(band), scratch, compact)
end

# With `Val(true)`, the traceback records only the substitutions (CompactSub),
# as needed while comparing with a centre; otherwise both alignment rows.
function nwalign_vectorized(s1::Vector{UInt8}, s2::Vector{UInt8}, match::T, mismatch::T,
                            gap::T, end_gap::T, band::Int, scratch::AlignScratch,
                            ::Val{compact}=Val(false)) where {T<:Union{Int16,Int32},compact}
    len1 = length(s1); len2 = length(s2)
    swap = false
    if len1 > len2
        s1, s2 = s2, s1; len1, len2 = len2, len1; swap = true
    end
    band < 0 && (band = len2)
    start_col = 1 + (1 + min(band, len1)) ÷ 2
    ncol = 2 + start_col + min(len2-len1+band, len2) ÷ 2
    nrow = len1 + len2 + 1
    fill_val = (Int(typemin(T)) - min(min(Int(mismatch), Int(gap)), min(Int(match), 0))) % T
    dbuffer = score_buffer(scratch, T)
    # As upstream, only the boundary columns are initialised: every other cell
    # is written before it is read (checked with randomised buffers against
    # the R oracles), so the buffers are reused without clearing.
    d = resize!(dbuffer, ncol*nrow)
    p = resize!(scratch.p, ncol*nrow)
    r1 = resize!(scratch.reversed, len1)
    @inbounds for i in 1:len1
        r1[i] = s1[len1-i+1]
    end
    at(row, col) = row*ncol + col + 1
    @inbounds for row in 0:nrow-1
        d[at(row,0)] = fill_val; d[at(row,1)] = fill_val
        d[at(row,ncol-2)] = fill_val; d[at(row,ncol-1)] = fill_val
    end
    d[at(0,start_col)] = zero(T)
    # Ends-free "left column" and "top row".
    row = 1; col = start_col-1; d_free = end_gap
    while row < 1 + min(band, len1)
        d[at(row,col)] = d_free; p[at(row,col)] = 3
        row % 2 == 0 && (col -= 1)
        row += 1; d_free += end_gap
    end
    row = 1; col = start_col; d_free = end_gap
    while row < 1 + min(band+len2-len1, len2)
        d[at(row,col)] = d_free; p[at(row,col)] = 2
        row % 2 == 1 && (col += 1)
        row += 1; d_free += end_gap
    end
    row = 2; col_min = start_col; col_max = start_col
    i_max = 0; j_min = 0; even = true
    recalc_left = false; recalc_right = false
    top = min(band, len1); right = min(band+len2-len1, len2)
    @inbounds while row <= len1 + len2
        width = col_max - col_min + 1
        previous = at(row-2, col_min)
        # s1[i_max-k+1] == r1[len1-i_max+k]: both sequences are read forwards.
        rbase = len1 - i_max; sbase = j_min + 1
        left_base = at(row-1, col_min - even)
        up_base = at(row-1, col_min + 1 - even)
        # Reads from rows row-2 and row-1, writes to row: no dependencies.
        out = at(row, col_min)
        if swap  # Precedence left > up > diag
            @simd ivdep for k in 0:width-1
                diag = d[previous+k] + ifelse(r1[rbase+k] == s2[sbase+k], match, mismatch)
                left = d[left_base+k] + gap; up = d[up_base+k] + gap
                first = left >= up
                entry = ifelse(first, left, up); pentry = ifelse(first, 0x02, 0x03)
                keep = entry >= diag
                d[out+k] = ifelse(keep, entry, diag); p[out+k] = ifelse(keep, pentry, 0x01)
            end
        else     # Precedence up > left > diag
            @simd ivdep for k in 0:width-1
                diag = d[previous+k] + ifelse(r1[rbase+k] == s2[sbase+k], match, mismatch)
                left = d[left_base+k] + gap; up = d[up_base+k] + gap
                first = up >= left
                entry = ifelse(first, up, left); pentry = ifelse(first, 0x03, 0x02)
                keep = entry >= diag
                d[out+k] = ifelse(keep, entry, diag); p[out+k] = ifelse(keep, pentry, 0x01)
            end
        end
        if row == top
            col_min -= 1; i_max += 1; j_min -= 1
        end
        row == right && (col_max += 1)
        if end_gap > gap
            if recalc_left
                d_free = d[left_base] + end_gap
                cell = at(row,col_min)
                if d_free > d[cell]
                    d[cell] = d_free; p[cell] = 2
                elseif !swap && d_free == d[cell] && p[cell] == 1
                    p[cell] = 2
                elseif swap && d_free == d[cell] && p[cell] != 2
                    p[cell] = 2
                end
            end
            i_max == len1 - 1 && (recalc_left = true)
            if recalc_right
                d_free = d[up_base + col_max - col_min] + end_gap
                cell = at(row,col_max)
                if d_free > d[cell]
                    d[cell] = d_free; p[cell] = 3
                elseif !swap && d_free == d[cell] && p[cell] != 3
                    p[cell] = 3
                elseif swap && d_free == d[cell] && p[cell] == 1
                    p[cell] = 3
                end
            end
            (row+1) ÷ 2 + col_max - start_col == len2 && (recalc_right = true)
        end
        if row < band && row < len1
            even && (col_min -= 1)
            i_max += 1
        elseif i_max < len1 - 1
            if band % 2 == 0
                even ? (j_min += 1) : (i_max += 1)
            elseif even
                col_min -= 1; i_max += 1
            else
                col_min += 1; j_min += 1
            end
        else
            even || (col_min += 1)
            j_min += 1
        end
        if row < right
            even || (col_max += 1)
        elseif (row+1) ÷ 2 + col_max - start_col < len2
            if (band+len2-len1) % 2 == 0
                even ? (col_max -= 1) : (col_max += 1)
            end
        else
            even && (col_max -= 1)
        end
        row += 1; even = !even
    end
    compact && return compact_traceback(p, s1, s2, len1, len2, ncol, start_col, swap)
    al0 = empty!(scratch.al0); al1 = empty!(scratch.al1)
    i = len1; j = len2
    @inbounds while i > 0 || j > 0
        offset = 2*start_col + j - i
        offset >= 0 || error("N-W Align out of range.")
        move = p[at(i+j, offset ÷ 2)]
        if move == 1
            i -= 1; j -= 1; push!(al0, s1[i+1]); push!(al1, s2[j+1])
        elseif move == 2
            j -= 1; push!(al0, 0x00); push!(al1, s2[j+1])
        elseif move == 3
            i -= 1; push!(al0, s1[i+1]); push!(al1, 0x00)
        else
            error("N-W Align out of range.")
        end
    end
    swap && ((al0, al1) = (al1, al0))
    PairAlignment(reverse!(al0), reverse!(al1))
end

"""
Traceback of `nwalign_vectorized` that records only the substitutions of the
query (the second sequence before any swap) against the reference, with the
query positions and transitions of `CompactSub(al2subs-alignment)`. In a
batch (`nwalign_vectorized_batch`) the cells hold `stride` lanes and the
alignment is that of lane `lane`.
"""
function compact_traceback(p, s1, s2, len1, len2, ncol, start_col, swap, stride::Int=1, lane::Int=1)
    pos = UInt16[]; trans = UInt8[]
    i = len1; j = len2
    @inbounds while i > 0 || j > 0
        offset = 2*start_col + j - i
        offset >= 0 || error("N-W Align out of range.")
        move = p[((i+j)*ncol + offset ÷ 2)*stride + lane]
        if move == 1
            i -= 1; j -= 1
            a = s1[i+1]; b = s2[j+1]
            if a != b  # reference base → query base, at the query position
                ref, query, at_query = swap ? (b, a, i + 1) : (a, b, j + 1)
                push!(pos, at_query); push!(trans, 4*(ref-1) + query)
            end
        elseif move == 2
            j -= 1
        elseif move == 3
            i -= 1
        else
            error("N-W Align out of range.")
        end
    end
    CompactSub(reverse!(pos), reverse!(trans))
end

"Pairs aligned together by `nwalign_vectorized_batch`: 16 Int16 lanes fill an AVX2 register."
const BATCH_LANES = 16

"Reusable buffers of `nwalign_vectorized_batch`; each cell holds `BATCH_LANES` lanes."
struct BatchScratch
    d::Vector{Int16}
    p::Vector{UInt8}
    r1::Vector{UInt8}   # first sequences reversed, by position then lane
    s2::Vector{UInt8}   # second sequences, by position then lane
end
BatchScratch() = BatchScratch(Int16[], UInt8[], UInt8[], UInt8[])

"Whether `nwalign_vectorized` scores the pair in Int16 (the only type of the batched aligner)."
function int16_scores(len0::Int, len1::Int, match, mismatch, gap, end_gap)
    shorter = min(len0, len1); total = len0 + len1
    # In-band cells lie between the diagonal path from a free start and the
    # best all-match path; global end gaps add at most end_gap per base.
    bound = max(abs(match), abs(mismatch)) * shorter + (end_gap < 0 ? abs(end_gap) * total : 0) +
            4 * (abs(match) + abs(mismatch) + abs(gap))
    bound <= 32000
end

"""
`nwalign_vectorized(reference, queries[l], ...; compact=Val(true))` for up to
`BATCH_LANES` queries of one length, aligned together: the band geometry
depends only on the two lengths, so every statement of the single-pair
aligner runs on all lanes at once, one pair per lane, with the same integer
operations, tie-breaking and traceback. Requires Int16 scores
(`int16_scores`). Returns the substitutions of each query.
"""
function nwalign_vectorized_batch(reference::Vector{UInt8}, queries::AbstractVector{Vector{UInt8}},
                                  match::Int16, mismatch::Int16, gap::Int16, end_gap::Int16,
                                  band::Int, scratch::BatchScratch)
    L = BATCH_LANES; T = Int16
    m = length(queries)
    1 <= m <= L || throw(ArgumentError("1 to $L queries per batch"))
    lenq = length(queries[1])
    all(q -> length(q) == lenq, queries) || throw(ArgumentError("Queries of one batch must have one length"))
    # As the single-pair aligner, the shorter sequence is the first one.
    swap = length(reference) > lenq
    len1, len2 = swap ? (lenq, length(reference)) : (length(reference), lenq)
    first_seq(l) = swap ? queries[l] : reference
    second_seq(l) = swap ? reference : queries[l]
    band < 0 && (band = len2)
    start_col = 1 + (1 + min(band, len1)) ÷ 2
    ncol = 2 + start_col + min(len2-len1+band, len2) ÷ 2
    nrow = len1 + len2 + 1
    fill_val = (Int(typemin(T)) - min(min(Int(mismatch), Int(gap)), min(Int(match), 0))) % T
    d = resize!(scratch.d, ncol*nrow*L)
    p = resize!(scratch.p, ncol*nrow*L)
    r1 = resize!(scratch.r1, len1*L); s2 = resize!(scratch.s2, len2*L)
    @inbounds for l in 1:L
        q = l <= m ? l : 1  # unused lanes repeat the first pair
        a = first_seq(q); b = second_seq(q)
        for i in 1:len1
            r1[(i-1)*L + l] = a[len1-i+1]
        end
        for j in 1:len2
            s2[(j-1)*L + l] = b[j]
        end
    end
    # Cell of (row, col), counted from 0 as in upstream; lane l is at cell*L + l.
    at(row, col) = row*ncol + col
    setcell!(buffer, cell, v) = (@inbounds for l in 1:L; buffer[cell*L + l] = v; end)
    for row in 0:nrow-1
        setcell!(d, at(row,0), fill_val); setcell!(d, at(row,1), fill_val)
        setcell!(d, at(row,ncol-2), fill_val); setcell!(d, at(row,ncol-1), fill_val)
    end
    setcell!(d, at(0,start_col), zero(T))
    row = 1; col = start_col-1; d_free = end_gap
    while row < 1 + min(band, len1)
        setcell!(d, at(row,col), d_free); setcell!(p, at(row,col), 0x03)
        row % 2 == 0 && (col -= 1)
        row += 1; d_free += end_gap
    end
    row = 1; col = start_col; d_free = end_gap
    while row < 1 + min(band+len2-len1, len2)
        setcell!(d, at(row,col), d_free); setcell!(p, at(row,col), 0x02)
        row % 2 == 1 && (col += 1)
        row += 1; d_free += end_gap
    end
    row = 2; col_min = start_col; col_max = start_col
    i_max = 0; j_min = 0; even = true
    recalc_left = false; recalc_right = false
    top = min(band, len1); right = min(band+len2-len1, len2)
    @inbounds while row <= len1 + len2
        width = col_max - col_min + 1
        previous = at(row-2, col_min)
        rbase = len1 - i_max; sbase = j_min + 1
        left_base = at(row-1, col_min - even)
        up_base = at(row-1, col_min + 1 - even)
        out = at(row, col_min)
        for k in 0:width-1
            pc = (previous+k)*L; lc = (left_base+k)*L; uc = (up_base+k)*L; oc = (out+k)*L
            rc = (rbase+k-1)*L; sc = (sbase+k-1)*L
            if swap  # Precedence left > up > diag
                @simd ivdep for l in 1:L
                    diag = d[pc+l] + ifelse(r1[rc+l] == s2[sc+l], match, mismatch)
                    left = d[lc+l] + gap; up = d[uc+l] + gap
                    first = left >= up
                    entry = ifelse(first, left, up); pentry = ifelse(first, 0x02, 0x03)
                    keep = entry >= diag
                    d[oc+l] = ifelse(keep, entry, diag); p[oc+l] = ifelse(keep, pentry, 0x01)
                end
            else     # Precedence up > left > diag
                @simd ivdep for l in 1:L
                    diag = d[pc+l] + ifelse(r1[rc+l] == s2[sc+l], match, mismatch)
                    left = d[lc+l] + gap; up = d[uc+l] + gap
                    first = up >= left
                    entry = ifelse(first, up, left); pentry = ifelse(first, 0x03, 0x02)
                    keep = entry >= diag
                    d[oc+l] = ifelse(keep, entry, diag); p[oc+l] = ifelse(keep, pentry, 0x01)
                end
            end
        end
        if row == top
            col_min -= 1; i_max += 1; j_min -= 1
        end
        row == right && (col_max += 1)
        if end_gap > gap
            if recalc_left
                cell = at(row,col_min)*L
                for l in 1:L
                    free = d[left_base*L + l] + end_gap
                    if free > d[cell+l]
                        d[cell+l] = free; p[cell+l] = 0x02
                    elseif !swap && free == d[cell+l] && p[cell+l] == 0x01
                        p[cell+l] = 0x02
                    elseif swap && free == d[cell+l] && p[cell+l] != 0x02
                        p[cell+l] = 0x02
                    end
                end
            end
            i_max == len1 - 1 && (recalc_left = true)
            if recalc_right
                cell = at(row,col_max)*L; from = (up_base + col_max - col_min)*L
                for l in 1:L
                    free = d[from + l] + end_gap
                    if free > d[cell+l]
                        d[cell+l] = free; p[cell+l] = 0x03
                    elseif !swap && free == d[cell+l] && p[cell+l] != 0x03
                        p[cell+l] = 0x03
                    elseif swap && free == d[cell+l] && p[cell+l] == 0x01
                        p[cell+l] = 0x03
                    end
                end
            end
            (row+1) ÷ 2 + col_max - start_col == len2 && (recalc_right = true)
        end
        if row < band && row < len1
            even && (col_min -= 1)
            i_max += 1
        elseif i_max < len1 - 1
            if band % 2 == 0
                even ? (j_min += 1) : (i_max += 1)
            elseif even
                col_min -= 1; i_max += 1
            else
                col_min += 1; j_min += 1
            end
        else
            even || (col_min += 1)
            j_min += 1
        end
        if row < right
            even || (col_max += 1)
        elseif (row+1) ÷ 2 + col_max - start_col < len2
            if (band+len2-len1) % 2 == 0
                even ? (col_max -= 1) : (col_max += 1)
            end
        else
            even && (col_max -= 1)
        end
        row += 1; even = !even
    end
    [compact_traceback(p, first_seq(l), second_seq(l), len1, len2, ncol, start_col, swap, L, l) for l in 1:m]
end

# ---------------------------------------------------------------------------
# K-mers (kmers.cpp). Counts are dense vectors of 4^5 bytes, as upstream's
# `kmer8`; the rare counts above 255 are kept exactly in a short list, so the
# shared count needs no 16-bit fallback. `kord` keeps the k-mers in order.

function kmer_words(seq::Vector{UInt8}, k::Int=KMER_SIZE)
    n = length(seq) - k + 1
    words = Vector{UInt16}(undef, max(n, 0))
    @inbounds for i in 1:n
        w = 0
        for j in i:i+k-1
            w = 4w + seq[j] - 1
        end
        words[i] = w % UInt16
    end
    words
end

const N_KMERS = 4^KMER_SIZE

"Write k-mer counts saturated at 255 into `dense`; return the exact counts above 255."
function kmer_counts!(dense::AbstractVector{UInt8}, words::Vector{UInt16})
    extra = Dict{UInt16,Int}()
    @inbounds for w in words
        if dense[w+1] < 0xff
            dense[w+1] += 0x01
        else
            extra[w] = get(extra, w, 0) + 1
        end
    end
    sort!([w => 255 + c for (w, c) in extra]; by=first)
end

# Sum over k-mers of min(a, b) in wrap-around arithmetic of type T: exact
# whenever the true sum is below 2^(bits of T). Callers pass a bound on it
# (the k-mers of the shorter sequence), so that the narrowest type is used:
# with bytes the scan runs on 32 lanes, about 1.5 times as fast as 16 bits.
# Fixed trip count: with a range computed from the length LLVM did not vectorize.
function dense_min_sum(a::AbstractVector{UInt8}, b::AbstractVector{UInt8}, bound::Integer=typemax(Int))
    length(a) == length(b) == N_KMERS || throw(DimensionMismatch("k-mer count vectors"))
    bound <= typemax(UInt8) ? wrapped_min_sum(a, b, UInt8) :
    bound <= typemax(UInt16) ? wrapped_min_sum(a, b, UInt16) : wrapped_min_sum(a, b, UInt32)
end

function wrapped_min_sum(a::AbstractVector{UInt8}, b::AbstractVector{UInt8}, ::Type{T}) where {T<:Unsigned}
    acc = zero(T)
    @inbounds @simd for i in 1:N_KMERS
        acc += T(min(a[i], b[i]))
    end
    Int(acc)
end

function true_count(dense::AbstractVector{UInt8}, overflow, k::Integer)
    c = dense[k+1]
    c < 0xff && return Int(c)
    for (word, count) in overflow
        word == k && return count
    end
    255
end

"Sorted multiset intersection; reference for the dense shared count."
function kmer_dot(a::Vector{UInt16}, b::Vector{UInt16})
    i = j = 1; common = 0
    @inbounds while i <= length(a) && j <= length(b)
        if a[i] == b[j]
            common += 1; i += 1; j += 1
        elseif a[i] < b[j]
            i += 1
        else
            j += 1
        end
    end
    common
end

"""
Ordered k-mer matches over the shorter sequence (upstream `kord_dist_SSEi`),
from the sequences: the k-mers at a position are equal exactly when the last
`k` bases ending there are all equal.
"""
function kord_dot(a::Vector{UInt8}, b::Vector{UInt8}, k::Int=KMER_SIZE)
    run = 0; common = 0
    @inbounds for i in 1:min(length(a), length(b))
        run = a[i] == b[i] ? run + 1 : 0
        common += run >= k
    end
    common
end

"Ordered k-mer matches of two k-mer vectors (reference for `kord_dot` on sequences)."
function kord_dot(a::Vector{UInt16}, b::Vector{UInt16})
    common = 0
    @inbounds for i in 1:min(length(a), length(b))
        common += a[i] == b[i]
    end
    common
end

# ---------------------------------------------------------------------------
# Substitutions (al2subs)

"Substitutions of a query against a reference; `map` is reference → query position (0 = gap)."
struct Sub
    map::Vector{UInt16}
    pos::Vector{UInt16}  # reference positions
    nt0::Vector{UInt8}
    nt1::Vector{UInt8}
end
nsubs(s::Sub) = length(s.pos)

function al2subs(al::PairAlignment)
    map = sizehint!(UInt16[], length(al.al0)); pos = UInt16[]; nt0 = UInt8[]; nt1 = UInt8[]
    i0 = 0; i1 = 0
    @inbounds for k in eachindex(al.al0)
        a = al.al0[k]; b = al.al1[k]
        a != 0 && (i0 += 1)
        b != 0 && (i1 += 1)
        a != 0 && push!(map, b != 0 ? i1 : 0)
        if a != 0 && b != 0 && a != b
            push!(pos, i0); push!(nt0, a); push!(nt1, b)
        end
    end
    Sub(map, pos, nt0, nt1)
end

"Compact substitutions for lambda: query positions and 16-row transition indices."
struct CompactSub
    pos::Vector{UInt16}
    trans::Vector{UInt8}
end
CompactSub(s::Sub) = CompactSub(UInt16[s.map[p] for p in s.pos],
                                UInt8[4(s.nt0[k]-1) + s.nt1[k] for k in eachindex(s.pos)])

function CompactSub(al::PairAlignment)
    n = 0
    @inbounds for k in eachindex(al.al0)
        a = al.al0[k]; b = al.al1[k]
        n += a != 0 && b != 0 && a != b
    end
    pos = Vector{UInt16}(undef, n); trans = Vector{UInt8}(undef, n)
    i1 = 0; s = 0
    @inbounds for k in eachindex(al.al0)
        a = al.al0[k]; b = al.al1[k]
        b != 0 && (i1 += 1)
        if a != 0 && b != 0 && a != b
            s += 1; pos[s] = i1; trans[s] = 4(a-1) + b
        end
    end
    CompactSub(pos, trans)
end

"`CompactSub(nwalign_gapless(s0, s1))` without the alignment: paired positions that differ."
function gapless_compact(s0::Vector{UInt8}, s1::Vector{UInt8})
    n = min(length(s0), length(s1))
    count = 0; zero_code = false
    @inbounds for k in 1:n
        count += s0[k] != s1[k]
        zero_code |= (s0[k] == 0x00) | (s1[k] == 0x00)
    end
    zero_code && return CompactSub(nwalign_gapless(s0, s1))  # the gap code: as the alignment
    pos = Vector{UInt16}(undef, count); trans = Vector{UInt8}(undef, count)
    s = 0
    @inbounds for k in 1:n
        if s0[k] != s1[k]
            s += 1; pos[s] = k; trans[s] = 4(s0[k]-1) + s1[k]
        end
    end
    CompactSub(pos, trans)
end

struct AlignOptions
    match::Int
    mismatch::Int
    gap::Int
    homo_gap::Int
    band::Int
    use_kmers::Bool
    kdist_cutoff::Float64
    vectorized::Bool
    gapless::Bool
end

"Column of the shared k-mer count matrix (contiguous, so the scans vectorize)."
const KmerColumn = SubArray{UInt8,1,Matrix{UInt8},Tuple{Base.Slice{Base.OneTo{Int}},Int},true}

"Unique sequence prepared for comparisons."
struct RawSeq
    seq::Vector{UInt8}
    qual::Vector{UInt8}
    kmer::KmerColumn                    # dense counts, saturated at 255
    overflow::Vector{Pair{UInt16,Int}}  # exact counts above 255
end

"""
Uniques prepared for comparisons. Their k-mer counts are the columns of one
4^5 × n matrix: scanning all uniques against a centre then streams through
contiguous memory, about twice as fast as separate vectors.
"""
function raw_seqs(seqs::Vector{Vector{UInt8}}, quals::Vector{Vector{UInt8}}, use_kmers::Bool;
                  threaded::Bool=true)
    n = length(seqs)
    counts = zeros(UInt8, use_kmers ? N_KMERS : 0, n)
    raws = Vector{RawSeq}(undef, n)
    build(i) = begin
        column = view(counts, :, i)
        overflow = use_kmers ? kmer_counts!(column, kmer_words(seqs[i])) : Pair{UInt16,Int}[]
        raws[i] = RawSeq(seqs[i], quals[i], column, overflow)
    end
    if threaded && Threads.nthreads() > 1 && n >= 256
        Threads.@threads for i in 1:n
            build(i)
        end
    else
        foreach(build, 1:n)
    end
    raws
end
RawSeq(seq::Vector{UInt8}, qual::Vector{UInt8}, use_kmers::Bool) = only(raw_seqs([seq], [qual], use_kmers))

"Shared k-mer count of two uniques (sum of minimum multiplicities)."
function kmer_dot(a::RawSeq, b::RawSeq)
    # Each byte minimum is at most the true one, so their sum is bounded by
    # the k-mers of the shorter sequence.
    total = dense_min_sum(a.kmer, b.kmer, min(length(a.seq), length(b.seq)) - KMER_SIZE + 1)
    (isempty(a.overflow) && isempty(b.overflow)) && return total
    # Saturated entries: replace the byte minimum by the exact one.
    for (k, _) in a.overflow
        total += min(true_count(a.kmer, a.overflow, k), true_count(b.kmer, b.overflow, k)) -
                 Int(min(a.kmer[k+1], b.kmer[k+1]))
    end
    for (k, _) in b.overflow
        any(p -> p.first == k, a.overflow) && continue
        total += min(true_count(a.kmer, a.overflow, k), true_count(b.kmer, b.overflow, k)) -
                 Int(min(a.kmer[k+1], b.kmer[k+1]))
    end
    total
end

"Outcomes of the first steps of upstream `raw_align`."
@enum PairRoute::UInt8 SCREENED GAPLESS ALIGN

"The k-mer screen and the gapless shortcut of upstream `raw_align`."
function pair_route(r0::RawSeq, r1::RawSeq, o::AlignOptions, use_kmers::Bool, kdist_cutoff::Float64)
    kdist = 0.0; gapless = false
    if use_kmers
        denominator = min(length(r0.seq), length(r1.seq)) - KMER_SIZE + 1.0
        dot = kmer_dot(r0, r1)
        kdist = 1.0 - dot/denominator
        # The ordered count only matters for pairs that pass the screen.
        o.gapless && kdist <= kdist_cutoff && (gapless = kord_dot(r0.seq, r1.seq) == dot)
    end
    use_kmers && kdist > kdist_cutoff ? SCREENED : o.band == 0 || gapless ? GAPLESS : ALIGN
end

"Upstream `raw_align`: k-mer screen, gapless shortcut, then the chosen aligner."
function raw_align(r0::RawSeq, r1::RawSeq, o::AlignOptions, use_kmers::Bool, kdist_cutoff::Float64,
                   scratch::AlignScratch=AlignScratch(); compact::Bool=false)
    route_align(r0, r1, o, pair_route(r0, r1, o, use_kmers, kdist_cutoff), scratch; compact)
end

"The alignment of upstream `raw_align` after the screen; `nothing` if screened out."
function route_align(r0::RawSeq, r1::RawSeq, o::AlignOptions, route::PairRoute,
                     scratch::AlignScratch=AlignScratch(); compact::Bool=false)
    if route == SCREENED
        nothing
    elseif route == GAPLESS
        nwalign_gapless(r0.seq, r1.seq)
    elseif o.vectorized
        compact ? nwalign_vectorized(r0.seq, r1.seq, o.match, o.mismatch, o.gap, 0, o.band; scratch,
                                     compact=Val(true)) :
                  nwalign_vectorized(r0.seq, r1.seq, o.match, o.mismatch, o.gap, 0, o.band; scratch)
    else
        nwalign_endsfree(r0.seq, r1.seq, o.match, o.mismatch, o.gap, o.band;
                         homo_gap=o.homo_gap != o.gap && o.homo_gap <= 0 ? o.homo_gap : o.gap)
    end
end

function sub_new(r0::RawSeq, r1::RawSeq, o::AlignOptions, use_kmers::Bool, kdist_cutoff::Float64,
                 scratch::AlignScratch=AlignScratch())
    al = raw_align(r0, r1, o, use_kmers, kdist_cutoff, scratch)
    al === nothing ? nothing : al2subs(al)
end

function compact_sub_new(r0::RawSeq, r1::RawSeq, o::AlignOptions, use_kmers::Bool,
                         kdist_cutoff::Float64, scratch::AlignScratch)
    al = raw_align(r0, r1, o, use_kmers, kdist_cutoff, scratch; compact=true)
    al === nothing ? nothing : al isa CompactSub ? al : CompactSub(al)
end

"Index ranges processed by one task each, in increasing order."
work_chunks(n::Int, threaded::Bool) = threaded && Threads.nthreads() > 1 && n >= 64 ?
    collect(Iterators.partition(1:n, cld(n, 4*Threads.nthreads()))) : [1:n]

"Run `f(scratch, i)` for `i in 1:n`, in chunks with one scratch per chunk."
function foreach_scratch(f, n::Int, threaded::Bool)
    if threaded && Threads.nthreads() > 1 && n >= 64
        chunks = collect(Iterators.partition(1:n, cld(n, 4*Threads.nthreads())))
        Threads.@threads for chunk in chunks
            local scratch = AlignScratch()
            for i in chunk
                f(scratch, i)
            end
        end
    else
        local serial = AlignScratch()
        for i in 1:n
            f(serial, i)
        end
    end
end

# ---------------------------------------------------------------------------
# Lambda and abundance p-values (pval.cpp)

"Probability that the center produces the raw: product over raw positions, in order."
compute_lambda(raw::RawSeq, sub::CompactSub, err::Matrix{Float64}) =
    compute_lambda(raw, sub.pos, sub.trans, err)

function compute_lambda(raw::RawSeq, pos::AbstractVector{UInt16}, trans::AbstractVector{UInt8},
                        err::Matrix{Float64})
    lambda = 1.0; s = 1; ns = length(pos)
    @inbounds for p in eachindex(raw.seq)
        if s <= ns && pos[s] == p
            t = Int(trans[s]); s += 1
        else
            t = 5*(raw.seq[p]-1) + 1
        end
        lambda *= err[t, raw.qual[p]+1]
    end
    0 <= lambda <= 1 || error("Bad lambda.")
    lambda
end

"Upstream `calc_pA`: P(X ≥ reads), conditional on presence unless `prior`."
function calc_pA(reads::Integer, expected::Float64, prior::Bool)
    pval = ccdf(Poisson(expected), reads - 1)
    # As R's pgamma, results close to underflow are recomputed in log space,
    # keeping subnormal values that order the most significant sequences.
    pval < floatmin(Float64)/eps(Float64) && (pval = exp(logccdf(Poisson(expected), reads - 1)))
    if !prior
        norm = 1.0 - exp(-expected)
        norm < TAIL_APPROX_CUTOFF && (norm = expected - 0.5*expected*expected)
        pval = pval/norm
    end
    pval
end

# ---------------------------------------------------------------------------
# Partition (containers.cpp, cluster.cpp)

struct Comparison
    i::Int32        # cluster
    index::Int32    # raw
    lambda::Float64
    hamming::Int32  # typemax for a screened (NULL) comparison
end
const NULL_HAMMING = typemax(Int32)
const NO_COMPARISON = Comparison(0, 0, 0.0, 0)

mutable struct Cluster
    center::Int
    raws::Vector{Int}
    reads::Int
    update_e::Bool
    check_locks::Bool
    birth_from::Int
    birth_pval::Float64
    birth_fold::Float64
    birth_e::Float64
    birth_comp::Comparison
    comps::Vector{Comparison}
end
Cluster() = Cluster(0, Int[], 0, true, true, 0, 0.0, 1.0, 0.0, NO_COMPARISON, Comparison[])

"""
Substitutions of the uniques compared with one centre, with indices in
increasing order. `aligned[k]` is false for a unique screened out by k-mers.
The substitutions of the aligned uniques are stored back to back, without
one object per pair: those of the `q`-th aligned unique are
`pos[start[q]:start[q+1]-1]` and `trans[...]` (query positions and 16-row
transition indices, as `CompactSub`).
"""
struct CenterComparisons
    index::Vector{Int32}
    aligned::BitVector
    start::Vector{UInt32}  # number of aligned uniques + 1
    pos::Vector{UInt16}
    trans::Vector{UInt8}
end
Base.length(c::CenterComparisons) = length(c.index)

"""
Final alignment of a unique with its centre: number of substitutions and the
centre → unique position map (0 = gap), `nothing` when it is the identity
(no indels, the usual case), to keep one small object per unique.
"""
struct FinalAlignment
    center::Int32
    nsubs::Int32
    map::Union{Nothing,Vector{UInt16}}
end
function FinalAlignment(center::Integer, sub::Sub)
    identity = all(k -> @inbounds(sub.map[k]) == k, eachindex(sub.map))
    FinalAlignment(Int32(center), Int32(nsubs(sub)), identity ? nothing : sub.map)
end
"Position of the unique aligned with centre position `pos0` (0 for a gap)."
@inline mapped(f::FinalAlignment, pos0::Int) = f.map === nothing ? pos0 : Int(@inbounds f.map[pos0])

"Mean qualities of unique `i` rounded half away from zero, as upstream `raw_new`."
rounded_qualities(q::MeanQualities, i::Int) = q.counts[i] == 1 ? UInt8.(q.sums[i]) :
    UInt8[round(Int, s / q.counts[i], RoundNearestTiesAway) for s in q.sums[i]]
rounded_qualities(q::AbstractVector, i::Int) = UInt8[round(Int, x, RoundNearestTiesAway) for x in q[i]]

"Highest mean quality of a dereplicated sample."
max_quality(q::MeanQualities) =
    maximum((maximum(q.sums[i]; init=0) / q.counts[i] for i in eachindex(q.sums)); init=0.0)
max_quality(q::AbstractVector) = maximum(x -> maximum(x; init=0.0), q; init=0.0)

"Caller-owned sequence data and alignment caches, reusable across error-learning rounds."
mutable struct InferenceCache
    raws::Vector{RawSeq}
    order::Vector{Int}                       # processing index → Derep index
    options::Union{Nothing,AlignOptions}
    cache_alignments::Bool
    compare::Vector{Union{Nothing,CenterComparisons}}  # by centre
    final::Vector{Union{Nothing,FinalAlignment}}       # by unique
end

function InferenceCache(d::Derep; useKmers=true, cacheAlignments=true, threaded=true, kwargs...)
    n = length(d.sequences)
    # Process uniques by decreasing abundance, ties in input order (derepFastq).
    order = sortperm(1:n; by=i -> (-d.counts[i], i))
    raws = raw_seqs([encode_dna(d.sequences[i]) for i in order],
                    [rounded_qualities(d.qualities, i) for i in order],
                    useKmers; threaded)
    InferenceCache(raws, order, nothing, cacheAlignments,
                   Vector{Union{Nothing,CenterComparisons}}(nothing, n),
                   Vector{Union{Nothing,FinalAlignment}}(nothing, n))
end

function check_cache!(cache::InferenceCache, d::Derep, o::AlignOptions, cache_alignments::Bool)
    length(cache.raws) == length(d.sequences) && cache.cache_alignments == cache_alignments &&
        (!o.use_kmers || all(r -> length(r.kmer) == N_KMERS, cache.raws)) ||
        throw(ArgumentError("Invalid inference cache"))
    if cache.options === nothing
        cache.options = o
    elseif cache.options != o
        # Alignments depend on the options: start again rather than mix them.
        fill!(cache.compare, nothing); fill!(cache.final, nothing); cache.options = o
    end
    cache
end

"""
Outcome of comparing the uniques of a chunk with a centre, slot by slot
(lambda, hamming distance, whether newly computed, substitutions). The
pairs that need the vectorized aligner wait in `pending` (slots, one query
length) and are aligned `BATCH_LANES` at a time.
"""
struct ChunkComparisons
    lambda::Vector{Float64}
    hamming::Vector{Int32}
    fresh::Vector{Bool}
    sub::Vector{Union{Nothing,CompactSub}}
    pending::Vector{Int}
    scratch::AlignScratch
    batch::BatchScratch
end
ChunkComparisons(n::Int) = ChunkComparisons(zeros(n), fill(NULL_HAMMING, n), fill(false, n),
                                            Vector{Union{Nothing,CompactSub}}(nothing, n), Int[],
                                            AlignScratch(), BatchScratch())

"Empty the slots for a chunk of `n` uniques (buffers kept)."
function reset_slots!(r::ChunkComparisons, n::Int)
    fill!(resize!(r.lambda, n), 0.0); fill!(resize!(r.hamming, n), NULL_HAMMING)
    fill!(resize!(r.fresh, n), false); fill!(resize!(r.sub, n), nothing)
    empty!(r.pending)
    r
end

mutable struct Partition
    raws::Vector{RawSeq}
    reads::Vector{Int}
    prior::Vector{Bool}
    p::Vector{Float64}
    E_minmax::Vector{Float64}
    comp::Vector{Comparison}
    lock::Vector{Bool}
    correct::Vector{Bool}
    clusters::Vector{Cluster}
    total::Int
    nalign::Int
    omegaA::Float64
    omegaP::Float64
    # Scratch of `shuffle!` and `compare!` (one per chunk), reused across calls.
    compmax::Vector{Comparison}
    emax::Vector{Float64}
    chunk_buffers::Vector{ChunkComparisons}
    comp_cuts::Vector{Vector{Int32}}       # see `comparison_cuts!`
    cut_ranges::Vector{UnitRange{Int}}
end

function add_raw!(c::Cluster, b::Partition, r::Int)
    push!(c.raws, r); c.reads += b.reads[r]; c.update_e = true
    c
end

function pop_raw!(c::Cluster, b::Partition, k::Int)
    r = c.raws[k]
    c.raws[k] = c.raws[end]; pop!(c.raws)
    c.reads -= b.reads[r]; c.update_e = true
    r
end

function assign_center!(c::Cluster, b::Partition)
    c.center = 0; max_reads = 0
    for r in c.raws
        b.lock[r] = false
        if b.reads[r] > max_reads
            c.center = r; max_reads = b.reads[r]
        end
    end
    c.check_locks = true
    c
end

function Partition(raws, reads, prior, omegaA, omegaP)
    n = length(raws)
    b = Partition(raws, reads, prior, zeros(n), fill(-999.0, n), fill(NO_COMPARISON, n),
                  falses(n), trues(n), Cluster[], sum(reads), 0, omegaA, omegaP,
                  Vector{Comparison}(undef, n), Vector{Float64}(undef, n), ChunkComparisons[],
                  Vector{Int32}[], UnitRange{Int}[])
    c = Cluster()
    c.birth_e = b.total
    for r in 1:n
        add_raw!(c, b, r)
    end
    push!(b.clusters, c)
    assign_center!(c, b)
    b
end

struct DadaOptions
    align::AlignOptions
    err::Matrix{Float64}
    greedy::Bool
    detect_singletons::Bool
    min_fold::Float64
    min_hamming::Int
    min_abund::Int
    threaded::Bool
end

function set_comparison!(r::ChunkComparisons, q::Int, raw::RawSeq, sub::Union{Nothing,CompactSub},
                         err::Matrix{Float64})
    r.fresh[q] = true; r.sub[q] = sub
    if sub !== nothing
        r.lambda[q] = compute_lambda(raw, sub, err); r.hamming[q] = Int32(length(sub.pos))
    end
    r
end

"Align the pending pairs of `chunk` with the centre together."
function flush_pending!(r::ChunkComparisons, b::Partition, o::DadaOptions, center::Int, chunk)
    isempty(r.pending) && return r
    queries = [b.raws[chunk[q]].seq for q in r.pending]
    a = o.align
    subs = nwalign_vectorized_batch(b.raws[center].seq, queries, Int16(a.match), Int16(a.mismatch),
                                    Int16(a.gap), Int16(0), a.band, r.batch)
    for (q, sub) in zip(r.pending, subs)
        set_comparison!(r, q, b.raws[chunk[q]], sub, o.err)
    end
    empty!(r.pending)
    r
end

"""
Upstream comparison of unique `chunk[q]` with the centre, without cache:
greedy skip, k-mer screen, gapless shortcut, alignment. Pairs for the
vectorized aligner are batched with others of the same query length (same
integer operations per pair, hence the same alignment as one at a time).
"""
function compare_fresh!(r::ChunkComparisons, b::Partition, o::DadaOptions, center::Int, chunk,
                        q::Int, cutoff::Float64)
    index = chunk[q]
    o.greedy && (b.reads[index] > b.reads[center] || b.lock[index]) && return r
    r0 = b.raws[center]; r1 = b.raws[index]; a = o.align
    route = pair_route(r0, r1, a, a.use_kmers, cutoff)
    if route == ALIGN && a.vectorized &&
       int16_scores(length(r0.seq), length(r1.seq), a.match, a.mismatch, a.gap, 0)
        if !isempty(r.pending) && length(b.raws[chunk[r.pending[1]]].seq) != length(r1.seq)
            flush_pending!(r, b, o, center, chunk)
        end
        push!(r.pending, q)
        length(r.pending) == BATCH_LANES && flush_pending!(r, b, o, center, chunk)
        return r
    end
    sub = route == GAPLESS ? gapless_compact(r0.seq, r1.seq) :
          (al = route_align(r0, r1, a, route, r.scratch; compact=true);
           al === nothing ? nothing : al isa CompactSub ? al : CompactSub(al))
    set_comparison!(r, q, r1, sub, o.err)
end

"""
Per-task output of `compare!`: stored comparisons and the newly computed
substitutions, in the flat form of `CenterComparisons` (`nsub` per aligned one).
"""
struct CompareChunk
    comps::Vector{Comparison}
    index::Vector{Int32}
    aligned::Vector{Bool}
    nsub::Vector{Int32}
    pos::Vector{UInt16}
    trans::Vector{UInt8}
end
CompareChunk() = CompareChunk(Comparison[], Int32[], Bool[], Int32[], UInt16[], UInt8[])

function record_fresh!(r::CompareChunk, index::Int, sub::Union{Nothing,CompactSub})
    push!(r.index, Int32(index))
    push!(r.aligned, sub !== nothing)
    if sub !== nothing
        push!(r.nsub, Int32(length(sub.pos)))
        append!(r.pos, sub.pos); append!(r.trans, sub.trans)
    end
    r
end

"""
Comparisons with a centre after a `compare!` pass: the cached ones and the
fresh ones of the tasks (indices disjoint, each list in increasing order),
merged in index order with a single copy. `nothing` (no cache for this
centre: comparisons are recomputed) if the substitutions exceed 32-bit offsets.
"""
function store_comparisons(cached::Union{Nothing,CenterComparisons}, out::Vector{CompareChunk})
    nfresh = sum(r -> length(r.index), out; init=0)
    nfresh == 0 && return cached
    n0 = cached === nothing ? 0 : length(cached.index)
    na = (cached === nothing ? 0 : length(cached.start) - 1) + sum(r -> length(r.nsub), out; init=0)
    ns = (cached === nothing ? 0 : length(cached.pos)) + sum(r -> length(r.pos), out; init=0)
    ns < typemax(UInt32) || return nothing
    n = n0 + nfresh
    index = Vector{Int32}(undef, n); aligned = falses(n)
    start = Vector{UInt32}(undef, na + 1)
    pos = Vector{UInt16}(undef, ns); trans = Vector{UInt8}(undef, ns)
    a = 0; s = 0                  # aligned entries and substitutions written
    j = 1; aj = 0                 # cached cursor and aligned entries passed
    c = 1; i = 1; ai = 0; si = 0  # fresh cursor: task, entry, aligned entries, substitutions
    @inbounds for k in 1:n
        while c <= length(out) && i > length(out[c].index)
            c += 1; i = 1; ai = 0; si = 0
        end
        if c > length(out) || (j <= n0 && cached.index[j] < out[c].index[i])
            index[k] = cached.index[j]
            if cached.aligned[j]
                aj += 1
                from = Int(cached.start[aj]); len = Int(cached.start[aj+1]) - from
                a += 1; start[a] = s + 1; aligned[k] = true
                copyto!(pos, s + 1, cached.pos, from, len)
                copyto!(trans, s + 1, cached.trans, from, len)
                s += len
            end
            j += 1
        else
            r = out[c]
            index[k] = r.index[i]
            if r.aligned[i]
                ai += 1; len = Int(r.nsub[ai])
                a += 1; start[a] = s + 1; aligned[k] = true
                copyto!(pos, s + 1, r.pos, si + 1, len)
                copyto!(trans, s + 1, r.trans, si + 1, len)
                s += len; si += len
            end
            i += 1
        end
    end
    start[na+1] = s + 1
    CenterComparisons(index, aligned, start, pos, trans)
end

"""
Upstream `b_compare_parallel`: compare every raw with the center of cluster `i`.
Each task also applies upstream's storing rule to its own indices
(`E_minmax` and `comp` of an index are only touched by that index), and the
stored comparisons are concatenated in chunk order, that is by index as in R.
"""
function compare!(b::Partition, i::Int, cache::InferenceCache, o::DadaOptions, cutoff::Float64)
    n = length(b.raws); c = b.clusters[i]; center = c.center
    cached = cache.cache_alignments ? cache.compare[center] : nothing
    chunks = work_chunks(n, o.threaded)
    out = [CompareChunk() for _ in chunks]
    while length(b.chunk_buffers) < length(chunks)
        push!(b.chunk_buffers, ChunkComparisons(0))
    end
    work(k) = begin
        chunk = chunks[k]; result = out[k]
        # First every comparison of the chunk (alignments in batches), then
        # upstream's storing rule in index order.
        slots = reset_slots!(b.chunk_buffers[k], length(chunk))
        # Cursor into the cached, index-ordered comparisons of this centre, and
        # number of aligned entries before it (to find their substitutions).
        cursor = cached === nothing ? 1 : searchsortedfirst(cached.index, Int32(first(chunk)))
        rank = cached === nothing ? 0 : count(view(cached.aligned, 1:cursor-1))
        center_reads = b.reads[center]
        for (q, index) in enumerate(chunk)
            hit = false
            if cached !== nothing
                while cursor <= length(cached.index) && cached.index[cursor] < index
                    rank += cached.aligned[cursor]; cursor += 1
                end
                hit = cursor <= length(cached.index) && cached.index[cursor] == index
            end
            if hit
                slots.lambda[q], slots.hamming[q], _, _ =
                    compare_cached(b, o, index, center_reads, cached, cursor, rank)
            else
                compare_fresh!(slots, b, o, center, chunk, q, cutoff)
            end
        end
        flush_pending!(slots, b, o, center, chunk)
        for (q, index) in enumerate(chunk)
            lambda = slots.lambda[q]; hamming = slots.hamming[q]
            fresh = slots.fresh[q]; sub = slots.sub[q]
            0 <= lambda <= 1 || error("Lambda out-of-range error.")
            fresh && cache.cache_alignments && record_fresh!(result, index, sub)
            if lambda * b.total > b.E_minmax[index]
                e = lambda * center_reads
                e > b.E_minmax[index] && (b.E_minmax[index] = e)
                comp = Comparison(i, index, lambda, hamming)
                push!(result.comps, comp)
                (i == 1 || index == center) && (b.comp[index] = comp)
            end
        end
    end
    if length(chunks) > 1
        Threads.@threads for k in eachindex(chunks)
            work(k)
        end
    else
        work(1)
    end
    b.nalign += n
    for result in out
        append!(c.comps, result.comps)
    end
    cache.cache_alignments && (cache.compare[center] = store_comparisons(cached, out))
    b
end

"""
Comparison from the cached entry `k` of a centre, preceded by `rank` aligned
entries (greedy skips are checked first, as upstream).
"""
function compare_cached(b::Partition, o::DadaOptions, index::Int, center_reads::Int,
                        cached::CenterComparisons, k::Int, rank::Int)
    if o.greedy && (b.reads[index] > center_reads || b.lock[index])
        return 0.0, NULL_HAMMING, false, nothing
    end
    cached.aligned[k] || return 0.0, NULL_HAMMING, false, nothing
    from = Int(cached.start[rank+1]); stop = Int(cached.start[rank+2]) - 1
    lambda = compute_lambda(b.raws[index], view(cached.pos, from:stop),
                            view(cached.trans, from:stop), o.err)
    lambda, Int32(stop - from + 1), false, nothing
end

"Run `f(s)` for each piece `s` of `ranges`, in parallel when there are several."
function foreach_piece(f, ranges::Vector{UnitRange{Int}})
    if length(ranges) > 1
        Threads.@threads for s in eachindex(ranges)
            f(s)
        end
    else
        foreach(f, eachindex(ranges))
    end
end

"""
For each cluster, the first of its comparisons in each range of raw indices
(and one past the last): they never change once `compare!` has stored them,
sorted by index, so they are found once per cluster rather than per shuffle.
"""
function comparison_cuts!(b::Partition, ranges::Vector{UnitRange{Int}})
    if b.cut_ranges != ranges
        empty!(b.comp_cuts); b.cut_ranges = copy(ranges)
    end
    for i in eachindex(b.clusters)
        comps = b.clusters[i].comps
        i <= length(b.comp_cuts) && last(b.comp_cuts[i]) == length(comps) + 1 && continue
        cut = Int32[searchsortedfirst(comps, Comparison(0, Int32(Base.first(r)), 0.0, 0); by=c -> c.index)
                    for r in ranges]
        push!(cut, length(comps) + 1)
        i <= length(b.comp_cuts) ? (b.comp_cuts[i] = cut) : push!(b.comp_cuts, cut)
    end
    b.comp_cuts
end

"""
Upstream `b_shuffle2`: move raws to the cluster expected to produce the most reads.

With `threaded`, the same result is computed in parallel:
- the best comparison of each raw is found per range of raw indices; the
  comparisons of a cluster are sorted by index (`compare!` appends them in
  index order, once per cluster), so each range finds its own by bisection
  and visits the clusters in the same order as upstream (same tie-breaking);
- the raws to move are found first: scanning a cluster from its end, a move
  swaps the last raw into an already visited position, and raws added during
  the pass go to the end of their new cluster, which they never leave in it.
  The positions that upstream moves are hence those found on the arrays at
  the start, which are then moved in upstream's order.
"""
function shuffle!(b::Partition, threaded::Bool=false)
    n = length(b.raws)
    first = b.clusters[1].comps
    compmax = b.compmax; emax = b.emax  # every entry is set below
    reads1 = b.clusters[1].reads
    ranges = work_chunks(n, threaded)
    cuts = comparison_cuts!(b, ranges)
    foreach_piece(ranges) do s
        @inbounds for index in ranges[s]
            comp = first[index]
            comp.index == index || error("Missing initial comparison")
            compmax[index] = comp; emax[index] = comp.lambda * reads1
        end
        for i in 2:length(b.clusters)
            reads = b.clusters[i].reads; comps = b.clusters[i].comps; cut = cuts[i]
            @inbounds for k in cut[s]:cut[s+1]-1
                comp = comps[k]
                e = comp.lambda * reads
                if e > emax[comp.index]
                    compmax[comp.index] = comp; emax[comp.index] = e
                end
            end
        end
    end
    # Positions to move, in the order (cluster, position) of the raws.
    offsets = cluster_offsets(b)
    pieces = work_chunks(offsets[end], threaded)
    moves = [Tuple{Int,Int}[] for _ in pieces]
    foreach_piece(pieces) do s
        for (i, k1, k2) in position_spans(offsets, pieces[s])
            c = b.clusters[i]
            @inbounds for k in k1:k2
                r = c.raws[k]
                Int(compmax[r].i) != i && r != c.center && push!(moves[s], (i, k))
            end
        end
    end
    found = reduce(vcat, moves; init=Tuple{Int,Int}[])
    # Upstream order: clusters in order, each from its end.
    start = 1
    while start <= length(found)
        stop = start
        while stop < length(found) && found[stop+1][1] == found[start][1]
            stop += 1
        end
        for m in stop:-1:start
            i, k = found[m]
            c = b.clusters[i]; r = c.raws[k]
            pop_raw!(c, b, k)
            add_raw!(b.clusters[Int(compmax[r].i)], b, r)
            b.comp[r] = compmax[r]
        end
        start = stop + 1
    end
    !isempty(found)
end

"Raws before each cluster in the order (cluster, position); the last entry is the total."
function cluster_offsets(b::Partition)
    offsets = Vector{Int}(undef, length(b.clusters) + 1); offsets[1] = 0
    for (i, c) in enumerate(b.clusters)
        offsets[i+1] = offsets[i] + length(c.raws)
    end
    offsets
end

"Spans `(i, first, last)` of the positions in cluster `i` of the raws numbered `range` (order of `cluster_offsets`)."
function position_spans(offsets::Vector{Int}, range::UnitRange{Int})
    spans = NTuple{3,Int}[]
    isempty(range) && return spans
    i = searchsortedlast(offsets, Base.first(range) - 1); g = Base.first(range)
    while g <= last(range)
        stop = min(last(range), offsets[i+1])
        stop >= g && push!(spans, (i, g - offsets[i], stop - offsets[i]))
        g = max(g, stop + 1); i += 1
    end
    spans
end

"First best candidates of `bud_candidates` among the raws of `spans` (zeros: none)."
function range_candidates(b::Partition, o::DadaOptions, spans)
    i0 = k0 = r0 = ip = kp = rp = 0
    @inbounds for (i, k1, k2) in spans
        c = b.clusters[i]
        for k in max(k1, 2):k2  # position 1 is the center
            r = c.raws[k]
            b.reads[r] < o.min_abund && continue
            comp = b.comp[r]
            comp.hamming >= o.min_hamming || continue
            o.min_fold <= 1 || b.reads[r] >= o.min_fold * comp.lambda * c.reads || continue
            if r0 == 0 ? !isnan(b.p[r]) : better_raw(b, r, r0)
                i0 = i; k0 = k; r0 = r
            end
            if b.prior[r] && (rp == 0 ? !isnan(b.p[r]) : better_raw(b, r, rp))
                ip = i; kp = k; rp = r
            end
        end
    end
    (i0, k0, r0, ip, kp, rp)
end

function get_pA(b::Partition, r::Int, c::Cluster, detect_singletons::Bool)
    comp = b.comp[r]
    if b.reads[r] == 1 && !b.prior[r] && !detect_singletons
        1.0
    elseif comp.hamming == 0
        1.0
    elseif comp.lambda == 0
        0.0
    else
        calc_pA(b.reads[r], comp.lambda * c.reads, b.prior[r] || detect_singletons)
    end
end

"Upstream `b_p_update`, including greedy locking on the first update of a cluster."
function p_update!(b::Partition, o::DadaOptions)
    # Each p-value depends only on its raw and cluster: those of the clusters
    # to update are computed in parallel, over their raws.
    updated = [i for (i, c) in enumerate(b.clusters) if c.update_e]
    offsets = zeros(Int, length(updated) + 1)
    for (u, i) in enumerate(updated)
        offsets[u+1] = offsets[u] + length(b.clusters[i].raws)
    end
    pieces = work_chunks(offsets[end], o.threaded)
    foreach_piece(pieces) do s
        for (u, k1, k2) in position_spans(offsets, pieces[s])
            c = b.clusters[updated[u]]
            @inbounds for k in k1:k2
                r = c.raws[k]
                b.p[r] = get_pA(b, r, c, o.detect_singletons)
            end
        end
    end
    foreach(i -> b.clusters[i].update_e = false, updated)
    for c in b.clusters
        if o.greedy && c.check_locks
            center_reads = b.reads[c.center]
            for r in c.raws
                center_reads * b.comp[r].lambda > b.reads[r] && (b.lock[r] = true)
                r == c.center && (b.lock[r] = true)
            end
            c.check_locks = false
        end
    end
    b
end

"Upstream's order of candidates in `b_bud`: lower p-value, then more reads."
@inline better_raw(b::Partition, r::Int, m::Int) =
    @inbounds(b.p[r] < b.p[m] || (b.p[r] == b.p[m] && b.reads[r] > b.reads[m]))

"""
Most significant raws (abundance and prior), as searched by upstream `b_bud`.

Upstream keeps the first raw, in the order (cluster, position), that no
later one beats; as the order is a strict weak one, that is the first best
raw of the first range of raws holding a raw better than the start, so the
ranges are searched in parallel (each from no candidate) and then combined
in order. A NaN p-value is never chosen, as upstream.
"""
function bud_candidates(b::Partition, o::DadaOptions)
    offsets = cluster_offsets(b)
    ranges = work_chunks(offsets[end], o.threaded)
    best = Vector{NTuple{6,Int}}(undef, length(ranges))
    foreach_piece(ranges) do s
        best[s] = range_candidates(b, o, position_spans(offsets, ranges[s]))
    end
    minraw = minprior = b.clusters[1].center
    mini = minr = mini_prior = minr_prior = 0
    for (i, k, r, ip, kp, rp) in best
        r != 0 && better_raw(b, r, minraw) && ((mini, minr, minraw) = (i, k, r))
        rp != 0 && better_raw(b, rp, minprior) && ((mini_prior, minr_prior, minprior) = (ip, kp, rp))
    end
    pA = b.p[minraw] * length(b.raws)
    pP = b.p[minprior]
    if pA < b.omegaA && mini > 0
        (mini, minr, minraw, pA)
    elseif pP < b.omegaP && mini_prior > 0
        (mini_prior, minr_prior, minprior, pP)
    else
        nothing
    end
end

"Upstream `b_bud`: split the most significant raw into a new cluster; 0 if none."
function bud!(b::Partition, o::DadaOptions)
    found = bud_candidates(b, o)
    found === nothing && return 0
    i, k, r, pval = found
    comp = b.comp[r]
    expected = comp.lambda * b.clusters[i].reads
    pop_raw!(b.clusters[i], b, k)
    c = Cluster()
    c.birth_from = i; c.birth_pval = pval; c.birth_fold = b.reads[r]/expected
    c.birth_e = expected; c.birth_comp = comp
    push!(b.clusters, c)
    add_raw!(c, b, r)
    assign_center!(c, b)
    length(b.clusters)
end

"Upstream `run_dada`; returns the partition and whether it converged."
function run_dada!(b::Partition, cache::InferenceCache, o::DadaOptions, max_clust::Int)
    # Everyone is aligned with the initial center, without the k-mer screen.
    compare!(b, 1, cache, o, 1.0)
    p_update!(b, o)
    max_clust < 1 && (max_clust = length(b.raws))
    converged = true
    while length(b.clusters) < max_clust
        newi = bud!(b, o)
        newi == 0 && break
        compare!(b, newi, cache, o, o.align.kdist_cutoff)
        nshuffle = 0
        while true
            shuffled = shuffle!(b, o.threaded)
            shuffled && (nshuffle += 1) < MAX_SHUFFLE && continue
            shuffled && (converged = false)  # Reached the maximum number of shuffles.
            break
        end
        p_update!(b, o)
    end
    length(b.clusters) >= max_clust && bud_candidates(b, o) !== nothing && (converged = false)
    converged
end

"Alignment of a raw with its final center, without the k-mer screen (cached)."
function final_sub(b::Partition, cache::InferenceCache, o::DadaOptions, center::Int, r::Int,
                   scratch::AlignScratch=AlignScratch())
    # Each unique has one final centre per run: its slot is written by one task.
    if cache.cache_alignments
        entry = cache.final[r]
        entry !== nothing && entry.center == center && return entry
    end
    f = FinalAlignment(center, sub_new(b.raws[center], b.raws[r], o.align, false, 1.0, scratch))
    cache.cache_alignments && (cache.final[r] = f)
    f
end
