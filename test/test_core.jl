# Outputs of the DADA2 1.36.0 C++ core, written by validation/core_reference.R.
const CORE = joinpath(@__DIR__, "fixtures", "core")
const CORE_OPTIONS = Dict("OMEGA_C"=>:omegaC, "GREEDY"=>:greedy, "GAPLESS"=>:gapless,
    "VECTORIZED_ALIGNMENT"=>:vectorizedAlignment, "HOMOPOLYMER_GAP_PENALTY"=>:homopolymerGap,
    "BAND_SIZE"=>:band, "USE_KMERS"=>:useKmers, "DETECT_SINGLETONS"=>:detectSingletons,
    "MIN_FOLD"=>:minFold, "MIN_HAMMING"=>:minHamming, "MIN_ABUNDANCE"=>:minAbundance,
    "OMEGA_A"=>:omegaA, "KDIST_CUTOFF"=>:kdistCutoff, "MAX_CLUST"=>:maxClusters)

core_value(s) = s == "TRUE" ? true : s == "FALSE" ? false :
    something(tryparse(Int, s), parse(Float64, s))
gapped(v) = String([b == 0 ? '-' : "ACGT"[b] for b in v])
read_tsv(path) = [split(line, '\t') for line in readlines(path)]

function core_case(dir)
    rows = read_tsv(joinpath(dir, "uniques.tsv"))
    derep = Derep(String.(getindex.(rows, 1)), parse.(Int, getindex.(rows, 2)),
                  [Float64.(codeunits(r[3])) .- 33 for r in rows])
    err = ErrorModel(permutedims(hcat([parse.(Float64, r) for r in read_tsv(joinpath(dir, "err.tsv"))]...)))
    kwargs = Dict{Symbol,Any}()
    for line in readlines(joinpath(dir, "options.txt"))
        key, value = split(line, '=')
        kwargs[CORE_OPTIONS[key]] = core_value(value)
    end
    priors = joinpath(dir, "priors.txt")
    isfile(priors) && (kwargs[:priors] = readlines(priors))
    denoised = read_tsv(joinpath(dir, "denoised.tsv"))[2:end]
    sequences = String.(getindex.(denoised, 1))
    expected = (asvs=Dict(zip(sequences, parse.(Int, getindex.(denoised, 2)))),
                map=[line == "NA" ? "" : sequences[parse(Int, line)] for line in readlines(joinpath(dir, "map.txt"))],
                trans=permutedims(hcat([parse.(Int, r) for r in read_tsv(joinpath(dir, "trans.tsv"))]...)))
    derep, err, kwargs, expected
end

@testset "Alignment identical to the upstream C++ aligners" begin
    rows = read_tsv(joinpath(CORE, "nwalign.tsv"))[2:end]
    @test length(rows) == 400
    for (s1, s2, band, endsfree, vec, homo, al0, al1) in rows
        a = Dada2.encode_dna(s1); b = Dada2.encode_dna(s2)
        band = parse(Int, band); free = endsfree == "TRUE"
        al = vec == "TRUE" ? Dada2.nwalign_vectorized(a, b, 5, -4, -8, free ? 0 : -8, band) :
            Dada2.nwalign_endsfree(a, b, 5, -4, -8, band; homo_gap=parse(Int, homo), endsfree=free)
        @test (gapped(al.al0), gapped(al.al1)) == (al0, al1)
    end
    gl = Dada2.nwalign_gapless(Dada2.encode_dna("ACGTA"), Dada2.encode_dna("ACG"))
    @test (gapped(gl.al0), gapped(gl.al1)) == ("ACGTA", "ACG--")
    sub = Dada2.al2subs(Dada2.PairAlignment(Dada2.encode_dna("ACGT"), UInt8[1, 0, 4, 4]))
    @test sub.map == [1, 0, 2, 3] && sub.pos == [3] && (sub.nt0, sub.nt1) == ([3], [4])
end

@testset "Partitions identical to the upstream C++ core" begin
    cases = filter(isdir, readdir(CORE; join=true))
    @test length(cases) == 14
    for dir in cases, threaded in (false, true)
        derep, err, kwargs, expected = core_case(dir)
        result = dada(derep, err; threaded, kwargs...)
        @test Dict(zip(result.sequences, result.counts)) == expected.asvs
        @test [i == 0 ? "" : result.sequences[i] for i in result.assignments] == expected.map
        @test result.transitions == expected.trans
        @test sum(result.counts) + result.rejected == sum(derep.counts)
    end
end

@testset "Core helpers" begin
    @test Dada2.calc_pA(1, 0.5, true) ≈ 1 - exp(-0.5)
    @test Dada2.calc_pA(2, 0.1, false) ≈ (1 - exp(-0.1)*1.1)/(1 - exp(-0.1))
    @test Dada2.calc_pA(2, 1e-9, false) ≈ 5e-10 rtol=1e-6  # Taylor normalisation
    # The ordered k-mer count equals the shared count only for gapless pairs.
    a = Dada2.kmer_words(Dada2.encode_dna("ACGTACGTTT")); b = Dada2.kmer_words(Dada2.encode_dna("ACGTACGATT"))
    @test Dada2.kord_dot(a, b) == Dada2.kmer_dot(sort(a), sort(b))
    c = Dada2.kmer_words(Dada2.encode_dna("CGTACGTTTA"))
    @test Dada2.kord_dot(a, c) < Dada2.kmer_dot(sort(a), sort(c))
    short = Derep(["ACGTA", "ACGTT"], [5, 1], [fill(30.0, 5), fill(30.0, 5)])
    @test_throws ArgumentError dada(short)
    # A cache built with other options is reset, not reused.
    d = Derep(["ACGTACGTACGT", "ACGTACGAACGT"], [50, 3], [fill(30.0, 12), fill(30.0, 12)])
    cache = Dada2.InferenceCache(d)
    first = dada(d; _cache=cache)
    @test dada(d; _cache=cache, band=-1).assignments == first.assignments
    @test cache.options.band == -1
end

@testset "Error learning identical to R learnErrors" begin
    root = joinpath(@__DIR__, "fixtures", "learn")
    files = [joinpath(root, "sample$i.fastq.gz") for i in 1:3]
    matrix(path) = permutedims(hcat([parse.(Float64, r) for r in read_tsv(path)]...))
    for name in ("all", "two")
        nbases, rounds = parse.(Int, readlines(joinpath(root, "$(name)_info.txt")))
        for threaded in (false, true)
            learned = learnErrors(files; nbases, threaded)
            @test learned.transitions == round.(Int, matrix(joinpath(root, "$(name)_trans.tsv")))
            @test learned.errors.rates ≈ matrix(joinpath(root, "$(name)_err.tsv")) rtol=1e-12
            @test learned.iterations == rounds && learned.converged
            @test learned.quality_mode == :mean
        end
    end
    derep = derepFastq.(files)
    @test learnErrors(derep).errors.rates == learnErrors(files).errors.rates
    learned = learnErrors(derep)
    @test [r.sequences for r in dada(derep, learned)] == [r.sequences for r in dada(derep, learned.errors)]
    @test_throws ArgumentError learnErrors(files; maxClusters=2)
end

@testset "Binned-quality error function identical to R makeBinnedQualErrfun" begin
    root = joinpath(@__DIR__, "fixtures", "binned")
    matrix(path, T=Float64) = permutedims(hcat([parse.(T, r) for r in read_tsv(path)]...))
    errfun = makeBinnedQualErrfun([2, 12, 23, 37])
    for k in 1:40
        trans = matrix(joinpath(root, "trans$(lpad(k, 2, '0')).tsv"), Int)
        @test errfun(trans).rates ≈ matrix(joinpath(root, "err$(lpad(k, 2, '0')).tsv")) rtol=1e-14 atol=1e-17
    end
    # learnErrors on simulated reads with binned qualities, unpooled and pseudo-pooled.
    files = [joinpath(root, "sample$i.fastq.gz") for i in 1:3]
    for (name, pool) in (("unpooled", false), ("pseudo", :pseudo)), threaded in (false, true)
        learned = learnErrors(files; errorEstimationFunction=errfun, pool, threaded)
        @test learned.transitions == matrix(joinpath(root, "$(name)_trans.tsv"), Int)
        @test learned.errors.rates ≈ matrix(joinpath(root, "$(name)_err.tsv")) rtol=1e-14 atol=1e-17
        @test learned.iterations == parse(Int, readline(joinpath(root, "$(name)_info.txt")))
        @test learned.converged
    end
    # Errors as in R; malformed bins are rejected up front (R fails later).
    trans = zeros(Int, 16, 41); trans[1, 41] = 10
    @test_throws ArgumentError errfun(trans)  # quality above the bins
    trans = zeros(Int, 16, 41); trans[1, 2] = 10
    @test_throws ArgumentError errfun(trans)  # quality below the bins
    trans = zeros(Int, 16, 41)
    for q in (2, 37), from in 1:4
        trans[4(from-1)+from, q+1] = 100
    end
    @test_throws ArgumentError errfun(trans)  # bins 12 and 23 without exposure
    @test_throws ArgumentError errfun(zeros(Int, 16, 41))
    @test_throws ArgumentError makeBinnedQualErrfun(Int[])
    @test_throws ArgumentError makeBinnedQualErrfun([37])
    @test_throws ArgumentError makeBinnedQualErrfun([12, 2, 23])
    @test_throws ArgumentError makeBinnedQualErrfun([2.5, 12])
    # Custom estimators: a matrix of the right shape is accepted, anything else refused.
    flat(t) = (r = fill(0.01, 16, size(t, 2)); r[[1, 6, 11, 16], :] .= 0.97; r)
    @test learnErrors(files[1:1]; errorEstimationFunction=flat).errors.rates == flat(zeros(Int, 16, 41))
    @test_throws ArgumentError learnErrors(files[1:1]; errorEstimationFunction=t -> fill(0.5, 16, 3))
    @test_throws ArgumentError learnErrors(files[1:1]; errorEstimationFunction=t -> fill(2.0, 16, size(t, 2)))
end

@testset "Review regressions DD5-DD8" begin
    # DD5: Int16 scores overflow upstream from about 6,500 identical bases.
    rng = MersenneTwister(5)
    for len in (1000, 6600, 7000)
        s = String(rand(rng, UInt8.(['A','C','G','T']), len))
        d = Derep([s], [2], [fill(30.0, len)])
        @test sum(dada(d).transitions) == 2len
        @test dada(d).transitions == dada(d; vectorizedAlignment=false).transitions
        al = Dada2.nwalign_vectorized(Dada2.encode_dna(s), Dada2.encode_dna(s), 5, -4, -8, 0, 16)
        @test al.al0 == al.al1 == Dada2.encode_dna(s)
    end
    # DD6: every new comparison reaches the cache, also with several tasks.
    seqs = unique([String(rand(rng, UInt8.(['A','C','G','T']), 6)) for _ in 1:200])[1:64]
    d = Derep(seqs, fill(2, 64), [fill(30.0, 6) for _ in 1:64])
    complete = map(1:200) do _
        cache = Dada2.InferenceCache(d)
        dada(d; _cache=cache, threaded=true, maxClusters=1)
        length(cache.compare[cache.order[1]]) == 64
    end
    @test all(complete)
    # DD7: headers that readFasta would reject are refused before writing.
    mktempdir() do dir
        for id in ("", "   ")
            path = joinpath(dir, "empty.fasta")
            @test_throws ArgumentError writeFasta(path, ["ACGTACGT"]; ids=[id])
            @test !isfile(path)
        end
    end
    # DD8: the extended-precision sum ignores the caller's BigFloat precision.
    reference = Dada2.long_double_sum([0.1, 0.2, 0.3])
    @test setprecision(() -> Dada2.long_double_sum([0.1, 0.2, 0.3]), BigFloat, 32) == reference
    @test setprecision(() -> Dada2.long_double_sum([0.1, 0.2, 0.3]), BigFloat, 512) == reference
end

@testset "Fast paths equal the reference computations" begin
    rng = MersenneTwister(21)
    bases = UInt8.(['A','C','G','T'])
    for _ in 1:300
        # Long repeats push some k-mer counts above the 255 kept in the dense bytes.
        s = vcat(rand(rng, bases, rand(rng, 6:300)), repeat(rand(rng, bases, rand(rng, 1:3)), rand(rng, 0:400)))
        t = vcat(rand(rng, bases, rand(rng, 6:300)), repeat(rand(rng, bases, rand(rng, 1:3)), rand(rng, 0:400)))
        a = Dada2.RawSeq(Dada2.encode_dna(String(s)), UInt8[], true)
        b = Dada2.RawSeq(Dada2.encode_dna(String(t)), UInt8[], true)
        wa = Dada2.kmer_words(a.seq); wb = Dada2.kmer_words(b.seq)
        @test Dada2.kmer_dot(a, b) == Dada2.kmer_dot(sort(wa), sort(wb))
        @test Dada2.kord_dot(a.seq, b.seq) == Dada2.kord_dot(wa, wb)
        x = rand(rng, 0x01:0x04, rand(rng, 20:250)); y = copy(x)
        for _ in 1:rand(rng, 0:6)
            y[rand(rng, eachindex(y))] = rand(rng, 0x01:0x04)
        end
        rand(rng) < 0.4 && deleteat!(y, rand(rng, 2:length(y)-1))
        for (p, q) in ((x, y), (y, x)), band in (16, -1)
            full = Dada2.CompactSub(Dada2.nwalign_vectorized(p, q, 5, -4, -8, 0, band))
            fast = Dada2.nwalign_vectorized(p, q, 5, -4, -8, 0, band; compact=Val(true))
            @test (full.pos, full.trans) == (fast.pos, fast.trans)
        end
    end
end

@testset "Review regressions DD9-DD11" begin
    root = joinpath(@__DIR__, "fixtures", "learn")
    files = [joinpath(root, "sample$i.fastq.gz") for i in 1:3]
    dereps = derepFastq.(files)
    matrix(path) = permutedims(hcat([parse.(Float64, r) for r in read_tsv(path)]...))
    # DD10: dereplicated inputs use R's budget of whole samples.
    nbases = parse(Int, first(readlines(joinpath(root, "two_info.txt"))))
    budget = learnErrors(dereps; nbases)
    @test budget.transitions == round.(Int, matrix(joinpath(root, "two_trans.tsv")))
    @test budget.errors.rates ≈ matrix(joinpath(root, "two_err.tsv")) rtol=1e-12
    @test budget.transitions == learnErrors(files; nbases).transitions
    @test learnErrors(dereps[1]; nbases=1).transitions == learnErrors(dereps[1:1]).transitions
    @test_throws ArgumentError learnErrors(dereps; nbases=0)
    # DD11: quality sums are widened before they can overflow.
    builder = Dada2.DerepBuilder(; keepmap=false)
    Dada2.add_read!(builder, FastqRecord("a", "ACGTACGT", fill(40, 8)))
    Dada2.add_read!(builder, FastqRecord("b", "ACGTACGT", fill(40, 8)))
    limit = Int(typemax(UInt32) ÷ 93)
    builder.counts[1] = limit                       # state reached after `limit` reads
    builder.quality_sums[1] = fill(UInt32(40 * limit), 8)
    Dada2.add_read!(builder, FastqRecord("c", "ACGTACGT", fill(40, 8)))
    @test builder.quality_sums[1] isa Vector{UInt64}
    @test builder.quality_sums[1] == fill(UInt64(40) * (limit + 1), 8)
    @test Dada2.finish(builder).qualities[1] == fill(40.0, 8)
    # DD9: serial preparation gives the same uniques as the parallel one.
    d = dereps[1]
    serial = Dada2.InferenceCache(d; threaded=false); parallel = Dada2.InferenceCache(d; threaded=true)
    @test all(i -> (serial.raws[i].seq, serial.raws[i].qual, collect(serial.raws[i].kmer)) ==
                   (parallel.raws[i].seq, parallel.raws[i].qual, collect(parallel.raws[i].kmer)),
              eachindex(serial.raws))
    @test dada(d; threaded=false).assignments == dada(d; threaded=true).assignments
end

@testset "Batched and parallel paths equal the serial ones" begin
    rng = MersenneTwister(31)
    # Pairs aligned together give the alignments of one pair at a time.
    for _ in 1:400
        lr = rand(rng, [6, 12, 40, 150, 251])
        ref = rand(rng, 0x01:0x04, lr)
        lq = max(6, lr + rand(rng, -12:12))
        queries = map(1:rand(rng, 1:Dada2.BATCH_LANES)) do _
            q = lq <= lr ? ref[1:lq] : vcat(ref, rand(rng, 0x01:0x04, lq - lr))
            for _ in 1:rand(rng, 0:8)
                q[rand(rng, eachindex(q))] = rand(rng, 0x01:0x04)
            end
            if rand(rng) < 0.5 && lq > 8  # an indel of each kind, length kept
                deleteat!(q, rand(rng, 2:lq-1)); insert!(q, rand(rng, 2:lq-1), rand(rng, 0x01:0x04))
            end
            rand(rng) < 0.1 ? rand(rng, 0x01:0x04, lq) : q
        end
        band = rand(rng, [16, 15, 1, 2, -1, 40])
        got = Dada2.nwalign_vectorized_batch(ref, queries, Int16(5), Int16(-4), Int16(-8), Int16(0), band,
                                             Dada2.BatchScratch())
        @test all(zip(queries, got)) do (q, g)
            want = Dada2.nwalign_vectorized(ref, q, 5, -4, -8, 0, band; compact=Val(true))
            (want.pos, want.trans) == (g.pos, g.trans)
        end
    end
    @test_throws ArgumentError Dada2.nwalign_vectorized_batch(UInt8[1, 2, 3, 4, 1, 2], [UInt8[1, 2, 3, 4, 1, 2],
        UInt8[1, 2, 3, 4, 1]], Int16(5), Int16(-4), Int16(-8), Int16(0), 16, Dada2.BatchScratch())
    # Substitutions of the gapless shortcut, read without the alignment.
    @test all(1:2000) do _
        a = rand(rng, 0x01:0x04, rand(rng, 1:60)); b = rand(rng, 0x01:0x04, rand(rng, 1:60))
        x = Dada2.gapless_compact(a, b); y = Dada2.CompactSub(Dada2.nwalign_gapless(a, b))
        (x.pos, x.trans) == (y.pos, y.trans)
    end
    # Whole inference: parallel shuffles, bud searches and p-value updates,
    # and a cache kept by the caller, give the serial result.
    d = derepFastq(joinpath(@__DIR__, "fixtures", "sam1F.fastq.gz"))
    learned = learnErrors(d)
    result(r) = (r.sequences, r.counts, r.assignments, r.transitions, r.clustering, r.converged, r.comparisons)
    serial = result(dada(d, learned; threaded=false))
    @test isequal(result(dada(d, learned; threaded=true)), serial)
    @test isequal(result(dada(d, learned; _cache=Dada2.InferenceCache(d))), serial)
    # The bud search and the shuffle keep upstream's order on ties.
    seqs = [String(rand(rng, UInt8.(['A','C','G','T']), 40)) for _ in 1:300]
    tied = Derep(seqs, fill(3, 300), [fill(30.0, 40) for _ in 1:300])
    @test isequal(result(dada(tied; threaded=false)), result(dada(tied; threaded=true)))
end
