# R dada2 1.36.0 outputs written by validation/utilities_reference.R.
const UTIL = joinpath(@__DIR__, "fixtures", "utilities")

function fastq_records(path)
    reader = FastqReader(path)
    try
        [(r.id, r.sequence, r.quality) for r in reader]
    finally
        close(reader)
    end
end
function read_seqtab(path)
    lines = split.(readlines(path), '\t')
    SequenceTable(String.(getindex.(lines[2:end], 1)), String.(lines[1][2:end]),
                  permutedims(hcat([parse.(Int, l[2:end]) for l in lines[2:end]]...)))
end
same_table(a, b) = a.samples == b.samples && a.sequences == b.sequences && a.counts == b.counts
stats_of(path) = parse.(Int, readlines(path))

@testset "filterAndTrim trimRight, minQ and orientFwd identical to R" begin
    fin = joinpath(UTIL, "filter_F.fastq.gz"); rin = joinpath(UTIL, "filter_R.fastq.gz")
    orient = "GTGCCAGCAGC"
    # R defaults where they differ from FilterOptions: maxEE=Inf.
    opts(; kw...) = FilterOptions(; maxEE=Inf, kw...)
    single = Dict(
        "trimright" => (opts(trimRight=15, minLen=20), nothing, 100_000),
        "minq" => (opts(minQ=12, truncQ=2, trimLeft=3), nothing, 100_000),
        "combined" => (opts(trimLeft=4, trimRight=9, truncLen=100, minQ=8, maxEE=3.0), nothing, 100_000),
        "orient" => (opts(trimRight=5), orient, 50),
        "orient_minq" => (opts(minQ=15, truncQ=10), orient, 100_000))
    paired = Dict(
        "trimright" => (opts(trimRight=5, minLen=20), opts(trimRight=12, minLen=20), nothing, 100_000),
        "minq" => (opts(minQ=10), opts(minQ=14), nothing, 100_000),
        "orient" => (opts(trimRight=3, minQ=5), opts(trimRight=7, minQ=6), orient, 64))
    mktempdir() do dir
        for (name, (o, orientFwd, n)) in single
            out = joinpath(dir, "single_$name.fastq.gz")
            s = filterAndTrim(fin, out; options=o, orientFwd, n)
            @test [s.reads_in, s.reads_out] == stats_of(joinpath(UTIL, "single_$(name)_stats.txt"))
            @test fastq_records(out) == fastq_records(joinpath(UTIL, "single_$name.fastq.gz"))
        end
        for (name, (oF, oR, orientFwd, n)) in paired
            outF = joinpath(dir, "paired_$(name)_F.fastq.gz"); outR = joinpath(dir, "paired_$(name)_R.fastq.gz")
            s = filterAndTrim(fin, rin, outF, outR; optionsF=oF, optionsR=oR, orientFwd, n)
            @test [s.reads_in, s.reads_out] == stats_of(joinpath(UTIL, "paired_$(name)_stats.txt"))
            @test fastq_records(outF) == fastq_records(joinpath(UTIL, "paired_$(name)_F.fastq.gz"))
            @test fastq_records(outR) == fastq_records(joinpath(UTIL, "paired_$(name)_R.fastq.gz"))
        end
        @test_throws ArgumentError filterAndTrim(fin, joinpath(dir, "x.fastq"); orientFwd="ACGN")
        @test_throws ArgumentError filterAndTrim(fin, joinpath(dir, "x.fastq"); n=0)
        @test_throws ArgumentError filterAndTrim(fin, joinpath(dir, "x.fastq"); options=FilterOptions(trimRight=-1))
        @test_throws ArgumentError filterAndTrim(fin, joinpath(dir, "x.fastq"); options=FilterOptions(minQ=-1))
    end
end

@testset "collapseNoMismatch identical to R" begin
    for k in 1:3
        table = read_seqtab(joinpath(UTIL, "table$k.tsv"))
        @test same_table(collapseNoMismatch(table), read_seqtab(joinpath(UTIL, "collapse$k.tsv")))
        @test same_table(collapseNoMismatch(table; minOverlap=100, orderBy=:nsamples),
                         read_seqtab(joinpath(UTIL, "collapse$(k)_nsamples.tsv")))
        @test same_table(collapseNoMismatch(table; vec=false, orderBy=nothing),
                         read_seqtab(joinpath(UTIL, "collapse$(k)_novec.tsv")))
        @test collapseNoMismatch(table; identicalOnly=true) === table
        collapsed = collapseNoMismatch(table)
        @test sum(collapsed.counts) == sum(table.counts)
        @test size(collapsed.counts, 2) < size(table.counts, 2)
        # The fixtures distinguish the options.
        @test !same_table(collapsed, read_seqtab(joinpath(UTIL, "collapse$(k)_nsamples.tsv")))
    end
    @test nwhamming("ACGTACGTAC", "ACGTACGTAC") == 0
    @test nwhamming("ACGTACGTAC", "CGTACGTAC") == 0       # end gaps are free
    @test nwhamming("ACGTACGTAC", "ACGTTCGTAC") == 1
    @test nwhamming("ACGTACGTACGTTT", "ACGTACCGTACGTTT"; vec=true) == 1
    @test_throws ArgumentError collapseNoMismatch(read_seqtab(joinpath(UTIL, "table1.tsv")); orderBy=:other)
end

@testset "mergeSequenceTables identical to R" begin
    t1, t2 = read_seqtab(joinpath(UTIL, "table1.tsv")), read_seqtab(joinpath(UTIL, "table2.tsv"))
    t3 = read_seqtab(joinpath(UTIL, "table_rc.tsv"))
    expected(name) = read_seqtab(joinpath(UTIL, "$name.tsv"))
    @test same_table(mergeSequenceTables(t1, t2), expected("merge12"))
    @test same_table(mergeSequenceTables([t1, t2]; orderBy=:nsamples), expected("merge12_nsamples"))
    @test same_table(mergeSequenceTables(t1, t2; orderBy=nothing), expected("merge12_none"))
    @test same_table(mergeSequenceTables(t1, t2, t3; repeats=:sum, tryRC=true), expected("merge_rc_sum"))
    @test same_table(mergeSequenceTables(t1, t3; repeats=:sum), expected("merge_sum"))
    @test_throws ArgumentError mergeSequenceTables(t1, t3)  # shared sample names
    @test_throws ArgumentError mergeSequenceTables([t1])
    @test_throws ArgumentError mergeSequenceTables(t1, t2; repeats=:keep)
end

@testset "removePrimers identical to R" begin
    pin = joinpath(UTIL, "primers.fastq.gz")
    cases = Dict(
        "both" => (;), "fwdonly" => (;), "exact" => (maxMismatch=1,),
        "noorient" => (orient=false, maxMismatch=3), "notrim" => (trimFwd=false, trimRev=false, maxMismatch=0))
    info = Dict(l[1] => l[2:end] for l in split.(readlines(joinpath(UTIL, "primers_info.tsv")), '\t'))
    mktempdir() do dir
        for (name, kw) in cases
            pf, pr, nin, nout = info[name]
            out = joinpath(dir, "primers_$name.fastq.gz")
            s = removePrimers(pin, out, pf; primerRev=pr == "-" ? nothing : pr, kw...)
            @test (s.reads_in, s.reads_out) == (parse(Int, nin), parse(Int, nout))
            @test fastq_records(out) == fastq_records(joinpath(UTIL, "primers_$name.fastq.gz"))
        end
        # No read with the forward primer: no output, as R.
        pf, _, nin, nout, written = info["nohit"]
        out = joinpath(dir, "nohit.fastq.gz")
        s = removePrimers(joinpath(UTIL, "primers_none.fastq.gz"), out, pf)
        @test (s.reads_in, s.reads_out) == (parse(Int, nin), parse(Int, nout))
        @test isfile(out) == (written == "TRUE")
        @test_throws ArgumentError removePrimers(pin, joinpath(dir, "y.fastq"), pf; allowIndels=true)
        @test_throws ArgumentError removePrimers(pin, joinpath(dir, "y.fastq"), "ACG"; maxMismatch=3)
        @test_throws ArgumentError removePrimers([pin], String[], pf)
    end
    # Biostrings matching: out-of-limits matches, IUPAC both ways, N.
    m(p, r, k, fixed) = Dada2.primer_matches(collect(codeunits(p)), codeunits(r), k, fixed)
    @test m("ACGT", "CGTAAAACGTAAACG", 1, true) == [0, 7, 13]
    @test m("ACRT", "NNGTAAA", 0, false) == [1]
    @test m("ACGT", "NNGTAAA", 2, true) == [1]
    @test m("ACGT", "AAA", 2, true) == Int[]
end
