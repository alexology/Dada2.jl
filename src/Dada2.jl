"""
    Dada2

Julia translation of the DADA2 1.36.0 amplicon pipeline: `filterAndTrim`,
`derepFastq`, `learnErrors`, `dada`, `mergePairs`, `makeSequenceTable` and
`removeBimeraDenovo` give the results of R dada2 for the same inputs and
options. Taxonomic assignment (`assignTaxonomy`, `addSpecies`) is an
independent implementation.
"""
module Dada2

using CodecZlib: GzipCompressorStream, GzipDecompressorStream
import BioSequences
import FASTX
using Distributions: Poisson, ccdf, logccdf
using Random: MersenneTwister
using LinearAlgebra: pinv, qr, svd, dot

export FastqRecord, FastqReader, Derep, ErrorModel, ErrorLearningResult, DadaResult, SequenceTable,
       FilterOptions, FilterStats, MergeResult, TaxonomyResult,
       filterAndTrim, derepFastq, dereplicate, dada, learnErrors, phredErrors, errorDiagnostics,
       makeBinnedQualErrfun, mergeSequenceTables, collapseNoMismatch, nwhamming, removePrimers,
       mergePairs, makeSequenceTable, removeBimeraDenovo, isBimeraDenovo, isBimeraDenovoTable, isBimera,
       reverseComplement, expectedErrors, alignSequences,
       assignTaxonomy, trainTaxonomy, TaxonomyModel, addSpecies, trainSpecies,
       SpeciesModel, readFasta, writeFasta, abundancePvalue, isPhiX

include("types.jl")
include("fastq.jl")
include("alignment.jl")
include("core.jl")
include("rloess.jl")
include("errfuns.jl")
include("inference.jl")
include("community.jl")
include("tables.jl")
include("primers.jl")
include("phix.jl")
include("merge.jl")
include("chimeras.jl")
include("taxonomy.jl")

end
