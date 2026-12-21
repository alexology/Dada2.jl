# API

```@meta
CurrentModule = Dada2
```

```@docs
Dada2
```

## Reading and filtering

```@docs
FastqRecord
FastqReader
FilterOptions
FilterStats
filterAndTrim
removePrimers
expectedErrors
isPhiX
readFasta
writeFasta
reverseComplement
```

## Dereplication

```@docs
Derep
derepFastq
dereplicate
```

## Error models

```@docs
ErrorModel
phredErrors
learnErrors
makeBinnedQualErrfun
ErrorLearningResult
errorDiagnostics
```

## Denoising

```@docs
dada
DadaResult
abundancePvalue
alignSequences
```

## Merging and sequence tables

```@docs
mergePairs
MergeResult
makeSequenceTable
mergeSequenceTables
collapseNoMismatch
nwhamming
SequenceTable
```

## Chimeras

```@docs
removeBimeraDenovo
isBimeraDenovo
isBimeraDenovoTable
isBimera
```

## Taxonomy

```@docs
trainTaxonomy
TaxonomyModel
assignTaxonomy
TaxonomyResult
trainSpecies
SpeciesModel
addSpecies
```
