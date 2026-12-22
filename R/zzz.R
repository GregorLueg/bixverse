.onLoad <- function(...) {
  S7::methods_register()

  # S3 <> S7 weirdness: manual registration of print methods
  classes <- c(
    "BlitzGseaNull",
    "ScenicGrn",
    "CellQc",
    "ScrubletRes",
    "BoostRes",
    "ScDblFinderRes",
    "SingleCellNearestNeighbour",
    "SingleCellConnectivity",
    "KbetScores",
    "BatchSilhouetteScores",
    "LisiScores",
    "PcrScores",
    "CellTypeAswScores",
    "GraphConnectivityScores",
    "Hotspot",
    "SingleCellFastClusters",
    "ADTCounts",
    "NmfResult",
    "StabilisedNmfResult",
    "ConsensusNmfResult",
    "NmfKSweepResult",
    "LdaResult",
    "LdaKSweepResult",
    "DialogueResult",
    "LigandTargetInfluence",
    "ScTypeResults",
    "ScTypeCellResults",
    "BulkModuleResult",
    "ScPipeline",
    "ScStep",
    "PalantirRes",
    "PagaRes",
    "BonsaiTree",
    "ScMagic",
    "GeneTrendsRes",
    "ScSpecificMarkers",
    "ScNebula",
    "ScResidualFit",
    "AtacInfo",
    "ScSlideRes",
    "SampleDiffusionRes",
    "ScCnvRes"
  )
  for (cls in classes) {
    registerS3method("print", cls, get(paste0("print.", cls)))
  }

  registerS3method("format", "BulkModuleResult", format.BulkModuleResult)
  registerS3method("dim", "BulkModuleResult", dim.BulkModuleResult)
  registerS3method("dim", "LdaResult", dim.LdaResult)
}

.onAttach <- function(...) {
  .warn_stale_agent_skills()
}
