defineModule(sim, list(
  name = "LandMine",
  description = "Reimplementation of Andison (1999) LandMine fire model",
  keywords = c("Fire", "Landscape", "Percolation", "Pixel-based"),
  authors = c(
    person(c("Eliot", "J", "B"), "McIntire", email = "eliot.mcintire@nrcan-rncan.gc.ca", role = c("aut")),
    person(c("Alex", "M."), "Chubaty", email = "achubaty@for-cast.ca", role = c("ctb", "cre"))
  ),
  childModules = character(0),
  version = list(LandMine = numeric_version("1.1.0.9005")),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.md", "LandMine.Rmd"),
  reqdPkgs = list(
    "assertthat", "cli", "cowplot", "data.table", "fasterize", "fpCompare", "ggplot2",
    "ragg", "RColorBrewer", "sf", "stats", "terra", "tidyterra", "VGAM", "withr (>= 2.5.0)",
    "DEoptim", "dplyr", "fs", "igraph", "purrr", ## LandMine.Rmd
    "PredictiveEcology/LandR@development (>= 1.1.0.9003)",
    "PredictiveEcology/LandWebUtils@development (>= 1.0.3.9052)", ## landmine_start_cells(), masked first step
    "PredictiveEcology/pemisc@development",
    "PredictiveEcology/SpaDES.tools@development (>= 2.1.2.9000)"
  ),
  parameters = rbind(
    defineParameter("biggestPossibleFireSizeHa", "numeric", 1e6, 1e4, 2e6,
                    "An upper limit, in hectares, of the truncated Pareto distribution of fire sizes"),
    defineParameter("burnInitialTime", "numeric", start(sim, "year") + 1, NA, NA,
                    "This describes the simulation time at which the first burn event should occur"),
    defineParameter("fireTimestep", "integer", 1L, NA, NA,
                    "This describes the simulation time interval between burn events"),
    defineParameter("kBest", "numeric", NULL, NA, NA,
                    paste("Shape of the truncated Pareto distribution fire sizes are drawn from",
                          "(`VGAM::rtruncpareto()`). `NULL` (the default) fits it at init with",
                          "`LandWebUtils::landmine_estimate_kBest()`; see `useSeed`.",
                          "A single positive number is used as given, and the fit is skipped.",
                          "The fitted value depends on `biggestPossibleFireSizeHa`: refit it when that changes.")),
    defineParameter("maxReburns", "integer", c(1L, 20L), 1L, 500L,
                    paste("Number of attempts to burn fires that don't reach their target fire size.",
                          "Reburning occurs in two phases, hence accepting a parameter value of length 2.",
                          "In the first phase, fires that did not reach their target size are reignited",
                          "from new pixels within the FRI zone, so they are less likely to continue",
                          "being stuck in a region with sinuous fires or discontinuous fuels.",
                          "If, after `maxReburns[1]` attempts, there are still fires that haven't reached",
                          "their target size, the second reburn phase is attempted.",
                          "After recording the the pixels that *did* burn in phase one,",
                          "*new* fires are ignited, whose target sizes are set equal the difference",
                          "between the previous target and the previously burned area. Repeats up to `maxReburns[2]` times.",
                          "This results in additional (smaller) fires, but since the purpose of LandMine",
                          "is to replicate area burned per year to achieve LTHFC, this is an acceptable compromise.")),
    defineParameter("maxRetriesPerID", "integer", 4L, 0L, 299L,
                    paste("Number of additional attempts ('jumps') that will be made per firelet ID, before abandoning.",
                          "See `?SpaDES.tools::spread2`.",
                          "NOTE: increasing this value results in longer simulation times when firelets get 'stuck',",
                          "but higher values are needed to achive larger fire sizes with discontinuous fuels.")),
    defineParameter("minPropBurn", "numeric", 0.90, 0.00, 1.00,
                    "Minimum proportion burned pixels to use when triggering warnings about simulated fires."),
    defineParameter("mixedType", "numeric", 2, 1, 2,
                    paste("How to define mixed stands: 1 for any species admixture;",
                          "2 for deciduous > conifer. See ?vegTypeMapGenerator.")),
    defineParameter("mode", "character", "single", NA, NA,
                    paste("use 'single' to run part of a landscape simulation;",
                          "use 'multi' to run as part of postprocessing multiple simulation runs.")),
    defineParameter("optimParsRowID", "integer", 1L, 1L, NA,
                    paste("which set of optimization parameter values to use for simulating fire spread,",
                          "specified by row number of the `LandMine_DEoptim_params.csv` file.",
                          "Row 1 is the 120 m fit, and is the default at EVERY resolution:",
                          "it scores as well as the 240 m fit on the 240 m landscape (0.70 vs",
                          "0.81, 0.33 pooled sd) with a fifth of the variance, while the 240 m",
                          "fit is much worse at 120 m (1.78 vs 0.61, 4.91 sd). The 120 m fit is",
                          "also far better determined: repeat runs land within 4.6% of the",
                          "search interval, against 24.8% at 240 m.",
                          "`2L` is the 240 m fit, retained for reference. Rows fitted before",
                          "2026-08 were removed: they used a different objective (a size penalty",
                          "that never fired, a constant perimeter:area target, and fire sizes in",
                          "pixels rather than hectares) and are not comparable. They remain in",
                          "git history.")),
    defineParameter("reps", "integer", NA_integer_, 1L, NA_integer_,
                    paste("number of replicates/runs per study area when running in 'multi' mode.")),
    defineParameter("ROSother", "integer", 30L, NA, NA,
                    paste0("default ROS value for non-forest vegetation classes.",
                           "this is needed when passing a modified `ROSTable`, e.g. using log-transformed values.")),
    defineParameter("ROStype", "character", "default", NA, NA,
                    "One of 'default' or 'burny'."),
    defineParameter("sppEquivCol", "character", "LandWeb", NA, NA,
                    paste("The column in `sim$sppEquiv` data.table to use as a naming convention.",
                          "LandMine's fuel types are keyed on the LandWeb species groups: Init() and",
                          "`LandWebUtils::landmine_fire_ros()` read the `LandWeb` column directly,",
                          "so species must be named by that column.")),
    defineParameter("sppEquivColFuel", "character", NA_character_, NA, NA,
                    paste("Column of `sim$sppEquiv` that groups the simulated species (`sppEquivCol`) for",
                          "fuel typing. When set, cohorts are recoded to these groups before the leading",
                          "vegetation type is decided, so biomass is summed within a group, and each group's",
                          "fuel type is looked up in `LandWebUtils::landmine_fuel_types()`, whose names the",
                          "groups must use (LandWeb's reporting groups). For species simulated separately:",
                          "the leading type of a stand of jack pine 35%, lodgepole pine 25% and black spruce",
                          "40% is then pine, as when the pines were one simulated group. `NA` (the default)",
                          "types fuel from the simulated species' names (`LandWebUtils::landmine_known_species()`).")),
    defineParameter("useSeed", "integer", NULL, NA, NA,
                    paste("Seed for the `kBest` fit only. The fit's objective draws random fire sizes,",
                          "so unseeded fits differ between replicates.",
                          "`NULL` (the default) fits from the simulation's random stream.",
                          "An integer fits on its own stream, from `set.seed(useSeed)` with R's default",
                          "generator, then restores the simulation's stream: the same seed gives the same",
                          "`kBest` in any session, and fires still vary between replicates.",
                          "Ignored when `kBest` is supplied.")),
    defineParameter("vegLeadingProportion", "numeric", 0.8, 0, 1,
                    "a number that define whether a species is leading for a given pixel"),
    defineParameter(".plotInitialTime", "numeric", start(sim, "year") + 1, NA, NA,
                    "This describes the simulation time at which the first plot event should occur"),
    defineParameter(".plotInterval", "numeric", 1, NA, NA,
                    "This describes the simulation time interval between plot events"),
    defineParameter(".plots", "character", c("png", "screen"), NA, NA,
                    paste("Passed to `types` in `Plots` (see `?Plots`). There are a few plots that are made within this module, if set.",
                          "Note that plots (or their data) saving will ONLY occur at `end(sim)`.",
                          "If `NA`, plotting is turned off completely (this includes plot saving).")),
    defineParameter(".saveInitialTime", "numeric", NA, NA, NA,
                    "This describes the simulation time at which the first save event should occur"),
    defineParameter(".saveInterval", "numeric", NA, NA, NA,
                    "This describes the simulation time interval between save events"),
    defineParameter(".studyAreaName", "character", "test", NA, NA,
                    "Human-readable name for the study area used - e.g., a hash of the study",
                    "area obtained using `reproducible::studyAreaName()`"),
    defineParameter(".useCache", "logical", FALSE, NA, NA,
                    paste("Should this entire module be run with caching activated?",
                          "This is generally intended for data-type modules,",
                          "where stochasticity and time are not relevant")),
    defineParameter(".unitTest", "logical", getOption("LandR.assertions", TRUE), NA, NA,
                    "Some functions can have internal testing. This will turn those on or off, if any exist."),
    defineParameter(".useParallel", "numeric", 2, NA, NA,
                    paste("Used in burning. Will be passed to `data.table::setDTthreads()`.",
                          "NOTE: use `.useParallel <= 2` as the additonal RAM overhead too high given marginal speedup."))
  ),
  inputObjects = bindrows(
    expectsInput("cohortData", "data.table",
                 desc = paste("Columns: B, pixelGroup, speciesCode (as a factor of the names), age.",
                              "indicating several features about the current vegetation of stand."),
                 sourceURL = NA),
    expectsInput("fireReturnInterval", "SpatRaster",
                 desc = paste("A raster layer that is a factor raster, with at least 1 column called",
                              "`fireReturnInterval`, representing the fire return interval in years."),
                 sourceURL = NA),
    expectsInput("pixelGroupMap", "SpatRaster",
                 desc = "Pixels with identical values share identical stand features",
                 sourceURL = NA),
    expectsInput("rasterToMatch", "SpatRaster",
                 desc = paste("a raster of the `studyArea` to use as a template raster",
                              "(resolution, projection, etc.) for all other rasters in the simulation."),
                 sourceURL = NA),
    expectsInput("ROSTable", "data.table",
                 desc = paste("A data.table with 3 columns, 'age', 'leading', and 'ros'.",
                              "The values under the 'age' column can be 'mature', 'immature',",
                              "'young' and compound versions of these, e.g., 'immature_young'",
                              "which can be used when 2 or more age classes share same 'ros'.",
                              "'leading' should be vegetation type.",
                              "'ros' gives the rate of spread values for each age and type."),
                 sourceURL = NA),
    expectsInput("flammableMap", "SpatRaster",
                 desc = paste("A raster layer, with 0, 1 and NA, where 1 indicates areas",
                              "that are flammable, 0 not flammable (e.g., lakes)",
                              "and NA not applicable (e.g., masked)")),
    expectsInput("rstTimeSinceFire", "SpatRaster",
                 desc = "a time since fire raster layer",
                 sourceURL = NA),
    expectsInput("species", "data.table",
                 desc = "Columns: species, speciesCode, Indicating several features about species",
                 sourceURL = NA),
    expectsInput("sppColorVect", "character",
                 desc = "named character vector of hex colour codes corresponding to each species",
                 sourceURL = NA),
    expectsInput("sppEquiv", "data.table",
                 desc = paste("Multi-columned data.table indicating species name equivalencies.",
                              "Must have a `LandWeb` column. Default is `LandR::sppEquivalencies_CA`",
                              "with the LandWeb species groups added by `LandWebUtils::landweb_sppEquiv()`."),
                 sourceURL = NA),
    expectsInput("studyArea", "SpatVector",
                 desc = paste("multipolygon, typically buffered around an area of interest",
                              "(i.e., `studyAreaReporting`) to use for simulation.",
                              "Defaults to an area in Southwestern Alberta, Canada."),
                 sourceURL = NA),
    expectsInput("studyAreaReporting", "sf",
                 desc = paste("multipolygon (typically smaller/unbuffered than `studyArea`)",
                              "to use for plotting/reporting.",
                              "Defaults to an area in Southwestern Alberta, Canada."),
                 sourceURL = NA)
  ),
  outputObjects = bindrows(
    createsOutput("fireInitialTime", "numeric", paste(
      "The initial event time of the burn event.",
      "This is simply a reassignment from `P(sim)$burnInitialTime`.")
    ),
    createsOutput("fireSizes", "list", paste(
      "A list of data.tables, one per burn event, with `size`, `maxSize` and the fire-identity",
      "columns `fireID`, `attempt` and `targetSize`.",
      "`size` and `maxSize` are the actual and expected sizes burned.",
      "`fireID` is issued per burn YEAR, so (rep, year, fireID) identifies one fire; rows",
      "sharing it are the pieces that fire was burned in, and are NOT necessarily contiguous.",
      "`attempt` is the reburn round that produced the row, and `targetSize` the ORIGINAL",
      "target, constant across a fire's rows.",
      "NOTE: `maxSize` is NOT an independent record of the target. When a fire stalls, the",
      "retry loop rewrites its `maxSize` to the area that did burn and issues the shortfall",
      "as new fires, so `size == maxSize` by construction and cannot be used as evidence",
      "that fires reach their targets; stalling shows up in the fire COUNT instead.",
      "Named by simulation year, so `rbindlist(sim$fireSizes, idcol = 'year')` gives a",
      "`year` column carrying the actual year (as character) rather than a 1..n counter.",
      "A burn year with no fires has a zero-row table with the same columns, so it adds no rows.")
    ),
    createsOutput("fireReturnInterval", "SpatRaster", paste(
      "The input `fireReturnInterval`, coerced to integer and with zero-valued pixels set to `NA`.",
      "It is NOT masked to flammable pixels or to `studyArea`, so the FRI summaries can report",
      "how much of each zone is flammable and inside the study area. Fires are ignited and",
      "counted on an internal copy masked to both.")
    ),
    createsOutput("fireReturnIntervalsByPolygonNumeric", "numeric", paste(
      "A vector of the fire return intervals, ordered by the numeric representation of polygon ID")
    ),
    createsOutput("fireTimestep", "numeric", paste(
      "The number of time units between successive fire events in a fire module.")
    ),
    createsOutput("friSummary", "data.table", "summary fire return interval table"),
    createsOutput("friDiagnostics", "data.table", paste(
      "per-FRI-zone attainment diagnostics: achieved/target ratio over the BURNABLE area,",
      "the same ratio computed the way `friSummary` does it, the share of each zone that",
      "lies inside the study area, and the structural measurements that tell the failure",
      "modes apart (flammable fraction, patch structure, cohort coverage)."
    )),
    createsOutput("kBest", "numeric", paste(
      "Shape of the truncated Pareto distribution fire sizes are drawn from (`rtruncpareto`):",
      "the `kBest` parameter when supplied, otherwise fitted at init (see `useSeed`).")
    ),
    createsOutput("numFiresPerYear", "numeric", paste(
      "The average number of fires per year, by fire return interval level on `rstCurrentBurn`.")
    ),
    createsOutput("rstCurrentBurn", "SpatRaster", paste(
      "A raster layer, produced at each timestep, where each",
      "pixel is either 1 or 0 indicating burned or not burned.")
    ),
    createsOutput("burnMap", "SpatRaster", "Cumulative number of times a pixel has burned"),
    createsOutput("sppEquiv", "data.table", paste("Same as input, but with new column, `LandMine`."))
  )
))

doEvent.LandMine <- function(sim, eventTime, eventType, debug = FALSE) {
  if (eventType == "init") {
    ### check for more detailed object dependencies:
    ### (use `checkObject` or similar)

    # do stuff for this event
    #  ff package, used in SpaDES.tools::spread2, doesn't always set this correctly.
    options(fftempdir = tempdir())
    sim <- EstimateTruncPareto(sim)
    sim <- Init(sim)

    # schedule future event(s)
    if (P(sim)$mode == "single") {
      sim <- scheduleEvent(sim, P(sim)$burnInitialTime, "LandMine", "Burn", 2.5)
      sim <- scheduleEvent(sim, P(sim)$.plotInitialTime, "LandMine", "plot")
      sim <- scheduleEvent(sim, end(sim), "LandMine", "plot")
      sim <- scheduleEvent(sim, end(sim), "LandMine", "summarySingle")
    } else if (P(sim)$mode == "multi") {
      sim <- scheduleEvent(sim, start(sim), "LandMine", "summaryMulti")
    }
  } else if (eventType == "plot") {
    sim <- plotFn(sim)
    sim <- scheduleEvent(sim, time(sim) + P(sim)$.plotInterval, "LandMine", "plot")
  } else if (eventType == "Burn") {
    sim <- Burn(sim)
    sim <- scheduleEvent(sim, time(sim) + P(sim)$fireTimestep, "LandMine", "Burn", 2.5)
  } else if (eventType == "summarySingle") {
    sim <- SummarizeFRIsingle(sim)
  } else if (eventType == "summaryMulti") {
    sim <- SummarizeFRImulti(sim)
  } else {
    warning(paste("Undefined event type: '", current(sim)[1, "eventType", with = FALSE],
                  "' in module '", current(sim)[1, "moduleName", with = FALSE], "'", sep = ""))
  }
  return(invisible(sim))
}

### initialization
EstimateTruncPareto <- function(sim, verbose = getOption("LandR.verbose", TRUE)) {
  ## A supplied shape is used as given: no fit, so init draws no random numbers.
  kBest <- P(sim)$kBest
  if (!is.null(kBest) && !isTRUE(is.na(kBest))) {
    if (!is.numeric(kBest) || length(kBest) != 1L || !is.finite(kBest) || kBest <= 0) {
      stop("LandMine: `kBest` must be a single positive number, or NULL to fit it.", call. = FALSE)
    }
    sim$kBest <- kBest
    if (verbose > 0) {
      message("Truncated Pareto shape: kBest = ", format(kBest, digits = 6), " (supplied, not fitted)")
    }
    return(invisible(sim))
  }

  if (verbose > 0) {
    message("Estimate Truncated Pareto parameters")
  }

  ## Promoted to LandWebUtils: fits the truncated-Pareto shape to Dave Andison's "95% of the
  ## area is in 5% of the fires" rule of thumb -- deliberately a rule of thumb, not a fit to
  ## NBAC/NFDB. The module previously carried the two superseded versions of that rule as
  ## commented-out code; they are recorded in the function's documentation instead.
  ## The objective draws 1e6 fire sizes per evaluation, so the fit is noisy: over 100 seeds at
  ## `biggestPossibleFireSizeHa = 3e5`, kBest ran 0.628-0.683, a mean fire size of 115-183 ha.
  upper <- P(sim)$biggestPossibleFireSizeHa
  seed <- P(sim)$useSeed
  seeded <- !is.null(seed) && !isTRUE(is.na(seed))
  sim$kBest <- if (seeded) {
    ## On its own stream, put back as it was afterwards, so the draws that follow are the ones
    ## they would have been without a fit. R's default generator, not the session's (parallel
    ## workers may run L'Ecuyer-CMRG), so a seed gives the same kBest in any session.
    withr::with_seed(
      seed,
      LandWebUtils::landmine_estimate_kBest(biggestPossibleFireSizeHa = upper),
      .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection"
    )
  } else {
    ## from the simulation's random stream, as before `useSeed` was read
    LandWebUtils::landmine_estimate_kBest(biggestPossibleFireSizeHa = upper)
  }
  if (verbose > 0) {
    message("Truncated Pareto shape: kBest = ", format(sim$kBest, digits = 6),
            if (seeded) paste0(" (fitted, useSeed = ", seed, ")") else " (fitted)")
  }

  return(invisible(sim))
}

Init <- function(sim, verbose = getOption("LandR.verbose", TRUE)) {
  ## DEBUGGING: random seed issues
  #fseed <- file.path(outputPath(sim), "seed.txt")
  #writeEventInfo(sim, fseed, append = TRUE)
  #writeRNGInfo(fseed, append = TRUE)
  ## END DEBUGGING

  if (is.null(P(sim)$maxReburns) || is.null(P(sim)$maxRetriesPerID)) {
    stop("maxReburns and maxRetries must be integer values and cannot be NULL.")
  }

  if (length(P(sim)$maxReburns) == 1) {
    P(sim, "maxReburns", "LandMine") <- rep(P(sim)$maxReburns, 2)
  }

  P(sim, "maxReburns", "LandMine") <- as.integer(P(sim, "maxReburns", "LandMine"))
  P(sim, "maxRetriesPerID", "LandMine") <- as.integer(P(sim, "maxRetriesPerID", "LandMine"))

  terra::compareGeom(sim$rasterToMatch, sim$fireReturnInterval, sim$flammableMap, sim$rstTimeSinceFire)

  ## from DEoptim fitting; see `LandWebUtils::landmine_optim_calibrate()` and LandMine.Rmd.
  ## The CSV schema and the `10^` parameter convention are defined once, in LandWebUtils.
  optimPars <- LandWebUtils::landmine_optim_unpack(
    LandWebUtils::landmine_optim_params_read(
      file.path(dataPath(sim), "LandMine_DEoptim_params.csv"),
      rowID = P(sim)$optimParsRowID
    )
  )

  mod$spawnNewActive <- optimPars$spawnNewActive
  mod$sizeCutoffs <- optimPars$sizeCutoffs

  ## 2024-10: use `sim$flammableMap` instead of `sim$fireReturnInterval` raster
  ##          to ensure coverage across entire studyArea (e.g., boundaries along grasslands)
  mod$spreadProb <- terra::rast(sim$flammableMap)
  mod$spreadProb[sim$flammableMap[] == 1] <- optimPars$spreadProb ## assign spreadProb to flammable pixels
  mod$spreadProb[is.na(sim$flammableMap[]) | sim$flammableMap[] == 0] <- switch(
    P(sim)$ROStype,
    burny = optimPars$spreadProb, ## non-flammable pixels *can* spread fire (but won't count as burned pixels for fire stats)
    NA_real_ ## non-flammable pixels don't have a spreadProb value (i.e., can't spread)
  )
  mod$spreadProb <- terra::mask(mod$spreadProb, sim$studyArea) ## mask only; don't crop

  sim$fireSizes <- list()

  ## `sim$fireReturnInterval` stays as supplied apart from these two normalisations: it is NOT
  ## masked to flammable pixels or to `studyArea`. The FRI summaries need each zone's whole
  ## extent to report `pctFlam` and `pctInStudyArea`; the fire code uses the masked copy
  ## `mod$fireReturnIntervalMasked` built below. A zero means "no interval", so it becomes NA
  ## here, or the summaries would report a zone with a target interval of 0 years.
  if (!is.integer(sim$fireReturnInterval[])) {
    sim$fireReturnInterval[] <- as.integer(sim$fireReturnInterval[])
  }
  zeroFRI <- which(sim$fireReturnInterval[] == 0L)
  if (length(zeroFRI) > 0) {
    sim$fireReturnInterval[zeroFRI] <- NA_integer_
  }

  if (verbose > 0) {
    message("Initializing fire maps")
  }
  sim$fireTimestep <- P(sim)$fireTimestep
  sim$fireInitialTime <- P(sim)$burnInitialTime

  if (verbose > 0) {
    message("Determine mean fire size and per-zone ignition budget...")
  }
  ## Promoted to LandWebUtils: masks zero-FRI and non-flammable pixels out of the raster,
  ## tabulates pixels per FRI zone, and converts to expected fires/yr
  ## (`(area / meanFireSize) / FRI`). Unit-tested there for the ORDERING CONTRACT that the
  ## reburn loop below consumes POSITIONALLY via `numFiresThisPeriod[.GRP]`: `terra::freq()`
  ## sorts ascending, the NA row is appended last, and that entry is NA-VALUED so `na.omit()`
  ## drops it (an NA *name* alone would not). Break any one and zones silently receive each
  ## other's fire counts. Masking here is also why non-flammable pixels -- and now pixels outside
  ## the study area -- can never be ignition locations: the start-cell pool is built from this
  ## same raster.
  ## `studyArea` matters as much as `flammableMap` here, and for the same reason. `ROSmap` and
  ## `mod$spreadProb` are both masked to it, so a fire ignited outside burns its own start cell
  ## and spreads no further -- yet the supplied `fireReturnInterval` overhangs the polygon, so
  ## unmasked, those pixels inflate each zone's area and therefore its expected fires per year,
  ## AND enter the start-cell pool. On WesternAlbertaUpland that allocated 2,918 fires/yr
  ## against a correct 2,015: 31% of every year's ignitions aimed at unburnable ground, with one
  ## zone (99.95% outside) over-allocated 2,008-fold.
  ##
  ## The masked raster is kept in `mod`, NOT written back to `sim$fireReturnInterval`. Writing it
  ## back made every zone look 100% flammable and 100% inside the study area to
  ## `landmine_fri_metrics()` (`pctFlam`, `pctInStudyArea`), because those are measured on the
  ## raster the summaries read. Everything that ignites, spreads or counts fire uses this copy.
  ignitionBudget <- LandWebUtils::landmine_ignition_budget(
    fireReturnInterval = sim$fireReturnInterval,
    flammableMap = sim[["flammableMap"]],
    kBest = sim$kBest,
    biggestPossibleFireSizeHa = P(sim)$biggestPossibleFireSizeHa,
    studyArea = sim$studyArea
  )
  mod$fireReturnIntervalMasked <- ignitionBudget$fireReturnInterval
  sim$fireReturnIntervalsByPolygonNumeric <- ignitionBudget$fireReturnIntervalsByPolygonNumeric
  sim$numFiresPerYear <- ignitionBudget$numFiresPerYear

  sim$rstCurrentBurn <- terra::rast(mod$fireReturnIntervalMasked) ## creates no-value raster
  sim$rstCurrentBurn[] <- 0L
  if (verbose > 0) {
    message("6: ", Sys.time())
  }

  mod$areaBurnedOverTime <- data.frame(
    time = numeric(0),
    nPixelsBurned = numeric(0),
    haBurned = numeric(0),
    FRI = numeric(0)
  )

  ## knownSpecies needs to use 'LandWeb' column, not 'LandR'!
  mod$knownSpecies <- LandWebUtils::landmine_known_species()
  if (is.na(P(sim)$sppEquivColFuel)) {
    sim$sppEquiv[, LandMine := mod$knownSpecies[LandWeb]]
  } else {
    ## fuel groups (see Burn()): every group needs a fuel type
    mod$fuelGroups <- LandWebUtils::sppEquiv_groups(sim$sppEquiv, P(sim)$sppEquivCol, P(sim)$sppEquivColFuel)
    groups <- mod$fuelGroups$groups[[mod$fuelGroups$col]]
    noFuel <- setdiff(groups, names(LandWebUtils::landmine_fuel_types()))
    if (length(noFuel)) {
      stop("LandMine: no fuel type in LandWebUtils::landmine_fuel_types() for `",
           P(sim)$sppEquivColFuel, "` group(s): ", paste(noFuel, collapse = ", "), ".", call. = FALSE)
    }
    mod$fuelColors <- LandR::sppColors(mod$fuelGroups$groups, mod$fuelGroups$col,
                                       newVals = "Mixed", palette = "Accent")
  }

  return(invisible(sim))
}

### plot events
plotFn <- compiler::cmpfun(function(sim) {
  if (time(sim) == P(sim)$.plotInitialTime) {
    ## the zones as supplied, not the masked copy the fires use: the flammability panel beside
    ## it shows which parts can burn, and this matches the LTHFC map the summaries write.
    gg_fri <- ggplot() +
      tidyterra::geom_spatraster(data = terra::as.factor(sim$fireReturnInterval)) +
      tidyterra::scale_fill_terrain_d() +
      tidyterra::geom_spatvector(data = sim$studyAreaReporting, fill = NA, linewidth = 1.5) +
      ggtitle("Fire Return Interval (i.e., LTHFC)") +
      theme_minimal()

    gg_flm <- ggplot() +
      tidyterra::geom_spatraster(data = terra::as.factor(sim$flammableMap)) +
      tidyterra::scale_fill_whitebox_d(palette = "bl_yl_rd") +
      tidyterra::geom_spatvector(data = sim$studyAreaReporting, fill = NA, linewidth = 1.5) +
      ggtitle("Landscape flammability") +
      theme_minimal()

    if ("png" %in% P(sim)$.plots) {
      f_gg_fri <- file.path(figurePath(sim), "LandMine_fireReturnInterval.png")
      ggsave(f_gg_fri, gg_fri, device = ragg::agg_png)
      sim <- registerOutputs(f_gg_fri)

      f_gg_flm <- file.path(figurePath(sim), "LandMine_flammableMap.png")
      ggsave(f_gg_flm, gg_flm, device = ragg::agg_png)
      sim <- registerOutputs(f_gg_flm)
    }

    if ("screen" %in% P(sim)$.plots) {
      print(cowplot::plot_grid(gg_fri, gg_flm))
    }
  } else {
    gg_abot <- mod$gg_areaBurnedOverTime +
      ggtitle("Current area burned (ha)")

    rcbc <- sim$burnMap
    rcbc[!is.na(sim$rstCurrentBurn) & sim$rstCurrentBurn == 0 &
           sim$burnMap == 0] <- 0L

    gg_cbc <- ggplot() +
      tidyterra::geom_spatraster(data = rcbc) +
      tidyterra::scale_fill_princess_c(palette = "maori") +
      tidyterra::geom_spatvector(data = sim$studyAreaReporting, fill = NA, linewidth = 1.5) +
      ggtitle(sprintf("Cumulative Fire Map (t = %d)", time(sim))) +
      theme_minimal()

    if ("png" %in% P(sim)$.plots) {
      f_gg_cbc <- file.path(figurePath(sim), sprintf("LandMine_cumulative_burn_map_%04d.png", time(sim)))
      ggsave(f_gg_cbc, gg_cbc, device = ragg::agg_png)
      sim <- registerOutputs(f_gg_cbc)
    }

    if ("screen" %in% P(sim)$.plots) {
      print(cowplot::plot_grid(gg_abot, gg_cbc))
    }
  }

  # ! ----- STOP EDITING ----- ! #
  return(invisible(sim))
})

### burn events
Burn <- compiler::cmpfun(function(sim, verbose = getOption("LandR.verbose", TRUE)) {
  ## DEBUGGING: random seed issues
  #fseed <- file.path(outputPath(sim), "seed.txt")
  #writeEventInfo(sim, fseed, append = TRUE)
  #writeRNGInfo(fseed, append = TRUE)
  ## END DEBUGGING

  sim$numFiresPerYear <- na.omit(sim$numFiresPerYear)
  ## Promoted to LandWebUtils (unit-tested: names survive the draw -- `rnbinom()` drops them,
  ## and the counts are indexed by zone below -- and the overdispersion still gives a
  ## low-rate zone its long runs of zero-fire years).
  numFiresThisPeriod <- LandWebUtils::landmine_draw_num_fires(
    sim$numFiresPerYear,
    fireTimestep = P(sim)$fireTimestep
  )
  thisYrStartCellsDT <- data.table(
    pixel = seq(terra::ncell(mod$fireReturnIntervalMasked)),
    polygonNumeric = terra::values(mod$fireReturnIntervalMasked, mat = FALSE),
    key = "polygonNumeric"
  )

  ## August 2022: reburn fires that did not meet their target size

  ## Rate of Spread
  byGroup <- !is.na(P(sim)$sppEquivColFuel)
  vegTypeMap <- if (byGroup) {
    ## leading FUEL GROUP: cohorts recoded to their groups first, so that vegTypeMapGenerator(),
    ## which sums B within a code, sums it within a group
    LandR::vegTypeMapGenerator(
      LandWebUtils::recode_cohorts(sim$cohortData, mod$fuelGroups$map),
      pixelGroupMap = sim$pixelGroupMap,
      vegLeadingProportion = P(sim)$vegLeadingProportion,
      mixedType = P(sim)$mixedType,
      sppEquiv = mod$fuelGroups$groups,
      sppEquivCol = mod$fuelGroups$col,
      colors = mod$fuelColors,
      doAssertion = P(sim)$.unitTest
    )
  } else {
    LandR::vegTypeMapGenerator(
      sim$cohortData,
      pixelGroupMap = sim$pixelGroupMap,
      vegLeadingProportion = P(sim)$vegLeadingProportion,
      mixedType = P(sim)$mixedType,
      sppEquiv = sim$sppEquiv,
      sppEquivCol = P(sim)$sppEquivCol,
      colors = sim$sppColorVect,
      doAssertion = P(sim)$.unitTest
    )
  }
  ROSmap <- terra::rast(sim$pixelGroupMap) ## empty raster as template
  ROSmap[] <- LandWebUtils::landmine_fire_ros(
    vegTypeMap = vegTypeMap,
    rstTimeSinceFire = sim$rstTimeSinceFire,
    flammableMap = sim$flammableMap,
    ROSTable = sim$ROSTable,
    sppEquiv = sim$sppEquiv,
    sppEquivCol = P(sim)$sppEquivCol,
    ROSother = P(sim)$ROSother,
    knownSpecies = mod$knownSpecies,
    fuelTypes = if (byGroup) LandWebUtils::landmine_fuel_types() else NULL,
    ROStype = P(sim)$ROStype
  )
  ROSmap <- terra::mask(ROSmap, sim$studyArea)
  ## PERFORMANCE: for the same reason as `spreadProbThisStep` below, a raster
  ## `spreadProbRel` is re-materialised by `spread2()` on *every* spread step.
  ## Numeric `spreadProbRel` requires SpaDES.tools >= 2.1.2.9000 (SpaDES.tools#106).
  ROSvals <- terra::values(ROSmap, mat = FALSE)

  ## PERFORMANCE: `spread2()` re-materialises a `SpatRaster` `spreadProb` on *every*
  ## spread step (`as.vector(spreadProb)` in SpaDES.tools' spread2.R). Because
  ## `landmine_burn1()` calls `spread2(iterations = 1L)` in a while loop, that is one
  ## O(ncell) read per step -- ~36 MB per step on a 4.5 Mpix study area. Passing a
  ## numeric vector instead is ~1.5x faster overall and bit-identical (same values, so
  ## the same cells burn). It also makes the `[<-` NA-marking below an O(k) vector
  ## write rather than an O(ncell) terra raster write.
  spreadProbThisStep <- terra::values(mod$spreadProb, mat = FALSE)

  ## A year with no ignitions draws no fire sizes, so it reaches the no-fires path below with
  ## empty vectors. `VGAM::rtruncpareto(n = 0)` warned "no non-missing arguments to max" (from
  ## `max(p)` in `qtruncpareto()`) and returned one `NA`, not an empty vector; rounding that
  ## `NA` to pixels then drew one `runif()`, so skipping both changes later draws for a seed.
  fireSizesInPixels <- numeric(0)
  if (sum(numFiresThisPeriod) > 0) {
    ## If fire sizes are in hectares, must adjust based on resolution of maps
    ##  NOTE: round causes fires < 0.5 pixels to NOT EXIST ...
    ##        e.g., 3.25 ha fires are "not detectable" if resolution is 6.25 ha
    fireSizesThisPeriod <- VGAM::rtruncpareto(
      n = sum(numFiresThisPeriod),
      lower = 1,
      upper = P(sim)$biggestPossibleFireSizeHa,
      shape = sim$kBest
    )

    ## Because annual number of fires includes fires <6.25 ha, sometimes this will round down to 0 pixels.
    ##   This calculation makes that probabilistic.
    ## Promoted to LandWebUtils (unit-tested: the rounding preserves E[pixels], which is the
    ## entire reason it is probabilistic, and exact pixel multiples never round up).
    fireSizesInPixels <- LandWebUtils::landmine_sizes_to_pixels(
      fireSizesThisPeriod,
      pixelAreaHa = prod(res(sim$flammableMap)) / 1e4
    )
  }

  firesList <- fireSizes <- list()
  maxOrder <- 0L
  iter <- 1L

  ## Fire identity, carried through every reburn round so `fireSizes` can be collapsed back to
  ## one row per FIRE (LandWebUtils::landmine_fire_attainment()). Needed because `size` and
  ## `maxSize` agree on every recorded row by construction -- a stalled fire is either dropped
  ## and retried at full target, or has `maxSize` rewritten to what burned -- so a shortfall is
  ## only visible as sum(size) per fireID against its original `targetSize`.
  ## Issued per burn YEAR, so the identifying key downstream is (rep, year, fireID).
  ## These three stay positionally paired with `fireSizesInPixels` through every filter below.
  fireIDs <- seq_along(fireSizesInPixels)
  attempts <- rep(1L, length(fireSizesInPixels))
  targetSizes <- fireSizesInPixels

  ## 2024-10: normally, non-flammable pixels are NA in ROSvals and spreadProbThisStep;
  ##          except in 'burny' scenarios, where fires *can* spread through those pixels,
  ##          but aren't counted towards burn stats/summaries.
  ## PERFORMANCE: hoisted out of the reburn loop below -- `sim$flammableMap` is not
  ## modified within this event, so this is loop-invariant. It was previously recomputed
  ## every reburn iteration (two O(ncell) raster reads + a `which()` per round, and
  ## burny runs average ~6 rounds/yr).
  omitPixels <- switch(
    P(sim)$ROStype,
    burny = which(is.na(sim$flammableMap[]) | (sim$flammableMap[] == 0)),
    NULL
  )

  ## PERFORMANCE: the eligible start-cell pool is loop-invariant -- the `:=` filter is
  ## idempotent after the first pass and `thisYrStartCellsDT` is not otherwise modified --
  ## so build it ONCE rather than re-filtering and re-`na.omit()`ing every reburn round.
  ## Only the per-polygon resample has to be redone. On a 4.5 Mpix study area this is
  ## ~306 ms -> ~24 ms per round, and WesternAlbertaUpland averages ~8 rounds/yr.
  ## Verified to give the same start cells, in the same order, for the same seed: order
  ## matters because `fireSizesInPixels` is matched positionally to `thisYrStartCells`
  ## and `numFiresThisPeriod[.GRP]` depends on group order.
  ## `polygonNumeric` is read from `mod$fireReturnIntervalMasked`, which is NA on zero-FRI,
  ## non-flammable and outside-`studyArea` pixels -- so `na.omit()` alone drops every ineligible
  ## start cell, and none of those pixels is ever an ignition location. The `> 0` filter is a
  ## belt-and-braces guard for a raster that skipped the zero handling.
  ##
  ## This previously also tested `polygonNumeric %in% NA_ids`, where `NA_ids` came from
  ## `attr(na.omit(numFiresPerYear), "na.action")` -- i.e. POSITIONS compared against FRI
  ## VALUES. It was harmless only by accident (no study area has an FRI equal to one of those
  ## positions). Had it ever matched, that zone would have been dropped from `startCellPool`
  ## while remaining in `numFiresPerYear`, and the positional `.GRP` indexing below would then
  ## have silently handed every subsequent zone another zone's fire count.
  startCellPool <- na.omit(thisYrStartCellsDT)[polygonNumeric > 0]
  data.table::setkeyv(startCellPool, "polygonNumeric")

  ## The `numFiresThisPeriod[.GRP]` indexing below is POSITIONAL: it assumes the groups of
  ## `startCellPool` (keyed, so ascending `polygonNumeric`) line up 1:1 and in order with
  ## `sim$numFiresPerYear` (named by FRI, ascending from `terra::freq()`). Nothing enforces
  ## that, and a mismatch would not error -- it would quietly simulate the wrong fire regime.
  ## Assert it, so a future change to the masking, the FRI values, or the freq() ordering
  ## fails loudly here instead of producing plausible-looking wrong output.
  assertthat::assert_that(
    identical(
      as.character(startCellPool[, unique(polygonNumeric)]),
      names(sim$numFiresPerYear)
    ),
    msg = paste(
      "LandMine: start-cell pool zones do not match `numFiresPerYear` -- the positional",
      "`.GRP` indexing of `numFiresThisPeriod` would assign fire counts to the wrong FRI",
      "zones. Pool:", paste(startCellPool[, unique(polygonNumeric)], collapse = ","),
      "| numFiresPerYear:", paste(names(sim$numFiresPerYear), collapse = ",")
    )
  )

  ## 2023-09: after maxReburns, if not reaching fire size, take the last burn,
  ## and start new fire(s) to burn the remaining area until the target is achieved.
  ## Should be OK b/c LandMine replicates FRIs (i.e., area burned each year), not number of fires
  polysNeedMoreFires <- NULL ## set inside the loop; NULL when the loop body never reburns
  while (sum(numFiresThisPeriod) > 0 && (iter <= sum(P(sim)$maxReburns))) {
    ## No fire starts on a pixel `spreadProbThisStep` marks `NA`: the pool is flammable study
    ## area, so those are the pixels earlier rounds of this year burned (masked below). Starting
    ## on one burned it a second time and recorded it twice. A zone with fewer unburned pixels
    ## than fires gives the rest no start cell (`NA`); they are dropped and logged below.
    startCellsDT <- startCellPool[
      , list(cell = LandWebUtils::landmine_start_cells(
        pixel, numFiresThisPeriod[.GRP], available = !is.na(spreadProbThisStep[pixel])
      )),
      by = polygonNumeric
    ]
    thisYrStartCells <- startCellsDT$cell

    firesGT0 <- fireSizesInPixels > 0L
    noStartCell <- firesGT0 & is.na(thisYrStartCells)
    if (any(noStartCell)) {
      ## fewer unburned pixels left in the zone than fires: one machine-parseable line per zone,
      ## as for the reburn ceiling below
      unplaced <- data.table(FRI = startCellsDT$polygonNumeric[noStartCell],
                             size = fireSizesInPixels[noStartCell])[
        , list(nFires = .N, pixelsShort = sum(size)), by = "FRI"]
      for (i in seq_len(NROW(unplaced))) {
        message(sprintf(
          "reburn-no-start-cell year=%g FRI=%g nFires=%d pixelsShort=%d",
          time(sim), unplaced$FRI[i], unplaced$nFires[i], as.integer(unplaced$pixelsShort[i])
        ))
      }
      firesGT0 <- firesGT0 & !noStartCell
      if (!any(firesGT0)) {
        numFiresThisPeriod[] <- 0L ## nothing left that can burn; logged above, not as a ceiling
      }
    }
    thisYrStartCells <- thisYrStartCells[firesGT0]
    fireSizesInPixels <- fireSizesInPixels[firesGT0]
    fireIDs <- fireIDs[firesGT0]
    attempts <- attempts[firesGT0]
    targetSizes <- targetSizes[firesGT0]

    if (!all(is.na(thisYrStartCells)) && length(thisYrStartCells) > 0) {
      if (iter > 1 && iter <= P(sim)$maxReburns[1]) {
        message("Some fires did not reach their target size; reburning these fires (", iter, "/", P(sim)$maxReburns[1], ")")
      } else if (iter > P(sim)$maxReburns[1] && iter <= sum(P(sim)$maxReburns)) {
        message("Some fires did not reach their target size; starting additional fires (",
                iter - P(sim)$maxReburns[1], "/", P(sim)$maxReburns[2], ")")
      }

      if (is.numeric(P(sim)$.useParallel)) {
        a <- data.table::setDTthreads(P(sim)$.useParallel)
        message(sprintf("Burn should be using >100%% CPU (useParallel = %s)", as.character(P(sim)$.useParallel)))
      } else {
        a <- data.table::setDTthreads(1)
      }
      on.exit(data.table::setDTthreads(a), add = TRUE)

      fires <- LandWebUtils::landmine_burn1(
        mod$fireReturnIntervalMasked,
        startCells = thisYrStartCells,
        fireSizes = fireSizesInPixels,
        spreadProbRel = ROSvals,
        sizeCutoffs = mod$sizeCutoffs,
        maxRetriesPerID = P(sim)$maxRetriesPerID,
        spawnNewActive = mod$spawnNewActive,
        spreadProb = spreadProbThisStep,
        omitPixels = omitPixels
      )

      ## occasionally, `order` col drops from fires, but it's not supposed to (SpaDES.tools#74)
      if (!"order" %in% colnames(fires)) {
        fires[, order := 1:nrow(fires)]
      }
      fires[, order := order + maxOrder]

      ## occasionally, `numNeighs` col appears in fires, but it's not supposed to (SpaDES.tools#74)
      if ("numNeighs" %in% colnames(fires)) {
        set(fires, NULL, "numNeighs", NULL)
      }

      fa <- attr(fires, "spreadState")$clusterDT
      ## `spread2()` returns clusters in its own order, so identity is JOINED on the start
      ## cell rather than assigned by position; an unmatched cluster is an error there.
      fa <- LandWebUtils::landmine_attach_identity(
        fa,
        data.table(
          initialPixels = thisYrStartCells,
          fireID = fireIDs, attempt = attempts, targetSize = targetSizes
        )
      )
      fa1 <- fa[, list(numPixelsBurned = sum(size),
                       expectedNumBurned = sum(maxSize),
                       proportionBurned = sum(size) / sum(maxSize))]

      if (verbose > 0) {
        print(fa[order(maxSize)][(.N - pmin(7, NROW(fa))):.N])
        print(fa1)
      }

      fa[, maxSize := asInteger(maxSize)]

      tooSmall <- which(fa$size != fa$maxSize)
      if (length(tooSmall)) {
        tooSmallDT <- fa[tooSmall, c("initialPixels", "maxSize", "fireID", "attempt", "targetSize")]
        tooSmallDT[, attempt := attempt + 1L] ## this fire is about to be tried again
        tooSmallByPoly <- thisYrStartCellsDT[tooSmallDT, on = c(pixel = "initialPixels")]

        ## In both phases, the fires that reached target are recorded and their pixels masked in
        ## `spreadProbThisStep`. Through 1.1.0.9002 only phase 1 did this: a phase-2 round
        ## recorded only its stalled fires, so the fires that reached target in it were burned
        ## but never recorded, mapped or masked.
        firesOK <- fires[!initialPixels %in% tooSmallDT$initialPixels, ]
        firesList <- append(firesList, list(firesOK))
        fireSizes <- append(
          fireSizes, list(fa[!tooSmall, c("fireID", "attempt", "targetSize", "size", "maxSize")])
        )
        maxOrder <- max(fires$order)
        spreadProbThisStep[firesOK$pixels] <- NA_real_

        if (iter <= P(sim)$maxReburns[1]) {
          ## Promoted to LandWebUtils. Phase 1: each too-small fire keeps its FULL original
          ## target and is re-ignited from a fresh start cell.
          reburn <- LandWebUtils::landmine_reburn_budget(
            tooSmallByPoly, sim$fireReturnIntervalsByPolygonNumeric
          )
          polysNeedMoreFires <- reburn$polysNeedMoreFires
          numFiresThisPeriod <- reburn$numFiresThisPeriod
          fireSizesInPixels <- reburn$fireSizesInPixels
          fireIDs <- reburn$fireIDs
          attempts <- reburn$attempts
          targetSizes <- reburn$targetSizes
        } else {
          firesTooSmall <- fires[initialPixels %in% tooSmallDT$initialPixels, ]

          fa2 <- fa[tooSmall, c("fireID", "attempt", "targetSize", "size", "maxSize")] ## what did burn
          fa3 <- copy(fa2)                          ## track what's left to burn

          ## Consider the area that did burn as having reached target, and issue the shortfall
          ## (`fa3`) as new fires. Deliberate: LandMine replicates FRIs (area burned per year),
          ## not fire counts. Note what it does to the RECORD, though: no branch here ever writes
          ## a row with `size < maxSize`. A fire that reaches target is recorded truthfully; one
          ## that stalls is either discarded and retried at full target (the `iter <=
          ## maxReburns[1]` branch above) or recorded with its target rewritten to match (here).
          ## So `simSize == expSize` downstream in `burnSummaries_fireSizes.csv` is uninformative
          ## about target attainment -- not because the equality is fabricated (most fires really
          ## do reach target) but because a shortfall has no way to appear. The observable
          ## signature of stalling is the fire COUNT, not the shortfall. Per-fire attainment is
          ## recoverable from the identity columns:
          ## `LandWebUtils::landmine_fire_attainment(fireSizes, by = c("year", "fireID"))`.
          fa2[, maxSize := size]

          fa3[, maxSize2 := maxSize - size]
          fa3[, size := 0]
          fa3[, maxSize := maxSize2]
          set(fa3, NULL, "maxSize2", NULL)

          firesList <- append(firesList, list(firesTooSmall))
          fireSizes <- append(fireSizes, list(fa2))

          ## Promoted to LandWebUtils. Phase 2: NEW fires sized to the REMAINING shortfall
          ## (`fa3$maxSize`), assigned positionally onto the too-small rows -- both descend
          ## from the same `fa[tooSmall]` subset. The promoted function is equivalence-tested
          ## against this exact logic over randomised multi-zone inputs.
          reburn <- LandWebUtils::landmine_reburn_budget(
            tooSmallByPoly, sim$fireReturnIntervalsByPolygonNumeric,
            remainingSize = fa3$maxSize
          )
          polysNeedMoreFires <- reburn$polysNeedMoreFires
          numFiresThisPeriod <- reburn$numFiresThisPeriod
          fireSizesInPixels <- reburn$fireSizesInPixels
          fireIDs <- reburn$fireIDs
          attempts <- reburn$attempts
          targetSizes <- reburn$targetSizes
          spreadProbThisStep[firesTooSmall$pixels] <- NA_real_
        }
      } else {
        firesList <- append(firesList, list(fires))
        fireSizes <- append(
          fireSizes, list(fa[, c("fireID", "attempt", "targetSize", "size", "maxSize")])
        )

        if (length(tooSmall) == 0) {
          assertthat::assert_that(fa1$proportionBurned %==% 1)
          numFiresThisPeriod <- rep(0L, length(numFiresThisPeriod))
        } else if (isTRUE(P(sim)$.unitTest)) {
          if (any(tail(fa1$proportionBurned, 10)  < P(sim)$minPropBurn)) {
            mess <- "In 'LandMine' module 'Burn()': proportion area burned is less than 'minPropBurn'!"
            if (verbose > 0)
              message(cli::col_red(mess))
            warning(mess, call. = FALSE)
          }
        }
      }
    }

    iter <- iter + 1L
  }

  ## The loop above exits EITHER because every fire reached its target (converged) OR because
  ## it ran out of reburn attempts. Those two are indistinguishable in the log otherwise, and
  ## the second one means this year's area-burned target was abandoned unmet. Record WHERE:
  ## `polygonNumeric` is the fire-return-interval zone, so this says which FRI zones the
  ## reburn ceiling is failing to satisfy -- the thing a `maxReburns[2]` change has to fix.
  ## One machine-parseable line per zone; only emitted when the ceiling actually binds.
  ## The tabulation is promoted to LandWebUtils (unit-tested: zero-outstanding zones and the
  ## NA-FRI row are excluded, and NULL/empty input gives zero rows rather than an error --
  ## a silently wrong diagnostic would mislead the next `maxReburns` decision).
  if (sum(numFiresThisPeriod) > 0) {
    unmet <- LandWebUtils::landmine_reburn_ceiling(polysNeedMoreFires, year = time(sim))
    for (i in seq_len(NROW(unmet))) {
      message(sprintf(
        "reburn-ceiling year=%g FRI=%g nFires=%d pixelsShort=%d",
        unmet$year[i], unmet$FRI[i], unmet$nFires[i], unmet$pixelsShort[i]
      ))
    }
  }

  firesDT <- rbindlist(firesList)
  fireSizesDT <- rbindlist(fireSizes)

  ## TODO: how to best deal with no fires and their impacts on FRI & area burned calculations?
  if (nrow(firesDT) == 0) {
    message(cli::col_yellow("no fires this period!"))
    firesDT <- data.table(
      initialPixels = integer(0),
      pixels = integer(0),
      state = character(0),
      order = integer(0)
    )
  }

  ## A fire-free year records NO rows, with the columns and types of a year with fires. The
  ## placeholder was one zero-size fire with only `size` and `maxSize`: it predated the identity
  ## columns, so `rbindlist(sim$fireSizes, idcol = "year")` in burnSummaries stopped on the
  ## column-count mismatch. Before those columns it bound, but added a fire that never burned.
  if (nrow(fireSizesDT) == 0) {
    fireSizesDT <- data.table(
      fireID = integer(0),
      attempt = integer(0),
      targetSize = numeric(0),
      size = integer(0),
      maxSize = integer(0)
    )
  }

  ## Keyed by YEAR, not by position. The index was `time - burnInitialTime + 1`, which
  ## coincides with the year only when `fireTimestep` is 1: with a longer timestep the burn
  ## years are spaced out, the intervening list slots stay NULL, and `rbindlist()` drops them
  ## -- so the `idcol` this object's documentation tells users to read as the year would
  ## silently be a 1..n counter instead. A named list keeps the year attached to the data.
  sim$fireSizes[[as.character(time(sim))]] <- fireSizesDT

  sim$rstCurrentBurn[] <- 0L
  if (nrow(firesDT) > 0) {
    sim$rstCurrentBurn[firesDT$pixels] <- 1L # as.numeric(factor(firesDT$initialPixels))
  }

  if (is.null(sim$burnMap)) {
    sim$burnMap <- terra::deepcopy(sim$rstCurrentBurn) ## keeps 1s
    sim$burnMap[!is.na(sim$burnMap[])
                                 & sim$burnMap[] == 0] <- 0
  } else {
    sim$burnMap <- sim$rstCurrentBurn + sim$burnMap
  }

  currBurn <- terra::mask(sim$rstCurrentBurn, sim$studyAreaReporting)
  ## NOTE: this previously counted burned pixels with `table(currBurn[ids])[2]`, which returns
  ## NA when a zone burns COMPLETELY (only one level in the table) -- and the following
  ## `npix[is.na(npix)] <- 0` then recorded that total burn as ZERO ha. Promoted to
  ## LandWebUtils, where it counts with `sum(vals == 1)` and is unit-tested for the
  ## fully-burned, partly-burned and unburned cases.
  burnedDF <- LandWebUtils::landmine_area_burned_by_zone(
    currentBurn = currBurn,
    fireReturnInterval = mod$fireReturnIntervalMasked,
    time = as.numeric(times(sim)$current),
    pixelAreaHa = prod(res(sim$rstCurrentBurn)) / 100^2
  )
  mod$areaBurnedOverTime <- rbind(mod$areaBurnedOverTime, burnedDF)
  mod$gg_areaBurnedOverTime <- landmine_plot_areaBurnedOverTime(mod$areaBurnedOverTime)

  if (time(sim) == end(sim)) {
    fgg_areaBurnedOverTime <- file.path(figurePath(sim), "LandMine_areaBurnedOverTime.png")
    ggsave(fgg_areaBurnedOverTime, mod$gg_areaBurnedOverTime, device = ragg::agg_png)
    sim <- registerOutputs(fgg_areaBurnedOverTime)
  }

  return(invisible(sim))
})

### summary events
SummarizeFRIsingle <- function(sim) {
  studyAreaName <- P(sim)$.studyAreaName

  flammableMap <- sim[["flammableMap"]]   ## SpatRaster
  lthfc <- sim[["fireReturnInterval"]]    ## SpatRaster
  pixelRes <- res(sim[["rasterToMatch"]]) ## c(240, 240)

  meanAnnualCumulBurnMap <- sim[["burnMap"]] / (end(sim) - start(sim))

  ## sanity check
  compareGeom(flammableMap, lthfc, meanAnnualCumulBurnMap, res = TRUE)

  ## Promoted to LandWebUtils: this block was duplicated VERBATIM in the single- and
  ## multi-mode summaries, so the two could silently diverge. It is now one unit-tested
  ## function (covering the non-flammable masking, the never-burned -> Inf case, and the
  ## implicit contract that the NA masks of `lthfc` and the burn map agree).
  ##
  ## `studyArea` is what keeps unburnable pixels OUT of the denominator: `ROSmap` and
  ## `mod$spreadProb` are both masked to it, so a pixel outside cannot be ignited or spread
  ## into, while `sim$fireReturnInterval` is deliberately left unmasked (see Init()) and
  ## overhangs the polygon. Without this, every such pixel inflates its zone's achieved
  ## interval -- on WesternAlbertaUpland that was 29.4% of flammable zone pixels, and made two
  ## zones look as though they under-burned by 3.5x and 12.2x when in fact every zone was within
  ## 0.90-1.07 of its target. The unmasked raster is what lets `landmine_fri_metrics()` report
  ## each zone's flammable share (`pctFlam`) and its share inside the study area
  ## (`pctInStudyArea`), and the uncorrected `ratioUnmasked` beside `ratio`.
  sim$friSummary <- LandWebUtils::landmine_fri_summary(
    lthfc = lthfc,
    flammableMap = flammableMap,
    meanAnnualCumulBurnMap = meanAnnualCumulBurnMap,
    studyAreaName = studyAreaName,
    studyArea = sim$studyArea
  )

  ## per-zone attainment diagnostics: a CSV a developer can diff between runs, two figures,
  ## and a one-line verdict, so nobody has to read this log to learn a zone missed its target.
  sim$friDiagnostics <- LandWebUtils::landmine_fri_metrics(
    lthfc = lthfc,
    flammableMap = flammableMap,
    meanAnnualCumulBurnMap = meanAnnualCumulBurnMap,
    studyAreaName = studyAreaName,
    pixelAreaHa = prod(pixelRes) / 1e4,
    studyArea = sim$studyArea,
    nYears = end(sim) - start(sim)
  )

  fDiag <- file.path(outputPath(sim), "LandMine_FRI_diagnostics.csv")
  fwrite(sim$friDiagnostics, fDiag)
  sim <- registerOutputs(fDiag)

  message(LandWebUtils::landmine_fri_verdict(sim$friDiagnostics))

  if ("png" %in% P(sim)$.plots) {
    fggFriZones <- file.path(figurePath(sim), "LandMine_FRI_zones_diagnostic.png")
    ggsave(fggFriZones, LandWebUtils::landmine_plot_fri_zones(
      lthfc, sim$friDiagnostics, studyAreaName
    ), height = 7, width = 12, device = ragg::agg_png)
    sim <- registerOutputs(fggFriZones)

    fggFriDrivers <- file.path(figurePath(sim), "LandMine_FRI_drivers.png")
    ggsave(fggFriDrivers, LandWebUtils::landmine_plot_fri_drivers(
      sim$friDiagnostics, studyAreaName
    ), height = 5, width = 12, device = ragg::agg_png)
    sim <- registerOutputs(fggFriDrivers)
  }

  f <- file.path(outputPath(sim), paste0("LandMine_FRI_summary.csv"))
  fwrite(sim$friSummary, f)
  sim <- registerOutputs(f)

  ## LTHFC/FRI polygons
  ggFriPolys <- landmine_plot_LTHFC(lthfc, studyAreaName) ## rasterVis::levelplot

  if ("png" %in% P(sim)$.plots) {
    fggFriPolys <- file.path(figurePath(sim), "LandMine_LTHFC_map.png")

    ## NOTE: this is a rasterVis::levelplot (not ggplot)
    ragg::agg_png(fggFriPolys, height = 1000, width = 1000)
    print(ggFriPolys)
    dev.off()

    sim <- registerOutputs(fggFriPolys)
  }

  ## expected vs simulated fire return intervals
  ggFriExpVsSim <- landmine_plot_FRI(sim$friSummary)

  if ("png" %in% P(sim)$.plots) {
    fggFriExpVsSim <- file.path(figurePath(sim), "LandMine_FRI_exp_vs_sim.png")
    ggsave(fggFriExpVsSim, ggFriExpVsSim, height = 10, width = 10, device = ragg::agg_png) ## NOTE: keep square aspect ratio
    sim <- registerOutputs(fggFriExpVsSim)
  }

  return(invisible(sim))
}

SummarizeFRImulti <- function(sim) {
  studyAreaName <- P(sim)$.studyAreaName

  allReps <- P(sim)$reps
  flammableMap <- NULL
  lthfc <- NULL
  pixelRes <- NULL

  burnMaps <- lapply(allReps, function(rep) {
    message(paste("loading simulation data for rep", rep, "..."))
    fsim <- findSimFile(outputPath(sim), rep)

    tmpSim <- suppressMessages(loadSimList(fsim))

    if (rep == 1L) {
      ## all reps have same flammable + LTHFC maps. Reps saved before LandMine 1.0.14 hold the
      ## MASKED interval raster, so their `pctFlam` and `pctInStudyArea` read 100.
      flammableMap <<- tmpSim[["flammableMap"]]   ## SpatRaster
      lthfc <<- tmpSim[["fireReturnInterval"]]    ## SpatRaster
      pixelRes <<- res(tmpSim[["rasterToMatch"]]) ## c(240, 240)

      ## sanity check
      compareGeom(tmpSim[["fireReturnInterval"]],
                  tmpSim[["flammableMap"]],
                  tmpSim[["burnMap"]],
                  res = TRUE)
    }

    ## mean annual cumulative burn map
    tmpSim[["burnMap"]] / (end(tmpSim) - start(tmpSim))
  }) |>
    terra::c() |>
    terra::app(sum, na.rm = TRUE) ## TODO: confirm c() and app() replaces stack() and calc()

  meanAnnualCumulBurnMap <- burnMaps / length(allReps)

  ## Promoted to LandWebUtils: this block was duplicated VERBATIM in the single- and
  ## multi-mode summaries, so the two could silently diverge. It is now one unit-tested
  ## function (covering the non-flammable masking, the never-burned -> Inf case, and the
  ## implicit contract that the NA masks of `lthfc` and the burn map agree).
  ##
  ## `studyArea` is what keeps unburnable pixels OUT of the denominator: `ROSmap` and
  ## `mod$spreadProb` are both masked to it, so a pixel outside cannot be ignited or spread
  ## into, while `sim$fireReturnInterval` is deliberately left unmasked (see Init()) and
  ## overhangs the polygon. Without this, every such pixel inflates its zone's achieved
  ## interval -- on WesternAlbertaUpland that was 29.4% of flammable zone pixels, and made two
  ## zones look as though they under-burned by 3.5x and 12.2x when in fact every zone was within
  ## 0.90-1.07 of its target. The unmasked raster is what lets `landmine_fri_metrics()` report
  ## each zone's flammable share (`pctFlam`) and its share inside the study area
  ## (`pctInStudyArea`), and the uncorrected `ratioUnmasked` beside `ratio`.
  sim$friSummary <- LandWebUtils::landmine_fri_summary(
    lthfc = lthfc,
    flammableMap = flammableMap,
    meanAnnualCumulBurnMap = meanAnnualCumulBurnMap,
    studyAreaName = studyAreaName,
    studyArea = sim$studyArea
  )

  ## per-zone attainment diagnostics: a CSV a developer can diff between runs, two figures,
  ## and a one-line verdict, so nobody has to read this log to learn a zone missed its target.
  sim$friDiagnostics <- LandWebUtils::landmine_fri_metrics(
    lthfc = lthfc,
    flammableMap = flammableMap,
    meanAnnualCumulBurnMap = meanAnnualCumulBurnMap,
    studyAreaName = studyAreaName,
    pixelAreaHa = prod(pixelRes) / 1e4,
    studyArea = sim$studyArea,
    nYears = end(sim) - start(sim)
  )

  fDiag <- file.path(outputPath(sim), "LandMine_FRI_diagnostics_multi.csv")
  fwrite(sim$friDiagnostics, fDiag)
  sim <- registerOutputs(fDiag)

  message(LandWebUtils::landmine_fri_verdict(sim$friDiagnostics))

  if ("png" %in% P(sim)$.plots) {
    fggFriZones <- file.path(figurePath(sim), "LandMine_FRI_zones_diagnostic_multi.png")
    ggsave(fggFriZones, LandWebUtils::landmine_plot_fri_zones(
      lthfc, sim$friDiagnostics, studyAreaName
    ), height = 7, width = 12, device = ragg::agg_png)
    sim <- registerOutputs(fggFriZones)

    fggFriDrivers <- file.path(figurePath(sim), "LandMine_FRI_drivers_multi.png")
    ggsave(fggFriDrivers, LandWebUtils::landmine_plot_fri_drivers(
      sim$friDiagnostics, studyAreaName
    ), height = 5, width = 12, device = ragg::agg_png)
    sim <- registerOutputs(fggFriDrivers)
  }

  f <- file.path(outputPath(sim), paste0("LandMine_FRI_summary_multi.csv"))
  fwrite(sim$friSummary, f)
  sim <- registerOutputs(f)

  ## LTHFC/FRI polygons
  ggFriPolys <- landmine_plot_LTHFC(lthfc, studyAreaName)

  if ("png" %in% P(sim)$.plots) {
    fggFriPolys <- file.path(figurePath(sim), "LandMine_LTHFC_map.png")
    ragg::agg_png(fggFriPolys, height = 1000, width = 1000)
    print(ggFriPolys)
    dev.off()
    sim <- registerOutputs(fggFriPolys)
  }

  ## expected vs simulated fire return intervals
  ggFriExpVsSim <- landmine_plot_FRI(sim$friSummary) +
    geom_smooth(method = "lm")

  if ("png" %in% P(sim)$.plots) {
    fggFriExpVsSim <- file.path(figurePath(sim), "LandMine_FRI_exp_vs_sim.png")
    ggsave(fggFriExpVsSim, ggFriExpVsSim, height = 10, width = 10, device = ragg::agg_png) ## NOTE: keep square aspect ratio
    sim <- registerOutputs(fggFriExpVsSim)
  }

  return(invisible(sim))
}

## .inputObjects
.inputObjects <- function(sim) {
  ## DEBUGGING: random seed issues
  # fseed <- file.path(outputPath(sim), "seed.txt")
  # writeEventInfo(sim, fseed, append = TRUE)
  # writeRNGInfo(fseed, append = TRUE)
  ## END DEBUGGING

  dPath <- asPath(inputPath(sim), 1)

  # Make random forest cover map
  mod$numDefaultPixelGroups <- 20L
  mod$numDefaultPolygons <- 4L
  numDefaultSpeciesCodes <- 2L

  if (!suppliedElsewhere("studyArea", sim)) {
    if (getOption("LandR.verbose", TRUE) > 0) {
      message("'studyArea' was not provided by user. Using a polygon in southwestern Alberta, Canada.")
    }

    sim$studyArea <- randomStudyArea(seed = 1234, size = 1e9)
  }

  if (!suppliedElsewhere("studyAreaReporting", sim)) {
    if (getOption("LandR.verbose", TRUE) > 0) {
      message("'studyAreaReporting' was not provided by user. Using the same as 'studyArea'.")
    }
    sim$studyAreaReporting <- sim$studyArea
  }

  if (is.null(sim$rasterToMatch)) {
    if (!suppliedElsewhere("rasterToMatch", sim)) {
      sim$rasterToMatch <- raster(sim$studyArea, res = 100)
      sim$rasterToMatch <- fasterize::fasterize(sf::st_as_sf(sim$studyArea), sim$rasterToMatch)
    }
  }
  ## TODO: use LandR::defineFlammable() below
  if (!suppliedElsewhere("flammableMap", sim)) {
    sim$flammableMap <- sim$rasterToMatch
    sim$flammableMap[] <- 1L  # 1 means flammable  ## TODO: use LandR::defineFlammable()
  }

  if (!suppliedElsewhere("fireReturnInterval", sim)) {
    sim$fireReturnInterval <- Cache(randomPolygons, sim$rasterToMatch,
                                    numTypes = mod$numDefaultPolygons)

    vals <- factor(sim$fireReturnInterval[],
                   levels = 1:mod$numDefaultPolygons,
                   labels = c(60, 100, 120, 250))
    sim$fireReturnInterval[] <- as.integer(as.character(vals))
  }

  ## `fireReturnInterval` is NOT masked to flammable pixels here, supplied or default:
  ## `LandWebUtils::landmine_ignition_budget()` masks the copy the fires use (see Init()), and
  ## the FRI summaries need the unmasked zones to measure each zone's flammable share.

  if (!suppliedElsewhere(sim$ROSTable)) {
    ## ROS classes and values from Table 3.2 of Andison 1996
    sim$ROSTable <- LandWebUtils::landmine_ros_table()
  }

  if (!suppliedElsewhere("pixelGroupMap", sim)) {
    sim$pixelGroupMap <- Cache(randomPolygons, sim$rasterToMatch,
                               numTypes = mod$numDefaultPixelGroups)
  }

  if (!suppliedElsewhere("rstTimeSinceFire", sim)) {
    sim$rstTimeSinceFire <- terra::rast(sim$pixelGroupMap)
    sim$rstTimeSinceFire[] <- 200L
  }

  if (!suppliedElsewhere("species", sim)) {
    sim$species <- data.table(
      species = c("Pinu_spp", "Pice_gla"), ## LandWeb species groups; see `sppEquivCol`
      speciesCode = 1:numDefaultSpeciesCodes
    )
  }

  if (!suppliedElsewhere("cohortData", sim)) {
    sim$cohortData <- data.table(
      pixelGroup = seq(mod$numDefaultPixelGroups),
      speciesCode = factor(sample(sim$species$species, size = mod$numDefaultPixelGroups, replace = TRUE)),
      B = sample(10:20, size = mod$numDefaultPixelGroups, replace = TRUE) * 100,
      age = sample(5:20, size = mod$numDefaultPixelGroups, replace = TRUE) * 10
    )
  }

  if (!suppliedElsewhere("sppColorVect", sim)) {
    sim$sppColorVect <- c("Red", "Green")
    names(sim$sppColorVect) <- sim$species$species
  }

  if (!suppliedElsewhere("sppEquiv", sim)) {
    sim$sppEquiv <- LandWebUtils::landweb_sppEquiv(LandR::sppEquivalencies_CA)
    sppNames <- LandR::equivalentName(sim$species$species, sim$sppEquiv, column = P(sim)$sppEquivCol)
    sim$sppEquiv <- sim$sppEquiv[get(P(sim)$sppEquivCol) %in% sppNames]
  }

  return(invisible(sim))
}

