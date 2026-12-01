---
title: "LandMine Manual"
subtitle: "v.1.1.0.9005"
date: "18 May 2018; updated 29 Oct 2025"
output:
  bookdown::html_document2:
    toc: true
    toc_float: true
    theme: sandstone
    number_sections: false
    df_print: paged
    keep_md: yes
editor_options:
  chunk_output_type: console
  bibliography: citations/references_LandMine.bib
citation-style: citations/ecology-letters.csl
link-citations: true
always_allow_html: true
---

# *LandMine* Module

<!-- the following are text references used in captions for LaTeX compatibility -->
(ref:LandMine) *LandMine*



:::{.rmdwarning}
This documentation is work in progress.
Please report any discrepancies or omissions at <https://github.com/PredictiveEcology/LandMine/issues>.
:::

#### Authors:

Eliot J B McIntire <eliot.mcintire@nrcan-rncan.gc.ca> [aut], Alex M. Chubaty <achubaty@for-cast.ca> [ctb, cre]
<!-- ideally separate authors with new lines, '\n' not working -->

## Module Overview

### Module summary

Landmine is a model created for simulating the natural range of variation for landscapes in the boreal forest [@Andison:1996; @Andison:1998].
It has been widely used by the public and the private sector for various purposes.
This SpaDES module is a rewrite of the fire component in native R.

### Model Differences

The current version has not yet been fully tested and compared with the original version, but there are currently several known differences:

1. Fire sizes are taken from a Truncated Pareto distribution, resulting in numerous very small fires, and few large fires;
2. Parameters have been fitted to the landscapes that are under study in the LandWeb project.

### Species and fuel types

Fire spreads at a rate (ROS) set by each pixel's fuel type and stand age class (`ROSTable`, from Table 3.2 of @Andison:1996).
A pixel's fuel type comes from its leading vegetation type, and the parameter `sppEquivColFuel` decides what that vegetation type is.

With `sppEquivColFuel` set to a column of `sim$sppEquiv` that groups the simulated species, each cohort is recoded to its group before the leading type is decided, so biomass is summed within a group.
LandWeb sets it to `"LandWebReport"`, its reporting groups, so that a stand of 35% jack pine, 25% lodgepole pine and 40% black spruce, with the species simulated separately, is led by pine, as when the pines were one simulated group.
The groups must be named as in `LandWebUtils::landmine_fuel_types()`, which gives each its fuel type (Table \@ref(tab:species-table)).

With `sppEquivColFuel = NA` (the default), fuel types come from the simulated species' own names, through `LandWebUtils::landmine_known_species()`, which is keyed on the merged-group codes of the `LandWeb` column (e.g., `Pinu_spp`, `Popu_spp`).
A species code it does not list, such as `Pinu_con`, stops the run at the first fire.


Table: (\#tab:species-table)LandMine fuel type of each LandWeb reporting group, used when `sppEquivColFuel` is set.

|Group     |Fuel type |LandWeb species codes                            |
|:---------|:---------|:------------------------------------------------|
|Wh_Spruce |spruce    |Pice_eng, Pice_eng_gla, Pice_gla                 |
|Bl_Spruce |spruce    |Lari_lar, Lari_occ, Lari_spp, Pice_mar           |
|Pine      |pine      |Pinu_ban, Pinu_con, Pinu_spp                     |
|Fir       |softwood  |Abie_bal, Abie_las, Abie_spp, Thuj_pli, Tsug_het |
|Doug_fir  |softwood  |Pseu_men                                         |
|Decid     |decid     |Betu_pap, Popu_bal, Popu_spp, Popu_tre           |
|Mixed     |mixed     |(stands no group leads)                          |

\newpage

### Module inputs and parameters

Table \@ref(tab:moduleInputs-LandMine) shows the full list of module inputs.

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>(\#tab:moduleInputs-LandMine)(\#tab:moduleInputs-LandMine)List of (ref:LandMine) input objects and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> objectName </th>
   <th style="text-align:left;"> objectClass </th>
   <th style="text-align:left;"> desc </th>
   <th style="text-align:left;"> sourceURL </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> cohortData </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Columns: B, pixelGroup, speciesCode (as a factor of the names), age. indicating several features about the current vegetation of stand. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireReturnInterval </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> A raster layer that is a factor raster, with at least 1 column called `fireReturnInterval`, representing the fire return interval in years. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> pixelGroupMap </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Pixels with identical values share identical stand features </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rasterToMatch </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> a raster of the `studyArea` to use as a template raster (resolution, projection, etc.) for all other rasters in the simulation. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> ROSTable </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> A data.table with 3 columns, 'age', 'leading', and 'ros'. The values under the 'age' column can be 'mature', 'immature', 'young' and compound versions of these, e.g., 'immature_young' which can be used when 2 or more age classes share same 'ros'. 'leading' should be vegetation type. 'ros' gives the rate of spread values for each age and type. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> flammableMap </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> A raster layer, with 0, 1 and NA, where 1 indicates areas that are flammable, 0 not flammable (e.g., lakes) and NA not applicable (e.g., masked) </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rstTimeSinceFire </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> a time since fire raster layer </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> species </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Columns: species, speciesCode, Indicating several features about species </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> sppColorVect </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> named character vector of hex colour codes corresponding to each species </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> sppEquiv </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Multi-columned data.table indicating species name equivalencies. Must have a `LandWeb` column. Default is `LandR::sppEquivalencies_CA` with the LandWeb species groups added by `LandWebUtils::landweb_sppEquiv()`. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> studyArea </td>
   <td style="text-align:left;"> SpatVector </td>
   <td style="text-align:left;"> multipolygon, typically buffered around an area of interest (i.e., `studyAreaReporting`) to use for simulation. Defaults to an area in Southwestern Alberta, Canada. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> studyAreaReporting </td>
   <td style="text-align:left;"> sf </td>
   <td style="text-align:left;"> multipolygon (typically smaller/unbuffered than `studyArea`) to use for plotting/reporting. Defaults to an area in Southwestern Alberta, Canada. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
</tbody>
</table>

Summary of user-visible parameters (Table \@ref(tab:moduleParams-LandMine)).

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>(\#tab:moduleParams-LandMine)(\#tab:moduleParams-LandMine)List of (ref:LandMine) parameters and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> paramName </th>
   <th style="text-align:left;"> paramClass </th>
   <th style="text-align:left;"> default </th>
   <th style="text-align:left;"> min </th>
   <th style="text-align:left;"> max </th>
   <th style="text-align:left;"> paramDesc </th>
   <th style="text-align:left;"> cacheKey </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> biggestPossibleFireSizeHa </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 1e+06 </td>
   <td style="text-align:left;"> 10000 </td>
   <td style="text-align:left;"> 2e+06 </td>
   <td style="text-align:left;"> An upper limit, in hectares, of the truncated Pareto distribution of fire sizes </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> burnInitialTime </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> This describes the simulation time at which the first burn event should occur </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireTimestep </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> This describes the simulation time interval between burn events </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> kBest </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Shape of the truncated Pareto distribution fire sizes are drawn from (`VGAM::rtruncpareto()`). `NULL` (the default) fits it at init with `LandWebUtils::landmine_estimate_kBest()`; see `useSeed`. A single positive number is used as given, and the fit is skipped. The fitted value depends on `biggestPossibleFireSizeHa`: refit it when that changes. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> maxReburns </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 1, 20 </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> 500 </td>
   <td style="text-align:left;"> Number of attempts to burn fires that don't reach their target fire size. Reburning occurs in two phases, hence accepting a parameter value of length 2. In the first phase, fires that did not reach their target size are reignited from new pixels within the FRI zone, so they are less likely to continue being stuck in a region with sinuous fires or discontinuous fuels. If, after `maxReburns[1]` attempts, there are still fires that haven't reached their target size, the second reburn phase is attempted. After recording the the pixels that did burn in phase one, new fires are ignited, whose target sizes are set equal the difference between the previous target and the previously burned area. Repeats up to `maxReburns[2]` times. This results in additional (smaller) fires, but since the purpose of LandMine is to replicate area burned per year to achieve LTHFC, this is an acceptable compromise. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> maxRetriesPerID </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 4 </td>
   <td style="text-align:left;"> 0 </td>
   <td style="text-align:left;"> 299 </td>
   <td style="text-align:left;"> Number of additional attempts ('jumps') that will be made per firelet ID, before abandoning. See `?SpaDES.tools::spread2`. NOTE: increasing this value results in longer simulation times when firelets get 'stuck', but higher values are needed to achive larger fire sizes with discontinuous fuels. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> minPropBurn </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 0.9 </td>
   <td style="text-align:left;"> 0 </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> Minimum proportion burned pixels to use when triggering warnings about simulated fires. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> mixedType </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 2 </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> 2 </td>
   <td style="text-align:left;"> How to define mixed stands: 1 for any species admixture; 2 for deciduous &gt; conifer. See ?vegTypeMapGenerator. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> mode </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> single </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> use 'single' to run part of a landscape simulation; use 'multi' to run as part of postprocessing multiple simulation runs. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> optimParsRowID </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> which set of optimization parameter values to use for simulating fire spread, specified by row number of the `LandMine_DEoptim_params.csv` file. Row 1 is the 120 m fit, and is the default at EVERY resolution: it scores as well as the 240 m fit on the 240 m landscape (0.70 vs 0.81, 0.33 pooled sd) with a fifth of the variance, while the 240 m fit is much worse at 120 m (1.78 vs 0.61, 4.91 sd). The 120 m fit is also far better determined: repeat runs land within 4.6% of the search interval, against 24.8% at 240 m. `2L` is the 240 m fit, retained for reference. Rows fitted before 2026-08 were removed: they used a different objective (a size penalty that never fired, a constant perimeter:area target, and fire sizes in pixels rather than hectares) and are not comparable. They remain in git history. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> reps </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> number of replicates/runs per study area when running in 'multi' mode. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> ROSother </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 30 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> default ROS value for non-forest vegetation classes.this is needed when passing a modified `ROSTable`, e.g. using log-transformed values. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> ROStype </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> default </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> One of 'default' or 'burny'. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> sppEquivCol </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> LandWeb </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> The column in `sim$sppEquiv` data.table to use as a naming convention. LandMine's fuel types are keyed on the LandWeb species groups: Init() and `LandWebUtils::landmine_fire_ros()` read the `LandWeb` column directly, so species must be named by that column. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> sppEquivColFuel </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Column of `sim$sppEquiv` that groups the simulated species (`sppEquivCol`) for fuel typing. When set, cohorts are recoded to these groups before the leading vegetation type is decided, so biomass is summed within a group, and each group's fuel type is looked up in `LandWebUtils::landmine_fuel_types()`, whose names the groups must use (LandWeb's reporting groups). For species simulated separately: the leading type of a stand of jack pine 35%, lodgepole pine 25% and black spruce 40% is then pine, as when the pines were one simulated group. `NA` (the default) types fuel from the simulated species' names (`LandWebUtils::landmine_known_species()`). </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> useSeed </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Seed for the `kBest` fit only. The fit's objective draws random fire sizes, so unseeded fits differ between replicates. `NULL` (the default) fits from the simulation's random stream. An integer fits on its own stream, from `set.seed(useSeed)` with R's default generator, then restores the simulation's stream: the same seed gives the same `kBest` in any session, and fires still vary between replicates. Ignored when `kBest` is supplied. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> vegLeadingProportion </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 0.8 </td>
   <td style="text-align:left;"> 0 </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> a number that define whether a species is leading for a given pixel </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .plotInitialTime </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> This describes the simulation time at which the first plot event should occur </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .plotInterval </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> This describes the simulation time interval between plot events </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .plots </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> png, screen </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Passed to `types` in `Plots` (see `?Plots`). There are a few plots that are made within this module, if set. Note that plots (or their data) saving will ONLY occur at `end(sim)`. If `NA`, plotting is turned off completely (this includes plot saving). </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .saveInitialTime </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> This describes the simulation time at which the first save event should occur </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .saveInterval </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> This describes the simulation time interval between save events </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .studyAreaName </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> test </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Human-readable name for the study area used - e.g., a hash of the studyarea obtained using `reproducible::studyAreaName()` </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .useCache </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> FALSE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Should this entire module be run with caching activated? This is generally intended for data-type modules, where stochasticity and time are not relevant </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .unitTest </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> TRUE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Some functions can have internal testing. This will turn those on or off, if any exist. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .useParallel </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 2 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Used in burning. Will be passed to `data.table::setDTthreads()`. NOTE: use `.useParallel &lt;= 2` as the additonal RAM overhead too high given marginal speedup. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
</tbody>
</table>

### Module outputs

Description of the module outputs (Table \@ref(tab:moduleOutputs-LandMine)).

<table class="table" style="width: auto !important; margin-left: auto; margin-right: auto;">
<caption>(\#tab:moduleOutputs-LandMine)(\#tab:moduleOutputs-LandMine)List of (ref:LandMine) outputs and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> objectName </th>
   <th style="text-align:left;"> objectClass </th>
   <th style="text-align:left;"> desc </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> fireInitialTime </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> The initial event time of the burn event. This is simply a reassignment from `P(sim)$burnInitialTime`. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireSizes </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> A list of data.tables, one per burn event, with `size`, `maxSize` and the fire-identity columns `fireID`, `attempt` and `targetSize`. `size` and `maxSize` are the actual and expected sizes burned. `fireID` is issued per burn YEAR, so (rep, year, fireID) identifies one fire; rows sharing it are the pieces that fire was burned in, and are NOT necessarily contiguous. `attempt` is the reburn round that produced the row, and `targetSize` the ORIGINAL target, constant across a fire's rows. NOTE: `maxSize` is NOT an independent record of the target. When a fire stalls, the retry loop rewrites its `maxSize` to the area that did burn and issues the shortfall as new fires, so `size == maxSize` by construction and cannot be used as evidence that fires reach their targets; stalling shows up in the fire COUNT instead. Named by simulation year, so `rbindlist(sim$fireSizes, idcol = 'year')` gives a `year` column carrying the actual year (as character) rather than a 1..n counter. A burn year with no fires has a zero-row table with the same columns, so it adds no rows. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireReturnInterval </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> The input `fireReturnInterval`, coerced to integer and with zero-valued pixels set to `NA`. It is NOT masked to flammable pixels or to `studyArea`, so the FRI summaries can report how much of each zone is flammable and inside the study area. Fires are ignited and counted on an internal copy masked to both. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireReturnIntervalsByPolygonNumeric </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> A vector of the fire return intervals, ordered by the numeric representation of polygon ID </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireTimestep </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> The number of time units between successive fire events in a fire module. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> friSummary </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> summary fire return interval table </td>
  </tr>
  <tr>
   <td style="text-align:left;"> friDiagnostics </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> per-FRI-zone attainment diagnostics: achieved/target ratio over the BURNABLE area, the same ratio computed the way `friSummary` does it, the share of each zone that lies inside the study area, and the structural measurements that tell the failure modes apart (flammable fraction, patch structure, cohort coverage). </td>
  </tr>
  <tr>
   <td style="text-align:left;"> kBest </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> Shape of the truncated Pareto distribution fire sizes are drawn from (`rtruncpareto`): the `kBest` parameter when supplied, otherwise fitted at init (see `useSeed`). </td>
  </tr>
  <tr>
   <td style="text-align:left;"> numFiresPerYear </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> The average number of fires per year, by fire return interval level on `rstCurrentBurn`. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rstCurrentBurn </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> A raster layer, produced at each timestep, where each pixel is either 1 or 0 indicating burned or not burned. </td>
  </tr>
  <tr>
   <td style="text-align:left;"> burnMap </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Cumulative number of times a pixel has burned </td>
  </tr>
  <tr>
   <td style="text-align:left;"> sppEquiv </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Same as input, but with new column, `LandMine`. </td>
  </tr>
</tbody>
</table>

### Events



<div class="figure">
<img src="figures/LandMine_eventFlow.png" alt="(ref:LandMine) events, as read from the module code with its default parameters." width="100%" />
<p class="caption">(\#fig:eventFlow-LandMine)(ref:LandMine) events, as read from the module code with its default parameters.</p>
</div>

Table \@ref(tab:eventObjects-LandMine) lists, for each object, the code that writes it and the code that only reads it.

<table class="table" style="width: auto !important; ">
<caption>(\#tab:eventObjects-LandMine)Where each object of (ref:LandMine) is written and read, in run order.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> Object </th>
   <th style="text-align:left;"> Written by </th>
   <th style="text-align:left;"> Read by </th>
  </tr>
 </thead>
<tbody>
  <tr grouplength="10"><td colspan="3" style="border-bottom: 1px solid;"><strong>Inputs</strong></td></tr>
<tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> species </td>
   <td style="text-align:left;"> .inputObjects (default) </td>
   <td style="text-align:left;">  </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> flammableMap </td>
   <td style="text-align:left;"> .inputObjects (default) </td>
   <td style="text-align:left;"> init: Init(), Burn (single), plot (single), summarySingle (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> rasterToMatch </td>
   <td style="text-align:left;"> .inputObjects (default) </td>
   <td style="text-align:left;"> init: Init(), summarySingle (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> rstTimeSinceFire </td>
   <td style="text-align:left;"> .inputObjects (default) </td>
   <td style="text-align:left;"> init: Init(), Burn (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> studyArea </td>
   <td style="text-align:left;"> .inputObjects (default) </td>
   <td style="text-align:left;"> init: Init(), Burn (single), summarySingle (single), summaryMulti (multi) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> cohortData </td>
   <td style="text-align:left;"> .inputObjects (default) </td>
   <td style="text-align:left;"> Burn (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> pixelGroupMap </td>
   <td style="text-align:left;"> .inputObjects (default) </td>
   <td style="text-align:left;"> Burn (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> ROSTable </td>
   <td style="text-align:left;"> .inputObjects (default) </td>
   <td style="text-align:left;"> Burn (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> sppColorVect </td>
   <td style="text-align:left;"> .inputObjects (default) </td>
   <td style="text-align:left;"> Burn (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> studyAreaReporting </td>
   <td style="text-align:left;"> .inputObjects (default) </td>
   <td style="text-align:left;"> Burn (single), plot (single) </td>
  </tr>
  <tr grouplength="2"><td colspan="3" style="border-bottom: 1px solid;"><strong>Inputs the module also updates</strong></td></tr>
<tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> fireReturnInterval </td>
   <td style="text-align:left;"> .inputObjects (default), init: Init() </td>
   <td style="text-align:left;"> plot (single), summarySingle (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> sppEquiv </td>
   <td style="text-align:left;"> .inputObjects (default), init: Init() </td>
   <td style="text-align:left;"> Burn (single) </td>
  </tr>
  <tr grouplength="10"><td colspan="3" style="border-bottom: 1px solid;"><strong>Outputs</strong></td></tr>
<tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> kBest </td>
   <td style="text-align:left;"> init: EstimateTruncPareto() </td>
   <td style="text-align:left;"> init: Init(), Burn (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> fireInitialTime </td>
   <td style="text-align:left;"> init: Init() </td>
   <td style="text-align:left;">  </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> fireReturnIntervalsByPolygonNumeric </td>
   <td style="text-align:left;"> init: Init() </td>
   <td style="text-align:left;"> Burn (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> fireSizes </td>
   <td style="text-align:left;"> init: Init(), Burn (single) </td>
   <td style="text-align:left;">  </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> fireTimestep </td>
   <td style="text-align:left;"> init: Init() </td>
   <td style="text-align:left;">  </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> numFiresPerYear </td>
   <td style="text-align:left;"> init: Init(), Burn (single) </td>
   <td style="text-align:left;">  </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> rstCurrentBurn </td>
   <td style="text-align:left;"> init: Init(), Burn (single) </td>
   <td style="text-align:left;"> plot (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> burnMap </td>
   <td style="text-align:left;"> Burn (single) </td>
   <td style="text-align:left;"> plot (single), summarySingle (single) </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> friDiagnostics </td>
   <td style="text-align:left;"> summarySingle (single), summaryMulti (multi) </td>
   <td style="text-align:left;">  </td>
  </tr>
  <tr>
   <td style="text-align:left;padding-left: 2em;" indentlevel="1"> friSummary </td>
   <td style="text-align:left;"> summarySingle (single), summaryMulti (multi) </td>
   <td style="text-align:left;">  </td>
  </tr>
</tbody>
</table>


#### .inputObjects {-}

during simInit: defaults for inputs not supplied

![](figures/LandMine_io_.inputObjects.png){width=100%}



#### EstimateTruncPareto() {-}

init event, step 1 of 2

![](figures/LandMine_io_init_EstimateTruncPareto.png){width=100%}



#### Init() {-}

init event, step 2 of 2

![](figures/LandMine_io_init_Init.png){width=100%}



#### Burn {-}

mode = "single": every year (fireTimestep); first at start + 1 year (burnInitialTime)

![](figures/LandMine_io_Burn.png){width=100%}



#### plot {-}

mode = "single": every year (.plotInterval); first at start + 1 year (.plotInitialTime); and at end

![](figures/LandMine_io_plot.png){width=100%}



#### summarySingle {-}

mode = "single": once, at end

![](figures/LandMine_io_summarySingle.png){width=100%}



#### summaryMulti {-}

mode = "multi": once, at start

![](figures/LandMine_io_summaryMulti.png){width=100%}

### Fire-size distribution: `kBest`

Fire sizes are drawn from a truncated Pareto distribution between 1 ha and `biggestPossibleFireSizeHa`, with shape `kBest`.
By default `kBest` is fitted at init to Dave Andison's rule of thumb that 95% of the area burned is in the largest 5% of fires (`LandWebUtils::landmine_estimate_kBest()`).
The fit draws random fire sizes, so it differs between replicates: over 100 seeds at `biggestPossibleFireSizeHa = 3e5`, `kBest` ran 0.628--0.683, a mean fire size of 115--183 ha.
For replicates that share one distribution, supply `kBest`, which skips the fit, or set `useSeed`, which fits on a separate random stream and leaves the simulation's stream as it was.

### Reported fire sizes: what `maxSize` does and does not mean

`fireSizes` carries `size` and `maxSize` per fire, which `burnSummaries` writes out as `simSize`
and `expSize`. They agree for essentially every fire --- 100 % of 1,081,686 in the v3 Western
Alberta Upland run --- and it is tempting to read that as evidence fires reach their targets.
**It is not evidence either way**, and the reason is worth stating precisely, because the naive
version of this warning is wrong.

Most fires genuinely do reach their target, and those are recorded truthfully. The problem is that
**no branch of the burn loop ever records a fire that fell short.** There are three ways a fire's
row reaches `fireSizes`, and none of them can carry `size < maxSize`:

1. **Everything reached target this iteration** --- all rows recorded as-is, with a
   `proportionBurned == 1` assertion. The equality is real.
2. **A fire stalled, within the first `maxReburns[1]` attempts** --- that fire is *dropped* from
   the record entirely and re-ignited from a fresh start cell keeping its **full original target**.
   Only the fires that did reach target are recorded for that iteration. The stalled attempt leaves
   no row behind.
3. **A fire stalled, past `maxReburns[1]`** --- its `maxSize` is rewritten to the area that did
   burn, and the shortfall is re-issued as new fires. The equality here is bookkeeping. Fires that
   reached target in the same iteration are recorded as-is, as in (2). Through v1.1.0.9002 they
   were dropped instead: they burned, but were left out of `fireSizes` and the burn map.

So a shortfall is either discarded and retried (2) or laundered into equality plus extra fires (3).
The statistic is not "always fabricated" --- it is *incapable of expressing the failure mode*, which
is why it reads as a perfect score.

This is a deliberate design trade-off rather than a defect, and follows from what the model is
actually calibrated to: LandMine replicates fire *return intervals* --- area burned per year --- not
the number of fires. Annual area burned is therefore preserved, while the realized size
distribution is pushed away from the calibrated heavy tail.

The practical consequences:

- **Never cite `simSize`/`expSize` agreement** in a report or diagnostic as evidence of target
  attainment. The record cannot show disagreement, so the agreement carries no information.
- **Stalling shows up in the fire count instead.** One stalled large fire is recorded as several
  smaller fires that each "reached target", so an inflated fire count at a small mean size is the
  observable signature. The same v3 WAU run recorded 1,082 fires/yr (min 258, max 3,271) at a mean
  of 33.8 pixels.
- **Judge the size distribution directly**, against the calibrated truncated Pareto or against
  NBAC/NFDB, rather than against `expSize`.

### Measuring attainment properly

Since v1.0.13 the rows carry `fireID`, `attempt` and `targetSize`, which make the questions above
answerable. `fireID` is issued per burn **year**, so `(rep, year, fireID)` identifies one fire, and
the rows sharing it are the pieces that fire was burned in --- not necessarily contiguous ones.

```r
att <- LandWebUtils::landmine_fire_attainment(
  data.table::rbindlist(sim$fireSizes, idcol = "year"),
  by = c("year", "fireID")
)
att[reached == FALSE]        ## fires that exhausted maxReburns[2] and fell short
att[, .N, by = attempts]     ## reached on the 1st attempt, the 2nd, the 3rd...
```

`reached == FALSE` is the shortfall that no `size`-versus-`maxSize` comparison can show. Note that
attempts abandoned within the first `maxReburns[1]` rounds still leave no row of their own --- the
fire is retried at full target --- so `attempts` counts rounds, not burned-then-discarded area.

\newpage

## Usage

To run this Landmine module alone (*i.e.*, for fitting), the following should work (*iff* raster inputs for `studyArea` and `rasterToMatch` are available), assuming all R packages are available.

**NB:** Paths will have be changed for a different user.

### Package dependencies

To determine which packages are used by `LandMine`, use:


``` r
SpaDES.core::packages(modules = "LandMine", paths = "..")[[1]]
```

```
##  [1] "SpaDES.core"                                               
##  [2] "assertthat"                                                
##  [3] "cli"                                                       
##  [4] "cowplot"                                                   
##  [5] "data.table"                                                
##  [6] "DEoptim"                                                   
##  [7] "dplyr"                                                     
##  [8] "fasterize"                                                 
##  [9] "fpCompare"                                                 
## [10] "fs"                                                        
## [11] "ggplot2"                                                   
## [12] "igraph"                                                    
## [13] "PredictiveEcology/LandR@development (>= 1.1.0.9003)"       
## [14] "PredictiveEcology/LandWebUtils@development (>= 1.0.3.9052)"
## [15] "PredictiveEcology/pemisc@development"                      
## [16] "PredictiveEcology/SpaDES.tools@development (>= 2.1.2.9000)"
## [17] "purrr"                                                     
## [18] "ragg"                                                      
## [19] "RColorBrewer"                                              
## [20] "sf"                                                        
## [21] "stats"                                                     
## [22] "terra"                                                     
## [23] "tidyterra"                                                 
## [24] "VGAM"                                                      
## [25] "withr (>= 2.5.0)"
```

### Module usage

First, define a study area and create a template raster.


``` r
studyArea <- SpaDES.tools::randomStudyArea(seed = 1234, size = 1e10)
rasterToMatch <- terra::rast(studyArea, resolution = 240)
```

Next, set up the simulation to run for 13 timesteps using default module parameters.


``` r
times <- list(start = 0, end = 13)

parameters <- list()

modules <- list("LandMine")

objects <- list(
  studyArea = studyArea,
  rasterToMatch = rasterToMatch
)

paths <- list(
  cachePath = cacheDir,
  modulePath = moduleDir,
  inputPath = inputDir,
  outputPath = outputDir
)
```


``` r
mySim <- simInit(
  times = times,
  params = parameters,
  modules = modules,
  objects = objects,
  paths = paths
)

dev()
mySimOut <- spades(mySim, .plotInitialTime = times$start, debug = TRUE)
```

\newpage

## Testing the burn algorithm


``` r
s <- simInit(
  times = times, 
  params = parameters, 
  modules = modules,
  objects = objects, 
  paths = paths
)
```

\newpage

## Optimizing parameters

The following code chunk tries to find values of `spawnNewActive` that creates "reasonable" fire shapes at all sizes.


``` r
pixelSize <- 240
DEoptim_file <- file.path(moduleDir, "LandMine", "data", "LandMine_DEoptim_params.csv")

## The calibration landscape is deliberately uniform and fully flammable, so the fitted
## shape statistics aren't confounded by any one study area's fuel pattern. The helper
## also returns the ignition cell and a file path -- the objective takes the landscape as
## a path because `SpatRaster`s can't be serialized to cluster workers.
lscape <- LandWebUtils::landmine_optim_landscape(pixelSize = pixelSize)
ros <- lscape$file
centreCell <- lscape$centreCell

## Fire sizes are specified in HECTARES, because that is how the calibration targets are
## defined (Andison fitted the shape relationship over 10-3,000 ha), and converted to pixels
## for the resolution being calibrated. Specifying pixel counts directly means a different
## physical fire at every resolution -- `c(10, ..., 1e5)` pixels is 10-100,000 ha at 100 m but
## 57.6-576,000 ha at 240 m -- which put most of the v3 calibration outside the fitted range,
## and defeats the point of calibrating at several pixel sizes.
fireSizesHa <- c(50, 200, 600, 1500, 3000)
fireSizes <- LandWebUtils::landmine_optim_fireSizes(pixelSize, fireSizesHa)

## Current best-fit parameters, used by the visual-inspection runs further below.
## Read via `landmine_optim_params_read()`/`landmine_optim_unpack()` so the CSV schema and
## the `10^` convention have a single definition, shared with `LandMine.R`.
nRuns <- nrow(LandWebUtils::landmine_optim_params_read(DEoptim_file))
pars <- LandWebUtils::landmine_optim_unpack(
  LandWebUtils::landmine_optim_params_read(DEoptim_file, rowID = nRuns)
)
spawnNewActive <- pars$spawnNewActive
sizeCutoffs <- pars$sizeCutoffs
spreadProb <- pars$spreadProb
fireSize <- 1e5

## Set variables to be exported to the cluster workers
objs <- c("centreCell", "fireSize", "ros", "spawnNewActive", "sizeCutoffs", "spreadProb")
pkgs <- c("data.table", "LandWebUtils", "terra", "SpaDES.tools")
```


``` r
wantParallel <- TRUE

## numCores should be >= 70 and needs to be multiple of number of params to be fit (7)
numCores <- (parallelly::availableCores(constraints = c("connections")) %/% 7) * 7

clNames <- rep("localhost", numCores)

if (wantParallel) {
  cl <- LandWebUtils::landmine_optim_clusterSetup(nodes = clNames)
} else {
  cl <- NULL
}

if (!inherits(cl[[1]], "forknode")) {
  LandWebUtils::landmine_optim_clusterExport(cl, objs = objs, pkgs = pkgs)
}

## double check that necessary objects exist:
if (!is.null(cl)) {
  parallel::clusterEvalQ(cl, ls())
}
```

### What the objective fits

The spread parameters are fitted against the landscape statistics @Andison:1996 reported, on a
uniform, fully-flammable synthetic landscape so the fit is not conditioned on any one study
area's fuel pattern. Three components, per fire size:

- **shape** --- the simulated shape index against `SHAPE = 1.770 + 0.041 log10(AREA)^4`
  (thesis §3.3.1). Note this is the coefficient fitted to his *empirical* data; the thesis also
  reports 1.881 for his own model's output, and targeting that would be circular.
- **size** --- a continuous shortfall against the target fire size.
- **islands** --- percent of fire area in remnant islands against Table 3.5 (empirical column:
  4.0 / 6.0 / 9.0 % by size class).

Four properties of this fit are worth stating plainly, because each was wrong or absent before
2026-08 and each changes how the results should be read.

**Fire sizes are specified in hectares, not pixels.** Andison rasterized at 50 m
(quarter-hectare) pixels and fitted the shape relationship over 10--3,000 ha. A fixed
pixel-count vector means a different physical fire at every resolution --- `c(10, ..., 1e5)`
pixels is 10--100,000 ha at 100 m but 57.6--576,000 ha at 240 m --- which had put nearly the
whole 240 m calibration outside the fitted range, and made calibrating at several pixel sizes
uninterpretable, since the runs were fitting different physical fires.

**The remnant-island term is down-weighted with coarsening resolution.** Table 3.6 puts 65 % of
island area in the 2--5 ha class for fires under 1,000 ha; at 240 m a single pixel is already
5.76 ha, so that class cannot exist and the target is unreachable however the parameters are
set. The weight is `min(1, 50 / pixelSize)`: 1.0 at 50 m, 0.42 at 120 m, 0.21 at 240 m.

**The objective is stochastic, so it must be replicated.** Common random numbers make parameter
vectors comparable but let the optimizer exploit the particular realization it was given. At
`replicates = 2` the fits over-fitted their realization by 12.9x (240 m) and 9.3x (120 m) when
re-scored at independent seeds; at `replicates = 10` that fell to 3.4x and 1.9x. Always re-score
a fit at independent seeds before adopting it --- `landmine_optim_calibrate()` reports this.

**Iteration count is not the binding constraint.** Improvement stopped at iteration 149 and 128
of 200 in the first runs, with no gain across the final 50. Noise is the constraint; replication
addresses it, more generations do not.

### Running the fit


``` r
## `landmine_optim_calibrate()` wraps the DEoptim fit; its defaults reproduce the fit that
## was previously written out inline here (same bounds, VTR, itermax, strategy, objective).
## `objective = "andison"` (the default) fits the shape-vs-area relationship and the remnant
## island fractions from Andison (1996), rather than a single constant perimeter:area target.
## `crnSeed` applies common random numbers, so parameter vectors are compared against the same
## random draws; `replicates` averages over draws, which the island statistic needs.
opt_sn <- LandWebUtils::landmine_optim_calibrate(
  pixelSize = pixelSize,
  fireSizesHa = fireSizesHa,
  itermax = 200,
  cl = cl,
  seed = 1234L,   ## with a fixed NP, this makes the per-worker RNG streams reproducible
  crnSeed = 1L,
  paramsFile = DEoptim_file ## appends the best parameters as a new dated row
)

opt_sn$optim$bestmem ## best param values

parallel::stopCluster(cl)
cl <- NULL
gc()
```


``` r
## Diagnostics at the fitted solution, using the same functions the project reports use.
## `components` carries the per-fire-size observed-vs-expected values behind each figure.
best <- opt_sn$optim$bestmem
lscape <- LandWebUtils::landmine_optim_landscape(pixelSize = pixelSize)
comp <- attr(
  LandWebUtils::landmine_optim_fitAndison(
    par = as.numeric(best), ros = lscape$file, centreCell = lscape$centreCell,
    fireSizes = as.integer(fireSizes), replicates = 5L, crnSeed = 99L
  ),
  "components"
)

## simulated shape against Andison's fitted relationship
LandWebUtils::landmine_plot_calibShape(comp)

## simulated remnant islands against Andison Table 3.5
LandWebUtils::landmine_plot_calibIslands(comp)

## did the run converge, or did it hit itermax while still improving?
LandWebUtils::landmine_plot_calibConvergence(opt_sn)
```

### Results (2026-08)

Calibrated at both 120 m and 240 m with `replicates = 10`, holding everything else identical so
the two are comparable.

The **120 m fit is well determined**: repeat runs land within 4.6 % of the search interval, and
its shape fit is close to exact at the large end (7.80 against a target of 7.76 at 3,000 ha).

The **240 m optimum is a broad plateau, not a point**: two 240 m fits differing by 24.8 % of the
search interval score identically (0.16 pooled sd). That is expected at that grain --- a 50 ha
fire is 9 pixels, so the shape statistic is quantization-limited, and the island term carries a
weight of only 0.21.

The parameters **transfer asymmetrically**. The 120 m fit scores as well as the 240 m fit on the
240 m landscape (0.70 vs 0.81, 0.33 pooled sd) with a fifth of the variance, while the 240 m fit
is much worse at 120 m (1.78 vs 0.61, 4.91 sd). The 120 m fit is therefore adopted at **every**
resolution (`optimParsRowID = 1L`); the 240 m fit is retained as row 2 for reference but should
not be quoted as a determined value.

**The objective identifies some parameters and not others, and any single fit is one draw from a
broad optimum.** Fitted against the *previous* objective, 43 repeat runs of the same configuration
scattered four of the seven parameters across more than 90 % of their search interval, and repeat
solutions proved statistically indistinguishable from one another --- and from some randomly drawn
parameter vectors. That objective was effectively fitting seven parameters to one statistic,
because its size penalty was dead code: `landmine_optim_burnFun()` filled every burned cell with
the *ignition cell index* rather than 1, so summing the burned map summed pixel IDs instead of
counting cells. That defect is fixed (the count is now `nBurned`), and the current objective adds
constraints and does separate fitted from random parameters --- but it still cannot rank
near-equivalent solutions. Report fitted parameters as a region, not a point estimate, and re-score
any candidate fit at independent seeds before adopting it.

**The adopted fit holds on a real landscape.** On 2026-09-01, after the fixes to the ignition
budget and the mixedwood rates of spread, the adopted parameters were scored at 240 m on the
uniform calibration landscape and on the real Western Alberta Upland landscape, 5 fire sizes by 12
replicates each. The shape component was 0.0736 on the uniform landscape and 0.0782 on the real
one, the size penalty was 0 on both, and fires reached 99.8--103.7 % of their target size, so those
fixes did not call for a re-calibration.

**Large fires are less convoluted than Andison's relationship at 240 m.** There the simulated shape
index falls short of the target by 4 % at 50 ha and by 38--40 % at 3,000 ha, on the uniform
calibration landscape as well as on the real one, so the landscape is not the cause. At 120 m the
same fit is within 0.5 % of the target at 3,000 ha (above). Two causes are possible and neither has
been tested: the fit was made at 120 m and is used at 240 m, and a perimeter traced along coarser
pixel edges may measure shape differently. Look at this before the next calibration.

**One region of the spawn rules has no rule of its own.** `LandWebUtils::landmine_burn1()` picks
the probability that an active firelet spreads to two neighbours instead of one from the four
values of `spawnNewActive`, by the number of active firelets (NF, against
`nActiveCells1 = c(10, 36)`) and the fire's size so far (FS, against `sizeCutoffs`, about 2,226
and 5,559 ha in the adopted fit); see `?LandWebUtils::landmine_burn1`. When
`NF >= nActiveCells1[2]` and `FS >= sizeCutoffs[1]`, none of its three rules applies and
`spawnNewActive[1]` is used: 0.49 in the adopted fit, the highest of the four, and the value meant
for a fire with few active firelets. The deprecated `landmine_burn()` set this region to 0, noting
that it is "undescribed in Andison" and that fires "look too circular" without it. Choosing a value
there changes fire behaviour and needs a re-fit, so the gap is documented rather than patched.

## Alternate optimization

A second (alternative) version tries the optimization using fewer parameters, to test whether a simpler version gets better/different results.
Although this version was not used for the final module, we preserve it here for posterity.

Both `landmine_optim_fitSN()` and `landmine_optim_fitSN2()` are the **legacy** objective: a single
constant perimeter-to-area target at every fire size. That target works against Andison's central
result --- that shape complexity *increases* with fire area --- and its size penalty never fired
(it summed pixel IDs rather than counting cells, from 2018 until 2026-08). They are retained so
historical fits can be reproduced, not for new calibration.


``` r
## NOTE: needs a live cluster; re-create it (the `optimization` chunk stops its own).
cl <- LandWebUtils::landmine_optim_clusterSetup(nodes = clNames)

fs_optim2 <- c(0.2, 1:8) * 10000
opt_sn2 <- DEoptim::DEoptim(
  fn = LandWebUtils::landmine_optim_fitSN2,
  lower = c(1, -1, 1, 3, 4),
  upper = c(3, -0.3, 3, 4, 5), 
  control = DEoptim::DEoptim.control(
    VTR = 0.001, 
    itermax = 40, 
    cluster = cl,
    strategy = 6
  ), 
  ros = ros, 
  centreCell = centreCell, 
  fireSizes = fs_optim2, 
  desiredPerimeterArea = 0.003
)
```

### Visual examination


``` r
fs_sn2 <- round(runif(10, 10, 4000))
fit_sn2 <- LandWebUtils::landmine_optim_fitSN2(
  par = c(2, -0.63333, 1, 3.2, 4.4),
  ros = ros,
  centreCell = centreCell,
  fireSizes = fs_sn2,
  desiredPerimeterArea = 0.003,
  spreadProb = 0.9
)
bfs1_sn2 <- purrr::transpose(attr(fit_sn2, "bfs1"))
LM_sn2 <- do.call(rbind, bfs1_sn2$LM)

## NOTE: visual inspection - not too round; not too sinuous
plot(log10(fs_sn2), LM_sn2[, "perim.area.ratio"]) 
```

\newpage

## Manual inspection of optimization results

Fires are simulated at a range of sizes and replicated, then plotted for visual
inspection: the shapes should be neither too round nor too sinuous. This uses 240 m pixels,
matching LandWeb v3. (Earlier 100 m and 250 m explorations are in the git history.)


``` r
library(ggplot2)
library(tidyterra)

## `spawnNewActive`, `sizeCutoffs` and `spreadProb` are set in the `fit-values` chunk
## above, from the most recent row of the calibration CSV.

cl <- NULL ## new cluster created below; will be reused for each fireSize
n <- 3^2 ## number of reps per fireSize (square numbers best for plotting)

for (i in 1:5) {
  fireSize <- 10^i
  ## landscape sized to the fire (5x the fire's linear extent), via the shared helper
  lscape_i <- LandWebUtils::landmine_optim_landscape(
    pixelSize = pixelSize,
    n = round(sqrt(fireSize) * 5)
  )
  ros <- lscape_i$file
  centreCell <- lscape_i$centreCell
  reps <- sprintf("rep%02d", 1:n + (i - 1)*n)
  burnedMapList <- LandWebUtils::landmine_optim_clusterWrap(
    cl = cl,
    nodes = clNames, 
    reps = reps, 
    objs = objs, 
    pkgs = pkgs
  )
  cl <- burnedMapList$cl ## recover the cluster for re-use in the loop
  
  names(burnedMapList$out) <- reps
  burnedMapList <- purrr::transpose(burnedMapList$out)
  do.call(rbind, burnedMapList$LM)
  burnedMapList$burnedMap <- lapply(burnedMapList$burnedMap, terra::unwrap)

  bm <- terra::rast(burnedMapList$burnedMap) |> terra::trim()
  gg <- ggplot() +
    geom_spatraster(data = bm) +
    scale_fill_grass_c("reds") +
    facet_wrap(~lyr) +
    labs(title = sprintf("Fire size: %.0e", fireSize)) +
    theme_void() +
    theme(legend.position = "none")
    
  f_gg <- file.path(figDir, sprintf("%s_fireSize_1e%d.png", format(Sys.Date(), "%Y-%m-%d"), i))
  ggsave(f_gg, gg)
  
  print(gg)
}
```

### Cleaning up


``` r
parallel::stopCluster(cl)
gc()

terra::tmpFiles(remove = TRUE)
unlink(cacheDir, recursive = TRUE)
```

### Code and data availability

Code available from <https://github.com/PredictiveEcology/LandMine>.

### Links to other modules

Originally developed as part of the [LandWeb](https://github.com/PredictiveEcology/LandWeb) project.
