# Fly Proliferation

**Version 0.9.** A web app that compares the early proliferation of bacteria in two groups of flies, as described in the protocol (section "Early proliferation"). It fits a generalized additive model of log2 load against time, in which both curves start at the inoculum measured by injecting into PBS. From it, the app gives:

- where the groups differ, as a simultaneous band of the difference curve;
- five parameters of each curve and their differences, with 95% intervals: growth, apparent lag, time of fastest growth, time to control and maximum;
- growth over the apparent lag, the number that separates a phase without growth from a slow start: the apparent lag is the intercept of the steepest tangent with the starting load, so it is positive for any curve that accelerates, and only a value near zero here means the curve was really flat;
- the correlations between the five parameters across the draws, since all five are read from one fitted curve;
- how often the steepest point of the curve would fall before the first sampled time, where nothing is observed: the steepest point is sought from that time on, so that the parameters are not read off interpolation between the inoculum and the first flies;
- the protocol's figure, a methods paragraph and the R code of the analysis.

The analysis is R itself (package `mgcv`). The app is built with shinylive, so R runs in the browser: there is no server, and the data are never uploaded. The first visit downloads R and the packages, which takes a few seconds.

## The data

Two tables, both saved by **[CFU Drop Counter](https://dduneau.github.io/cfu-drop-counter/)** (Load step, log2). The loads are estimated there, once, so that every app uses the same estimate.

1. **The flies**: the per-fly table of the flies sampled after injection, one row per fly. The layout file given to CFU Drop Counter must carry the columns this analysis needs: the group (sex, genotype …), the time post-injection in hours and, if there is more than one, the replicate experiment.
2. **Time zero**: the per-fly table of the Time 0 plate, one row per tube injected into PBS. It needs no group or time: the dose was measured in PBS and belongs to neither group. The app merges these tubes with the flies as observations at time 0, the common start of both curves (protocol, step 1). With a replicate column of the same name, each replicate starts at its own dose; without one, all replicates share it.

Further rules:

- **Times are in hours.** Use only times before any mortality (protocol, CRITICAL note in "Quantification of Early Bacterial Proliferation"). Rows of the flies table at time 0 are not used: time zero comes from its own file.
- **Only flies and tubes with the status `Detected` enter the model.** Flies without a load are listed in the Flies tab and counted in a warning, and are shown at their detection limit in the plot of flies.

Any tables with one row per fly (or tube) and a log2 (or log10) load work as well, separated by commas, semicolons or tabs, with decimal points or decimal commas. Column names in the flies table are free: you tell the app which column plays which role. In the time zero table the app looks for the load column by the same name, or by the names CFU Drop Counter uses.

### Example data set

The experiment of the protocol's figure: Canton-S females and males injected with *P. rettgeri* (OD 0.1), and sampled hourly from 1 to 12 h, 8 per sex and time point.

- `example_proliferation_CS_sexdim.csv` holds the flies.
- `example_time0_CS_sexdim.csv` holds the 8 time zero tubes.

Both are per-fly tables saved by CFU Drop Counter with the protocol's settings: censored drops above a ceiling of 30, a homogenate of 250 µL, log2. Their loads agree with the lab's R estimator to 10⁻¹³.

This experiment predates the protocol's plate design. Each dilution was spotted on its own lid, so in CFU Drop Counter each lid was given its own plate name (plate01_dil5 …) and each fly one layout row per lid. A second set of 8 time zero tubes was not used as the inoculum and is not included.

The app opens the example with the seed and the equivalence margins of the original analysis: seed 99; margins of 0.5 doublings/h for growth, 1 h for the apparent lag and the time of fastest growth, 2 h for the time to control, and 1 log2 for the maximum. It then gives the figure of the protocol.

## Using the app

1. **Data.** Load the two tables, the flies and time zero, or try the example.
2. **Comparison.** Choose the column of the **groups to compare**; it must hold exactly two groups among the flies kept. Then set their **order**: the first is the reference, which carries the inoculum, and differences are the second minus the first.
   - **Keep only flies where** restricts the analysis, for example to one genotype when the comparison is between the sexes. The inoculum tubes are always kept.
   - **Replicate experiment** (optional): each replicate is fitted separately, with its own inoculum, and the differences are compared between replicates rather than pooled (protocol, Note on replicated experiments).
3. **Model.**
   - **Time points used**: leave some out to see how much the parameters depend on the sampling density; time 0 is always kept.
   - **Basis dimension k**: starts at 10, or at the number of time points when there are fewer. Increase it if the basis check shows too little flexibility. Set too low, it flattens the peak of the curve and can hide a real difference in the time to control.
   - **Random seed**: reported with the results.

   The 10,000 draws and the definition of time to control (growth below 10% of its maximum) are fixed, as in the protocol.
4. **Equivalence margins** (optional). Set them before looking at the results. A parameter is called equivalent when the 90% interval of its difference lies within the margin; otherwise the comparison is inconclusive. Without a margin, no equivalence is declared.

   A margin must be wider than the half-width of the 90% interval the app prints, or the interval cannot fit inside it and the test returns inconclusive however small the true difference. On the example those half-widths are 0.37 doublings/h for growth, 0.49 h for the apparent lag, 0.33 h for the time of fastest growth, 0.74 log2 for the maximum and 1.42 h for the time to control, which is why the time to control is prefilled at 2 h. `tools/simulate_margin_calibration.R` shows what a margin on growth allows: with the example curve, 0.5 doublings/h permits a fivefold difference in the final load if the host starts controlling at the same time, so equivalence on growth is a weaker statement than equivalence on the maximum.

5. **Colours** (optional). One colour per group, used in the curves figure, the flies figure and the R code the app writes. Females are orange and males blue by default, as in the other apps of the protocol; "Back to the default colours" undoes any change.

The curves figure puts the three graphs on one line, each about square, with the table of the five parameters under the first two and the caption below. At 174 mm wide it comes out 114 mm tall.

## What it gives

- **Curves**, the protocol's figure, in four panels. PDF, PNG or SVG.
  - Fitted log2 load, with the end of the apparent lag (dotted tangent at the steepest point) and the maximum.
  - Growth rate, with the time of fastest growth and the time to control.
  - The difference between the groups, with its simultaneous 95% band and the time from which the band excludes zero.
  - The five parameters: the difference for each, with its 95% interval and reading.
- **Flies over time**: every fly and the inoculum, with medians from the common start and the detection limit.
- **Results**:
  - the test of the difference smooth;
  - the basis check;
  - the stretches where the simultaneous band excludes zero;
  - the five parameters of each group and their differences, with 95% intervals, the 90% interval, the margin and the reading;
  - the share of draws in which each parameter exists in both groups;
  - with replicates, the differences of every replicate side by side.

  "Differ" means the 95% interval of the difference excludes zero; "differ, within margin" means it does, but the 90% interval also lies within the margin, so the difference is real but smaller than the one set as meaningful. Five parameters are examined, and the protocol asks for the pattern to be weighed rather than one verdict.
- **Flies**: every fly and time zero tube, with its role and whether it entered the model.
- **Methods text**: a paragraph with the model, the settings and the results.
- **R code**: the functions the app runs (`prolif_core.R`), then the analysis with the settings chosen. It runs on the table from the Flies tab and reproduces the app's results exactly.

## How well the tests hold their level

`tools/simulate_no_difference.R` simulates 200 experiments of the protocol's design in which the two groups share the same curve (the females of the example, with their observed spread at each time). Each test should call about 5% of them different.

| Test | Spread as observed (grows with time) | Spread held constant |
|---|---|---|
| Simultaneous 95% band of the difference | 10.5% | 3.0% |
| Difference smooth, p < 0.05 | 15.0% | 7.0% |
| Growth (95% interval excludes 0) | 7.0% | 3.5% |
| Apparent lag | 5.5% | 2.0% |
| Time of fastest growth | 0.0% | 0.0% |
| Time to control | 2.0% | 0.5% |
| Maximum | 13.0% | 5.5% |

Two things follow. With a constant spread every test holds its level or is conservative, and the band is the one to read: the p-value of the difference smooth is approximate, as for any penalized smooth in mgcv, and too optimistic.

But the spread of log2 load grows several-fold over the window, from about 0.5 early to near 2 late, and the model assumes it does not. Under that spread the band's level roughly doubles, to about 10%, and the maximum's to 13%. The inflation falls in the late window, where the spread is largest, which is also where a difference between groups is most often reported. A difference confined to the end of the window therefore deserves more caution than its interval suggests; replicating the experiment is the answer, not a narrower interval. Fitting the variance as well as the mean (a location-scale model) would remove this, at the cost of a more complex fit, and is not what this app does.

These rates depend on the fitting k only slightly: with the same simulated data, k = 6 and k = 10 gave 10.5% for the band and 13% for the maximum alike.

The model is not symmetric in the two groups: the reference has its own smooth and the other group a difference smooth. With the example, swapping the reference moved the differences by up to 0.3 (apparent lag) and changed no reading. Choose the reference before looking at the results.

### Saving a figure for a journal

Under each figure, choose the width and height of the saved file and the size of its text. The file is written at that width in millimetres with the text at that many points, so it is placed in the manuscript without resizing: shrinking a figure afterwards shrinks its text with it. Cell Press columns are 85, 114 and 174 mm, and ask for 6 to 8 pt. The caption is rewrapped to the chosen width, and PNG is written at 600 dpi. Points, marks and line widths are scaled with the text, so the drawing does not look heavy beside it; lines are held at 0.5 pt or more so they still print. Margins and the gaps between panels scale too, so the figure tightens as the text shrinks. The shape is the one on screen: to take up less of the page, narrow the figure rather than flatten it, since flattening compresses the y axis and makes a real difference between curves look smaller than it is. The height box is there if you need it anyway. SVG keeps the text editable, so labels can be adjusted in Illustrator or Inkscape.

## Repository layout and updating

```
app_proliferation/   the app: app.R, prolif_core.R (the analysis) and the two example files (edit here)
docs/                the published site, made by shinylive from app_proliferation/ (do not edit)
run_me.R             tidies the folder, rebuilds docs/ and checks it before you push
tools/               checks that are not part of the app: simulate_no_difference.R (the levels above),
                     simulate_margin_calibration.R (what a margin on growth allows, and the precision available),
                     simulate_level_by_k.R and simulate_level_constant_variance.R
```

To update the app, edit `app_proliferation/app.R` or `prolif_core.R`, then open R in this folder and run:

```r
source("run_me.R")
```

It moves stray files out of `app_proliferation/` so they are not bundled into the page, checks the
packages, rebuilds `docs/`, writes `docs/.nojekyll`, and stops with an error if the version in the
rebuilt site does not match the one in `app.R`, which is what catches an export that silently used
older code. The version shown next to the app's title is the quickest way to tell which version the
live site is serving. The equivalent by hand is:

```r
shinylive::export("app_proliferation", "docs")
file.create("docs/.nojekyll")
httpuv::runStaticServer("docs")   # check it locally
```

The empty file `docs/.nojekyll` lets GitHub Pages serve all of shinylive's files. Then commit and push. GitHub Pages serves `docs/` from the `main` branch.

To run the app in R instead: `shiny::runApp("app_proliferation")`.

## Citation

If you use this app, please cite the protocol: [authors, title, journal, year, DOI].
