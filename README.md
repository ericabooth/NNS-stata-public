# nnsreg

`nnsreg` is a Stata command for one outcome and one regressor. It divides the range of the regressor into segments and fits a connected line through them. With the option `slopes`, it lists the range, the number of observations, the slope, and a confidence interval for each segment. The method is univariate Nonlinear Nonparametric Statistics (NNS) regression: the data are split repeatedly at group means, and the line joins the averages of the groups.

## When To Use It

- You want to say where a relationship is steep, flat, or falling, in the units of the data, and how precisely each slope is estimated.
- You want the break points set by a stated rule instead of choosing them yourself. By default, the rule uses the regressor only.
- You want to use the same segments in a regression with covariates, survey weights, or clustered data (`basis()`).

For prediction or a smooth curve, see `npregress` and `lpoly`. To estimate the location of a break, see `threshold`.

## Install

From Stata:

```stata
net install nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/") replace
```

This copies the three small datasets that the help file uses (`texas_education.dta`, `texas_water.dta`, `clustered_peak_dip.dta`) into the current folder:

```stata
net get nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/") replace
```

`nnsreg` requires Stata 16 or later.

## Example

Diastolic blood pressure by age, from a dataset on the Stata website:

```stata
webuse nhanes2, clear
nnsreg bpdiast age, vce(robust) slopes basis(age_)
```

Below the coefficients, the output has this table:

```text
Slope of each segment, taking the knots as given
------------------------------------------------------------------------------
Segment         Range of age       n      Slope  Std. err.    [95% conf. int.]
------------------------------------------------------------------------------
    1         20 to    22.38     776   .2980245   .2475322  -.187186   .783235
    2      22.38 to    28.45   1,332   .4273781   .0729207   .284439   .570317
    3      28.45 to    34.82   1,105    .409112   .0755932   .260935   .557289
    4      34.82 to    42.82   1,142   .3706278   .0636282   .245904   .495351
    5      42.82 to    51.84   1,144   .2884423   .0596256   .171565    .40532
    6      51.84 to    60.12   1,350   -.054545   .0626945  -.177438   .068348
    7      60.12 to    64.92   1,238  -.0518099   .0997363  -.247312   .143692
    8      64.92 to    70.72   1,512  -.1778144   .0821451  -.338835  -.016794
    9      70.72 to       74     752  -.2210964   .2516241  -.714328   .272135
------------------------------------------------------------------------------
```

In this sample, diastolic pressure is higher by .3 to .4 mm Hg per year of age up to the early 50s, and it is level or slightly lower at older ages. These are differences between people of different ages, not changes within a person.

`nnsreg, fitted` lists the fitted pressure at the ends of the segments, and `nnsreg, slopeplot` graphs the slopes:

![Slope of diastolic blood pressure in each age segment, with 95% confidence intervals](examples/output/readme_slopes.png)

`basis(age_)` saved one variable per segment. In another regression, the coefficient of each variable is the slope of its segment. Here they are the slopes after adjustment for sex, body mass index, and race, with the survey design taken into account:

```stata
svy: regress bpdiast age_* i.sex bmi i.race
lincom age_2 - age_1        // second slope less the first
```

## Syntax

```stata
nnsreg depvar indepvar [if] [in] [, order(#) noise(mean|median) ///
    method(connect|ols) partition(xonly|xy) minobs(#) level(#) ///
    vce(robust | cluster clustvar | hc3 | hc3 clustvar) slopes fitted ///
    noheader notable noplot slopeplot knotlines tx2036style ///
    graph_opts(string) ///
    generate(newvar) basis(stub)]
```

- `order(#)` sets how many levels the partition has. The default, `order(4)`, gives up to nine segments; `order(3)` gives up to five.
- `method(connect)`, the default, joins the group averages. `method(ols)` fits the same segments by least squares; it is the better choice when the regressor has an extreme value.
- `partition(xonly)`, the default, splits on the regressor alone, so the knots do not depend on the outcome. For one regressor, the R package NNS normally does the same in `NNS.reg()`. `partition(xy)` also splits on the outcome; it places more knots, but they depend on the outcome.
- `noise(mean)`, the default, uses means to split the groups and to form the points. `noise(median)` uses medians.
- `minobs(#)` splits only groups with more than `#` observations (default 8).
- `vce()` gives robust or cluster-robust standard errors. `hc3` and `hc3 clustvar` are for small samples and few clusters.
- `slopes` lists the slope of every segment, `fitted` lists the fitted value at the ends of every segment, and `slopeplot` graphs the slopes. `noheader` and `notable` leave out the lines above the coefficient table and the table itself, so `nnsreg, slopes noheader notable` prints only the segments.
- `basis(stub)` saves one variable per segment for use in another command, and `generate(newvar)` saves the fitted values.
- `knotlines` marks the knots on the graph, and `graph_opts()` passes options to it. `tx2036style` draws the graph in the Texas 2036 house colors; it is off by default.

After a fit, `predict` gives fitted values, residuals, and the standard error of the fitted values, and `nnsreg` without arguments shows the results again:

```stata
use texas_education, clear
nnsreg staar_pass spend_pupil, method(ols) slopes
predict yhat
predict resid, residuals
predict se_yhat, stdp
nnsreg, fitted
```

The first coefficient in the output is the slope of the first segment, and the coefficients `knot1`, `knot2`, and so on are changes in slope. The help file (`help nnsreg`) describes every step of the method.

## Reading The Results

- An interval describes the slope at the reported knots: the slope of the line between two neighboring group averages, or with `method(ols)`, the slope of the best line with those knots. It does not cover choosing the order after looking at several fits, or singling out the steepest segment.
- Knots are group means, not estimated thresholds.
- Check the number of observations in a segment before you report its slope. In small samples, or with few clusters, use `vce(hc3)` or `vce(hc3 clustvar)`.
- The fit is descriptive. A bend in the line supports a causal claim only with a research design that does.

## Simulated Examples

`examples/test_nnsreg.do` draws 100 samples from each of three designs and measures how far each fitted curve is from the true one: the root mean squared distance, in the units of the outcome. The table shows the mean over the 100 samples.

| Design | Error SD | `nnsreg` | `nnsreg, method(ols)` | Linear spline, 8 percentile knots | `npregress kernel` | `npregress series` | Straight line |
|---|---|---|---|---|---|---|---|
| Education: smooth S-curve, N = 250 | 4.0 | .96 | .83 | .81 | .80 | .75 | 5.51 |
| Water: flat, then rising, N = 300 | 2.5 | .46 | .44 | .45 | .43 | .42 | 5.12 |
| Clustered: peak and dip, N = 260 | 1.2 | 1.19 | .69 | .86 | .72 | .47 | 9.17 |

At the default order, `nnsreg` follows all three curves. `method(ols)` is about as close to them as the kernel regression and the percentile spline, and the series regression is closest. `order(3)` gives a shorter table and a coarser fit.

`examples/robustness.do` draws 1,000 samples per design and counts how often the 95% interval of each segment contains the slope it describes, at the default order. With independent errors, the share is 94% to 96% in the education and water designs and 97% to 98% in the clustered design, where the intervals are a little wide. With errors correlated within clusters, the first and last segments need more care. With 30 clusters, their intervals contain the slope in 86% to 89% of the samples with `vce(cluster clustvar)` and in 92% to 94% with `vce(hc3 clustvar)`. With 300 clusters, the shares are 92% to 94% and 93% to 95%.

The education and water examples are simulated. They do not describe Texas schools or water systems.

## Scripts

Run these from the top folder of the repository. Their tables and graphs go to `examples/output/`.

- `examples/certify_nnsreg.do` checks the command in a few seconds against cases small enough to work by hand, against regression points from the R package NNS, and against `regress` and `mkspline`.
- `examples/test_nnsreg.do` has more tests, the three simulated examples, and the simulation study above.
- `examples/robustness.do` checks the confidence intervals.
- `examples/motorcycle_example.do` fits the motorcycle data of the Stata manuals and compares methods by cross-validation.
- `examples/r_fidelity.R` compares the fit with `NNS.reg()` in the R package NNS.
- `examples/simulated_data.do` creates the example datasets, `examples/readme_example.do` runs the example above, and `examples/make_sjlogs.do` writes Stata output for LaTeX.

## Repository Layout

- `code/`: the command (`nnsreg.ado`, `nnsreg_p.ado`, `nnsreg_estat.ado`, `nnsreg.sthlp`).
- `data/`: the example datasets.
- `examples/`: the scripts above and their output.
- `github/`: a second copy of the `net install` files.
- `manuscript/`: figures and source files from July 2026. They were made with version 1.3.2 and differ from the current results.
- `webpage/`: an earlier walkthrough, also made with version 1.3.2.

## Changes

- 1.5.0 (2026-12-23): **default results change.** `partition(xonly)` is now the default, so the knots depend on the regressor alone, and `order(4)` is the default depth; type `partition(xy) order(3)` for the earlier defaults. `method(connect)` now reports standard errors that take the regressor as given, and it accepts `vce()`. With `partition(xy)` or `noise(median)` it reports none, because in simulations the earlier ones were unreliable. Earlier versions also added a point halfway between the two middle regression points; it is no longer added, as in the current R package. New: `fitted` lists the fitted value at the ends of every segment, `slopeplot` graphs the slopes, `vce(hc3)` and `vce(hc3 clustvar)` are for small samples and few clusters, `basis()` saves one variable per segment, `predict` has the option `stdp`, the slopes table shows confidence intervals, and `noheader` and `notable` leave out parts of the output. The list of knots is now in `e(knotlist)` instead of `e(knots)`.
- 1.4.0 (2026-12-22): **results change at `order(3)` and above**, and wherever the regressor or the outcome has tied values. Some groups in the recursive partition shared an identifier from the third generation on and were pooled; every group now has its own. Regression points with the same x are merged with weights equal to their group sizes. A boundary value taken from the observations at the smallest or largest x is now their mean (or median), not the mean of the distinct values. Tied regression points no longer make results depend on the sort seed. Typing `nnsreg` alone redisplays the results, which also lets the `bootstrap` prefix run. New results `e(order_used)` and `e(N_groups)`. String cluster variables work, a single cluster gives a clear message, `predict` no longer reports in-range observations as out of range, a failed call keeps earlier estimation results, and `generate()` and the graph no longer need `nnsreg_p.ado`. The help file describes the full algorithm and how ties, small samples, and sparse ranges are handled.
- 1.3.3 (2026-11-09): `nnsreg` now runs under `set dp comma`. The knots were written with a decimal comma and broke the spline expressions (r(198)); they are now written with `%21.0g` and a period, which also keeps full precision when the regressor has a very small scale. The default plot takes its colors from the graph scheme; the Texas 2036 house colors are opt-in with `tx2036style`. `net get nnsreg` now ships the example datasets, and the help's `predict` example scores the `nnsreg` fit rather than `npregress`.

## Citation
Booth, Eric A. “Reportable Segment Slopes for Nonlinear Relationships in Stata (nnsreg)”. MetaArXiv, pre-print (Under Review at Stata Journal)  osf.io/preprints/metaarxiv/dftr7_v1.

## Author

Eric A. Booth, Sr Researcher, Texas 2036 (eric.a.booth@gmail.com).
