# nnsreg

`nnsreg` is a Stata command for one outcome and one regressor. It divides the range of the regressor into segments, fits a connected line through them, and lists the range, the number of observations, the slope, and a confidence interval for each segment. The method is univariate Nonlinear Nonparametric Statistics (NNS) regression: the data are split repeatedly at group means, and the line joins the averages of the groups.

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

This copies small simulated datasets (`texas_education.dta`, which the examples in the help file use, `texas_water.dta`, and `clustered_peak_dip.dta`) into the current folder:

```stata
net get nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/") replace
```

`nnsreg` requires Stata 16 or later.

## Example

Diastolic blood pressure by age, from a dataset on the Stata website:

```stata
webuse nhanes2, clear
nnsreg bpdiast age, vce(robust) basis(age_)
```

The knots are the ages at which one segment ends and the next begins, and the standard errors treat them as fixed. Below a few lines that describe the fit, the output has this table:

```text
Slope of each segment, taking the knots as given
------------------------------------------------------------------------------
                                                    Robust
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

`basis(age_)` saved one variable per segment. When these variables replace age in another regression, the coefficient of each one is the slope of its segment. In the survey regression below, the coefficients are the slopes after adjustment for sex, body mass index, and race. The last command compares the second slope with the first:

```stata
svy: regress bpdiast age_* i.sex bmi i.race
lincom age_2 - age_1
```

Such a regression uses least squares. Without covariates and survey weights, it gives the slopes of `method(ols)` and not those of the default table.

## Syntax

```stata
nnsreg depvar indepvar [if] [in] [, order(# | cv[, cv_options]) noise(mean|median) ///
    method(connect|ols) partition(xonly|xy) minobs(#) level(#) ///
    vce(robust | cluster clustvar | hc3 | hc3 clustvar) fitted ///
    coefficients noheader notable slopes noplot slopeplot knotlines ///
    tx2036style graph_opts(string) ///
    generate(newvar) basis(stub)]
```

- `order(#)` sets the depth of the repeated splits into smaller groups. A higher order allows more and shorter segments. `order(1)` keeps the sample as one group. The default, `order(4)`, gives up to nine segments, and `order(3)` gives up to five. With a weak relationship (an R-squared of about .25 or less) in a small sample (up to about 250 observations), `order(3)` is often closer to the underlying curve than `order(4)`, and its confidence intervals for the slopes are usually less than half as wide as those of `order(4)`. If you expect a peak or dip no wider than about two segments of the default fit, use `order(5)` or `order(6)`, or let `order(cv)` choose the order (see [Choosing the order](#choosing-the-order)).
- `method(connect)`, the default, joins the group averages. `method(ols)` fits the same segments by least squares. It is the better choice when the regressor has an extreme value. [Choosing the method](#choosing-the-method) describes when each one is closer to the underlying curve.
- With `partition(xonly)`, the default, the splits use the regressor alone and the knots do not depend on the outcome. For one regressor, the R package NNS normally does the same in `NNS.reg()`. `partition(xy)` also splits on the outcome and places more knots, which then depend on the outcome.
- `noise(mean)`, the default, uses means to split the groups and to form the points that the line joins, one per group. `noise(median)` uses medians.
- `minobs(#)` splits only groups with more than `#` observations (default 8).
- `vce()` gives robust standard errors, or cluster-robust ones, which also allow observations in the same cluster to be correlated. `hc3` and `hc3 clustvar` are for small samples and few clusters.
- `fitted` also lists the fitted value at the ends of every segment, and `coefficients` also lists the coefficients of the spline. `slopeplot` graphs the slopes. `noheader` leaves out the lines above the table, and `notable` leaves out the table itself. To print only the fitted values, type `nnsreg, fitted noheader notable`. `slopes` shows the table of segments even with `notable`.
- `basis(stub)` saves one variable per segment for use in another command, and `generate(newvar)` saves the fitted values. With `partition(xy)`, the data cannot always tell the slopes on the two sides of a knot apart. When they cannot, a note lists the saved variables to add together before you use them in the other command.
- `knotlines` marks the knots on the graph, and `graph_opts()` passes options to it. `tx2036style` draws the graph in the Texas 2036 house colors and is off by default.

After a fit, `predict` gives fitted values, residuals, and the standard error of the fitted values, and `nnsreg` without arguments shows the results again:

```stata
use texas_education, clear
nnsreg staar_pass spend_pupil, method(ols)
predict yhat
predict resid, residuals
predict se_yhat, stdp
nnsreg, fitted
```

`nnsreg, coefficients` lists the coefficients of the spline: the first is the slope of the first segment, and `knot1`, `knot2`, and so on are changes in slope. The help file (`help nnsreg`) describes every step of the method.

## Choosing The Method

At the same order, `method(connect)` and `method(ols)` use the same knots. If the regressor has an extreme value, `method(ols)` is the better choice. Otherwise, the choice depends on what you report.

If you report slopes and use `order(3)` or higher, the slopes of `method(connect)` are usually closer to those of the underlying curve. Their standard errors are also smaller.

For fitted values, the choice depends on the order, the shape of the curve, the number of observations, and the part of the range:

- With `order(3)` or lower, `method(ols)` is usually closer to the underlying curve. If the curve has a sharp peak or dip, this holds at any order up to 5.
- On a smooth curve at the default `order(4)`, the two methods are about equally close in samples of a few hundred observations. With 1,000 or more observations, `method(ols)` is usually closer if the curve bends clearly.
- On a smooth curve with `order(5)` or higher, `method(connect)` is usually closer, except in samples of many thousands of observations.
- Near the two ends of the range, among the outer 5 percent of the observations on each side, `method(ols)` is usually closer with `order(3)` and `order(4)`, and the two are about level at higher orders.

## Choosing The Order

`nnsreg` uses `order(4)`, up to nine segments, unless you type another order. If nine segments may be too few or too many, `order(cv)` chooses the order from the data and then reports the slopes at that order:

```stata
webuse motorcycle, clear
nnsreg accel time, order(cv, seed(1)) vce(hc3)
```

The command divides the sample at random into five parts, fits the line to four of them, and predicts the outcome in the fifth, until each part has been left out once (cross-validation). It does this for the orders from 1 to 7 and with 20 random divisions of the sample. The output lists the prediction error of every order, marks the smallest, and continues with the usual table for that order. The errors are also stored in `e(cv)`.

`order(cv)` fits the line about 700 times. On a recent computer, this takes about 10 seconds with 300 observations and a few minutes with 25,000. A dot appears after each of the 20 divisions. To cut the time to a quarter, type `order(cv, repeats(5))`. Because the standard errors do not account for an order that the outcome helped to choose, say in your report how you chose the order, and show the slopes at the default order as well. The help file describes the other settings: `orders()`, `folds()`, `seed()`, and `nodots`.

## Reading The Results

- Each interval is for the slope of one segment, with the knots taken as given. With `method(connect)`, this is the slope of the line between the expected values of two neighboring group averages (in the first and last segments, of the end point and the nearest group average). With `method(ols)`, it is the slope of that segment in the best linear spline with those knots.
- The confidence level applies to each interval separately and not to all intervals together. Choose the order before you look at the slopes. When you test several slopes, use a higher confidence level (`level()`).
- If `order(cv)` chose the order from the same data, the confidence intervals are slightly too narrow. In 1,000 samples of each simulated example below, 93 to 95 percent of the 95% intervals then contain the slope they describe, against 95 to 97 percent of the intervals at the default order.
- Knots are group means (or medians, with `noise(median)`), not estimated thresholds.
- With fewer than 50 observations in the first or last segment, or with few clusters, use `vce(hc3)` or `vce(hc3 clustvar)`.
- The fit is descriptive. A bend in the line supports a causal claim only if the research design supports one.

## Simulated Examples

`examples/test_nnsreg.do` fits three simulated examples and compares the fitted curve with the true one for `nnsreg`, a linear spline with percentile knots, and `npregress`. It shows `nnsreg` at its default order and at the order that cross-validation chooses. `examples/robustness.do` checks how often the 95% interval of each segment contains the slope it describes. Results are in `examples/output/`. The data are simulated and do not describe Texas schools or water systems.

In 100 new samples from each design, `method(ols)` at the default order is about as close to the true curve as the kernel regression. It is also about as close as the spline with eight percentile knots in the education and water designs, and closer than that spline in the design with a sharp peak and dip. The default fit, `method(connect)` at the same order, is farther from the true curve. Its average distance from that curve is 3 percent larger than that of `method(ols)` in the water design, 16 percent larger in the education design, and 72 percent larger in the design with a sharp peak and dip.

With the order that `order(cv)` chooses, both `method(connect)` and `method(ols)` are closer to the true curve than the kernel regression in at least 97 of the 100 samples of the design with a sharp peak and dip. In that design, they are also closer on average than the percentile spline when cross-validation chooses the number of knots of the spline. In the education and water designs, `method(ols)` is closer to the true curve at the default order than at the order that `order(cv)` chooses.

## Scripts

Run these from the top folder of the repository. Their tables and graphs go to `examples/output/`.

- `examples/certify_nnsreg.do` checks the command in less than a minute against cases small enough to work by hand, against regression points from the R package NNS, and against `regress` and `mkspline`. It also checks `order(cv)` against its steps written out.
- `examples/choose_knots.do` defines `choose_knots`, a program that chooses the number of knots of a spline by the same cross-validation that `order(cv)` uses in `nnsreg`. The next three scripts use it.
- `examples/test_nnsreg.do` has more tests, the three simulated examples, and a simulation study with 100 samples per design. It takes about two hours, nearly all of it for choosing the orders.
- `examples/robustness.do` checks the confidence intervals, at the default order and at the order that `order(cv)` chooses. It takes a little less than two hours.
- `examples/motorcycle_example.do` fits the motorcycle data of the Stata manuals and compares methods by cross-validation. It takes a little less than two hours.
- `examples/r_fidelity.R` compares the fit with `NNS.reg()` in the R package NNS.
- `examples/simulated_data.do` creates the example datasets, `examples/readme_example.do` runs the example above, and `examples/make_sjlogs.do` writes Stata output for LaTeX.

## Repository Layout

- `code/`: the command and its help file (`nnsreg.ado`, `nnsreg_p.ado`, `nnsreg_estat.ado`, `nnsreg.sthlp`).
- `data/`: the example datasets.
- `examples/`: the scripts above and their output.
- `github/`: a second copy of the `net install` files.
- `manuscript/`: figures and source files from July 2026. They were made with version 1.3.2 and differ from the current results.
- `webpage/`: an earlier walkthrough, also made with version 1.3.2.

## Changes

- 1.7.0 (2026-12-26): `order(cv)` chooses the order by cross-validation and fits the line at that order. It takes the place of the command `choose_order` in version 1.6.0.
- 1.6.0 (2026-12-25): the command `choose_order` compares orders by cross-validation. The output of `nnsreg` is the table of segments, and `coefficients` adds the table of changes in slope. Decimals stored as `float` are read as exact decimals, and the legend is below the graph. Results can differ from 1.5.0 with decimal values, with whole numbers above 2^24 (about 16.8 million) stored as `float`, with `partition(xy)`, with `vce()`, and when the regressor has extreme values or is far from zero compared with its range. `e(rank)` can differ when the regressor has much larger values than the outcome.
- 1.5.0 (2026-12-23): the defaults are `partition(xonly)`, which places the knots from the regressor alone, and `order(4)`, which gives up to nine segments. `method(connect)` reports standard errors and accepts `vce()`. `fitted`, `slopeplot`, `basis()`, `noheader`, `notable`, `vce(hc3)`, and `predict, stdp` are new, and the knots are in `e(knotlist)`. Results differ from 1.4.0, whose defaults were `partition(xy)` and `order(3)` and which also added a point halfway between the two middle regression points.
- 1.4.0 (2026-12-22): every group of the partition has its own identifier, and regression points with the same x are merged. Typing `nnsreg` alone redisplays the results, so the `bootstrap` prefix works. `e(order_used)` and `e(N_groups)` are new. Results can differ from 1.3.3 at `order(3)` and above and with tied values.
- 1.3.3 (2026-11-09): works with `set dp comma`. The graph uses the colors of the graph scheme, and `net get nnsreg` copies the example datasets.
- 1.3.2 (2026-07-18): first version on GitHub.

## Citation
Booth, Eric A. “Reportable Segment Slopes for Nonlinear Relationships in Stata (nnsreg)”. MetaArXiv, pre-print (Under Review at Stata Journal)  osf.io/preprints/metaarxiv/dftr7_v1.

## Author

Eric A. Booth, Sr Researcher, Texas 2036 (eric.a.booth@gmail.com).
