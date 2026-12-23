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
net install nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/github") replace
```

This copies the three small datasets that the help file uses (`texas_education.dta`, `texas_water.dta`, `clustered_peak_dip.dta`) into the current folder:

```stata
net get nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/github") replace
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

![Slope of diastolic blood pressure in each age segment, with 95% confidence intervals](../examples/output/readme_slopes.png)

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

The scripts, the simulated examples, and the list of changes are described in the [main README](../README.md).

## Author

Eric A. Booth, Sr Researcher, Texas 2036 (eric.a.booth@gmail.com).
