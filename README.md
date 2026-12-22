# nnsreg

`nnsreg` is a Stata implementation of univariate Nonlinear Nonparametric Statistics (NNS) regression. It partitions the data, computes regression points, and represents the fitted curve as a linear spline with data-driven knots.

The package is designed for applied users who want to inspect where a fitted relationship changes, identify relatively flat or steep ranges, and check whether those features survive sensitivity checks.

## What Questions Does It Help Answer?

- Where does the fitted relationship change direction or slope?
- Which parts of the observed support look flat, steep, or threshold-like?
- Are the slope changes robust to `order()`, `noise(mean|median)`, and `partition(xy|xonly)`?
- Do segmented fits recover a known or expected pattern better than a linear model or kernel smoother?
- Can the shape be reported with stored estimates, predicted values, residuals, and coefficient plots?

This makes `nnsreg` useful when the analyst needs more than a smooth curve: for example, clustered support, sharp local features, threshold-style patterns, or a reportable set of slope-change components.

## Install

From Stata:

```stata
net install nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/") replace
net get nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/") replace
```

`net get` copies the three example datasets used in the help file (`texas_education.dta`, `texas_water.dta`, `clustered_peak_dip.dta`) into the current folder.

For local development from this folder:

```stata
adopath ++ "`c(pwd)'/code"
which nnsreg
help nnsreg
```

<img width="695" height="511" alt="Screenshot 2026-08-10 at 6 44 23 PM" src="https://github.com/user-attachments/assets/02281231-cdea-4f66-b7ee-ebfb7a80f1e5" />

## Syntax

```stata
nnsreg depvar indepvar [if] [in] [, order(integer) noise(mean|median) ///
    method(connect|ols) partition(xy|xonly) minobs(integer) level(cilevel) ///
    vce(robust|cluster clustvar) slopes noplot knotlines tx2036style graph_opts(string) ///
    generate(newvar)]
```

Key options:

- `order(#)` sets the partition depth. Larger values allow more segments.
- `noise(mean)` uses means to form partition centers and regression points.
- `noise(median)` is a robustness check when outliers or skewness may matter.
- `method(connect)` connects NNS regression points directly.
- `method(ols)` estimates an OLS linear spline using NNS-derived knots.
- `partition(xy)`, the default, splits on both the regressor and the outcome.
- `partition(xonly)` splits on the regressor alone. It gives fewer, longer segments, and its knots do not depend on the outcome. The R package NNS uses this partition in `NNS.reg()` for one regressor.
- `minobs(#)` sets the smallest group the partition keeps splitting (default 8). An adjacent-knot range can still contain fewer observations, or none.
- `vce(robust|cluster clustvar)` requests robust or cluster-robust standard errors for the least-squares stage (`method(ols)` only).
- `slopes` reports per-segment slopes with delta-method standard errors (also stored in `e(segments)`).
- `knotlines` overlays the interior knots on the default plot.
- `tx2036style` draws the default plot in the Texas 2036 house colors. It is off by default; without it the plot uses the current graph scheme's colors.
- `generate(newvar)` stores fitted values for the estimation sample.

## Example Workflow

Run the full simulation, comparison, and figure script:

```stata
do examples/test_nnsreg.do
```

The script:

- Simulates an education example with diminishing returns.
- Simulates a water infrastructure example with threshold behavior.
- Simulates a clustered peak/dip benchmark inspired by NNS segmentation examples.
- Compares `regress`, `npregress kernel`, `nnsreg, method(connect)`, and `nnsreg, method(ols)`.
- Runs NNS sensitivity checks for `order()`, `noise()`, and partition choices.
- Exports single-method fit panels, a coefficient plot with knot-located labels, and a knot-location figure to `manuscript/`.
- Repeats the whole comparison across 100 Monte Carlo replications of each design and writes `manuscript/table_mc_summary.csv`.
- Writes single-run diagnostics to `manuscript/table_model_diagnostics.csv`.

`examples/certify_nnsreg.do` runs in a few seconds and checks the command against cases small enough to work by hand, against regression points from the R package NNS 14.3.1, and against `regress` on the same spline terms:

```stata
do examples/certify_nnsreg.do
```

## Interpreting The Examples

The examples are simulated. They test whether the commands recover known nonlinear shapes and do not estimate real Texas policy effects.

The 100-replication Monte Carlo study (seeds recorded in the script) compares `nnsreg` with `npregress kernel` and `npregress series`:

- In the smooth education and water designs, both `npregress` estimators recover the true curve more accurately on average; the mean error of NNS OLS at `order(3)` is higher by about 0.13 to 0.20.
- In the clustered peak/dip design, NNS OLS at `order(3)` and `npregress series` have about the same mean error (0.46 and 0.47). The error of NNS OLS varies less from draw to draw (standard deviation 0.06, against 0.33 for the series and 0.23 for the kernel).
- Moving NNS OLS from `order(3)` to `order(4)` raises the mean error in all three designs.

On the motorcycle data, repeated five-fold cross-validation gives mean held-out RMSEs of 24.07 for `npregress series`, 24.22 for NNS OLS, and 24.52 for `npregress kernel`. These differences are smaller than the spread across repeats (standard deviations of 0.8 to 1.3). The NNS output additionally reports range slopes and support counts for descriptive follow-up.

That is the intended use case: consider `nnsreg` when segmented structure or slope-change interpretation matters, particularly as a differently tuned comparison on clustered support. It reports a compact segment summary with named ranges, slopes, and support counts. Use validation and comparison fits to decide whether it adds value in a given application.

## Postestimation

After fitting:

```stata
nnsreg staar_pass spend_pupil, order(3) method(ols) partition(xy) generate(yhat)
estimates store nns_ols
predict resid, residuals
estimates table nns_ols, b se stats(r2 rmse N)
nnsreg, slopes        // redisplay the results with the slope of every segment
```

The first coefficient is the first segment slope. Knot coefficients are changes in slope after adaptive knots.

## Repository Layout

- `code/`: Stata package files (`nnsreg.ado`, `nnsreg_p.ado`,
  `nnsreg_estat.ado`, `nnsreg.sthlp`).
- `examples/`: simulated data generator, full verification script, the
  `motorcycle_example.do` real-data illustration (repeated k-fold
  cross-validation), `robustness.do` (interval coverage and an alternative
  clustered design), `certify_nnsreg.do` (checks that can be worked by hand), and `r_fidelity.R` (comparison against the R NNS package).
- `data/`: simulated example datasets.
- `manuscript/`: the article draft of July 2026, with its figures and tables.
- `webpage/`: webdoc2 page and statashiny companion.
- `github/`: `net install` files.
- `literature/`: background literature organized into `core_nns/` and `comparators/`.

## Changes

- 1.4.0 (2026-12-22): **results change at `order(3)` and above**, and wherever the regressor or the outcome has tied values. Some groups in the recursive partition shared an identifier from the third generation on and were pooled; every group now has its own. Regression points with the same x are merged with weights equal to their group sizes. A boundary value taken from the observations at the smallest or largest x is now their mean (or median), not the mean of the distinct values. Tied regression points no longer make results depend on the sort seed. Typing `nnsreg` alone redisplays the results, which also lets the `bootstrap` prefix run. New results `e(order_used)` and `e(N_groups)`. String cluster variables work, a single cluster gives a clear message, `predict` no longer reports in-range observations as out of range, a failed call keeps earlier estimation results, and `generate()` and the graph no longer need `nnsreg_p.ado`. The help file describes the full algorithm and how ties, small samples, and sparse ranges are handled.
- 1.3.3 (2026-11-09): `nnsreg` now runs under `set dp comma`. The knots were written with a decimal comma and broke the spline expressions (r(198)); they are now written with `%21.0g` and a period, which also keeps full precision when the regressor has a very small scale. The default plot takes its colors from the graph scheme; the Texas 2036 house colors are opt-in with `tx2036style`. `net get nnsreg` now ships the example datasets, and the help's `predict` example scores the `nnsreg` fit rather than `npregress`.

## Caveats

The current package is univariate. The `method(ols)` intervals describe the best linear-spline approximation at the reported knots and take those knots as given; with `partition(xonly)` the knots depend on the regressor alone. The `method(connect)` standard errors come from a rescaled OLS covariance matrix and are rough references. With `partition(xy)`, their intervals missed the slopes they describe far more often than the stated level in simulations, so do not use them to judge whether a slope differs from zero. A bend in the fitted line is descriptive unless paired with a research design that supports a causal claim. Empty or thinly supported ranges should be treated as prompts for inspection, not as local evidence.

When prediction is the main goal, compare `nnsreg` against `npregress kernel`, splines, and simpler baselines using a common validation metric. A future machine-learning version would be most useful if it adds validation-based tuning, multivariate partitioning, and uncertainty summaries.

## Citation
Booth, Eric A. “Reportable Segment Slopes for Nonlinear Relationships in Stata (nnsreg)”. MetaArXiv, pre-print (Under Review at Stata Journal)  osf.io/preprints/metaarxiv/dftr7_v1.

## Author

Eric A. Booth, Sr Researcher, Texas 2036 (eric.a.booth@gmail.com).
