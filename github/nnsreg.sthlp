{smcl}
{* *! version 1.5.0  23dec2026}{...}
{vieweralsosee "[R] regress" "help regress"}{...}
{vieweralsosee "[R] npregress kernel" "help npregress kernel"}{...}
{vieweralsosee "[R] lpoly" "help lpoly"}{...}
{vieweralsosee "[R] makespline" "help makespline"}{...}
{vieweralsosee "coefplot" "help coefplot"}{...}
{viewerjumpto "Syntax" "nnsreg##syntax"}{...}
{viewerjumpto "Description" "nnsreg##description"}{...}
{viewerjumpto "Options" "nnsreg##options"}{...}
{viewerjumpto "Examples" "nnsreg##examples"}{...}
{viewerjumpto "Stored results" "nnsreg##results"}{...}
{viewerjumpto "How the fit is built" "nnsreg##methods"}{...}
{viewerjumpto "Ties, small samples, and errors" "nnsreg##edge"}{...}
{viewerjumpto "Cautions" "nnsreg##cautions"}{...}
{viewerjumpto "Author" "nnsreg##author"}{...}

{title:Title}

{phang}
{bf:nnsreg} {hline 2} Nonlinear Nonparametric Statistics (NNS) regression in Stata

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmd:nnsreg}
{depvar}
{it:indepvar}
{ifin}
[{cmd:,} {it:options}]

{pstd}
Typing {cmd:nnsreg} without a variable list redisplays the last results.  The
options {opt level(#)}, {opt slopes}, {opt fitted}, {opt noheader},
{opt notable}, and {opt slopeplot} are allowed, the last one with
{opt knotlines} and {opt graph_opts()}.

{synoptset 25 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Main}
{synopt:{opt ord:er(#)}}number of levels in the partition; default is {cmd:order(4)}{p_end}
{synopt:{opt noi:se(string)}}center used to split groups and to form the regression points: {cmd:mean} or {cmd:median}; default is {cmd:noise(mean)}{p_end}
{synopt:{opt meth:od(string)}}fit type: {cmd:connect} or {cmd:ols}; default is {cmd:method(connect)}{p_end}
{synopt:{opt part:ition(string)}}partition style: {cmd:xonly} or {cmd:xy}; default is {cmd:partition(xonly)}{p_end}
{synopt:{opt min:obs(#)}}split only groups with more than {it:#} observations; default is {cmd:minobs(8)}{p_end}

{syntab:Reporting}
{synopt:{opt l:evel(#)}}set confidence level; default is {cmd:level(95)}{p_end}
{synopt:{opt vce(vcetype)}}{it:vcetype} may be {opt r:obust}, {opt cl:uster} {it:clustvar}, {opt hc3}, or {opt hc3} {it:clustvar}{p_end}
{synopt:{opt slop:es}}report the slope of every segment, with confidence intervals{p_end}
{synopt:{opt fit:ted}}report the fitted value at the ends of every segment, with confidence intervals{p_end}
{synopt:{opt nohe:ader}}leave out the lines above the coefficient table{p_end}
{synopt:{opt notab:le}}leave out the coefficient table{p_end}

{syntab:Graph}
{synopt:{opt nop:lot}}draw no graph{p_end}
{synopt:{opt slopep:lot}}graph the slope of every segment, instead of the data and the fit{p_end}
{synopt:{opt knotl:ines}}add vertical lines at the interior knots{p_end}
{synopt:{opt tx2036style}}draw the graph in the Texas 2036 house colors{p_end}
{synopt:{opt graph_opts(string)}}pass additional {help twoway} graph options{p_end}

{syntab:Generate}
{synopt:{opt gen:erate(newvar)}}create a fitted-value variable for the estimation sample{p_end}
{synopt:{opt bas:is(stub)}}save one variable per segment, {it:stub}{cmd:1}, {it:stub}{cmd:2}, ..., for use in another command{p_end}
{synoptline}
{p2colreset}{...}

{pstd}
After estimation, {cmd:predict} {newvar} [{cmd:,} {cmd:xb} {cmd:residuals}
{cmd:stdp}] computes fitted values ({cmd:xb}, the default), residuals, or the
standard error of the fitted values, which takes the knots as given
({cmd:stdp}).  The spline basis is rebuilt from {cmd:e(knotmat)}, so
{cmd:predict} also scores observations outside the estimation sample.
{cmd:nnsreg} requires Stata 16 or later.

{marker description}{...}
{title:Description}

{pstd}
{cmd:nnsreg} fits a univariate Nonlinear Nonparametric Statistics (NNS) regression curve.
The command splits the data repeatedly at group centers, computes a regression point inside each partition, and represents the fitted curve as a linear spline with data-derived knots.

{pstd}
The command is most useful when an analyst wants to describe which ranges are relatively flat or steep, inspect where the fitted relationship changes, and check whether those features survive alternative specifications.
Its main product is a table of segments, each with a range of the regressor, a count of observations, a slope, and a confidence interval.
The same segments can be used in another command, such as a regression with covariates or survey weights; see {opt basis()}.

{pstd}
{cmd:nnsreg} complements the commands that estimate a smooth curve, such as {helpb npregress} and {helpb lpoly}, and {helpb threshold}, which estimates the location of a break.  Use those when the curve itself or the break is the goal.

{pstd}
The coefficients are posted as a spline basis.  The first coefficient is the first-segment slope.
Coefficients named {cmd:knot1}, {cmd:knot2}, and so on are changes in slope after the NNS-derived knots, whose locations are stored in {cmd:e(knotlist)}.
This design supports {helpb estimates store}, {helpb estimates table}, {helpb predict}, {helpb lincom}, and coefficient plotting workflows.
After {cmd:method(connect)} with {cmd:partition(xy)} or {cmd:noise(median)}, no covariance matrix is stored, so {cmd:lincom}, {cmd:test}, and {cmd:estimates table} are not available; {helpb etable} still works.

{marker options}{...}
{title:Options}

{dlgtab:Main}

{phang}
{opt order(#)} specifies the partition depth.  A larger value allows more line segments.  This can follow curvature more closely, but it can also make the fit more sensitive to local noise.  The default is {cmd:order(4)}, which gives up to nine segments with the default partition; {cmd:order(3)} gives up to five.  {it:#} must be a positive integer; {cmd:order(1)} keeps the sample as one group.

{phang}
{opt noise(string)} specifies the center used for partitioning and regression points.  {cmd:noise(mean)}, the default, uses arithmetic means.  {cmd:noise(median)} uses medians and is a useful sensitivity check when the regressor or outcome is skewed or contains outlying values.

{phang}
{opt method(string)} specifies the fit:

{phang2}
{cmd:method(connect)} connects NNS regression points.  This is the default and is closest to the line-segment construction described in the NNS literature.

{phang2}
{cmd:method(ols)} uses the same NNS-derived knots but estimates the linear spline coefficients by ordinary least squares, so its in-sample fit is never worse than that of {cmd:method(connect)}.  It is also the better choice when the regressor has an extreme value, because the average of a group that contains one can lie far from the curve.

{phang}
{opt partition(string)} specifies the partition style.  {cmd:partition(xonly)}, the default, splits groups along the regressor alone, which makes two groups at each split.  Its knots do not depend on the outcome, so the usual standard errors apply to the slopes.  For one regressor, it is the partition that function {cmd:NNS.reg()} normally uses in version 14.3.1 of the R package NNS.  {cmd:partition(xy)} splits on the regressor and the outcome, which makes up to four groups.  It places more knots, but they depend on the outcome; see {help nnsreg##cautions:Cautions}.

{phang}
{opt minobs(#)} specifies that a group is split only if it holds more than {it:#} observations.  The default is {cmd:minobs(8)}, and {it:#} must be at least 2.  The groups that result can be smaller than {it:#}.  Larger values produce fewer, longer segments and are a useful sensitivity check alongside {opt order()}.  The ranges in the {opt slopes} table lie between neighboring knots, so a range can contain only a few observations or, with {cmd:partition(xy)}, none.

{dlgtab:Reporting}

{phang}
{opt level(#)} sets the confidence level for the reported intervals; the default is {cmd:level(95)} or as set by {helpb set level}.

{phang}
{opt vce(vcetype)} requests standard errors that allow the error variance to change with the regressor.  {it:vcetype} may be {opt robust}, {opt cluster} {it:clustvar}, {opt hc3}, or {opt hc3} {it:clustvar}.  {opt hc3} adjusts each residual, or each cluster of residuals, for its leverage, as {helpb regress} does; choose it when the sample or the number of clusters is small or the regressor is skewed (see {help nnsreg##cautions:Cautions}).  Without this option, the standard errors assume independent observations with the same error variance at every value of the regressor.  The option is allowed with {cmd:method(ols)} and with the default form of {cmd:method(connect)}, that is, {cmd:partition(xonly)} and {cmd:noise(mean)}.

{phang}
{opt slopes} reports a table of per-segment slopes, each the cumulative sum of the spline coefficients up to that segment, with its standard error, confidence interval, and number of observations.  These are the same quantities the manual {helpb lincom} recipe below produces; the table is also stored in {cmd:e(segments)}.  An observation at a knot counts in the segment that begins there.  With {cmd:method(connect)}, a slope joins the averages of two neighboring groups, so it also uses observations just outside its range.

{phang}
{opt fitted} reports the fitted value at the lowest value of the regressor, at each knot, and at the highest value, which are the ends of the segments, with standard errors and confidence intervals that take the knots as given.  The table is also stored in {cmd:e(fitted)}.  For other values of the regressor, use {cmd:predict} with {cmd:xb} and with {cmd:stdp}.

{phang}
{opt noheader} leaves out the lines above the coefficient table, and {opt notable} leaves out the coefficient table.  With both, {cmd:nnsreg, slopes noheader notable} prints only the table of segments.

{dlgtab:Graph}

{phang}
{opt noplot} draws no graph.  By default, {cmd:nnsreg} graphs the data and the fitted curve.

{phang}
{opt slopeplot} graphs the slopes instead: one horizontal line per segment, as wide as its range and at the height of its slope, with a confidence interval and a line at zero.  Slopes from ranges with fewer than {opt minobs()} observations are dashed.  {cmd:nnsreg, slopeplot} draws this graph from the results in memory.

{phang}
{opt knotlines} adds vertical dashed lines at the interior knots.

{phang}
{opt tx2036style} draws the graph in the Texas 2036 house colors.  This is an
internal Texas 2036 style and is off by default; without it the graph takes
its colors from the current graph scheme.  The option must be typed in full.

{phang}
{opt graph_opts(string)} passes standard {help twoway} options to the graph.

{dlgtab:Generate}

{phang}
{opt generate(newvar)} creates a fitted-value variable for the estimation sample.

{phang}
{opt basis(stub)} saves one variable per segment, {it:stub}{cmd:1}, {it:stub}{cmd:2}, and so on, to be used in place of the regressor in another command.  Each variable is the part of the regressor that lies in one segment, so its coefficient is the slope of that segment.  In a regression with covariates, it is the adjusted slope.  To test whether the slope changes at a knot, compare the coefficients on both sides with {helpb test} or {helpb lincom}.  The variables are created wherever the regressor is not missing.  With {cmd:partition(xonly)} the knots do not depend on the outcome, so the standard errors of the other command apply.  The knots are found without weights.

{marker examples}{...}
{title:Examples}

{pstd}The first examples use data from the Stata website.  The others use
{cmd:texas_education.dta}, one of three simulated datasets that come with the
package.  This command copies it, {cmd:texas_water.dta}, and
{cmd:clustered_peak_dip.dta} into the current folder:{p_end}
{phang2}{stata `"net get nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/")"' : . net get nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/")}{p_end}

{pstd}Diastolic blood pressure by age, with a table of segments{p_end}
{phang2}{stata "webuse nhanes2, clear" : . webuse nhanes2, clear}{p_end}
{phang2}{stata "nnsreg bpdiast age, vce(robust) slopes basis(age_)" : . nnsreg bpdiast age, vce(robust) slopes basis(age_)}{p_end}

{pstd}From the same results, the fitted value at the ends of the segments,
without the other output, and a graph of the slopes{p_end}
{phang2}{stata "nnsreg, fitted noheader notable" : . nnsreg, fitted noheader notable}{p_end}
{phang2}{stata "nnsreg, slopeplot" : . nnsreg, slopeplot}{p_end}

{pstd}The same segments in a survey regression with covariates.  The
coefficients on {cmd:age_1}, {cmd:age_2}, ... are the adjusted slopes.  The last
command compares the second slope with the first.{p_end}
{phang2}{stata "svy: regress bpdiast age_* i.sex bmi i.race" : . svy: regress bpdiast age_* i.sex bmi i.race}{p_end}
{phang2}{stata "lincom age_2 - age_1" : . lincom age_2 - age_1}{p_end}

{pstd}Cluster-robust standard errors, with the sampling units of the survey as
clusters{p_end}
{phang2}{stata "egen psu_id = group(strata psu)" : . egen psu_id = group(strata psu)}{p_end}
{phang2}{stata "nnsreg bpdiast age, vce(cluster psu_id) slopes" : . nnsreg bpdiast age, vce(cluster psu_id) slopes}{p_end}

{pstd}Education example: fit NNS connect and NNS OLS, then compare{p_end}
{phang2}{stata "use texas_education, clear" : . use texas_education, clear}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, method(connect) generate(fit_connect)" : . nnsreg staar_pass spend_pupil, method(connect) generate(fit_connect)}{p_end}
{phang2}{stata "estimates store edu_connect" : . estimates store edu_connect}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, method(ols) generate(fit_ols)" : . nnsreg staar_pass spend_pupil, method(ols) generate(fit_ols)}{p_end}
{phang2}{stata "estimates store edu_ols" : . estimates store edu_ols}{p_end}
{phang2}{stata "estimates table edu_connect edu_ols, b se stats(r2 rmse N)" : . estimates table edu_connect edu_ols, b se stats(r2 rmse N)}{p_end}

{pstd}Slope of the second segment: the first coefficient plus the first
change in slope.  Adding every knot coefficient gives the slope of the last
segment.{p_end}
{phang2}{stata "estimates restore edu_ols" : . estimates restore edu_ols}{p_end}
{phang2}{stata "lincom spend_pupil + knot1" : . lincom spend_pupil + knot1}{p_end}

{pstd}Report the slope of every segment{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, method(ols) slopes" : . nnsreg staar_pass spend_pupil, method(ols) slopes}{p_end}

{pstd}Sensitivity checks: change order, center, partition style, and minimum group size{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, order(3) noplot" : . nnsreg staar_pass spend_pupil, order(3) noplot}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, noise(median) noplot" : . nnsreg staar_pass spend_pupil, noise(median) noplot}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, method(ols) partition(xy) noplot" : . nnsreg staar_pass spend_pupil, method(ols) partition(xy) noplot}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, minobs(20) noplot" : . nnsreg staar_pass spend_pupil, minobs(20) noplot}{p_end}

{pstd}Prediction after {cmd:nnsreg} (restore the stored OLS fit first, so
{cmd:predict} scores the {cmd:nnsreg} model){p_end}
{phang2}{stata "estimates restore edu_ols" : . estimates restore edu_ols}{p_end}
{phang2}{stata "predict yhat" : . predict yhat}{p_end}
{phang2}{stata "predict resid, residuals" : . predict resid, residuals}{p_end}
{phang2}{stata "predict se_yhat, stdp" : . predict se_yhat, stdp}{p_end}

{pstd}Compare with linear regression and kernel regression{p_end}
{phang2}{stata "regress staar_pass spend_pupil" : . regress staar_pass spend_pupil}{p_end}
{phang2}{stata "npregress kernel staar_pass spend_pupil" : . npregress kernel staar_pass spend_pupil}{p_end}

{pstd}The full verification, comparison, and Monte Carlo script,
{cmd:examples/test_nnsreg.do}, and a short script of checks that can be worked
by hand, {cmd:examples/certify_nnsreg.do}, are in the GitHub repository
({browse "https://github.com/ericabooth/NNS-stata-public"}); they are not part
of {cmd:net install}.{p_end}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:nnsreg} stores the following in {cmd:e()}:

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations{p_end}
{synopt:{cmd:e(N_clust)}}number of clusters, if the standard errors are clustered{p_end}
{synopt:{cmd:e(N_exact)}}number of observations, or of clusters, that alone support part of the curve; stored if {opt vce()} is specified{p_end}
{synopt:{cmd:e(r2)}}coefficient of determination, 1 - sum(e^2)/sum((y-ybar)^2){p_end}
{synopt:{cmd:e(r2_a)}}adjusted coefficient of determination{p_end}
{synopt:{cmd:e(rmse)}}root mean squared error, sqrt(sum(e^2)/(N-k)), where k is the number of coefficients{p_end}
{synopt:{cmd:e(rss)}}residual sum of squares{p_end}
{synopt:{cmd:e(mss)}}model sum of squares{p_end}
{synopt:{cmd:e(F)}}model F statistic; missing for {cmd:method(connect)}, and with fewer clusters than slopes{p_end}
{synopt:{cmd:e(ll)}}log likelihood; missing for {cmd:method(connect)}{p_end}
{synopt:{cmd:e(ll_0)}}log likelihood of the constant-only model; missing for {cmd:method(connect)}{p_end}
{synopt:{cmd:e(order)}}partition depth requested{p_end}
{synopt:{cmd:e(order_used)}}deepest order at which a group was split; 1 if none was{p_end}
{synopt:{cmd:e(N_groups)}}number of groups in the final partition{p_end}
{synopt:{cmd:e(minobs)}}value of {opt minobs()}{p_end}
{synopt:{cmd:e(df_m)}}model degrees of freedom{p_end}
{synopt:{cmd:e(df_r)}}residual degrees of freedom; number of clusters less one if the standard errors are clustered{p_end}
{synopt:{cmd:e(rank)}}rank of {cmd:e(V)}, or the number of coefficients when {cmd:e(V)} is not stored{p_end}
{synopt:{cmd:e(xmin)}}minimum of the regressor in the estimation sample{p_end}
{synopt:{cmd:e(xmax)}}maximum of the regressor in the estimation sample{p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:nnsreg}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(title)}}estimation-command title{p_end}
{synopt:{cmd:e(properties)}}{cmd:b V}, or {cmd:b} when {cmd:e(V)} is not stored{p_end}
{synopt:{cmd:e(estat_cmd)}}{cmd:nnsreg_estat}, which rejects unsupported {cmd:estat} calls{p_end}
{synopt:{cmd:e(predict)}}{cmd:nnsreg_p}{p_end}
{synopt:{cmd:e(depvar)}}dependent variable name{p_end}
{synopt:{cmd:e(indepvar)}}independent variable name{p_end}
{synopt:{cmd:e(method)}}{cmd:connect} or {cmd:ols}{p_end}
{synopt:{cmd:e(model)}}{cmd:connect} for the connected fit; {cmd:ols} for the least-squares fit{p_end}
{synopt:{cmd:e(noise)}}{cmd:mean} or {cmd:median}{p_end}
{synopt:{cmd:e(partition)}}{cmd:xy} or {cmd:xonly}{p_end}
{synopt:{cmd:e(knotlist)}}space-separated interior knots{p_end}
{synopt:{cmd:e(vce)}}{cmd:ols}, {cmd:robust}, {cmd:cluster}, {cmd:hc3}, or {cmd:none}{p_end}
{synopt:{cmd:e(vcetype)}}display label for robust or cluster-robust standard errors, when applicable{p_end}
{synopt:{cmd:e(clustvar)}}cluster variable, if the standard errors are clustered{p_end}
{synopt:{cmd:e(basis)}}stub of the saved variables, if {opt basis()} is specified{p_end}

{p2col 5 20 24 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}coefficient vector{p_end}
{synopt:{cmd:e(beta)}}standardized coefficient vector{p_end}
{synopt:{cmd:e(V)}}variance-covariance matrix; not stored when {cmd:e(vce)} is {cmd:none}{p_end}
{synopt:{cmd:e(knotmat)}}interior knot locations (full precision, column vector){p_end}
{synopt:{cmd:e(segments)}}one row per segment: x_lo, x_hi, slope, se, n{p_end}
{synopt:{cmd:e(fitted)}}one row per end of a segment: x, fitted, se{p_end}

{p2col 5 20 24 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample{p_end}

{pstd}
For {cmd:method(connect)}, {cmd:e(r2)} and {cmd:e(rmse)} are computed from
raw (uncentered) squared residuals because the connected fit is not least
squares, so its residuals need not average zero.  {cmd:e(rss)}, {cmd:e(mss)},
and {cmd:e(r2_a)} are recomputed from the connected predictions; the
OLS-specific F and log-likelihood statistics are left missing.  With
{cmd:partition(xy)} or {cmd:noise(median)}, this method reports no standard
errors, {cmd:e(vce)} is {cmd:none}, and the {cmd:se} columns of
{cmd:e(segments)} and {cmd:e(fitted)} are missing.  After the {cmd:bootstrap}
or {cmd:jackknife} prefix, {cmd:e(vce)} names the prefix, and
{cmd:nnsreg, slopes fitted} uses its standard errors.

{marker methods}{...}
{title:How the fit is built}

{pstd}
The center of a group is its mean, or its median with {cmd:noise(median)}.

{phang}
1. {it:Partition.}  At order 1, the estimation sample is one group.  At each
higher order, up to {opt order()}, {cmd:nnsreg} takes every group formed at the
previous order that has more than {opt minobs()} observations and splits it at
its center.  {cmd:partition(xonly)} separates observations at or below the
center of the regressor from those above it.  {cmd:partition(xy)} also
separates observations at or below the center of the outcome from those above
it.

{phang}
2. {it:Regression points.}  Each final group gives one point, the center of its
regressor values and the center of its outcome values.  Points with the same x
are merged, and their y values are averaged with weights equal to the group
sizes.

{phang}
3. {it:Boundary points.}  At the smallest x, {cmd:nnsreg} fits one line to the
observations up to the first regression point and another to the observations
up to halfway there.  The boundary y is the average of the two predictions,
weighted by the number of observations in each fit.  If the first fit would
use fewer than six observations, or the second would have a single x value,
the boundary y is the center of the outcome among the observations at the
smallest x.  The largest x is handled in the same way.

{phang}
4. {it:Knots.}  The points are sorted by x, and a boundary point that has the
same x as a regression point is averaged with it.  The first and last points
are the ends of the curve.  The points between them are the interior knots,
k1 < k2 < ... < kM.

{phang}
5. {it:Fit.}  The curve is
{it:_cons} + {it:b0}*x + {it:b1}*max(0, x-k1) + ... + {it:bM}*max(0, x-kM).
{cmd:method(connect)} sets the coefficients so that the curve passes through
every point.  {cmd:method(ols)} estimates them by least squares.  The slope of
segment s is {it:b0} plus the first s-1 knot coefficients.

{phang}
6. {it:Standard errors.}  For {cmd:method(ols)} they are those of
{helpb regress} on the spline terms.  For {cmd:method(connect)} with
{cmd:partition(xonly)} and {cmd:noise(mean)}, every coefficient is a fixed
weighted sum of the outcome values once the regressor is given, so its
covariance matrix follows from the weights.  The error variance, or the
squared residuals for robust and cluster-robust errors, comes from the
least-squares spline on the same knots, with the finite-sample factors that
{cmd:regress} uses.  {cmd:vce(hc3)} uses the residual that each observation or
cluster has when it is left out of that spline.

{pstd}
With {cmd:partition(xonly)}, the groups and regression points match those of
function {cmd:NNS.part()} in version 14.3.1 of the R package NNS, when that
function is given the same order and {cmd:type = "XONLY"}, {cmd:obs.req = 0},
and {cmd:noise.reduction = "mean"}.  By default the R package uses another
center and chooses the order from the data, and its boundary points follow
other rules, so the default fits of the two programs differ.

{marker edge}{...}
{title:Ties, small samples, and errors}

{phang}
{it:Ties.}  Observations equal to a center go to the lower group.  Values that
differ only by rounding error count as equal.

{phang}
{it:Empty quadrants and groups that cannot be split.}  A quadrant without
observations gives no regression point.  A group whose observations all fall
on the same side of its center stays whole.

{phang}
{it:Small samples.}  Splitting ends when no group has more than {opt minobs()}
observations.  If that happens before the requested order, the output says so
and {cmd:e(order_used)} reports the order reached.

{phang}
{it:Segments with few observations.}  Knots are centers of groups, so the range
between two adjacent knots can contain few observations and, with
{cmd:partition(xy)}, none.  Its slope then describes the line between two nearby
points and can be very steep.  The {opt slopes} table shows the count for every
range.

{phang}
{it:Errors.}  {cmd:nnsreg} stops with a message if there are fewer than 3
observations, if the regressor has fewer than 3 distinct values, if the
spline has as many coefficients as observations, if {cmd:vce(cluster)} is
given fewer than 2 clusters, or if the regressor is named {cmd:knot1},
{cmd:knot2}, and so on, which are names of coefficients.  Earlier estimation
results are then kept.

{phang}
{it:Prediction.}  Beyond the smallest and largest x in the estimation sample,
{cmd:predict} extends the first and last segments in a straight line and
prints a note.

{phang}
{it:Bootstrap.}  Use {cmd:bootstrap _b:} {cmd:nnsreg} ... only if every
resample gives the same number of knots.  {cmd:bootstrap} does not stop if
they differ.  It leaves out resamples with a different number of knots, and
the output shows how many.  After a fit without standard errors, it keeps
those with more knots, although their coefficients belong to other knots.
Otherwise, bootstrap a quantity that is defined for every resample, such as
the difference between the fitted values at two chosen x values.

{marker cautions}{...}
{title:Cautions}

{pstd}
{cmd:nnsreg} is descriptive unless paired with a research design.  A bend in the fitted curve is not a causal estimate by itself.

{pstd}
{it:What the intervals describe.}  With {cmd:partition(xonly)}, an interval is
for a slope at the reported knots: for {cmd:method(ols)}, the slope of the
best linear spline with those knots, and for {cmd:method(connect)}, the slope
of the line between two neighboring points when each y is replaced by its
expected value.  It is not an interval for the steepest or flattest slope of a
curve inside the segment, or for the location of a change.  {cmd:nnsreg} does
not estimate thresholds; see {helpb threshold}.

{pstd}
{it:What the intervals leave out.}  They do not account for choosing
{opt order()} after looking at several fits, or for singling out the steepest
of several segments.  Set the order in advance, and use a stricter level when
you test several slopes.

{marker small}{...}
{pstd}
{it:Few clusters and small samples.}  As in any regression,
{cmd:vce(cluster)} and {cmd:vce(robust)} need many clusters or observations.
Here the count that matters is the number in the range of a segment, and the
first and last segments have the fewest.  {cmd:vce(hc3)} is made for this
case.  In simulations with 30 clusters, the 95% intervals for those two
segments contained the slope they describe in 76% to 89% of the samples with
{cmd:vce(cluster)}, depending on the design, and in 91% to 94% with
{cmd:vce(hc3} {it:clustvar}{cmd:)}.  With 300 clusters, {cmd:vce(cluster)}
reached 91% to 95%.  If one observation,
or one cluster, alone supports part of the curve, the fit passes through it and
leaves no residual there, so any of these standard errors is too small beside
it.  The output says when that happens.

{pstd}
{it:partition(xy).}  The outcome helps to choose the knots, and the intervals
of {cmd:method(ols)} ignore that.  {cmd:method(connect)} then reports no
standard errors, because in simulations intervals from the usual formula
missed their target far more often than stated.

{pstd}
Before you report a segment, check its number of observations, look at the
graph, and refit with other values of {opt order()}, {opt minobs()}, and
{opt noise()}.  When prediction accuracy is central, compare {cmd:nnsreg} with
{helpb npregress kernel}, splines, and simpler baselines using a common
validation metric.

{pstd}
{helpb margins} and {cmd:estat} (other than {cmd:estat bootstrap}) are not supported: the coefficient names ({cmd:knot1}, {cmd:knot2}, and so on) are spline-basis terms, not variables in the dataset, and the generated basis variables are temporary.  Use {helpb lincom} on the stored coefficients, or the {opt slopes} option and {cmd:e(segments)}, to report marginal slopes.  

{marker author}{...}
{title:Author}

{pstd}
Eric A. Booth, Sr Researcher, Texas 2036{break}
Support: eric.a.booth@gmail.com{break}
https://github.com/ericabooth/NNS-stata-public

{title:References}

{p 4 8 2}
Hayfield, T., and J. S. Racine. 2008. Nonparametric econometrics: The np package. {it:Journal of Statistical Software} 27(5): 1-32.

{p 4 8 2}
Jann, B. 2014. Plotting regression coefficients and other estimates. {it:Stata Journal} 14(4): 708-737.

{p 4 8 2}
Vinod, H. D., and F. Viole. 2018. Nonparametric regression using clusters. {it:Computational Economics} 52(4): 1317-1334.

{p 4 8 2}
Viole, F. 2026. NNS: Nonlinear Nonparametric Statistics. R package version 14.3.1. https://CRAN.R-project.org/package=NNS

{p 4 8 2}
Viole, F., and D. Nawrocki. 2013. {it:Nonlinear Nonparametric Statistics: Using Partial Moments}. CreateSpace Independent Publishing Platform.
{p_end}
