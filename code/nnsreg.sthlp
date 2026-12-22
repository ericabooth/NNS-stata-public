{smcl}
{* *! version 1.4.0  22dec2026}{...}
{vieweralsosee "[R] regress" "help regress"}{...}
{vieweralsosee "[R] npregress kernel" "help npregress kernel"}{...}
{vieweralsosee "[R] lpoly" "help lpoly"}{...}
{vieweralsosee "[R] mkspline" "help mkspline"}{...}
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
Typing {cmd:nnsreg} without a variable list redisplays the last results; the
options {opt level(#)} and {opt slopes} are allowed.

{synoptset 25 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Main}
{synopt:{opt ord:er(#)}}hierarchical partition depth; default is {cmd:order(3)}{p_end}
{synopt:{opt noi:se(string)}}partition center and regression-point summary: {cmd:mean} or {cmd:median}; default is {cmd:noise(mean)}{p_end}
{synopt:{opt meth:od(string)}}fit type: {cmd:connect} or {cmd:ols}; default is {cmd:method(connect)}{p_end}
{synopt:{opt part:ition(string)}}partition style: {cmd:xy} or {cmd:xonly}; default is {cmd:partition(xy)}{p_end}
{synopt:{opt min:obs(#)}}minimum group size that a partition keeps splitting; default is {cmd:minobs(8)}{p_end}

{syntab:Reporting}
{synopt:{opt l:evel(#)}}set confidence level; default is {cmd:level(95)}{p_end}
{synopt:{opt vce(vcetype)}}{it:vcetype} may be {opt r:obust} or {opt cl:uster} {it:clustvar}; allowed only with {cmd:method(ols)}{p_end}
{synopt:{opt slop:es}}report per-segment slopes and their standard errors{p_end}

{syntab:Plot}
{synopt:{opt nop:lot}}suppress the default scatter-and-fit graph{p_end}
{synopt:{opt knotl:ines}}overlay vertical lines at the interior knots on the default graph{p_end}
{synopt:{opt tx2036style}}draw the default graph in the Texas 2036 house colors{p_end}
{synopt:{opt graph_opts(string)}}pass additional {help twoway} graph options{p_end}

{syntab:Generate}
{synopt:{opt gen:erate(newvar)}}create a fitted-value variable for the estimation sample{p_end}
{synoptline}
{p2colreset}{...}

{pstd}
After estimation, {cmd:predict} {newvar} [{cmd:,} {cmd:xb} {cmd:residuals}]
computes fitted values ({cmd:xb}, the default) or residuals.  The spline
basis is rebuilt from {cmd:e(knotmat)}, so {cmd:predict} also scores
observations outside the estimation sample.  {cmd:nnsreg} requires Stata 16
or later.

{marker description}{...}
{title:Description}

{pstd}
{cmd:nnsreg} fits a univariate Nonlinear Nonparametric Statistics (NNS) regression curve.
The command recursively partitions the data using partial-moment quadrants, computes a regression point inside each partition, and represents the fitted curve as a linear spline with data-derived knots.

{pstd}
The command is most useful when an analyst wants to describe which ranges are relatively flat or steep, inspect where the fitted relationship changes, and check whether those features survive alternative specifications.
In simulation comparisons distributed with the package, {helpb npregress kernel} and {cmd:npregress series} recover smooth conditional means more accurately on average.  In the clustered benchmark, {cmd:nnsreg} with {cmd:method(ols)} has about the same mean error as {cmd:npregress series}, and its error varies less across replications.
{cmd:nnsreg} also fits without a bandwidth choice and yields a compact segment summary with named ranges, slopes, and support counts.

{pstd}
The coefficients are posted as a spline basis.  The first coefficient is the first-segment slope.
Coefficients named {cmd:knot1}, {cmd:knot2}, and so on are changes in slope after the NNS-derived knots, whose locations are stored in {cmd:e(knots)}.
This design supports {helpb estimates store}, {helpb estimates table}, {helpb predict}, {helpb lincom}, and coefficient plotting workflows.

{marker options}{...}
{title:Options}

{dlgtab:Main}

{phang}
{opt order(#)} specifies the partition depth.  A larger value allows more line segments.  This can follow curvature more closely, but it can also make the fit more sensitive to local noise.  The default is {cmd:order(3)}.

{phang}
{opt noise(string)} specifies the center used for partitioning and regression points.  {cmd:noise(mean)}, the default, uses arithmetic means.  {cmd:noise(median)} uses medians and is a useful sensitivity check when the regressor or outcome is skewed or contains outlying values.

{phang}
{opt method(string)} specifies the fit:

{phang2}
{cmd:method(connect)} connects NNS regression points.  This is the default and is closest to the line-segment construction described in the NNS literature.

{phang2}
{cmd:method(ols)} uses the same NNS-derived knots but estimates the linear spline coefficients by ordinary least squares.  This typically improves in-sample fit because coefficients are optimized after the knots are chosen.

{phang}
{opt partition(string)} specifies the partition style.  {cmd:partition(xy)}, the default, splits eligible groups using both the regressor and the outcome, which makes up to four groups at each split.  {cmd:partition(xonly)} splits only along the regressor, which makes two.  It gives fewer and longer segments, and its knots do not depend on the outcome.  For one regressor, it is the partition that function {cmd:NNS.reg()} uses in version 14.3.1 of the R package NNS.

{phang}
{opt minobs(#)} sets the smallest group the recursive partition keeps splitting; a group is split only if it holds more than {it:#} observations.  The default is {cmd:minobs(8)}.  Larger values produce fewer, longer segments and are a useful sensitivity check alongside {opt order()}.  Because the reported x ranges lie between adjacent regression-point knots, a range can contain fewer than {it:#} observations, or none at all, even though every partition group obeys {opt minobs()}.

{dlgtab:Reporting}

{phang}
{opt level(#)} sets the confidence level for the reported intervals; the default is {cmd:level(95)} or as set by {helpb set level}.

{phang}
{opt vce(vcetype)} requests a robust or cluster-robust covariance estimate for the least-squares stage.  {it:vcetype} may be {opt robust} or {opt cluster} {it:clustvar}.  It is allowed only with {cmd:method(ols)}, whose coefficients are ordinary least squares on the spline basis; the standard errors remain conditional on the data-derived knots.

{phang}
{opt slopes} reports a table of per-segment slopes, each the cumulative sum of the spline coefficients up to that segment, with delta-method standard errors and the number of observations in the range.  These are the same quantities the manual {helpb lincom} recipe below produces; the table is also stored in {cmd:e(segments)}.  A range with no observations represents interpolation between adjacent knots.

{dlgtab:Plot}

{phang}
{opt noplot} suppresses the default graph.

{phang}
{opt knotlines} overlays vertical dashed lines at the interior knot locations on the default graph.

{phang}
{opt tx2036style} draws the default graph in the Texas 2036 house colors
(gray markers, an orange fit line, and a light gray background).  This is an
internal Texas 2036 style and is off by default; without it the graph takes
its colors from the current graph scheme.  The option must be typed in full.

{phang}
{opt graph_opts(string)} passes standard {help twoway} options to the default graph.

{dlgtab:Generate}

{phang}
{opt generate(newvar)} creates a fitted-value variable for the estimation sample.

{marker examples}{...}
{title:Examples}

{pstd}The examples use three simulated datasets that come with the package.
This command copies {cmd:texas_education.dta}, {cmd:texas_water.dta}, and
{cmd:clustered_peak_dip.dta} into the current folder:{p_end}
{phang2}{stata `"net get nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/")"' : . net get nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/")}{p_end}

{pstd}Education example: fit NNS connect and NNS OLS, then compare{p_end}
{phang2}{stata "use texas_education, clear" : . use texas_education, clear}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, order(3) method(connect) generate(fit_connect)" : . nnsreg staar_pass spend_pupil, order(3) method(connect) generate(fit_connect)}{p_end}
{phang2}{stata "estimates store edu_connect" : . estimates store edu_connect}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, order(3) method(ols) generate(fit_ols)" : . nnsreg staar_pass spend_pupil, order(3) method(ols) generate(fit_ols)}{p_end}
{phang2}{stata "estimates store edu_ols" : . estimates store edu_ols}{p_end}
{phang2}{stata "estimates table edu_connect edu_ols, b se stats(r2 rmse N)" : . estimates table edu_connect edu_ols, b se stats(r2 rmse N)}{p_end}

{pstd}Slope of the second segment: the first coefficient plus the first
change in slope.  Adding every knot coefficient gives the slope of the last
segment.{p_end}
{phang2}{stata "estimates restore edu_ols" : . estimates restore edu_ols}{p_end}
{phang2}{stata "lincom spend_pupil + knot1" : . lincom spend_pupil + knot1}{p_end}

{pstd}Report the slope of every segment, with knots that depend on spending
alone{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, order(3) method(ols) partition(xonly) slopes" : . nnsreg staar_pass spend_pupil, order(3) method(ols) partition(xonly) slopes}{p_end}

{pstd}Cluster-robust standard errors for the least-squares fit{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, order(3) method(ols) vce(cluster district_id)" : . nnsreg staar_pass spend_pupil, order(3) method(ols) vce(cluster district_id)}{p_end}

{pstd}Sensitivity checks: change order, center, partition style, and minimum group size{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, order(2) noplot" : . nnsreg staar_pass spend_pupil, order(2) noplot}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, order(3) noise(median) noplot" : . nnsreg staar_pass spend_pupil, order(3) noise(median) noplot}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, order(3) method(ols) partition(xonly) noplot" : . nnsreg staar_pass spend_pupil, order(3) method(ols) partition(xonly) noplot}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, order(3) minobs(20) noplot" : . nnsreg staar_pass spend_pupil, order(3) minobs(20) noplot}{p_end}

{pstd}Prediction after {cmd:nnsreg} (restore the stored OLS fit first, so
{cmd:predict} scores the {cmd:nnsreg} model){p_end}
{phang2}{stata "estimates restore edu_ols" : . estimates restore edu_ols}{p_end}
{phang2}{stata "predict yhat" : . predict yhat}{p_end}
{phang2}{stata "predict resid, residuals" : . predict resid, residuals}{p_end}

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
{synopt:{cmd:e(N_clust)}}number of clusters when {cmd:vce(cluster ...)} is specified{p_end}
{synopt:{cmd:e(r2)}}coefficient of determination, 1 - sum(e^2)/sum((y-ybar)^2){p_end}
{synopt:{cmd:e(r2_a)}}adjusted coefficient of determination{p_end}
{synopt:{cmd:e(rmse)}}root mean squared error, sqrt(sum(e^2)/df_r){p_end}
{synopt:{cmd:e(rss)}}residual sum of squares{p_end}
{synopt:{cmd:e(mss)}}model sum of squares{p_end}
{synopt:{cmd:e(F)}}model F statistic; missing for {cmd:method(connect)}{p_end}
{synopt:{cmd:e(ll)}}log likelihood; missing for {cmd:method(connect)}{p_end}
{synopt:{cmd:e(ll_0)}}log likelihood of the constant-only model; missing for {cmd:method(connect)}{p_end}
{synopt:{cmd:e(order)}}partition depth requested{p_end}
{synopt:{cmd:e(order_used)}}deepest order at which a group was split; 1 if none was{p_end}
{synopt:{cmd:e(N_groups)}}number of groups in the final partition{p_end}
{synopt:{cmd:e(minobs)}}minimum group size for splitting{p_end}
{synopt:{cmd:e(df_m)}}model degrees of freedom{p_end}
{synopt:{cmd:e(df_r)}}residual degrees of freedom{p_end}
{synopt:{cmd:e(xmin)}}minimum of the regressor in the estimation sample{p_end}
{synopt:{cmd:e(xmax)}}maximum of the regressor in the estimation sample{p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:nnsreg}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(title)}}estimation-command title{p_end}
{synopt:{cmd:e(estat_cmd)}}{cmd:nnsreg_estat}, which rejects unsupported {cmd:estat} calls{p_end}
{synopt:{cmd:e(predict)}}{cmd:nnsreg_p}{p_end}
{synopt:{cmd:e(depvar)}}dependent variable name{p_end}
{synopt:{cmd:e(indepvar)}}independent variable name{p_end}
{synopt:{cmd:e(method)}}{cmd:connect} or {cmd:ols}{p_end}
{synopt:{cmd:e(model)}}{cmd:connect} for the connected fit; {cmd:ols} for the least-squares fit{p_end}
{synopt:{cmd:e(noise)}}{cmd:mean} or {cmd:median}{p_end}
{synopt:{cmd:e(partition)}}{cmd:xy} or {cmd:xonly}{p_end}
{synopt:{cmd:e(knots)}}space-separated interior knots{p_end}
{synopt:{cmd:e(vce)}}{cmd:ols}, {cmd:robust}, {cmd:cluster}, or {cmd:heuristic}{p_end}
{synopt:{cmd:e(vcetype)}}display label for robust, cluster-robust, or heuristic standard errors, when applicable{p_end}
{synopt:{cmd:e(clustvar)}}cluster variable when {cmd:vce(cluster ...)} is specified{p_end}

{p2col 5 20 24 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}coefficient vector{p_end}
{synopt:{cmd:e(beta)}}standardized coefficient vector{p_end}
{synopt:{cmd:e(V)}}variance-covariance matrix{p_end}
{synopt:{cmd:e(knotmat)}}interior knot locations (full precision, column vector){p_end}
{synopt:{cmd:e(segments)}}per-segment table: x_lo, x_hi, slope, se, n, one row per segment{p_end}

{p2col 5 20 24 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample{p_end}

{pstd}
For {cmd:method(connect)}, {cmd:e(r2)} and {cmd:e(rmse)} are computed from
raw (uncentered) squared residuals because the connected fit is not least
squares, so its residuals need not average zero.  {cmd:e(rss)}, {cmd:e(mss)},
and {cmd:e(r2_a)} are recomputed from the connected predictions; the
OLS-specific F and log-likelihood statistics are left missing.  For this
method, {cmd:e(vce)} is {cmd:heuristic} and {cmd:e(model)} is {cmd:connect},
so stored metadata does not mislabel the connected fit as OLS.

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
4. {it:Central point.}  When the number of regression points is even,
{cmd:nnsreg} adds a point halfway between the two middle ones.  Its y is the
center of the outcome among the observations between them or, if there are
none, the average of their two y values.

{phang}
5. {it:Knots.}  The points are sorted by x, and a boundary or central point that
has the same x as a regression point is averaged with it.  The first and last
points are the ends of the curve.  The points between them are the interior
knots, k1 < k2 < ... < kM.

{phang}
6. {it:Fit.}  The curve is
{it:_cons} + {it:b0}*x + {it:b1}*max(0, x-k1) + ... + {it:bM}*max(0, x-kM).
{cmd:method(connect)} sets the coefficients so that the curve passes through
every point.  {cmd:method(ols)} estimates them by least squares.  The slope of
segment s is {it:b0} plus the first s-1 knot coefficients.

{pstd}
With {cmd:partition(xonly)}, the groups and regression points match those of
function {cmd:NNS.part()} with {cmd:type = "XONLY"} and {cmd:obs.req = 0} in
version 14.3.1 of the R package NNS.  The boundary and central points follow
the rules above, so the fitted curves of the two programs can differ near
those points.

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
between two adjacent knots can contain few observations or none.  Its slope
then describes the line between two nearby points and can be very steep.  The
{opt slopes} table shows the count for every range.

{phang}
{it:Errors.}  {cmd:nnsreg} stops with a message if there are fewer than 3
observations, if the regressor has fewer than 3 distinct values, if the
spline has as many coefficients as observations, or if {cmd:vce(cluster)} is
given fewer than 2 clusters.  Earlier estimation results are then kept.

{phang}
{it:Prediction.}  Beyond the smallest and largest x in the estimation sample,
{cmd:predict} extends the first and last segments in a straight line and
prints a note.

{phang}
{it:Bootstrap.}  {cmd:bootstrap _b:} {cmd:nnsreg} ... runs only if every
resample gives the same number of knots.  Otherwise, bootstrap a quantity that
is defined for every resample, such as the difference between the fitted
values at two chosen x values.

{marker cautions}{...}
{title:Cautions}

{pstd}
{cmd:nnsreg} is descriptive unless paired with a research design.  A bend or threshold in the fitted curve is not a causal estimate by itself.

{pstd}
Use {cmd:method(ols)} if you need confidence intervals.  They describe the best
linear-spline approximation at the reported knots, and they take the knots as
given.  With {cmd:partition(xonly)} the knots depend only on the regressor.
With {cmd:partition(xy)} they also depend on the outcome.  The intervals do
not account for choosing {opt order()} after looking at several fits, or for
singling out the steepest of several segments.

{pstd}
The standard errors for {cmd:method(connect)} come from an OLS spline
covariance matrix rescaled by the connected fit's residual variance.  They are
rough references.  In simulations they were too wide with
{cmd:partition(xonly)}.  With {cmd:partition(xy)}, the intervals missed the
slopes they describe far more often than their stated level.  Do not use them
to judge whether a slope differs from zero.

{pstd}
Before you report a segment, check its number of observations, look at the
graph, and refit with other values of {opt order()}, {opt minobs()}, and
{opt noise()}.  When prediction accuracy is central, compare {cmd:nnsreg} with
{helpb npregress kernel}, splines, and simpler baselines using a common
validation metric.

{pstd}
{helpb margins} and {cmd:estat} are not supported: the coefficient names ({cmd:knot1}, {cmd:knot2}, and so on) are spline-basis terms, not variables in the dataset, and the generated basis variables are temporary.  Use {helpb lincom} on the stored coefficients, or the {opt slopes} option and {cmd:e(segments)}, to report marginal slopes.  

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
