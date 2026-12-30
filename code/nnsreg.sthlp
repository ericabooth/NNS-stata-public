{smcl}
{* *! version 1.7.0  26dec2026}{...}
{vieweralsosee "[R] regress" "help regress"}{...}
{vieweralsosee "[R] npregress kernel" "help npregress kernel"}{...}
{vieweralsosee "[R] lpoly" "help lpoly"}{...}
{vieweralsosee "[R] makespline" "help makespline"}{...}
{vieweralsosee "mkspline (Stata 17 or earlier)" "help mkspline"}{...}
{vieweralsosee "coefplot" "help coefplot"}{...}
{viewerjumpto "Syntax" "nnsreg##syntax"}{...}
{viewerjumpto "Description" "nnsreg##description"}{...}
{viewerjumpto "Options" "nnsreg##options"}{...}
{viewerjumpto "Choosing the order" "nnsreg##order"}{...}
{viewerjumpto "Examples" "nnsreg##examples"}{...}
{viewerjumpto "Stored results" "nnsreg##results"}{...}
{viewerjumpto "How the fit is built" "nnsreg##methods"}{...}
{viewerjumpto "Ties, small samples, and errors" "nnsreg##edge"}{...}
{viewerjumpto "Reading the results" "nnsreg##cautions"}{...}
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
options {opt level(#)}, {opt fitted}, {opt coefficients}, {opt slopes},
{opt noheader}, {opt notable}, and {opt slopeplot} are allowed.  With
{opt slopeplot}, so are {opt knotlines}, {opt tx2036style}, and
{opt graph_opts()}.

{synoptset 25 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Main}
{synopt:{opt ord:er(#)}}depth of the repeated splits; a higher {it:#} allows more segments; default is {cmd:order(4)}{p_end}
{synopt:{cmd:order(cv}[{cmd:,} {help nnsreg##cv:{it:cv_options}}]{cmd:)}}choose the order by cross-validation; slow, because the line is fitted about 700 times{p_end}
{synopt:{opt noi:se(string)}}center used to split groups and to form the regression points: {cmd:mean} or {cmd:median}; default is {cmd:noise(mean)}{p_end}
{synopt:{opt meth:od(string)}}{cmd:connect} joins the group averages; {cmd:ols} uses least squares with the same knots; default is {cmd:method(connect)}{p_end}
{synopt:{opt part:ition(string)}}variables on which groups are split: {cmd:xonly}, the regressor; {cmd:xy}, the regressor and the outcome; default is {cmd:partition(xonly)}{p_end}
{synopt:{opt min:obs(#)}}split only groups with more than {it:#} observations; default is {cmd:minobs(8)}{p_end}

{syntab:Reporting}
{synopt:{opt l:evel(#)}}set confidence level; default is {cmd:level(95)}{p_end}
{synopt:{opt vce(vcetype)}}{it:vcetype} may be {opt r:obust}, {opt cl:uster} {it:clustvar}, {opt hc3}, or {opt hc3} {it:clustvar}{p_end}
{synopt:{opt fit:ted}}also report the fitted value at the smallest and largest value of the regressor and at every knot (where two segments meet){p_end}
{synopt:{opt coef:ficients}}also report the spline coefficients: the first slope and the changes in slope{p_end}
{synopt:{opt nohe:ader}}leave out the lines above the table{p_end}
{synopt:{opt notab:le}}leave out the table of segments{p_end}
{synopt:{opt slop:es}}show the table of segments even with {opt notable}{p_end}

{syntab:Graph}
{synopt:{opt nop:lot}}draw no graph{p_end}
{synopt:{opt slopep:lot}}graph the slope of every segment, instead of the data and the fit{p_end}
{synopt:{opt knotl:ines}}add vertical lines at the knots{p_end}
{synopt:{opt tx2036style}}draw the graph in the Texas 2036 house colors{p_end}
{synopt:{opt graph_opts(string)}}pass additional {help twoway} graph options{p_end}

{syntab:Generate}
{synopt:{opt gen:erate(newvar)}}create a fitted-value variable for the estimation sample{p_end}
{synopt:{opt bas:is(stub)}}save one variable per segment, {it:stub}{cmd:1}, {it:stub}{cmd:2}, ..., for use in another command{p_end}
{synoptline}
{p2colreset}{...}

{pstd}
After estimation, {cmd:predict} {dtype} {newvar} {ifin}
[{cmd:,} {cmd:xb} | {cmdab:r:esiduals} | {cmd:stdp}] computes fitted values
({cmd:xb}, the default), residuals, or the standard error of the fitted values
({cmd:stdp}).  This standard error treats the knots as fixed, although they were
found from the data.  Because the knots are stored with the results,
{cmd:predict} also works for observations outside the estimation sample.
{cmd:nnsreg} requires Stata 16 or later.

{marker description}{...}
{title:Description}

{pstd}
{cmd:nnsreg} fits a univariate Nonlinear Nonparametric Statistics (NNS) regression curve.
The command splits the observations repeatedly into groups at the group means (or medians).  Each final group gives one regression point: the mean of the regressor and the mean of the outcome in that group.  By default, the fitted curve joins these points with straight lines.  The regressor values of the points are the knots, where the slope can change.  A segment is the part of the line between two neighboring knots, or between the first or last knot and the end of the data.

{pstd}
The command is most useful when an analyst wants to describe which ranges are relatively flat or steep, inspect where the fitted relationship changes, and check whether the flat and steep ranges remain with other settings, such as another {opt order()}.
The output is a table with one row per segment: its range, number of observations, slope, standard error, and confidence interval.
The same segments can be used in another command, such as a regression with covariates or survey weights; see {opt basis()}.

{pstd}
{cmd:nnsreg} complements the commands that estimate a smooth curve, such as {helpb npregress} and {helpb lpoly} (in R, the package np; Hayfield and Racine 2008), and {helpb threshold}, which estimates the location of a break.  Use {cmd:npregress} or {cmd:lpoly} when you want the curve itself, and {cmd:threshold} when you want the location of the break.

{pstd}
The coefficients in {cmd:e(b)} are those of a linear spline, not the slopes in the table of segments.  The first coefficient is the slope of the first segment.
Coefficients named {cmd:knot1}, {cmd:knot2}, and so on are changes in slope after the NNS-derived knots, whose locations are stored in {cmd:e(knotlist)}.
The option {opt coefficients} lists these coefficients.
This design supports {helpb estimates store}, {helpb estimates table}, {helpb predict}, {helpb lincom}, and coefficient plots, such as those of {cmd:coefplot} (Jann 2014).
No covariance matrix is stored after {cmd:method(connect)} with {cmd:partition(xy)} or {cmd:noise(median)}.  The commands {cmd:lincom}, {cmd:test}, and {cmd:estimates table} are then not available, but {cmd:etable} (Stata 17 or later) still works.

{marker options}{...}
{title:Options}

{dlgtab:Main}

{phang}
{opt order(#)} sets the depth of the repeated splits.  {cmd:order(1)} keeps the sample as one group, and each higher order adds one round of splits.  In each round, every group with more than {opt minobs()} observations is split.  {cmd:order(4)} has three rounds.  A larger {it:#} allows more line segments.  More segments can follow curvature more closely, but they can also make the fit more sensitive to local noise.  The default is {cmd:order(4)}.  With the default partition, it gives up to nine segments, and {cmd:order(3)} gives up to five.  With a weak relationship (an R-squared of about .25 or less) in a small sample (up to about 250 observations), {cmd:order(3)} is often closer to the underlying curve than {cmd:order(4)}, and its confidence intervals for the slopes are usually less than half as wide as those of {cmd:order(4)}.  If you expect a peak or dip no wider than about two segments of the default fit, use {cmd:order(5)} or {cmd:order(6)}.  {it:#} must be a positive integer.

{marker cv}{...}
{phang}
{cmd:order(cv}[{cmd:,} {it:cv_options}]{cmd:)} chooses the order from the data and then reports the slopes at that order.  {cmd:nnsreg} divides the sample at random into five parts, called folds.  At each order from 1 to 7, it fits the line to four folds and predicts the outcome in the fifth, until every fold has been left out once (five-fold cross-validation).  The knots are formed again in every fit, with the {opt method()}, {opt noise()}, {opt partition()}, and {opt minobs()} that you specify.  The order chosen can therefore differ between {cmd:method(connect)} and {cmd:method(ols)}.  Because one random division can favor an order by chance, {cmd:nnsreg} repeats the cross-validation with 20 random divisions and uses the order whose average squared prediction error is smallest.  See {help nnsreg##order:Choosing the order} for when to use it and how to read the output.

{pmore}
With the default settings, {cmd:nnsreg} fits the line 700 times (7 orders x 5 folds x 20 repeats).  This takes about 10 seconds with 300 observations and a few minutes with 25,000 on a recent computer.  A dot appears after every repeat.  After 20 dots, the comparison is finished.  {cmd:order(cv, repeats(5))} takes a quarter of the time.

{pmore}
{it:cv_options} are

{p 12 16 2}{opth ord:ers(numlist)}, the orders to compare; default is {cmd:orders(1/7)}{p_end}
{p 12 16 2}{opt fol:ds(#)}, the number of folds; default is {cmd:folds(5)}.  The sample must have at least four times as many observations as there are folds; with many tied values or a small {opt minobs()}, more can be needed.{p_end}
{p 12 16 2}{opt rep:eats(#)}, the number of times that the sample is divided anew; default is {cmd:repeats(20)}{p_end}
{p 12 16 2}{opt seed(#)}, the random-number seed.  With the same seed and the same data in the same sort order, {cmd:nnsreg} draws the same folds and chooses the same order again.  The option sets the seed as {helpb set seed} does, so random numbers that you draw after the command also depend on it.{p_end}
{p 12 16 2}{opt nodots}, to leave out the dots{p_end}

{pmore}
{cmd:order(cv)} is not allowed with the {helpb bootstrap}, {helpb jackknife}, and {helpb permute} prefixes, because every replication would choose its own order.  With these prefixes, type the chosen order as a number, for example, {cmd:order(5)}.  The standard errors of {cmd:bootstrap} then do not account for the choice of the order either.

{phang}
{opt noise(string)} specifies the center used for partitioning and regression points.  {cmd:noise(mean)}, the default, uses arithmetic means.  {cmd:noise(median)} uses medians and is a useful sensitivity check when the regressor or outcome is skewed or contains outlying values.

{phang}
{opt method(string)} specifies the fit:

{phang2}
{cmd:method(connect)} connects NNS regression points.  This is the default and is closest to the line-segment construction described in the NNS literature.

{phang2}
{cmd:method(ols)} uses the same NNS-derived knots but estimates the linear spline coefficients by ordinary least squares.  Its in-sample fit is therefore never worse than that of {cmd:method(connect)}.  When the regressor has an extreme value, {cmd:method(ols)} is also the better choice, because the average of a group that contains such a value can lie far from the curve.  Which method is closer to the underlying curve depends on what you report.  For slopes, {cmd:method(connect)} is usually closer with {cmd:order(3)} or higher and also has the smaller standard errors.  For fitted values, {cmd:method(ols)} is usually closer with {cmd:order(3)} or lower, and at any order up to 5 if the curve has a sharp peak or dip.  On a smooth curve at the default {cmd:order(4)}, the fitted values of the two methods are about equally close to the curve in samples of a few hundred observations.  If the curve bends clearly, those of {cmd:method(ols)} are usually closer with 1,000 or more observations.  With {cmd:order(5)} or higher, the fitted values of {cmd:method(connect)} are usually closer on a smooth curve, except in samples of many thousands of observations.  Near the two ends of the range of the regressor, among the outer 5 percent of the observations on each side, the fitted values of {cmd:method(ols)} are usually closer with {cmd:order(3)} and {cmd:order(4)}.  At higher orders, the two methods are about level there.

{phang}
{opt partition(string)} specifies the partition style.  {cmd:partition(xonly)}, the default, splits each group in two along the regressor alone.  Because its knots do not depend on the outcome, the usual standard errors apply to the slopes.  For one regressor, it is the partition that function {cmd:NNS.reg()} normally uses in version 14.3.1 of the R package NNS.  {cmd:partition(xy)} splits on the regressor and the outcome and makes up to four groups at each split.  It places more knots, but these knots depend on the outcome (see {help nnsreg##cautions:Reading the results}).

{phang}
{opt minobs(#)} specifies that a group is split only if it holds more than {it:#} observations.  The default is {cmd:minobs(8)}, and {it:#} must be at least 2.  The groups that result can be smaller than {it:#}.  Larger values produce fewer, longer segments and are a useful sensitivity check alongside {opt order()}.  The ranges in the table lie between neighboring knots, so a range can contain only a few observations or, with {cmd:partition(xy)}, none.

{dlgtab:Reporting}

{phang}
{opt level(#)} sets the confidence level for the reported intervals; the default is {cmd:level(95)} or as set by {helpb set level}.

{phang}
{opt vce(vcetype)} requests standard errors that allow the error variance to change with the regressor.  {it:vcetype} may be {opt robust}, {opt cluster} {it:clustvar}, {opt hc3}, or {opt hc3} {it:clustvar}.  With {it:clustvar}, the standard errors also allow observations in the same cluster to be correlated.  Observations with a missing value of {it:clustvar} are left out before the segments are formed.  {opt hc3} adjusts each residual, or each cluster of residuals, for its leverage, as {helpb regress} does.  Choose {opt hc3} when the first or last segment has fewer than 50 observations or there are few clusters (see {help nnsreg##cautions:Reading the results}).  Without this option, the standard errors assume independent observations with the same error variance at every value of the regressor.  The option is allowed with {cmd:method(ols)} and with the default form of {cmd:method(connect)}, that is, {cmd:partition(xonly)} and {cmd:noise(mean)}.

{phang}
{it:The table of segments} is the standard output and is also stored in {cmd:e(segments)}.  Each slope is the sum of the spline coefficients up to that segment.  In the examples below, {cmd:lincom spend_pupil + knot1} computes this sum for the second segment.  An observation at a knot counts in the segment that begins there.  With {cmd:method(connect)}, a slope is that of the line between the averages of two neighboring groups.  Observations just outside the range of the segment therefore also affect the slope.

{phang}
{opt fitted} also reports the fitted values at the ends of the segments, that is, at the lowest value of the regressor, at each knot, and at the highest value.  The standard errors and confidence intervals in this table take the knots as given.  The table is also stored in {cmd:e(fitted)}.  For other values of the regressor, use {cmd:predict} with {cmd:xb} and with {cmd:stdp}.

{phang}
{opt coefficients} also reports the coefficients of the spline.  The first is the slope of the first segment; {cmd:knot1}, {cmd:knot2}, and so on are the changes in slope at the knots; and {cmd:_cons} is the constant.

{phang}
{opt noheader} leaves out the lines above the table, and {opt notable} leaves out the table of segments, for example, in {cmd:nnsreg, fitted noheader notable}.  {opt slopes} shows the table of segments even with {opt notable}.

{dlgtab:Graph}

{phang}
{opt noplot} draws no graph.  By default, {cmd:nnsreg} graphs the data and the fitted curve.

{phang}
{opt slopeplot} graphs the slopes instead: one horizontal line per segment, as wide as its range and at the height of its slope, with a confidence interval and a line at zero.  Slopes from ranges with fewer than {opt minobs()} observations are dashed.  {cmd:nnsreg, slopeplot} draws this graph from the results in memory.

{phang}
{opt knotlines} adds vertical dashed lines at the knots.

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
{opt basis(stub)} saves one variable per segment, {it:stub}{cmd:1}, {it:stub}{cmd:2}, and so on, to be used in place of the regressor in another command.  Each variable is the part of the regressor that lies in one segment, and its coefficient is the slope of that segment.  In a regression with covariates, the coefficient is the adjusted slope.  Without covariates and weights, a least-squares regression on these variables gives the slopes of {cmd:method(ols)}, not those of the default table.  If the other command omits a variable because of collinearity, the coefficients on the neighboring variables are not the slopes of their segments.  This happens with {cmd:partition(xy)} when the data cannot tell the slopes on the two sides of a knot apart.  A note then lists the sums of variables to use in their place.  To test whether the slope changes at a knot, compare the coefficients on both sides with {helpb test} or {helpb lincom}.  The variables are created wherever the regressor is not missing.  The standard errors of the other command apply with {cmd:partition(xonly)}, because the knots then do not depend on the outcome.  {cmd:nnsreg} finds the knots without weights, even if the other command uses weights.

{marker order}{...}
{title:Choosing the order}

{pstd}
You do not have to choose an order.  Without the option, {cmd:nnsreg} uses {cmd:order(4)},
which gives up to nine segments.  If you fix the order before you look at the data, the confidence
intervals need no correction for that decision.

{pstd}
Nine segments may be too few if a graph from {helpb lowess} or {helpb lpoly}
shows a narrow peak or dip.  They may be too many if the sample is small or the
relationship is weak.  Use {cmd:order(cv)} in either case.

{pstd}
The output first lists the orders that were compared.  For each order, it shows
the number of segments in the whole sample and the root mean squared error
(RMSE) of the predictions for observations that were left out of the fit
("held-out RMSE").  The RMSE is in the units of the outcome, and a smaller RMSE
means better predictions.  The word "smallest" marks the order that {cmd:nnsreg}
uses.  If two orders have the same RMSE, {cmd:nnsreg} uses the lower one.  The
usual output for the chosen order follows.

{pstd}
If several orders have nearly the same RMSE, the lower order gives fewer and
longer segments with narrower confidence intervals.  You can type that order
yourself, for example, {cmd:order(3)}.

{pstd}
In your report, say that cross-validation chose the order, and show the slopes
at the default order as well.  Because the standard errors do not account for a
choice that used the outcome, the confidence intervals contain the slope that
they describe slightly less often than at the default order.

{pstd}
One observation with the smallest value of the regressor and one with the
largest are used in every fit and are never predicted.  This keeps every
prediction inside the range of the data in the fit.  Because the folds are drawn
by observation, the observations should be independent of one another.  With
clustered data, observations of one cluster can fall in different folds.  The
RMSEs can then be too small and can favor an order that is too high.

{marker examples}{...}
{title:Examples}

{pstd}The first examples use data from the Stata website.  The others use
{cmd:texas_education.dta}, a simulated dataset that comes with the
package.  This command copies it, {cmd:texas_water.dta}, and
{cmd:clustered_peak_dip.dta} into the current folder
({stata `"net get nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/")"':click to run}):{p_end}
{p 4 4 0}{cmd:. net get nnsreg, from("https://raw.githubusercontent.com/ericabooth/NNS-stata-public/main/")}{p_end}

{pstd}If you installed {cmd:nnsreg} from the SSC archive, copy them with this command instead:{p_end}
{p 4 4 0}{cmd:. ssc install nnsreg, all replace}{p_end}

{pstd}Diastolic blood pressure by age; {opt basis()} saves the segments for later use{p_end}
{phang2}{stata "webuse nhanes2, clear" : . webuse nhanes2, clear}{p_end}
{phang2}{stata "nnsreg bpdiast age, vce(robust) basis(age_)" : . nnsreg bpdiast age, vce(robust) basis(age_)}{p_end}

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
{phang2}{stata "nnsreg bpdiast age, vce(cluster psu_id)" : . nnsreg bpdiast age, vce(cluster psu_id)}{p_end}

{pstd}Passing rate ({cmd:staar_pass}) by spending per pupil ({cmd:spend_pupil}):
fit {cmd:method(connect)} and {cmd:method(ols)}, then compare their coefficients and
fit statistics{p_end}
{phang2}{stata "use texas_education, clear" : . use texas_education, clear}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, method(connect) generate(fit_connect)" : . nnsreg staar_pass spend_pupil, method(connect) generate(fit_connect)}{p_end}
{phang2}{stata "estimates store edu_connect" : . estimates store edu_connect}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, method(ols) generate(fit_ols)" : . nnsreg staar_pass spend_pupil, method(ols) generate(fit_ols)}{p_end}
{phang2}{stata "estimates store edu_ols" : . estimates store edu_ols}{p_end}
{phang2}{stata "estimates table edu_connect edu_ols, b se stats(r2 rmse N)" : . estimates table edu_connect edu_ols, b se stats(r2 rmse N)}{p_end}

{pstd}The spline coefficients, and the slope of the second segment from them:
the first coefficient plus the first change in slope.  Adding every knot
coefficient gives the slope of the last segment.{p_end}
{phang2}{stata "estimates restore edu_ols" : . estimates restore edu_ols}{p_end}
{phang2}{stata "nnsreg, coefficients noheader" : . nnsreg, coefficients noheader}{p_end}
{phang2}{stata "lincom spend_pupil + knot1" : . lincom spend_pupil + knot1}{p_end}

{pstd}Sensitivity checks: change the order, the center, the variables on which groups are split, and the minimum group size{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, order(3) noplot" : . nnsreg staar_pass spend_pupil, order(3) noplot}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, noise(median) noplot" : . nnsreg staar_pass spend_pupil, noise(median) noplot}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, method(ols) partition(xy) noplot" : . nnsreg staar_pass spend_pupil, method(ols) partition(xy) noplot}{p_end}
{phang2}{stata "nnsreg staar_pass spend_pupil, minobs(60) noplot" : . nnsreg staar_pass spend_pupil, minobs(60) noplot}{p_end}

{pstd}Prediction after {cmd:nnsreg}: restore {cmd:edu_ols}, the {cmd:method(ols)}
fit stored above, so that {cmd:predict} uses it{p_end}
{phang2}{stata "estimates restore edu_ols" : . estimates restore edu_ols}{p_end}
{phang2}{stata "predict yhat" : . predict yhat}{p_end}
{phang2}{stata "predict resid, residuals" : . predict resid, residuals}{p_end}
{phang2}{stata "predict se_yhat, stdp" : . predict se_yhat, stdp}{p_end}

{pstd}Compare with linear regression and kernel regression{p_end}
{phang2}{stata "regress staar_pass spend_pupil" : . regress staar_pass spend_pupil}{p_end}
{phang2}{stata "npregress kernel staar_pass spend_pupil" : . npregress kernel staar_pass spend_pupil}{p_end}

{pstd}Choose the order by cross-validation.  The data are 133 readings of the
acceleration of the head after simulated motorcycle collisions, and the curve has a
narrow dip.  The RMSE is smallest at order 5 (24.2, against 27.0 at the default
order 4), so the table of segments is that of order 5{p_end}
{phang2}{stata "webuse motorcycle, clear" : . webuse motorcycle, clear}{p_end}
{phang2}{stata "nnsreg accel time, order(cv, seed(1)) vce(hc3)" : . nnsreg accel time, order(cv, seed(1)) vce(hc3)}{p_end}

{pstd}List the RMSEs again, compare only the orders from 3 to 6, and show the
slopes at the default order, to report beside those at order 5{p_end}
{phang2}{stata "matrix list e(cv)" : . matrix list e(cv)}{p_end}
{phang2}{stata "nnsreg accel time, order(cv, orders(3/6) seed(1)) vce(hc3)" : . nnsreg accel time, order(cv, orders(3/6) seed(1)) vce(hc3)}{p_end}
{phang2}{stata "nnsreg accel time, vce(hc3)" : . nnsreg accel time, vce(hc3)}{p_end}

{pstd}The GitHub repository also has scripts that verify the command; {cmd:net install}
does not copy them.  {cmd:examples/certify_nnsreg.do} checks it against cases
small enough to work by hand, against regression points from the R package NNS,
and against {helpb regress} and {helpb mkspline}.
{cmd:examples/test_nnsreg.do} has more tests, comparisons with other smoothers,
and a simulation study:{p_end}
{phang2}{browse "https://github.com/ericabooth/NNS-stata-public"}{p_end}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:nnsreg} stores the following in {cmd:e()}:

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of observations{p_end}
{synopt:{cmd:e(N_clust)}}number of clusters, if the standard errors are clustered{p_end}
{synopt:{cmd:e(N_exact)}}number of observations, or of clusters, without which part of the least-squares spline could not be estimated; stored if {opt vce()} is specified{p_end}
{synopt:{cmd:e(r2)}}coefficient of determination, 1 - sum(e^2)/sum((y-ybar)^2){p_end}
{synopt:{cmd:e(r2_a)}}adjusted coefficient of determination{p_end}
{synopt:{cmd:e(rmse)}}root mean squared error, sqrt(sum(e^2)/(N-k)), where k is the number of coefficients that the data identify{p_end}
{synopt:{cmd:e(rss)}}residual sum of squares{p_end}
{synopt:{cmd:e(mss)}}model sum of squares{p_end}
{synopt:{cmd:e(F)}}model F statistic; missing for {cmd:method(connect)}, and with {opt vce()} if {cmd:e(rank)} is less than k, as it is when {cmd:e(N_exact)} is above 0, or if there are not more than k clusters{p_end}
{synopt:{cmd:e(ll)}}log likelihood; missing for {cmd:method(connect)}{p_end}
{synopt:{cmd:e(ll_0)}}log likelihood of the constant-only model; missing for {cmd:method(connect)}{p_end}
{synopt:{cmd:e(order)}}value of {opt order(#)}, or the order chosen by {cmd:order(cv)}{p_end}
{synopt:{cmd:e(order_used)}}highest order at which a group was split; 1 if no group was split{p_end}
{synopt:{cmd:e(N_groups)}}number of groups in the final partition{p_end}
{synopt:{cmd:e(minobs)}}value of {opt minobs()}{p_end}
{synopt:{cmd:e(cv_folds)}}number of folds, with {cmd:order(cv)}{p_end}
{synopt:{cmd:e(cv_repeats)}}number of random divisions of the sample, with {cmd:order(cv)}{p_end}
{synopt:{cmd:e(df_m)}}model degrees of freedom{p_end}
{synopt:{cmd:e(df_r)}}residual degrees of freedom; number of clusters less one if the standard errors are clustered{p_end}
{synopt:{cmd:e(rank)}}rank of {cmd:e(V)}, or the number of coefficients that the data identify when {cmd:e(V)} is not stored{p_end}
{synopt:{cmd:e(xmin)}}minimum of the regressor in the estimation sample{p_end}
{synopt:{cmd:e(xmax)}}maximum of the regressor in the estimation sample{p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:nnsreg}{p_end}
{synopt:{cmd:e(cmdline)}}command as typed{p_end}
{synopt:{cmd:e(title)}}estimation-command title{p_end}
{synopt:{cmd:e(properties)}}{cmd:b V}, or {cmd:b} when {cmd:e(V)} is not stored{p_end}
{synopt:{cmd:e(estat_cmd)}}{cmd:nnsreg_estat}, which rejects unsupported {cmd:estat} calls{p_end}
{synopt:{cmd:e(predict)}}{cmd:nnsreg_p}{p_end}
{synopt:{cmd:e(marginsnotok)}}predictions that {cmd:margins} rejects, {cmd:_ALL}{p_end}
{synopt:{cmd:e(depvar)}}dependent variable name{p_end}
{synopt:{cmd:e(indepvar)}}independent variable name{p_end}
{synopt:{cmd:e(method)}}{cmd:connect} or {cmd:ols}{p_end}
{synopt:{cmd:e(model)}}{cmd:connect} for the connected fit; {cmd:ols} for the least-squares fit{p_end}
{synopt:{cmd:e(noise)}}{cmd:mean} or {cmd:median}{p_end}
{synopt:{cmd:e(partition)}}{cmd:xy} or {cmd:xonly}{p_end}
{synopt:{cmd:e(order_select)}}{cmd:cv}, with {cmd:order(cv)}{p_end}
{synopt:{cmd:e(knotlist)}}knots, separated by spaces{p_end}
{synopt:{cmd:e(vce)}}{cmd:ols}, {cmd:robust}, {cmd:cluster}, {cmd:hc3}, or {cmd:none}{p_end}
{synopt:{cmd:e(vcetype)}}display label for robust or cluster-robust standard errors, when applicable{p_end}
{synopt:{cmd:e(clustvar)}}cluster variable, if the standard errors are clustered{p_end}
{synopt:{cmd:e(basis)}}stub of the saved variables, if {opt basis()} is specified{p_end}

{p2col 5 20 24 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}coefficient vector{p_end}
{synopt:{cmd:e(beta)}}standardized coefficient vector{p_end}
{synopt:{cmd:e(V)}}variance-covariance matrix; not stored when {cmd:e(vce)} is {cmd:none}{p_end}
{synopt:{cmd:e(knotmat)}}knots in full precision (column vector), if there are any{p_end}
{synopt:{cmd:e(segments)}}one row per segment: x_lo, x_hi, slope, se, n{p_end}
{synopt:{cmd:e(fitted)}}one row for each end and knot: x, fitted, se{p_end}
{synopt:{cmd:e(cv)}}one row for each order compared: order, segments, rmse; with {cmd:order(cv)}{p_end}

{p2col 5 20 24 2: Functions}{p_end}
{synopt:{cmd:e(sample)}}marks estimation sample{p_end}

{pstd}
The connected fit of {cmd:method(connect)} is not least squares, and its
residuals need not average zero.  For this method, {cmd:e(r2)} and {cmd:e(rmse)}
are therefore computed from raw (uncentered) squared residuals.  {cmd:e(rss)},
{cmd:e(mss)}, and {cmd:e(r2_a)} are recomputed from the connected predictions.
The OLS-specific F and log-likelihood statistics are left missing.  With
{cmd:partition(xy)} or {cmd:noise(median)}, this method reports no standard
errors, {cmd:e(vce)} is {cmd:none}, and the {cmd:se} columns of
{cmd:e(segments)} and {cmd:e(fitted)} are missing.  After the {cmd:bootstrap}
or {cmd:jackknife} prefix, {cmd:e(vce)} names the prefix.  The table of
{cmd:nnsreg, fitted} then uses the standard errors of the prefix, while
{cmd:e(segments)} and {cmd:e(fitted)} keep those of the original fit.

{pstd}
After {cmd:method(ols)} with {opt vce()}, {cmd:e(rank)} can be smaller than the
number of coefficients.  Because {helpb estimates stats} counts {cmd:e(rank)}
parameters, take AIC and BIC from the fit without {opt vce()}.

{pstd}
{cmd:nnsreg} also leaves the table of coefficients in {cmd:r(table)}, and
{cmd:etable} and {cmd:collect} show it.  To export it with {cmd:putdocx} or
{cmd:putexcel} and their {cmd:etable} output type, specify {opt coefficients},
because these commands export only a table that was displayed.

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
3. {it:Ends.}  At the smallest x, {cmd:nnsreg} fits one line to the
observations up to the first regression point and another to the observations
up to halfway between the smallest x and that point.  The height at this end is the average of the two
predictions, weighted by the number of observations in each fit.  If the first
fit would use fewer than six observations, or the second would have a single x
value, the height is the center of the outcome among the observations at the
smallest x.  The largest x is handled in the same way.

{phang}
4. {it:Knots.}  The points are sorted by x, and an end that has the same x as a
regression point is averaged with it.  The first and last points are the two
ends of the curve.  The x values of the points between them are the knots,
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
weighted sum of the outcome values once the regressor is given.  The covariance
matrix of the coefficients follows from the weights.  The error variance, or the
squared residuals for robust and cluster-robust errors, comes from the
least-squares spline on the same knots, with the finite-sample factors that
{cmd:regress} uses.  {cmd:vce(hc3)} uses the residual that each observation or
cluster has when it is left out of that spline.

{pstd}
With {cmd:partition(xonly)}, the groups and regression points match those of
function {cmd:NNS.part()} in version 14.3.1 of the R package NNS, if that
function is given the same order and {cmd:type = "XONLY"}, {cmd:obs.req = 0},
and {cmd:noise.reduction = "mean"}.  This holds when {opt minobs()} has
stopped no split and the sample has at least 2^{it:order} observations, because
the R function uses no higher order.  A value that equals the mean of its group
can be an exception.  {cmd:nnsreg} puts such a value in the lower group, and the
R function puts it in either one, depending on rounding error.  The default fits
of the two programs differ.  By default, the R package uses another center,
chooses the order from the data, and follows other rules for the two ends.

{marker edge}{...}
{title:Ties, small samples, and errors}

{phang}
{it:Ties.}  Observations equal to a center go to the lower group.  Values that
differ only by rounding error count as equal.  Decimals stored as {cmd:float}
have a larger rounding error, and so have variables computed from them, such as
{cmd:after - before}, {cmd:year - 2010} with decimal years, or the deviation from
a mean.  If {cmd:nnsreg} recognizes such values as multiples of 1/{it:p}, plus a
constant, it uses the exact multiples in every step.  Here {it:p} is a whole
number up to 1,000, such as 10 for tenths, 12 for months as parts of a year, or
100 for cents, or it is 365.25, 1,440, 1,461, 3,600, 10,000, 86,400, 100,000, or 1
million.  Dates given as years, from 1000 to 4095, are recognized as well.  Their
days are then 1/365 of a year or, in leap years, 1/366; days of 1/365 in every
year are used only if the values do not fit the calendar.

{phang}
{it:Decimals that need round().}  The multiples can go unrecognized in samples
with few different values, when the values are small compared with the {cmd:float}
variables they come from, and when 1/{it:p} is not much larger than the rounding
error of these variables, as with sums and differences of amounts with cents above
about 10,000.  Such variables need {helpb round()} first, for example,
{cmd:round(365.25*(year - start), 1)} for event time in days or
{cmd:round(after - before, .01)} for amounts.  The multiples also go
unrecognized in a {cmd:double} variable that is computed from a {cmd:float}
variable with a factor such as 2.20462.  Round the {cmd:float} variable before
the calculation, for example, {cmd:2.20462*round(kg, .1)}, or store decimals as
{cmd:double} from the start.

{phang}
{it:Very large values.}  The table has room for range limits of up to 9
characters.  The limits are numbers even when the regressor is a date.  A daily
date appears as the number of days since 1 January 1960.  If the values of the
regressor are longer, as with clock times in milliseconds, subtract a constant
or use a larger unit first, for example, hours since the first reading.  Make
the same change before you use {cmd:bootstrap} or put the variables of
{opt basis()} in another command.  When the regressor is far from zero compared
with its range, the standard errors of {cmd:bootstrap} or of that command can be
wrong or missing.  The table of {opt fitted} has room for longer values, and
{cmd:e(segments)} and {cmd:e(fitted)} have every digit.

{phang}
{it:Empty groups and groups that cannot be split.}  With {cmd:partition(xy)},
one or two of the four groups of a split can be empty.  An empty group gives no
regression point.
A group whose observations all fall on the same side of its center stays
whole.

{phang}
{it:Small samples.}  Splitting ends when no group has more than {opt minobs()}
observations.  If that happens before the requested order, the output says so
and {cmd:e(order_used)} reports the order reached.

{phang}
{it:Segments with few observations.}  Because knots are centers of groups, the
range between two adjacent knots can contain few observations or, with
{cmd:partition(xy)}, none.  The slope of such a range describes the line between
two nearby points and can be very steep.  The table shows the count for every
range.  With {cmd:method(ols)} and {cmd:partition(xy)}, the data may not
identify a change in slope at every knot.  Knots with the narrowest ranges are
then left out first, the segments beside such a knot share a slope, and a note
gives the number of knots left out.
Knots can also be left out when values of the regressor are almost equal, closer
than about 1/10,000 of the distance between two knots.  If such differences have
no meaning in the data, round the regressor first.

{phang}
{it:Errors.}  {cmd:nnsreg} stops with a message if there are fewer than 3
observations, if the regressor has fewer than 3 distinct values, if the
spline has as many coefficients as observations, if {it:clustvar} has
fewer than 2 clusters, or if the regressor is named {cmd:knot1},
{cmd:knot2}, and so on, which are names of coefficients.  Earlier estimation
results are then kept.

{phang}
{it:Prediction.}  Beyond the smallest and largest x in the estimation sample,
{cmd:predict} extends the first and last segments in a straight line and
prints a note.

{phang}
{it:Bootstrap.}  Use {cmd:bootstrap _b:} {cmd:nnsreg} ... only if every
resample gives the same number of knots.  {cmd:bootstrap} does not stop if
these numbers differ.  It leaves out resamples with a different number of knots,
and the output shows how many.  If the fit has no standard errors, however,
{cmd:bootstrap} keeps resamples with more knots than the original sample,
although their coefficients belong to other knots.
If the number of knots differs, bootstrap a quantity that is defined for every
resample instead, such as the difference between the fitted values at two chosen
x values.

{marker cautions}{...}
{title:Reading the results}

{pstd}
Each interval is for the slope of one segment, with the knots taken as given.
For {cmd:method(ols)}, this is the slope of the best linear spline with those
knots.  For {cmd:method(connect)}, it is the slope of the line between the
expected values of two neighboring group averages (in the first and last
segments, of the end and the nearest group average).  The interval does not
describe the average slope of a curve that bends inside the segment.  A knot is
a group mean (or median, with {cmd:noise(median)}) and does not estimate a
threshold.  To estimate a threshold, see {helpb threshold}.  The relationship is
descriptive unless the research design supports a causal claim.

{pstd}
The confidence level applies to each interval separately, not to all intervals
together.  When you test several slopes, use a higher confidence level; see
{opt level()}.  Fix {opt order()} before you look at the slopes.  With
{cmd:order(cv)}, the outcome helps to choose the order, and the intervals do not
account for that.  In this case, report how you chose the order.

{marker small}{...}
{pstd}
If the first or last segment has fewer than 50 observations, use
{cmd:vce(hc3)}.  The intervals of {cmd:vce(robust)} for such a segment tend to
be too narrow.  With few clusters, such as 30, use
{cmd:vce(hc3} {it:clustvar}{cmd:)}.  If one observation or cluster alone
supports part of the curve, the standard errors for that part are too small, and
a note in the output says so.  With {cmd:method(connect)}, the first and last
points of the line can each rest on a single observation, above all in a small
sample or with a higher order (see step 3 of
{help nnsreg##methods:How the fit is built}).

{pstd}
{cmd:partition(xy)} uses the outcome to place the knots.
{cmd:method(connect)} then reports no standard errors, and those of
{cmd:method(ols)} do not account for the choice of knots.

{pstd}
{helpb margins} and {cmd:estat} (other than {cmd:estat bootstrap}) are not
supported, because the coefficients belong to spline terms that are not
variables in the dataset.  For slopes, use the table of segments, {cmd:e(segments)}, or
{helpb lincom}.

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
