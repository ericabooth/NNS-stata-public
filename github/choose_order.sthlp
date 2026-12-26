{smcl}
{* *! version 1.0.0  25dec2026}{...}
{vieweralsosee "nnsreg" "help nnsreg"}{...}
{viewerjumpto "Syntax" "choose_order##syntax"}{...}
{viewerjumpto "Description" "choose_order##description"}{...}
{viewerjumpto "Options" "choose_order##options"}{...}
{viewerjumpto "Remarks" "choose_order##remarks"}{...}
{viewerjumpto "Examples" "choose_order##examples"}{...}
{viewerjumpto "Stored results" "choose_order##results"}{...}
{viewerjumpto "Author" "choose_order##author"}{...}

{title:Title}

{phang}
{bf:choose_order} {hline 2} Choose the order of {helpb nnsreg} by cross-validation

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmd:choose_order}
{depvar}
{it:indepvar}
{ifin}
[{cmd:,} {it:options}]

{synoptset 22 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opth ord:ers(numlist)}}orders to compare; default is {cmd:orders(1/7)}{p_end}
{synopt:{opt fol:ds(#)}}number of folds; default is {cmd:folds(5)}{p_end}
{synopt:{opt rep:eats(#)}}number of sets of folds; default is {cmd:repeats(20)}{p_end}
{synopt:{opt seed(#)}}set the random-number seed before the folds are drawn{p_end}
{synopt:{it:nnsreg_options}}options of {helpb nnsreg}, such as {cmd:method(ols)}, except {opt order()}, {opt generate()}, and {opt basis()}{p_end}
{synoptline}
{p2colreset}{...}

{marker description}{...}
{title:Description}

{pstd}
{cmd:choose_order} compares several values of {opt order()} by how well
{helpb nnsreg} predicts observations that it has not used.  It divides the
sample at random into parts of about equal size, called folds.  At every order,
{cmd:nnsreg} is fitted to all folds but one and predicts the outcome in that one,
until each fold has been left out once.  The knots are placed again in every
fit.

{pstd}
The output lists, for every order, the number of segments in the whole sample
and the root mean squared error (RMSE) of the predictions, and marks the order
with the smallest RMSE.  If two orders have the same RMSE, the smaller one is
marked.  The marked order is stored in {cmd:r(order)}.  Estimation results that
are in memory stay there.

{marker options}{...}
{title:Options}

{phang}
{opth orders(numlist)} specifies the orders to compare.  The default is
{cmd:orders(1/7)}.

{phang}
{opt folds(#)} specifies the number of folds.  The default is {cmd:folds(5)}, so
every fit uses four fifths of the sample.  The sample must have at least four
times as many observations as there are folds.

{phang}
{opt repeats(#)} specifies how many times the folds are drawn.  The squared
errors are averaged over the sets of folds.  With a single set, the choice can
depend on the draw.  The default is {cmd:repeats(20)}, which fits {cmd:nnsreg}
700 times when seven orders are compared in five folds.  In a large sample this
can take several minutes; {cmd:repeats(5)} gives a first impression.

{phang}
{opt seed(#)} sets the random-number seed, so that the same folds are drawn when
the command is repeated.

{phang}
{it:nnsreg_options} are passed on to {helpb nnsreg}.  Give the same options here
as in the fit that you want to report, above all {opt method()}, because the
best order can differ between {cmd:method(connect)} and {cmd:method(ols)}.

{marker remarks}{...}
{title:Remarks}

{pstd}
One observation with the smallest value of the regressor and one with the
largest are always in the fits, so no prediction lies outside the range of the
data.  These two observations are not predicted.

{pstd}
The folds are drawn by observation, so the observations should be independent
of one another.

{pstd}
An order that is chosen this way depends on the outcome, and so do the knots.
The confidence intervals of {cmd:nnsreg} do not account for the choice.  Report
how the order was chosen, and show the results at the default order as well.

{pstd}
The RMSEs of neighboring orders are often close.  The smaller order then
gives fewer and longer segments with narrower confidence intervals.

{marker examples}{...}
{title:Examples}

{pstd}Diastolic blood pressure by age{p_end}
{phang2}{stata "webuse nhanes2, clear" : . webuse nhanes2, clear}{p_end}
{phang2}{stata "choose_order bpdiast age, repeats(5) seed(1)" : . choose_order bpdiast age, repeats(5) seed(1)}{p_end}
{phang2}{stata "nnsreg bpdiast age, order(`r(order)') vce(robust)" : . nnsreg bpdiast age, order(`r(order)') vce(robust)}{p_end}

{pstd}The same with {cmd:method(ols)} and fewer orders{p_end}
{phang2}{stata "choose_order bpdiast age, orders(2/5) repeats(5) seed(1) method(ols)" : . choose_order bpdiast age, orders(2/5) repeats(5) seed(1) method(ols)}{p_end}
{phang2}{stata "matrix list r(table)" : . matrix list r(table)}{p_end}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:choose_order} stores the following in {cmd:r()}:

{synoptset 18 tabbed}{...}
{p2col 5 18 22 2: Scalars}{p_end}
{synopt:{cmd:r(order)}}order with the smallest RMSE{p_end}
{synopt:{cmd:r(segments)}}number of segments at that order in the whole sample{p_end}

{p2col 5 18 22 2: Matrices}{p_end}
{synopt:{cmd:r(table)}}one row for each order: order, segments, rmse{p_end}
{p2colreset}{...}

{marker author}{...}
{title:Author}

{pstd}
Eric A. Booth, Sr Researcher, Texas 2036{break}
Support: eric.a.booth@gmail.com{break}
https://github.com/ericabooth/NNS-stata-public
{p_end}
