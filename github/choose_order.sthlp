{smcl}
{* *! version 1.0.0  25dec2026}{...}
{vieweralsosee "nnsreg" "help nnsreg"}{...}
{viewerjumpto "Syntax" "choose_order##syntax"}{...}
{viewerjumpto "Description" "choose_order##description"}{...}
{viewerjumpto "When to use it" "choose_order##when"}{...}
{viewerjumpto "Options" "choose_order##options"}{...}
{viewerjumpto "Remarks" "choose_order##remarks"}{...}
{viewerjumpto "Examples" "choose_order##examples"}{...}
{viewerjumpto "Stored results" "choose_order##results"}{...}
{viewerjumpto "Author" "choose_order##author"}{...}

{title:Title}

{phang}
{bf:choose_order} {hline 2} Compare values of the option {opt order()} of {helpb nnsreg} by cross-validation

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
{synopt:{opth ord:ers(numlist)}}values of {opt order()} to compare; default is {cmd:orders(1/7)}{p_end}
{synopt:{opt fol:ds(#)}}number of parts into which the sample is divided; default is {cmd:folds(5)}{p_end}
{synopt:{opt rep:eats(#)}}number of times that the sample is divided anew; default is {cmd:repeats(20)}{p_end}
{synopt:{opt seed(#)}}set the random-number seed before the sample is divided{p_end}
{synopt:{it:nnsreg_options}}options of {helpb nnsreg}, such as {cmd:method(ols)}, except {opt order()}, {opt generate()}, and {opt basis()}{p_end}
{synoptline}
{p2colreset}{...}

{marker description}{...}
{title:Description}

{pstd}
{helpb nnsreg} divides the range of a regressor into segments and reports the
slope of the outcome in each one.  Its option {opt order()} sets the depth of the repeated splits and so how many segments there can be: up to 5 with
{cmd:order(3)}, up to 9 with {cmd:order(4)}, the default, and up to 17 with
{cmd:order(5)}.

{pstd}
{cmd:choose_order} helps you decide which value to type in {opt order()}.  It
fits {cmd:nnsreg} at several orders and shows how well each order predicts
observations that were left out of the fit.  It is an optional step before
{cmd:nnsreg}.  It reports prediction errors and no slopes, and it does not change
the default of {cmd:nnsreg}: you type the order that you decide on in the
{cmd:nnsreg} command yourself.

{pstd}
For each order, {cmd:choose_order} divides the sample at random into five parts,
called folds.  It fits {cmd:nnsreg} to four of the folds, with new knots, and
predicts the outcome in the fifth, until every fold has been left out once.  This
is five-fold cross-validation.  Because one random division can favor an order by
chance, the command divides the sample 20 times and averages the squared
prediction errors.

{pstd}
The output has one row for each order: the order, the number of segments that
{cmd:nnsreg} forms at this order in the whole sample, and the root mean squared
error (RMSE) of the predictions, in the units of the outcome ("held-out RMSE").  A smaller RMSE means better predictions.
The word "smallest" marks the order with the smallest RMSE.  If two orders have
the same RMSE, the lower order is marked.

{marker when}{...}
{title:When to use it}

{pstd}
{it:You do not have to run it.}  {cmd:nnsreg} works without it, at
{cmd:order(4)}.  If you fix the order before you look at the data, the confidence
intervals of {cmd:nnsreg} need no correction for that decision.

{pstd}
{it:Run it} if nine segments may be too few, because a graph from {helpb lowess}
or {helpb lpoly} shows a narrow peak or dip, or too many, because the sample is
small or the relationship is weak.

{pstd}
{it:Why it is a separate command.}  {cmd:nnsreg} fits one order, which you know
before you see the slopes.  {cmd:choose_order} fits {cmd:nnsreg} about 700 times at its
default settings, which can take minutes, and uses the outcome to compare the
orders.  As a separate command, it lets you see the comparison, make the decision
yourself, and report it.

{pstd}
{it:The steps are:}

{phang2}1. Run {cmd:choose_order} with the variables, the sample, and the options
that you want to use in {cmd:nnsreg}.{p_end}
{phang2}2. Compare the RMSEs.  A smaller RMSE means better predictions.  If those of several
orders are nearly equal, the lower order gives fewer and longer segments with narrower confidence intervals.{p_end}
{phang2}3. Run {cmd:nnsreg} with the order that you decided on, for example,
{cmd:order(5)}.{p_end}
{phang2}4. In your report, say that cross-validation chose the order, and show the
slopes at the default order as well.  The confidence intervals of {cmd:nnsreg} do
not account for a choice that used the outcome, and they contain the slope that
they describe slightly less often than at the default order.{p_end}

{marker options}{...}
{title:Options}

{phang}
{opth orders(numlist)} specifies the values of {opt order()} to compare.  The
default is {cmd:orders(1/7)}, the orders from 1 to 7.  In {cmd:choose_order}, {cmd:order(5)} is read
as {cmd:orders(5)}, so only order 5 is fitted and nothing is compared.

{phang}
{opt folds(#)} specifies the number of folds, the parts into which the sample is
divided.  With {cmd:folds(5)}, the default, each fit uses four fifths of the
sample and predicts the other fifth.  The sample must have at least four times as
many observations as there are folds.

{phang}
{opt repeats(#)} specifies how many times the sample is divided anew into folds.
The default is {cmd:repeats(20)}.  With the default 7 orders and 5 folds, this
makes 7 x 5 x 20 = 700 fits, which can take several minutes in a large sample;
{cmd:repeats(5)} gives a first impression in a quarter of the time.

{phang}
{opt seed(#)} sets the random-number seed.  With the same seed, {cmd:choose_order}
draws the same folds and gives the same results again.

{phang}
{it:nnsreg_options} are options of {helpb nnsreg} that are used in every fit.
Specify the options here that you will use in {cmd:nnsreg}, above all
{opt method()}, because the order with the smallest RMSE can differ between
{cmd:method(connect)} and {cmd:method(ols)}.

{marker remarks}{...}
{title:Remarks}

{pstd}
One observation with the smallest value of the regressor and one with the largest
are used in every fit and are never predicted, so that no prediction lies outside
the range of the data in the fit.

{pstd}
The folds are drawn by observation, so the observations should be independent of
one another.  With clustered data, observations of one cluster can fall in
different folds.  The RMSEs can then be too small and can favor an order that is too high.

{pstd}
Estimation results in memory before {cmd:choose_order} are still there after it.

{marker examples}{...}
{title:Examples}

{pstd}Acceleration of the head in a simulated motorcycle crash by time after the
impact, 133 readings: compare the orders from 1 to 7{p_end}
{phang2}{stata "webuse motorcycle, clear" : . webuse motorcycle, clear}{p_end}
{phang2}{stata "choose_order accel time, seed(1)" : . choose_order accel time, seed(1)}{p_end}

{pstd}The curve has a narrow dip, and the RMSE is smallest at order 5 (24.2, against
27.0 at the default order 4).  {cmd:choose_order} has stored the 5 in
{cmd:r(order)}, so either of these commands fits {cmd:nnsreg} at that order{p_end}
{phang2}{stata "nnsreg accel time, order(`r(order)') vce(hc3)" : . nnsreg accel time, order(`r(order)') vce(hc3)}{p_end}
{phang2}{stata "nnsreg accel time, order(5) vce(hc3)" : . nnsreg accel time, order(5) vce(hc3)}{p_end}

{pstd}The slopes at the default order, to report beside them{p_end}
{phang2}{stata "nnsreg accel time, vce(hc3)" : . nnsreg accel time, vce(hc3)}{p_end}

{pstd}Compare only the orders from 3 to 6, for {cmd:method(ols)}, and list the
stored RMSEs{p_end}
{phang2}{stata "choose_order accel time, orders(3/6) method(ols) seed(1)" : . choose_order accel time, orders(3/6) method(ols) seed(1)}{p_end}
{phang2}{stata "matrix list r(table)" : . matrix list r(table)}{p_end}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:choose_order} stores the following in {cmd:r()}:

{synoptset 18 tabbed}{...}
{p2col 5 18 22 2: Scalars}{p_end}
{synopt:{cmd:r(order)}}order with the smallest RMSE{p_end}
{synopt:{cmd:r(segments)}}number of segments that {cmd:nnsreg} forms at that order in the whole sample{p_end}

{p2col 5 18 22 2: Matrices}{p_end}
{synopt:{cmd:r(table)}}one row for each order, with columns order, segments, and rmse{p_end}
{p2colreset}{...}

{marker author}{...}
{title:Author}

{pstd}
Eric A. Booth, Sr Researcher, Texas 2036{break}
Support: eric.a.booth@gmail.com{break}
https://github.com/ericabooth/NNS-stata-public
{p_end}
