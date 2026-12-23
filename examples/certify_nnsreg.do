*! version 1.2.2  23dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! certify_nnsreg.do: checks for nnsreg that can be verified by hand
*!
*! Run from the folder that holds the repository (or with nnsreg installed):
*!     do examples/certify_nnsreg.do
*! Every check is an -assert-; the script stops at the first one that fails.
*! It takes a few seconds and needs no internet connection.
clear all
set more off
set varabbrev off
capture confirm file "code/nnsreg.ado"
if _rc == 0 adopath ++ "`c(pwd)'/code"
which nnsreg
* stop here if an older copy comes first on the ado-path
quietly findfile nnsreg.ado
tempname fh
file open `fh' using `"`r(fn)'"', read text
file read `fh' line
file close `fh'
if !strpos(`"`macval(line)'"', "version 1.5.0") {
    di as error `"these checks are for version 1.5.0 of nnsreg, but Stata found another version in `r(fn)'"'
    exit 9
}

* fitpoints: list of fit points implied by the current results, as r(P) = (x, y)
capture program drop fitpoints
program define fitpoints, rclass
    tempname P b S
    matrix `S' = e(segments)
    matrix `b' = e(b)
    local m = rowsof(`S')
    matrix `P' = J(`m' + 1, 2, .)
    matrix `P'[1, 1] = `S'[1, 1]
    matrix `P'[1, 2] = `b'[1, `m' + 1] + `b'[1, 1] * `S'[1, 1]
    forvalues s = 1/`m' {
        matrix `P'[`s' + 1, 1] = `S'[`s', 2]
        matrix `P'[`s' + 1, 2] = `P'[`s', 2] + `S'[`s', 3] * (`S'[`s', 2] - `S'[`s', 1])
    }
    return matrix P = `P'
end

* checkpoints: compare the fit points with a list typed by hand
capture program drop checkpoints
program define checkpoints
    args want
    fitpoints
    tempname P W
    matrix `P' = r(P)
    matrix `W' = `want'
    assert rowsof(`P') == rowsof(`W')
    assert mreldif(`P', `W') < 1e-12
end

* ---------------------------------------------------------------------------
* 1. Nine points, small enough to work by hand
* ---------------------------------------------------------------------------
clear
input x y
1  2
2  4
3  3
4  5
5  9
6  7
7  8
8 10
9 12
end

* order(1): one group, so one regression point, at (5, 60/9).  Fewer than six
* observations lie on or below x = 5, so each boundary value is the y observed
* there: (1, 2) and (9, 12).
quietly nnsreg y x, order(1) noplot
checkpoints "(1, 2 \ 5, 60/9 \ 9, 12)"
assert e(N_groups) == 1 & e(order_used) == 1

* order(2) partition(xonly): the mean of x is 5; x = 5 goes to the lower side.
*   lower group x = 1..5: (3, 4.6)     upper group x = 6..9: (7.5, 9.25)
* This partition is the default.
quietly nnsreg y x, order(2) noplot
assert "`e(partition)'" == "xonly"
checkpoints "(1, 2 \ 3, 4.6 \ 7.5, 9.25 \ 9, 12)"
assert e(N_groups) == 2
matrix S = e(segments)
assert reldif(S[1, 3], 1.3) < 1e-12 & reldif(S[2, 3], 4.65/4.5) < 1e-12
assert reldif(S[3, 3], 2.75/1.5) < 1e-12
assert S[1, 5] == 2 & S[2, 5] == 5 & S[3, 5] == 2

* order(2) partition(xy): the center is (5, 6.667).
*   lower left x = 1..4: (2.5, 3.5)    upper left x = 5: (5, 9)
*   upper right x = 6..9: (7.5, 9.25)  the lower right quadrant is empty
quietly nnsreg y x, order(2) partition(xy) noplot
checkpoints "(1, 2 \ 2.5, 3.5 \ 5, 9 \ 7.5, 9.25 \ 9, 12)"
assert e(N_groups) == 3

* minobs(9): nine observations are not more than nine, so nothing is split and
* the deepest order reached is 1
quietly nnsreg y x, order(4) minobs(9) noplot
checkpoints "(1, 2 \ 5, 60/9 \ 9, 12)"
assert e(order) == 4 & e(order_used) == 1

* ---------------------------------------------------------------------------
* 2. Regression points that share an x value are merged by group size
* ---------------------------------------------------------------------------
clear
input x y
1 1
2 2
1 2
2 1
1 9
2 10
1 10
2 9
3 11
4 12
3 12
4 11
end
* Groups: (1.5, 1.5) n=4, (1.5, 9.5) n=4, (3.5, 11.5) n=4.  The first two merge
* to (1.5, 5.5).  Boundary values: means of y at x = 1 and at x = 4.
quietly nnsreg y x, order(2) partition(xy) noplot
checkpoints "(1, 5.5 \ 1.5, 5.5 \ 3.5, 11.5 \ 4, 11.5)"

* the answer does not depend on the sort seed or on the sort order
matrix b0 = e(b)
forvalues r = 1/20 {
    quietly nnsreg y x, order(2) partition(xy) noplot
    assert mreldif(e(b), b0) == 0
}

* unequal group sizes: a yes/no outcome at six values of x, share of ones known
clear
set obs 600
gen x = 1 + mod(_n, 6)
bysort x: gen byte y = _n <= 10 * x
quietly nnsreg y x, order(5) partition(xy) noplot
quietly predict double fit
assert reldif(fit, x / 10) < 1e-12
drop fit
quietly nnsreg y x, order(5) partition(xonly) noplot
quietly predict double fit
assert reldif(fit, x / 10) < 1e-12

* ---------------------------------------------------------------------------
* 3. The partition: every split doubles the groups of partition(xonly)
* ---------------------------------------------------------------------------
clear
set obs 1024
gen double x = _n
gen double y = sin(x / 100)
local want 1
forvalues k = 1/7 {
    quietly nnsreg y x, order(`k') partition(xonly) minobs(2) noplot
    assert e(N_groups) == `want' & e(order_used) == `k'
    assert wordcount("`e(knotlist)'") == `want'
    local want = 2 * `want'
}
* far more orders than the data support: the partition stops by itself
quietly nnsreg y x, order(500) partition(xonly) minobs(20) noplot
assert e(order_used) == 7 & e(N_groups) == 64

* sort order of the data does not matter, also with values on a decimal grid
clear
set obs 200
set seed 101
gen double x = round(runiform() * 5, .1)
gen double y = round(sin(x) + .3 * rnormal(), .01)
gen double u = runiform()
foreach part in xy xonly {
    sort u
    quietly nnsreg y x, partition(`part') noplot
    matrix b0 = e(b)
    foreach s in "x y" "y x" {
        sort `s'
        quietly nnsreg y x, partition(`part') noplot
        assert mreldif(e(b), b0) < 1e-9
    }
}
* no segment of zero width
matrix S = e(segments)
forvalues s = 1/`=rowsof(S)' {
    assert S[`s', 2] - S[`s', 1] > 1e-6
}

* ---------------------------------------------------------------------------
* 4. Agreement with the R package NNS 14.3.1, function NNS.part(), for one
*    regressor: type = "XONLY", obs.req = 0, noise.reduction = "mean", order 3
* ---------------------------------------------------------------------------
* x = 1..20 and y = x^2 give four regression points in R:
*   (3, 11)  (8, 66)  (13, 171)  (18, 326)
clear
set obs 20
gen double x = _n
gen double y = x^2
quietly nnsreg y x, order(3) partition(xonly) minobs(2) noplot
fitpoints
matrix P = r(P)
assert reldif(P[2, 1], 3)  < 1e-12 & reldif(P[2, 2], 11)  < 1e-12
assert reldif(P[3, 1], 8)  < 1e-12 & reldif(P[3, 2], 66)  < 1e-12
assert reldif(P[4, 1], 13) < 1e-12 & reldif(P[4, 2], 171) < 1e-12
assert reldif(P[5, 1], 18) < 1e-12 & reldif(P[5, 2], 326) < 1e-12

* ---------------------------------------------------------------------------
* 5. Spline basis, predict, lincom, and stored results
* ---------------------------------------------------------------------------
clear
set obs 300
set seed 5
gen double x = 10 * runiform()
gen double y = cos(x) + .3 * rnormal()
gen int id = 1 + mod(_n, 25)
gen str4 ids = "c" + string(id)

* method(ols) equals regress on the truncated-line basis built from e(knotmat)
quietly nnsreg y x, method(ols) noplot
matrix K = e(knotmat)
matrix b = e(b)
matrix V = e(V)
local basis x
forvalues j = 1/`=rowsof(K)' {
    quietly gen double z`j' = max(0, x - K[`j', 1])
    local basis `basis' z`j'
}
quietly regress y `basis'
assert mreldif(e(b), b) < 1e-9 & mreldif(e(V), V) < 1e-7

* e(segments) equals lincom on the coefficients
quietly nnsreg y x, method(ols) noplot
matrix S = e(segments)
local sum x
forvalues s = 1/`=rowsof(S)' {
    if `s' > 1 local sum `sum' + knot`=`s'-1'
    quietly lincom `sum'
    assert reldif(r(estimate), S[`s', 3]) < 1e-9 & reldif(r(se), S[`s', 4]) < 1e-9
}

* predict: fitted values add up with residuals, extrapolate on the end segments,
* and print the out-of-range note only when it applies
quietly predict double f
quietly predict double r, residuals
assert reldif(y, f + r) < 1e-10
preserve
quietly summarize x
local hi = r(max)
clear
quietly set obs 1
gen double x = `hi' + 2
quietly predict double f
local m = rowsof(S)
fitpoints
matrix P = r(P)
assert reldif(f, P[`m' + 1, 2] + 2 * S[`m', 3]) < 1e-6
restore
tempfile lg
forvalues s = 1/20 {
    preserve
    clear
    quietly set obs 50
    set seed `s'
    quietly gen double x = runiform()
    quietly gen double y = x + rnormal()
    quietly nnsreg y x, order(1) noplot
    quietly log using `"`lg'"', text replace name(chk)
    predict double f
    quietly log close chk
    mata: t = cat(st_local("lg")); st_local("hit", strofreal(any(strpos(t, J(rows(t), 1, "outside")))))
    assert `hit' == 0
    restore
}

* one extreme value of the regressor: every term is kept, and the fit agrees
* with least squares on terms that are each scaled to run from 0 to 1
preserve
clear
quietly set obs 1000
set seed 42
gen double x = runiform()
gen double y = sin(6 * x) + .3 * rnormal()
quietly replace x = 1e6 in 1
quietly nnsreg y x, order(5) method(ols) noplot
matrix S = e(segments)
scalar rss = e(rss)
assert e(rank) == rowsof(S) + 1 & e(df_r) == e(N) - e(rank)
local terms
forvalues s = 1/`=rowsof(S)' {
    quietly gen double w`s' = min(max((x - S[`s', 1]) / (S[`s', 2] - S[`s', 1]), 0), 1)
    local terms `terms' w`s'
}
quietly regress y `terms'
assert reldif(e(rss), rss) < 1e-8
forvalues s = 1/`=rowsof(S)' {
    assert reldif(_b[w`s'] / (S[`s', 2] - S[`s', 1]), S[`s', 3]) < 1e-6
}
restore

* vce(hc3): the same as regress on the saved terms; with clusters, the sum of
* the squared changes in the slopes when one cluster is left out
quietly nnsreg y x, order(2) method(ols) vce(hc3) basis(h_) noplot
matrix S = e(segments)
quietly regress y h_*, vce(hc3)
forvalues s = 1/`=rowsof(S)' {
    assert reldif(_b[h_`s'], S[`s', 3]) < 1e-9 & reldif(_se[h_`s'], S[`s', 4]) < 1e-8
}
gen byte hcl = mod(_n, 12)
quietly nnsreg y x, order(2) method(ols) vce(hc3 hcl) noplot
matrix S = e(segments)
assert e(df_r) == 11 & e(N_clust) == 12 & "`e(vce)'" == "hc3"
local m = rowsof(S)
matrix D = J(`m', `m', 0)
quietly regress y h_*
matrix b = e(b)
forvalues g = 0/11 {
    quietly regress y h_* if hcl != `g'
    matrix d = e(b) - b
    matrix d = d[1, 1..`m']
    matrix D = D + d' * d
}
forvalues s = 1/`m' {
    assert reldif(sqrt(D[`s', `s']), S[`s', 4]) < 1e-8
}
* capital letters are accepted, and with fewer clusters than slopes there is
* no F statistic, as after regress
quietly nnsreg y x, order(2) method(ols) vce(HC3 hcl) noplot
matrix S2 = e(segments)
assert mreldif(S, S2) == 0
gen byte three = mod(_n, 3)
foreach v in "cluster three" "hc3 three" {
    quietly nnsreg y x, method(ols) vce(`v') noplot
    assert missing(e(F)) & e(df_r) == 2
}
drop three
* the connected fit gives the same matrix where it equals the least-squares fit
gen double x5 = 1 + mod(_n, 5)
foreach v in "hc3" "hc3 hcl" {
    quietly nnsreg y x5, order(6) minobs(2) vce(`v') noplot
    matrix V = e(V)
    quietly nnsreg y x5, order(6) minobs(2) vce(`v') method(ols) noplot
    assert mreldif(e(V), V) < 1e-6
}
drop h_* hcl x5

* other commands run after nnsreg, whatever nnsreg stores
quietly nnsreg y x, noplot
quietly npregress series y x

* basis() saves one variable per segment, also outside the estimation sample.
* Their coefficients are the segment slopes, and mkspline makes the same terms.
quietly nnsreg y x if x > 1, order(3) method(ols) vce(robust) noplot basis(s_)
matrix S = e(segments)
matrix b = e(b)
local klist "`e(knotlist)'"
assert "`e(basis)'" == "s_" & rowsof(S) == 5
quietly regress y s_* if x > 1, vce(robust)
assert reldif(_b[_cons], b[1, 6]) < 1e-9
forvalues s = 1/5 {
    assert reldif(_b[s_`s'], S[`s', 3]) < 1e-9 & reldif(_se[s_`s'], S[`s', 4]) < 1e-8
}
tokenize "`klist'"
quietly mkspline mk1 `1' mk2 `2' mk3 `3' mk4 `4' mk5 = x
forvalues s = 1/5 {
    quietly count if missing(s_`s') | reldif(s_`s', mk`s') > 1e-6
    assert r(N) == 0
}
drop mk*
* a name already in use, or shared with generate(), stops the command before
* it replaces the earlier results or creates a variable
capture nnsreg y x, noplot basis(s_)
assert _rc == 110 & e(cmd) == "regress"
capture nnsreg y x, noplot basis(q) generate(q2)
assert _rc == 110 & e(cmd) == "regress"
capture confirm variable q1
assert _rc != 0

* fitted: the value and standard error at the lowest x, each knot, and the
* highest x.  They agree with lincom, with predict, and with regress.
foreach m in connect ols {
    quietly nnsreg y x, order(3) method(`m') vce(robust) noplot
    matrix F = e(fitted)
    matrix S = e(segments)
    assert rowsof(F) == 6 & colsof(F) == 3
    local k1 = F[2, 1]
    local k2 = F[3, 1]
    local k3 = F[4, 1]
    quietly lincom `k3' * x + (`k3' - `k1') * knot1 + (`k3' - `k2') * knot2 + _cons
    assert reldif(r(estimate), F[4, 2]) < 1e-9 & reldif(r(se), F[4, 3]) < 1e-8
    forvalues s = 1/5 {
        assert F[`s', 1] == S[`s', 1] & F[`s' + 1, 1] == S[`s', 2]
        assert reldif(F[`s' + 1, 2], F[`s', 2] + S[`s', 3] * (S[`s', 2] - S[`s', 1])) < 1e-9
    }
    quietly predict double fx
    quietly predict double sx, stdp
    foreach i in 1 6 {
        quietly summarize fx if x == F[`i', 1]
        assert reldif(r(mean), F[`i', 2]) < 1e-9
        quietly summarize sx if x == F[`i', 1]
        assert reldif(r(mean), F[`i', 3]) < 1e-8
    }
    if "`m'" == "ols" {
        capture drop w_*
        quietly nnsreg y x, order(3) method(ols) basis(w_) noplot
        quietly regress y w_*, vce(robust)
        quietly predict double sr, stdp
        assert reldif(sx, sr) < 1e-8
        drop w_* sr
    }
    drop fx sx
}
quietly nnsreg y x, vce(robust) noplot
nnsreg, slopes fitted level(90)
* stdp needs standard errors, and predict takes one statistic at a time
capture predict double bad, stdp residuals
assert _rc == 198
quietly nnsreg y x, noise(median) fitted noplot
capture predict double bad, stdp
assert _rc == 321

* slopeplot draws the graph, on the first call or later, and leaves the data
* and the results as they were
quietly nnsreg y x, vce(robust) slopeplot graph_opts(name(chk1, replace) nodraw)
matrix b = e(b)
quietly describe
local kvar = r(k)
nnsreg, slopeplot knotlines level(90) graph_opts(name(chk2, replace) title("Slopes, by range") nodraw)
quietly graph describe chk2
quietly describe
assert r(k) == `kvar' & "`c(frame)'" == "default" & mreldif(e(b), b) == 0
capture nnsreg, slopeplot graph_opts(nosuchoption)
assert _rc == 198 & "`c(frame)'" == "default" & "`e(cmd)'" == "nnsreg"
capture nnsreg y x, noplot slopeplot
assert _rc == 198
graph drop chk1 chk2

* adding a constant to the regressor, as with dates, moves the knots by that
* constant and changes no slope, fitted value, or standard error
gen double xd = x + 21900
foreach v in "" "vce(robust)" "vce(cluster id)" "vce(hc3 id)" {
    quietly nnsreg y x, `v' noplot
    matrix S = e(segments)
    matrix F = e(fitted)
    quietly nnsreg y xd, `v' noplot
    matrix S2 = e(segments)
    matrix F2 = e(fitted)
    forvalues s = 1/`=rowsof(S)' {
        assert reldif(S[`s', 1] + 21900, S2[`s', 1]) < 1e-10
        assert reldif(S[`s', 3], S2[`s', 3]) < 1e-7 & reldif(S[`s', 4], S2[`s', 4]) < 1e-7
        assert reldif(F[`s', 2], F2[`s', 2]) < 1e-7 & reldif(F[`s', 3], F2[`s', 3]) < 1e-5
    }
}
drop xd

* an observation, or a cluster, that alone supports part of the curve is
* counted, because it makes the standard errors beside it too small
preserve
clear
quietly set obs 21
set seed 7
gen double x = _n
quietly replace x = 1000 in 21
gen double y = rnormal()
quietly nnsreg y x, order(1) vce(robust) noplot
assert e(N_exact) == 1
quietly replace x = 21 in 21
quietly nnsreg y x, order(1) vce(robust) noplot
assert e(N_exact) == 0
gen byte cl = cond(x > 11, 1, 2 + mod(_n, 4))
quietly nnsreg y x, order(1) vce(cluster cl) noplot
assert e(N_exact) == 1
quietly nnsreg y x, order(1) vce(hc3 cl) noplot
assert e(N_exact) == 1
quietly nnsreg y x, order(1) noplot
assert missing(e(N_exact))
restore

* ---------------------------------------------------------------------------
* 6. Standard errors of the connected fit
* ---------------------------------------------------------------------------
* With partition(xonly) and noise(mean) the coefficients are a fixed linear
* function of the outcome, b = A*y.  Column i of A is the fit to an outcome
* that is 1 for observation i and 0 otherwise.  The covariance matrix follows
* from A and the residuals of the least-squares spline on the same knots.
preserve
quietly keep in 1/48
quietly replace x = round(x, .5)
gen byte one_i = 0
quietly nnsreg y x, order(3) minobs(6) noplot
local p = colsof(e(b))
matrix A = J(`p', 48, .)
forvalues i = 1/48 {
    quietly replace one_i = _n == `i'
    quietly nnsreg one_i x, order(3) minobs(6) noplot
    matrix b = e(b)
    forvalues j = 1/`p' {
        matrix A[`j', `i'] = b[1, `j']
    }
}
quietly nnsreg y x, order(3) minobs(6) noplot
matrix b = e(b)
mata: assert(mreldif(st_matrix("b")', st_matrix("A") * st_data(., "y")) < 1e-9)
quietly nnsreg y x, order(3) minobs(6) method(ols) noplot
quietly predict double u, residuals
scalar s2 = e(rss) / e(df_r)
scalar df = e(df_r)
quietly nnsreg y x, order(3) minobs(6) noplot
matrix V = e(V)
mata: assert(mreldif(st_matrix("V"), st_numscalar("s2") * st_matrix("A") * st_matrix("A")') < 1e-8)
quietly nnsreg y x, order(3) minobs(6) vce(robust) noplot
matrix V = e(V)
mata: Au = st_matrix("A") :* st_data(., "u")'
mata: assert(mreldif(st_matrix("V"), 48 / st_numscalar("df") * Au * Au') < 1e-8)
quietly nnsreg y x, order(3) minobs(6) vce(cluster id) noplot
matrix V = e(V)
local G = e(N_clust)
mata: C = designmatrix(st_data(., "id"))
mata: assert(mreldif(st_matrix("V"), `G' / (`G' - 1) * 47 / st_numscalar("df") * (Au * C) * (Au * C)') < 1e-8)
restore

* vce() changes the standard errors and nothing else: the root MSE and the
* adjusted R-squared use N less the number of coefficients, also when the
* t statistics use the number of clusters
gen byte few = 1 + mod(_n, 3)
foreach m in connect ols {
    quietly nnsreg y x, method(`m') noplot
    assert e(order) == 4
    scalar rm = e(rmse)
    scalar ra = e(r2_a)
    foreach v in "robust" "cluster id" "cluster few" {
        quietly nnsreg y x, method(`m') vce(`v') noplot
        assert reldif(e(rmse), rm) < 1e-10 & reldif(e(r2_a), ra) < 1e-10
        capture confirm matrix e(V_modelbased)
        assert _rc != 0
    }
    assert e(df_r) == 2
}
* with fewer clusters than coefficients the factors still come from N less the
* number of coefficients.  One knot at each value of x makes the connected fit
* and the least-squares fit the same, so their covariance matrices must agree.
preserve
clear
quietly set obs 120
gen double x = 1 + mod(_n, 5)
gen double y = sin(x) + .3 * rnormal()
gen byte few = 1 + mod(_n, 3)
quietly regress y ibn.x, noconstant vce(cluster few)
matrix M = e(b)
quietly nnsreg y x, order(6) minobs(2) method(ols) vce(cluster few) noplot
matrix So = e(segments)
quietly nnsreg y x, order(6) minobs(2) vce(cluster few) noplot
matrix Sc = e(segments)
assert rowsof(Sc) == 4 & rowsof(So) == 4
forvalues s = 1/4 {
    assert reldif(Sc[`s', 3], M[1, `s' + 1] - M[1, `s']) < 1e-8
    assert reldif(Sc[`s', 3], So[`s', 3]) < 1e-8 & reldif(Sc[`s', 4], So[`s', 4]) < 1e-6
}
restore
drop few

* where no valid covariance is known, none is reported
foreach opt in "partition(xy)" "noise(median)" {
    quietly nnsreg y x, `opt' noplot
    assert "`e(vce)'" == "none"
    capture confirm matrix e(V)
    assert _rc != 0
    matrix S = e(segments)
    assert missing(S[1, 4])
    nnsreg, slopes
}

* ---------------------------------------------------------------------------
* 7. Clusters, replay, prefix commands, errors
* ---------------------------------------------------------------------------
quietly nnsreg y x, method(ols) vce(cluster id) noplot
matrix V = e(V)
assert e(N_clust) == 25
* (regress sums over string and numeric clusters in a different order, so the
* two matrices agree only up to rounding)
quietly nnsreg y x, method(ols) vce(cluster ids) noplot
assert e(N_clust) == 25 & mreldif(e(V), V) < 1e-7

* typing the command name redisplays the results; other results give r(301)
nnsreg
nnsreg, level(90) slopes
assert e(cmd) == "nnsreg"
quietly regress y x
capture nnsreg
assert _rc == 301

* the bootstrap prefix runs when the number of knots is the same in each sample
quietly bootstrap _b, reps(5) seed(1): nnsreg y x, order(1) noplot
assert "`e(prefix)'" == "bootstrap"
nnsreg, slopes
estat bootstrap

* after a prefix the slopes table uses the covariance matrix of the prefix
quietly jackknife _b if _n <= 60: nnsreg y x, order(2) noplot
nnsreg, slopes
matrix S = e(segments)
matrix V = e(V)
quietly lincom x + knot1
assert reldif(r(se), S[2, 4]) > 1e-4

* a call that stops with an error leaves earlier results alone
quietly nnsreg y x, order(2) noplot
matrix b0 = e(b)
gen byte one = 1
capture nnsreg y x, method(ols) vce(cluster one) noplot
assert _rc == 2001 & e(cmd) == "nnsreg" & mreldif(e(b), b0) == 0
* four observations and four fit points: the spline has as many terms as data
preserve
quietly keep in 1/4
quietly replace x = _n
capture nnsreg y x, order(2) partition(xonly) minobs(2) noplot
assert _rc == 198 & e(cmd) == "nnsreg" & mreldif(e(b), b0) == 0
foreach m in connect ols {
    capture nnsreg y x, order(2) minobs(2) method(`m') vce(cluster id) noplot
    assert _rc == 198 & e(cmd) == "nnsreg" & mreldif(e(b), b0) == 0
}
restore
gen byte two = _n > 150
capture nnsreg y two, noplot
assert _rc == 198 & mreldif(e(b), b0) == 0
capture nnsreg y ids, noplot
assert _rc == 109
capture nnsreg y x [aw = id], noplot
assert _rc == 101
capture by id, sort: nnsreg y x, noplot
assert _rc == 190
capture nnsreg y x, partition(xy) vce(robust) noplot
assert _rc == 198
capture nnsreg y x, noise(median) vce(robust) noplot
assert _rc == 198
capture nnsreg y x if x > 100, noplot
assert _rc == 2000
gen double knot1 = x
capture nnsreg y knot1, noplot
assert _rc == 198
drop knot1
quietly nnsreg y x, noplot
predict double r_short, res
predict double r_long, residuals
assert r_short == r_long
drop r_short r_long
capture estat summarize
assert _rc == 321

* vce(hc3) when one observation alone supports part of the curve: every slope
* still has a standard error, and the output can say so
preserve
clear
quietly set obs 60
set seed 42
quietly gen double x = rnormal()
quietly gen double y = sin(x) + .5 * rnormal()
foreach m in connect ols {
    quietly nnsreg y x, method(`m') vce(hc3) noplot
    assert e(N_exact) == 1
    matrix S = e(segments)
    forvalues s = 1/`=rowsof(S)' {
        assert S[`s', 4] > 0 & S[`s', 4] < .
    }
}
restore

* noheader and notable leave out parts of the output and change no result
quietly nnsreg y x, method(ols) noplot
matrix b0 = e(b)
foreach opts in "" "noheader" "notable" "noheader notable" {
    tempfile lg
    quietly log using `"`lg'"', text replace name(chk)
    nnsreg y x, method(ols) noplot slopes `opts'
    nnsreg, fitted `opts'
    quietly log close chk
    assert mreldif(e(b), b0) == 0
    local head = 0
    local coef = 0
    local segm = 0
    local fitt = 0
    file open fh using `"`lg'"', read text
    file read fh line
    while r(eof) == 0 {
        if strpos(`"`macval(line)'"', "Root MSE:") == 1 local ++head
        if strpos(`"`macval(line)'"', "knot1 |") > 0 local ++coef
        if strpos(`"`macval(line)'"', "Slope of each segment") == 1 local ++segm
        if strpos(`"`macval(line)'"', "Fitted value at the ends") == 1 local ++fitt
        file read fh line
    }
    file close fh
    assert `head' == 2 * (strpos("`opts'", "noheader") == 0)
    assert `coef' == 2 * (strpos("`opts'", "notable") == 0)
    assert `segm' == 1 & `fitt' == 1
}

* decimal comma
quietly nnsreg y x, method(ols) noplot
matrix b0 = e(b)
set dp comma
quietly nnsreg y x, method(ols) noplot
assert mreldif(e(b), b0) == 0
set dp period

di as result _n "All nnsreg checks passed."
