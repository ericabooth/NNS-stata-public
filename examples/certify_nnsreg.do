*! version 1.5.0  26dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! certify_nnsreg.do: checks nnsreg against cases worked by hand, the R package
*! NNS, regress, and mkspline, and order(cv) against its steps written out
*!
*! Run from the folder that holds the repository (or with nnsreg installed):
*!     do examples/certify_nnsreg.do
*! Every check is an -assert-; the script stops at the first one that fails.
*! It takes less than a minute and needs no internet connection.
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
if !strpos(`"`macval(line)'"', "version 1.7.0") {
    di as error `"these checks are for version 1.7.0 of nnsreg, but Stata found another version in `r(fn)'"'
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
* an observation at a knot counts in the segment that begins there, also when
* the knot is the mean of equal decimal values and so differs from them by
* rounding.  Ten of the 200 observations are at each multiple of .1.
preserve
clear
set obs 200
gen double x = .1 * (1 + mod(_n, 20))
gen double y = mod(7 * _n, 11) + x^2
foreach q in 3 4 5 {
    quietly nnsreg y x, order(`q') minobs(2) noplot
    matrix S = e(segments)
    forvalues s = 1/`=rowsof(S)' {
        local last = `s' == rowsof(S)
        quietly count if x > S[`s', 1] - 1e-9 & (x < S[`s', 2] - 1e-9 | `last')
        assert r(N) == S[`s', 5]
    }
}
* values of x that differ only by rounding error count as equal: the same data
* with a third of the values moved by one or two units in the last binary digit
* give the same curve, standard errors, and numbers of observations
gen double z = cond(mod(_n, 3) == 1, x * (1 + epsdouble()), x)
quietly count if z != x
assert r(N) > 50 & reldif(z, x) < 1e-15
foreach n in 200 40 25 {
    quietly keep in 1/`n'
    forvalues q = 2/5 {
        foreach how in "connect) partition(xonly" "connect) noise(median" "connect) partition(xy" ols {
            quietly nnsreg y x, order(`q') method(`how') noplot
            matrix S = e(segments)
            quietly predict double fx
            quietly nnsreg y z, order(`q') method(`how') noplot
            matrix T = e(segments)
            quietly predict double fz
            assert reldif(fx, fz) < 1e-9
            assert mreldif(S, T) < 1e-7
            drop fx fz
        }
    }
}
* two values and copies of them that differ in the last digit are two values
quietly replace x = cond(_n > 12, 2.3, .1)
quietly replace z = cond(mod(_n, 3) == 1, x * (1 + epsdouble()), x)
foreach v in x z {
    capture nnsreg y `v', noplot
    assert _rc == 198
}
restore
* no segment of zero width
quietly nnsreg y x, partition(xonly) noplot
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
* with varabbrev on, the regressor is also found under a longer name
preserve
quietly predict double f0
rename x xlonger
set varabbrev on
capture predict double f2
local rc = _rc
set varabbrev off
assert `rc' == 0 & f2 == f0
capture predict double f3
assert _rc == 111
restore
* a value that differs from the largest x only by rounding is not out of range
tempfile lg
preserve
quietly replace x = x * (1 + epsdouble())
quietly log using `"`lg'"', text replace name(chk)
predict double f2
quietly log close chk
mata: t = cat(st_local("lg")); st_local("hit", strofreal(any(strpos(t, J(rows(t), 1, "outside")))))
assert `hit' == 0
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
foreach g in _b _n _all if float str5 {
    capture nnsreg y x, noplot generate(`g')
    assert _rc == 198 & e(cmd) == "regress"
}
capture nnsreg y x, noplot basis(str)
assert _rc == 198 & e(cmd) == "regress"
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

* after a prefix, the table of slopes shows the standard errors of the prefix, not
* those of the original fit
quietly jackknife _b if _n <= 60: nnsreg y x, order(2) noplot
matrix S = e(segments)
quietly lincom x + knot1
assert reldif(r(se), S[2, 4]) > 1e-4
local want = strtrim("`: display %9.0g r(se)'")
tempfile lg
log using `"`lg'"', text replace name(chk)
nnsreg, slopes noheader
quietly log close chk
tempname fh
local found = 0
file open `fh' using `"`lg'"', read text
file read `fh' line
while r(eof) == 0 {
    if word(`"`macval(line)'"', 1) == "2" & strpos(`"`macval(line)'"', " `want' ") local ++found
    file read `fh' line
}
file close `fh'
assert `found' == 1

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

* the output is the table of segments; coefficients and fitted add tables,
* noheader and notable leave out parts, and none of them changes a result
quietly nnsreg y x, method(ols) noplot
matrix b0 = e(b)
foreach opts in "" "noheader" "notable" "noheader notable" "coefficients" "coef noheader notable" {
    tempfile lg
    quietly log using `"`lg'"', text replace name(chk)
    nnsreg y x, method(ols) noplot `opts'
    nnsreg, slopes fitted `opts'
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
    assert `coef' == 2 * (strpos("`opts'", "coef") > 0)
    assert `segm' == 1 + (strpos("`opts'", "notable") == 0)
    assert `fitt' == 1
}

* the tables say which standard errors they show, and a note appears when
* robust standard errors meet a thin first or last range
foreach v in "" "vce(robust)" "vce(hc3)" "vce(cluster id)" "vce(hc3 id)" {
    tempfile lg
    quietly log using `"`lg'"', text replace name(chk)
    nnsreg y x, fitted noheader noplot `v'
    quietly log close chk
    local rob = 0
    local hc3 = 0
    local clu = 0
    local thin = 0
    file open fh using `"`lg'"', read text
    file read fh line
    while r(eof) == 0 {
        if strtrim(`"`macval(line)'"') == "Robust" local ++rob
        if strtrim(`"`macval(line)'"') == "Robust HC3" local ++hc3
        if strpos(`"`macval(line)'"', "(Std. err. adjusted for 25 clusters in id)") local ++clu
        if strpos(`"`macval(line)'"', "robust intervals tend to be too narrow") local ++thin
        file read fh line
    }
    file close fh
    assert `rob' == 2 * inlist("`v'", "vce(robust)", "vce(cluster id)")
    assert `hc3' == 2 * (strpos("`v'", "hc3") > 0)
    assert `clu' == 2 * (strpos("`v'", "id)") > 0)
    matrix S = e(segments)
    assert `thin' == ("`v'" == "vce(robust)" & min(S[1, 5], S[rowsof(S), 5]) < 50)
}

* vce() leaves the other options as they were, a blank inside the parentheses
* makes no difference, and the choices appear in e()
foreach m in connect ols {
    foreach n in mean median {
        foreach v in "" "vce(robust )" "vce( hc3)" "vce(cluster id )" "vce(hc3 id )" {
            if "`m'`n'" == "connectmedian" & "`v'" != "" continue
            quietly nnsreg y x, method(`m') noise(`n') order(3) minobs(6) `v' noplot
            assert "`e(method)'" == "`m'" & "`e(noise)'" == "`n'" & "`e(partition)'" == "xonly"
            assert e(order) == 3 & e(minobs) == 6 & "`e(depvar)' `e(indepvar)'" == "y x"
            assert ("`e(clustvar)'" == "id") == (strpos("`v'", "id") > 0)
        }
    }
}

* decimal comma
quietly nnsreg y x, method(ols) noplot
matrix b0 = e(b)
set dp comma
quietly nnsreg y x, method(ols) noplot
assert mreldif(e(b), b0) == 0
set dp period

* decimals stored as float give the segments and counts of the same data in
* whole numbers, although a mean of floats differs from a float in the ninth
* digit
clear
quietly {
    set obs 200
    generate int k = 1 + mod(_n, 20)
    generate int y = mod(7 * _n, 11) + floor(k^2 / 40)
    generate float x = k / 10
}
foreach part in xonly xy {
    forvalues q = 2/5 {
        quietly nnsreg y k, order(`q') partition(`part') noplot
        matrix S = e(segments)
        quietly nnsreg y x, order(`q') partition(`part') noplot
        matrix T = e(segments)
        assert rowsof(S) == rowsof(T)
        forvalues s = 1/`=rowsof(S)' {
            assert S[`s', 5] == T[`s', 5]
            assert reldif(S[`s', 2], 10 * T[`s', 2]) < 1e-6
            assert reldif(S[`s', 3], T[`s', 3] / 10) < 1e-4
        }
    }
}

* and predict does not report the same decimals in double as out of range
generate double z = k / 10
drop x
rename z x
tempfile lg
quietly log using `"`lg'"', text replace name(chk)
predict fit
quietly log close chk
file open fh using `"`lg'"', read text
file read fh line
while r(eof) == 0 {
    assert strpos(`"`macval(line)'"', "outside the estimation-sample range") == 0
    file read fh line
}
file close fh

* an observation that alone supports one end of the curve has no residual, and
* its robust variance is zero; the other standard errors must not be lost.  By
* hand: the line joins the means of y at x = 0, 2, and 2.1, which are 0, 3.5,
* and 5/3, and the correction for the degrees of freedom is 6/3
foreach type in float double {
    clear
    quietly {
        set obs 6
        generate y = real(word("4 4 0 3 0 1", _n))
        generate `type' x = real(word("21 20 0 20 21 21", _n)) * (1/10)
    }
    quietly nnsreg y x, method(ols) order(4) minobs(3) vce(robust) noplot
    matrix S = e(segments)
    assert rowsof(S) == 2
    assert reldif(S[1, 4], .25) < 1e-5
    assert reldif(S[2, 4], 10 * sqrt(2 * 78/81 + .25)) < 1e-5
}

* the same with clusters: the standard errors are those of regress on the
* variables that basis() saves, whose coefficients are the segment slopes
sysuse auto, clear
quietly nnsreg price mpg, method(ols) vce(cluster foreign) basis(b_) noplot
matrix S = e(segments)
assert e(N_exact) == 2
quietly regress price b_*, vce(cluster foreign)
matrix V = e(V)
forvalues s = 1/`=rowsof(S)' {
    assert V[`s', `s'] > 0
    assert reldif(S[`s', 4], sqrt(V[`s', `s'])) < 1e-6
}

* with partition(xy), the data may be unable to tell the slopes on the two sides
* of a knot apart, and least squares then leaves that knot out.  Once the
* segments that share a slope are joined, regress finds no collinear terms, and
* its slopes and standard errors are the ones reported, in any order of the data
local joined = 0
foreach seed in 2 5 6 8 {
    clear
    quietly {
        set obs 250
        set seed `seed'
        generate double x = cond(runiform() < .7, 50 + 3 * rnormal(), 100 * runiform())
        generate double y = sin(x / 5) + .4 * rnormal()
        generate byte id = ceil(20 * runiform())
    }
    foreach v in "" "vce(robust)" "vce(cluster id)" {
        quietly nnsreg y x, order(5) method(ols) partition(xy) `v' noplot
        matrix S = e(segments)
        local m = rowsof(S)
        local rank = e(rank)
        local df = e(df_r)
        capture drop w*
        local g = 1
        matrix at = J(`m', 1, 1)
        quietly generate double w1 = min(max(x - S[1, 1], 0), S[1, 2] - S[1, 1])
        forvalues s = 2/`m' {
            quietly generate double add = min(max(x - S[`s', 1], 0), S[`s', 2] - S[`s', 1])
            if reldif(S[`s', 3], S[`s' - 1, 3]) < 1e-8 quietly replace w`g' = w`g' + add
            else {
                local ++g
                quietly generate double w`g' = add
            }
            matrix at[`s', 1] = `g'
            drop add
        }
        local joined = `joined' + `m' - `g'
        quietly regress y w*, `v'
        assert e(df_r) == `df'
        if "`v'" == "" assert e(rank) == `rank' & e(rank) == `g' + 1
        forvalues s = 1/`m' {
            local k = at[`s', 1]
            assert reldif(_b[w`k'], S[`s', 3]) < 1e-7
            assert reldif(_se[w`k'], S[`s', 4]) < 1e-7
        }
        tempvar u
        generate double `u' = runiform()
        sort `u'
        quietly nnsreg y x, order(5) method(ols) partition(xy) `v' noplot
        matrix T = e(segments)
        assert rowsof(T) == `m'
        forvalues s = 1/`m' {
            assert reldif(S[`s', 3], T[`s', 3]) < 1e-7 & reldif(S[`s', 4], T[`s', 4]) < 1e-7
        }
    }
}
assert `joined' > 0

* vce(hc3 clustvar) with the same number of observations at every x, where
* eigenvalues repeat: the variance is the one from fits that leave out one
* cluster at a time
forvalues seed = 1/12 {
    clear
    quietly {
        set obs 300
        set seed `seed'
        generate byte k = mod(_n - 1, 10)
        generate double x = k / 3
        generate double y = mod(7 * _n, 23) / 10 + (k - 4)^2 / 5
        generate byte g = ceil(8 * runiform())
    }
    quietly nnsreg y x, method(ols) vce(hc3 g) basis(b_) noplot
    matrix S = e(segments)
    local m = rowsof(S)
    quietly regress y b_*
    matrix b = e(b)
    matrix D = J(`m', `m', 0)
    forvalues i = 1/8 {
        quietly regress y b_* if g != `i'
        matrix d = e(b) - b
        matrix d = d[1, 1..`m']
        matrix D = D + d' * d
    }
    forvalues s = 1/`m' {
        assert reldif(sqrt(D[`s', `s']), S[`s', 4]) < 1e-7
    }
}

* ---------------------------------------------------------------------------
* 8. Results for other commands, and data on unusual scales
* ---------------------------------------------------------------------------
* the coefficients and standard errors of the fit are in r(table), where etable
* and collect find them, whatever has been printed or drawn
capture program drop checktable
program define checktable
    tempname T V
    matrix `T' = r(table)
    assert colsof(`T') == colsof(e(b))
    assert "`: colnames `T''" == "`: colnames e(b)'"
    capture confirm matrix e(V)
    local hasv = _rc == 0
    if `hasv' matrix `V' = e(V)
    forvalues j = 1/`=colsof(`T')' {
        assert `T'[1, `j'] == e(b)[1, `j']
        if `hasv' assert reldif(`T'[2, `j'], sqrt(`V'[`j', `j'])) < 1e-12
    }
end
sysuse auto, clear
quietly {
    nnsreg price weight, order(1) noplot
    checktable
    nnsreg price weight, order(2) notable noheader
    checktable
    nnsreg price weight, order(2) slopeplot
    checktable
    nnsreg price weight, order(2) method(ols) vce(hc3) noplot fitted
    checktable
    summarize price
    nnsreg
    checktable
    nnsreg, slopeplot
    checktable
    nnsreg price weight, order(2) partition(xy) noplot
    checktable
    nnsreg price weight, order(2) coefficients fitted
    checktable
    nnsreg, coefficients slopeplot
    checktable
}
graph close _all

* one extreme value must not make other values count as equal.  The results
* are those for the same values stored as double.
foreach big in 9999999 99999999 {
    clear
    quietly {
        set obs 500
        set seed 5
        generate float x = rnormal()
        generate y = sin(2 * x) + .3 * rnormal()
        replace x = `big' in 1
        generate double d = x
        nnsreg y d, noplot
        matrix T = e(segments)
        nnsreg y x, noplot
        matrix S = e(segments)
    }
    assert rowsof(S) == rowsof(T) & rowsof(S) > 3
    forvalues s = 1/`=rowsof(S)' {
        assert S[`s', 5] == T[`s', 5] & reldif(S[`s', 3], T[`s', 3]) < 1e-7
    }
}

* whole numbers are exact, also beyond the 7 digits of float
clear
quietly {
    set obs 400
    set seed 9
    generate byte k = floor(4 * runiform())
    generate float x = 20000000 + 2 * k
    generate y = k + rnormal()
    nnsreg y k, order(2) noplot
    matrix T = e(segments)
    nnsreg y x, order(2) noplot
    matrix S = e(segments)
}
assert rowsof(S) == rowsof(T)
forvalues s = 1/`=rowsof(S)' {
    assert S[`s', 5] == T[`s', 5] & reldif(S[`s', 3], T[`s', 3] / 2) < 1e-7
}

* large whole numbers that float had to round give the segments of the same
* data in small numbers
clear
quietly {
    set obs 270
    generate byte k = 1 + mod(_n, 27)
    generate float x = 123456789 * k
    generate double y = mod(_n * 11, 7) + k / 9
}
foreach call in "order(2)" "order(4)" "order(4) noise(median)" "order(3) partition(xy)" {
    quietly nnsreg y k, `call' noplot
    matrix T = e(segments)
    quietly nnsreg y x, `call' noplot
    matrix S = e(segments)
    assert rowsof(S) == rowsof(T)
    forvalues s = 1/`=rowsof(S)' {
        assert S[`s', 5] == T[`s', 5]
        assert reldif(123456789 * S[`s', 3], T[`s', 3]) < 1e-5
    }
}

* event time as one decimal year minus another has the rounding error of the
* years.  The results are those for the difference in whole months over 12.
forvalues r = 1/6 {
    clear
    quietly {
        set obs 200
        set seed `r'
        generate int a = floor(240 * runiform())
        generate int b = floor(120 * runiform())
        generate double t = (2005 + a / 12) - (2005 + b / 12)
        generate double m = (a - b) / 12
        generate double y = .3 * max(0, m) + rnormal()
    }
    foreach call in "order(6)" "order(5) noise(median)" "partition(xy)" "partition(xy) method(ols)" {
        quietly nnsreg y m, `call' noplot
        matrix T = e(segments)
        quietly nnsreg y t, `call' noplot
        matrix S = e(segments)
        assert rowsof(S) == rowsof(T)
        forvalues s = 1/`=rowsof(S)' {
            assert S[`s', 5] == T[`s', 5]
            assert reldif(S[`s', 3], T[`s', 3]) < 1e-9
        }
    }
}

* decimals that went through float: the results are those for the exact values,
* also when the variable was computed from floats, and generate(), predict, and
* basis() all use the exact values
capture program drop decimals
program define decimals
    args kind
    quietly {
        generate int a = floor(120 * runiform())
        generate int b = floor(60 * runiform())
        if `kind' == 1 {
            // one start date
            generate float yr = 2005 + a / 12
            generate double x = yr - 2010
            generate double exact = (a - 60) / 12
        }
        if `kind' == 2 {
            // two dates
            generate float yr = 2005 + a / 12
            generate float y0 = 2005 + b / 12
            generate float x = yr - y0
            generate double exact = (a - b) / 12
        }
        if `kind' == 3 {
            // less its mean
            generate float yr = 2005 + a / 10
            summarize yr
            generate double x = yr - r(mean)
            generate double exact = a / 10
        }
        if `kind' == 4 {
            // dollars and cents
            generate float x = 24000 + a / 100
            generate double exact = 24000 + a / 100
        }
        if `kind' == 5 {
            // tenths, with one value far away
            generate float x = cond(_n == 1, 50000.1, a / 10)
            generate double exact = cond(_n == 1, 50000.1, a / 10)
        }
        if `kind' == 6 {
            // days in years
            generate float yr = 2005 + 10 * a / 365.25
            generate double x = yr - 2010
            generate double exact = 10 * a / 365.25 - 5
        }
        if `kind' == 7 {
            // hours between two clock times
            generate float t1 = 8 + a / 60
            generate float t0 = 7 + b / 60
            generate double x = t1 - t0
            generate double exact = 1 + (a - b) / 60
        }
        if `kind' == 8 {
            // months, computed from years
            generate float yr = 2005 + a / 12
            generate double x = 12 * (yr - 2010)
            generate double exact = a - 60
        }
        if `kind' == 9 {
            // four decimals, which are not thirds
            generate float x = a + .3333 * (b < 30)
            generate double exact = a + .3333 * (b < 30)
        }
        if `kind' == 10 {
            // centimeters from inches
            generate float inches = a / 10
            generate float x = 2.54 * inches
            generate double exact = .254 * a
        }
        if `kind' == 11 {
            // change between two readings from 2 to 20
            generate float before = (50 + a) / 10
            generate float after = (20 + a + b) / 10
            generate double x = after - before
            generate double exact = (b - 30) / 10
        }
        if `kind' == 12 {
            // change of a price from 5 to 500 dollars
            generate double cents = round(500 * exp(a / 26))
            generate float before = cents / 100
            generate float after = (cents + b - 30) / 100
            generate float x = after - before
            generate double exact = (b - 30) / 100
        }
        if `kind' == 13 {
            // hours from the start to the end of a visit
            generate float start = a / 6
            generate float end = a / 6 + (5 + b) / 60
            generate double x = end - start
            generate double exact = (5 + b) / 60
        }
        if `kind' == 14 {
            // tenths, above 131,072
            generate float x = 140000 + a / 10
            generate double exact = 140000 + a / 10
        }
        if `kind' == 15 {
            // what three shares leave of 100 percent, for some nothing
            generate int c = 1000 - a - b - cond(mod(_n, 3), 0, floor(100 * runiform()))
            generate float s1 = a / 10
            generate float s2 = b / 10
            generate float s3 = c / 10
            generate float x = 100 - s1 - s2 - s3
            generate double exact = (1000 - a - b - c) / 10
            drop c
        }
        generate double y = sin(exact / 2) + .02 * exact + rnormal()
        drop a b
    }
end
forvalues kind = 1/15 {
    forvalues r = 1/2 {
        foreach n in 30 300 {
            clear
            set seed `r'
            quietly set obs `n'
            decimals `kind'
            foreach call in "vce(robust)" "partition(xy) method(ols) vce(hc3)" {
                capture drop f p s
                quietly nnsreg y exact, `call' noplot
                assert e(moved) == 0
                matrix T = e(segments)
                quietly nnsreg y x, `call' noplot generate(f)
                assert e(moved) > 0 & e(moved) < cond(`kind' == 14, .008, .002)
                matrix S = e(segments)
                assert rowsof(S) == rowsof(T)
                forvalues s = 1/`=rowsof(S)' {
                    assert S[`s', 5] == T[`s', 5]
                    if T[`s', 4] < . {
                        assert abs(S[`s', 3] - T[`s', 3]) < 1e-6 * (abs(T[`s', 3]) + T[`s', 4])
                        assert reldif(S[`s', 4], T[`s', 4]) < 1e-6
                    }
                }
                quietly predict double p
                assert reldif(p, f) < 1e-9
                quietly predict double s, stdp
                assert s < .
            }
        }
    }
}

* and predict does not report the rounded values as out of range
clear
quietly {
    set obs 300
    set seed 2
    generate float c = 2005 + floor(240 * runiform()) / 12
    generate float d = 2005 + floor(120 * runiform()) / 12
    generate float x = c - d
    generate double y = sin(x / 3) + .4 * rnormal()
    nnsreg y x, noplot
    replace d = x
    drop x
    generate double x = round(12 * d) / 12
    summarize x
    assert r(min) < e(xmin) - 1e-5
}
tempfile lg
log using "`lg'", name(range) text
predict double f
log close range
mata: t = cat(st_local("lg")); st_local("hit", strofreal(any(strpos(t, J(rows(t), 1, "outside")))))
assert `hit' == 0

* other values stay as they are: binary fractions, decimals in double, also over a
* wide range, values close to each other or to a whole number, and steps of any
* other length
clear
quietly {
    set obs 500
    set seed 3
    generate double k = floor(8 * runiform())
    generate float x1 = rnormal()
    generate double x2 = rnormal()
    generate float x3 = 24000 + floor(300 * runiform()) / 8
    generate double x4 = k + .005 * floor(4 * runiform())
    generate double x5 = k + .0001 * (k == 3) * floor(300 * runiform())
    generate double x6 = 1000 + k * .785398163397448
    generate double x7 = k + .0002 * rnormal()
    generate double x8 = 1 + k * 2^-23
    generate float x9 = 1 + k * 2^-23
    generate double y = k + rnormal()
    generate double x10 = floor(200 * runiform()) + .125 * (runiform() < .5)
    generate float x11 = floor(200 * runiform()) + .25 * (runiform() < .5)
    generate double x12 = floor(4000000 * runiform()) + .1 * (runiform() < .5)
    generate double x13 = 1 / ceil(200 * runiform())
    generate double x14 = round(100 * exp(rnormal(10, 1))) / 100
    generate float t = 2010 + .0413579 * floor(200 * runiform())
    generate double x15 = t - 2005
    drop t
    generate double x16 = cond(k < 3, 1e-9 * ceil(90 * runiform()), k)
    generate float x17 = ln(k + 1)
}
forvalues j = 1/17 {
    quietly nnsreg y x`j', noplot
    assert e(moved) == 0
    if `j' == 9 matrix S = e(segments)
}
quietly nnsreg y k, noplot
matrix T = e(segments)
mata: assert(st_matrix("S")[., 5] == st_matrix("T")[., 5])
* also with one value far from a few that are close to each other
clear
quietly {
    set obs 40
    generate double x = 1 / real(word("3 156 174 186 187", 1 + mod(_n, 5)))
    generate double y = _n
    nnsreg y x, noplot
}
assert e(moved) == 0
* and very small values beside decimals: by hand, the ranges have 2, 5, 5, 5, and 3
* observations
clear
input double x y
    2e-10 1
    3e-9 1
    8e-9 2
    1.5e-8 3
    2.6e-8 4
    4.1e-8 5
    5.7e-8 6
    6.9e-8 7
    7.7e-8 8
    9.4e-8 9
    .012 9
    .035 8
    .051 7
    .118 8
    .204 6
    .333 5
    .467 5
    .58 4
    .746 3
    .921 2
end
quietly nnsreg y x, noise(median) noplot
matrix S = e(segments)
mata: assert(st_matrix("S")[., 5]' == (2, 5, 5, 5, 3))
assert e(moved) == 0 & reldif(e(r2), .9095) < 1e-4
* a trace amount beside zero is not zero, and exact fractions with 10 binary digits
* stay as they are
clear
quietly {
    set obs 230
    generate int g = ceil(_n / 10)
    generate float x = cond(g == 1, 0, cond(g == 2, 1e-8, (g - 2) / 10))
    generate double y = cond(g == 1, 0, 5) + mod(37 * _n, 11) / 10 + sin(g / 4)
    nnsreg y x, order(6) minobs(4) noplot
}
matrix S = e(segments)
assert rowsof(S) == 22 & S[1, 5] == 10 & reldif(S[1, 2], 1e-8) < 1e-6
clear
quietly {
    set obs 120
    generate double k = real(word("117 128 243 301 302 508 714 785 912 935", 1 + mod(_n, 10)))
    generate double x = k / 1024
    generate double y = 5 * (k == 302) + mod(37 * _n, 11) / 10
    nnsreg y k, order(5) minobs(4) noplot
    matrix T = e(segments)
    nnsreg y x, order(5) minobs(4) noplot
}
assert e(moved) == 0
matrix S = e(segments)
mata: assert(st_matrix("S")[., 5] == st_matrix("T")[., 5])

* dates as years, with days as parts of 1/365 or, in leap years, 1/366: stored as
* float, they give the same result as in double, for random dates, for a weekly
* series that ends in the first days of a leap year, for every day once, and for the
* outcome of partition(xy)
foreach design in random weekly daily {
    clear
    quietly {
        set seed 1
        set obs 1096
        generate day = td(1jan2011) + cond("`design'" == "daily", _n - 1, floor(1096 * runiform()))
        if "`design'" == "weekly" {
            keep in 1/100
            replace day = td(3jan2024) - 7 * (_N - _n)
        }
        generate float year = year(day) + (doy(day) - 1) / doy(mdy(12, 31, year(day)))
        generate double exact = year(day) + (doy(day) - 1) / doy(mdy(12, 31, year(day)))
        generate y = rnormal()
        generate byte sample = _n <= 900
        nnsreg y exact if sample, noplot
        matrix T = e(segments)
        predict double fit_exact, xb
        nnsreg y year if sample, noplot basis(b)
        matrix S = e(segments)
        predict double fit_year, xb
        assert e(moved) > 0 & e(moved) < .00007 & e(grid_n) == 365.2425
        mata: assert(mreldif(st_matrix("S"), st_matrix("T")) < 1e-9)
        egen double total = rowtotal(b*)
        assert reldif(total, exact) < 1e-15
        assert reldif(fit_year, fit_exact) < 1e-9
    }
}
quietly {
    generate long z = 7 * _n
    nnsreg exact z, partition(xy) noplot
    matrix T = e(segments)
    nnsreg year z, partition(xy) noplot
    matrix S = e(segments)
}
mata: assert(st_matrix("S")[., (1, 2, 5)] == st_matrix("T")[., (1, 2, 5)])
* numbers of this size that are no dates stay as they are
quietly {
    generate float income = 1000 + 3000 * runiform()
    nnsreg y income, noplot
}
assert e(moved) == 0

* totals of cents: all floats of this size are multiples of 1/512, but the values
* are taken as cents, and equal totals of different parts count as equal
clear
quietly {
    set obs 121
    generate long cents = 2800000 + 307 * (_n - 1)
    generate float a = floor(.47 * cents) / 100
    generate float b = (cents - floor(.47 * cents)) / 100
    generate float total = a + b
    generate y = 5 * sin(_n / 20) + mod(37 * _n, 11)
    expand 2, generate(copy)
    replace a = floor(.3 * cents) / 100 if copy
    replace b = (cents - floor(.3 * cents)) / 100 if copy
    replace total = a + b if copy
}
foreach v in "" "noise(median)" "method(ols)" {
    quietly nnsreg y cents, noplot `v'
    matrix T = e(segments)
    quietly nnsreg y total, noplot `v'
    assert e(grid_n) == 100
    matrix S = e(segments)
    mata: assert(st_matrix("S")[., 5] == st_matrix("T")[., 5])
    mata: assert(mreldif(st_matrix("S")[., 3] / 100, st_matrix("T")[., 3]) < 1e-9)
}

* the mean in place of missing values, and deviations from the means of units, which
* are zero for units without a change.  The same values as whole numbers are exact.
capture program drop means
program define means
    args kind type
    quietly {
        generate int unit = ceil(_n / 7)
        generate int a = 2000 + floor(1200 * runiform())
        if "`kind'" == "unit" {
            // most units do not change
            by unit, sort: replace a = a[1] if mod(unit, 5) != 0
            generate `type' v = a / 100
            by unit: egen `type' m = mean(v)
            generate `type' x = v - m
            by unit: egen double exact = total(a)
            replace exact = 7 * a - exact
            global q = 700
        }
        else {
            generate byte known = runiform() < .8
            generate `type' x = a / 100 if known
            summarize x
            replace x = r(mean) if !known
            summarize a if known
            generate double exact = cond(known, r(N) * a, round(r(sum)))
            global q = 100 * r(N)
        }
        generate double y = sin(exact / 300) + rnormal()
    }
end
foreach kind in missing unit {
    foreach type in float double {
        forvalues r = 1/5 {
            clear
            set seed `r'
            quietly set obs 420
            means `kind' `type'
            quietly nnsreg y exact, noplot
            matrix T = e(segments)
            quietly nnsreg y x, noplot
            matrix S = e(segments)
            mata: assert(st_matrix("S")[., 5] == st_matrix("T")[., 5])
            mata: assert(mreldif(st_matrix("S")[., 3] / $q, st_matrix("T")[., 3]) < 1e-3)
        }
    }
}
macro drop q

* what is left after parts are subtracted from a whole is zero for most
* observations, with a rounding error that differs from one to the next.  The same
* amounts as whole numbers of cents are exact.
clear
quietly {
    set obs 400
    generate long whole = 1999 + 137 * mod(_n * 7, 41)
    generate long part1 = 500 + 31 * mod(_n * 11, 29)
    generate long part2 = 107 + 13 * mod(_n * 5, 23)
    generate long left = cond(mod(_n, 10) < 8, 0, 100 + 25 * mod(_n * 3, 37))
    generate long part3 = whole - part1 - part2 - left
    generate double y = (mod(_n * 7919, 1000) + left) / 1000
    generate byte age = 20 + mod(_n * 13, 60)
    foreach type in double float {
        capture drop a - due
        generate `type' a = whole / 100
        forvalues i = 1/3 {
            generate `type' p`i' = part`i' / 100
        }
        generate `type' due = a - p1 - p2 - p3
        foreach v in "" "noise(median)" "method(ols)" "partition(xy)" {
            nnsreg y left, noplot `v'
            matrix T = e(segments)
            nnsreg y due, noplot `v'
            matrix S = e(segments)
            mata: assert(st_matrix("S")[., 5] == st_matrix("T")[., 5])
            mata: assert(mreldif(st_matrix("S")[., 3] / 100, st_matrix("T")[., 3]) < 1e-7)
        }
        nnsreg left age, noplot partition(xy)
        matrix T = e(segments)
        nnsreg due age, noplot partition(xy)
        matrix S = e(segments)
        mata: assert(st_matrix("S")[., 5] == st_matrix("T")[., 5])
    }
}

* a code such as 999999999 beside values of about 1 millionth does not turn these
* values into rounding error
clear
quietly {
    set obs 300
    generate double exact = cond(_n == 1, 999999999e6, mod(_n * 37, 101))
    generate double x = cond(_n == 1, 999999999, mod(_n * 37, 101) / 1e6)
    generate double y = mod(_n * 37, 101) / 50 + mod(_n * 13, 7)
    nnsreg y exact, noplot
    matrix T = e(segments)
    nnsreg y x, noplot
    matrix S = e(segments)
    mata: assert(st_matrix("S")[., 5] == st_matrix("T")[., 5])
}

* amounts with cents from 66,000 to 67,000 that all end in 2 or 7 are not multiples
* of 1/88, although floats of that size leave this open
clear
quietly {
    set obs 200
    generate long cents = 6600017 + 315 * (_n - 1)
    generate float x = cents / 100
    generate double y = mod(53 * _n, 17) + abs(mod(_n, 40) - 20)
    nnsreg y cents, noplot
    matrix T = e(segments)
    nnsreg y x, noplot
    matrix S = e(segments)
    mata: assert(st_matrix("S")[., 5] == st_matrix("T")[., 5])
    mata: assert(mreldif(st_matrix("S")[., 3] / 100, st_matrix("T")[., 3]) < 1e-3)
}

* logarithms of doses are not decimals, although log10(2) is close to .30103
clear
quietly {
    set obs 120
    generate double x = log10(cond(mod(_n, 2), 1, 5) * 10^mod(_n, 3))
    generate double y = x^2 + mod(_n * 7, 11)
    nnsreg y x, noplot
    assert e(moved) == 0
}

* the same data give the same result in every call, also when the values barely
* suffice to recognize multiples of 1/12
clear
quietly {
    local state = c(rngstate)
    set seed 266
    set obs 30
    generate float before = floor(3600000 * runiform()) / 12
    generate float after = floor(3600000 * runiform()) / 12
    generate float x = after - before
    generate double y = mod(7 * _n, 11)
    set rngstate `state'
    nnsreg y x, noplot
    local p = e(grid_n)
    matrix T = e(segments)
    forvalues i = 1/20 {
        nnsreg y x, noplot
        assert e(grid_n) == `p'
        matrix S = e(segments)
        mata: assert(st_matrix("S") == st_matrix("T"))
    }
}

* miles from whole kilometers have 6 decimals, which a float cannot hold for the
* larger values; equal values still go to the same side of the center
clear
quietly {
    set obs 249
    generate km = _n
    generate y = mod(7 * km, 11)
    foreach factor in .621371 1.60934 3.78541 28.3495 {
        capture drop x
        generate float x = `factor' * km
        foreach n in 29 101 249 {
            nnsreg y km in 1/`n', noplot
            matrix T = e(segments)
            nnsreg y x in 1/`n', noplot
            matrix S = e(segments)
            mata: assert(st_matrix("S")[., 5] == st_matrix("T")[., 5])
            mata: assert(mreldif(`factor' * st_matrix("S")[., 3], st_matrix("T")[., 3]) < 1e-5)
        }
    }
}

* the fitted value at the end of the range uses the observations up to the
* nearest knot, and those up to halfway there, also with decimals in float
clear
quietly {
    set obs 27
    generate byte k = _n
    generate float x = _n / 10
    generate double y = mod(_n * 11, 7) + _n / 9
    nnsreg y k, order(2) noplot
    matrix T = e(segments)
    nnsreg y x, order(2) noplot
    matrix S = e(segments)
    assert rowsof(S) == rowsof(T)
    forvalues s = 1/`=rowsof(S)' {
        assert S[`s', 5] == T[`s', 5] & reldif(S[`s', 3], 10 * T[`s', 3]) < 1e-5
    }
    sysuse auto, clear
    generate int k = round(100 * gear_ratio)
    nnsreg mpg k, partition(xy) noise(median) order(3) noplot
    matrix T = e(segments)
    nnsreg mpg gear_ratio, partition(xy) noise(median) order(3) noplot
    matrix S = e(segments)
    assert rowsof(S) == rowsof(T)
    forvalues s = 1/`=rowsof(S)' {
        assert S[`s', 5] == T[`s', 5] & reldif(S[`s', 3], 100 * T[`s', 3]) < 1e-4
    }
}

* clock times in milliseconds and the same times in minutes since the first one
* give the same fitted values, standard errors, and slopes per minute
clear
quietly {
    set obs 361
    set seed 1
    generate double t = clock("23dec2026 10:00:00", "DMYhms") + 10000 * (_n - 1)
    generate double m = (_n - 1) / 6
    generate double y = sin(m / 10) + .3 * rnormal()
    generate byte g = mod(_n, 20)
}
foreach method in connect ols {
    foreach v in "" "vce(robust)" "vce(hc3)" "vce(cluster g)" "vce(hc3 g)" {
        foreach x in t m {
            quietly nnsreg y `x', method(`method') `v' noplot
            matrix S`x' = e(segments)
            matrix F`x' = e(fitted)
            capture drop fit`x' se`x'
            quietly predict double fit`x'
            quietly predict double se`x', stdp
        }
        assert rowsof(St) == rowsof(Sm)
        forvalues s = 1/`=rowsof(St)' {
            assert reldif(St[`s', 3] * 60000, Sm[`s', 3]) < 1e-6
            assert reldif(St[`s', 4] * 60000, Sm[`s', 4]) < 1e-6
        }
        forvalues i = 1/`=rowsof(Ft)' {
            assert reldif(Ft[`i', 2], Fm[`i', 2]) < 1e-6 & reldif(Ft[`i', 3], Fm[`i', 3]) < 1e-6
        }
        assert reldif(fitt, fitm) < 1e-6 & reldif(set, sem) < 1e-6
    }
}

* a segment far wider than the others, next to one value far away: the standard
* errors of regress on the variables that basis() saves
foreach big in 9999999 99999999 {
    clear
    quietly {
        set obs 200
        set seed 42
        generate double x = runiform()
        generate double y = 3 + sin(4 * x) + .3 * rnormal()
        replace x = `big' in 200
    }
    foreach v in "" "vce(robust)" {
        capture drop b_*
        quietly nnsreg y x, method(ols) `v' basis(b_) noplot
        matrix S = e(segments)
        local m = rowsof(S)
        quietly regress y b_*, `v'
        forvalues s = 1/`m' {
            assert reldif(S[`s', 4], _se[b_`s']) < 1e-6 * max(1, _se[b_`s']) & S[`s', 4] > 0
            assert abs(S[`s', 4] / _se[b_`s'] - 1) < 1e-4
        }
    }
}

* partition(xy) with a very skewed regressor: of the knots that the data cannot
* all use, those with the narrowest ranges around them are left out
clear
quietly {
    set obs 400
    set seed 35
    generate double x = round(exp(10 + 2.5 * rnormal()))
    generate double y = ln(x) + rnormal()
    nnsreg y x, order(5) method(ols) partition(xy) noplot
}
matrix S = e(segments)
matrix b = e(b)
local out ""
forvalues j = 1/`=rowsof(S) - 1' {
    if b[1, `j' + 1] == 0 local out `out' `j'
}
assert "`out'" == "5 13 35 68" & e(N_noid) == 4
assert S[6, 2] - S[5, 1] < S[7, 2] - S[6, 1]
assert S[14, 2] - S[13, 1] < S[15, 2] - S[14, 1]

* values that are almost equal: the ranges beside a knot that is not used have
* one slope and one standard error, those of regress with these ranges joined.
foreach data in 1 2 {
    clear
    quietly {
        set obs 80
        set seed `=cond(`data' == 1, 26, 14)'
        generate double x = floor(20 * runiform())
        replace x = x + cond(`data' == 1, 1e-5 * runiform(), 10^(-6 * runiform()))
        generate double y = sin(x) + .4 * rnormal()
        generate byte g = mod(_n, 16)
    }
    foreach v in "" "vce(robust)" "vce(hc3)" "vce(cluster g)" {
        capture drop b_*
        capture drop m_*
        quietly nnsreg y x, method(ols) partition(xy) `v' basis(b_) noplot
        assert e(moved) == 0
        assert e(N_noid) > 0 & e(N_noid) < 10 & inlist(e(N_exact), 0, .)
        matrix S = e(segments)
        matrix b = e(b)
        local m = rowsof(S)
        local k = 0
        forvalues s = 1/`m' {
            if `s' == 1 | b[1, `s'] != 0 {
                local ++k
                quietly generate double m_`k' = b_`s'
            }
            else {
                quietly replace m_`k' = m_`k' + b_`s'
                assert S[`s', 3] == S[`s' - 1, 3] & S[`s', 4] == S[`s' - 1, 4]
            }
            local at_`s' = `k'
        }
        assert `k' == `m' - e(N_noid)
        local r2 = e(r2)
        quietly regress y m_*, `v'
        assert reldif(e(r2), `r2') < 1e-9
        forvalues s = 1/`m' {
            assert reldif(S[`s', 3], _b[m_`at_`s'']) < 1e-6
            assert abs(S[`s', 4] / _se[m_`at_`s''] - 1) < 1e-6
        }
    }
}

* e(rank), e(df_m), and e(F) describe e(V).  With one observation that alone
* supports part of the curve, the rank is one less than the number of coefficients,
* and e(F) is missing, as after regress, in any order of the data; without one, F is
* that of regress in any units.
sysuse auto, clear
quietly nnsreg price mpg, method(ols) vce(robust) noplot
assert e(rank) == 9 & e(df_m) == 8 & missing(e(F)) & e(N_exact) == 1
quietly nnsreg price mpg, method(ols) vce(hc3) noplot
assert e(rank) == 9 & e(df_m) == 8 & missing(e(F)) & e(N_exact) == 1
quietly nnsreg price mpg, method(ols) vce(cluster foreign) noplot
assert e(rank) == 1 & e(df_m) == 0 & missing(e(F))
quietly nnsreg price mpg, method(ols) vce(cluster rep78) noplot
assert e(N_clust) == 5 & e(rank) == 4 & e(df_m) == 3 & missing(e(F))
clear
quietly {
    set obs 22
    generate double x = cond(_n == 1, 0, cond(_n == 22, 60, 19 + _n))
    generate double y = mod(7 * _n, 11) + x / 10
    set seed 7
    generate double u = .
}
forvalues i = 1/20 {
    quietly replace u = runiform()
    sort u
    quietly nnsreg y x, method(ols) order(3) vce(robust) noplot
    assert missing(e(F)) & e(rank) == 4
}
* the fitted value at the lowest x, which is 0, rests on one observation
clear
quietly {
    set obs 40
    generate double x = cond(_n == 1, 0, 18 + _n)
    generate double y = sqrt(x) + mod(17 * _n, 9) / 7
    set seed 7
    generate double u = .
}
forvalues i = 1/20 {
    quietly replace u = runiform()
    sort u
    foreach method in connect ols {
        quietly nnsreg y x, method(`method') noplot
        local k = e(rank)
        assert `k' == e(N) - e(df_r)
        quietly nnsreg y x, method(`method') vce(robust) noplot
        assert e(rank) == `k' - 1 & e(df_m) == `k' - 2 & missing(e(F))
    }
}
foreach scale in 1 1e-9 {
    clear
    quietly {
        set obs 60
        set seed 3
        generate double x = exp(rnormal()) / `scale'
        generate double y = `scale' * (ln(x * `scale') + rnormal())
        generate byte g = mod(_n, 12)
    }
    foreach v in "robust" "hc3" "cluster g" {
        capture drop b_*
        quietly nnsreg y x, order(3) method(ols) vce(`v') basis(b_) noplot
        local F = e(F)
        assert e(rank) == 6 & e(df_m) == 5 & !missing(`F')
        quietly regress y b_*, vce(`v')
        if `scale' == 1 {
            assert reldif(`F', e(F)) < 1e-7
            local F_`=word("`v'", 1)' = `F'
        }
        else assert reldif(`F', `F_`=word("`v'", 1)'') < 1e-7
    }
}
* also without vce(), where regress itself reports a smaller rank for an outcome in
* very small units
sysuse auto, clear
quietly generate double tiny = 1e-12 * price
foreach method in connect ols {
    quietly nnsreg tiny weight, order(2) method(`method') noplot
    assert e(rank) == 4 & e(df_m) == 3
}

* fractions that a float has exactly keep their differences: day numbers in
* quarters give the counts of the same data in small numbers
clear
quietly {
    set obs 100
    generate double day = 24000 + mod(_n, 5) / 4
    replace day = 24000.75 in 4
    generate double y = mod(_n, 5) * 2 + (mod(_n, 5) >= 2) * 3 + mod(_n, 3) / 10
    generate double small = day - 24000
    generate float dayf = day
}
foreach v in day small dayf {
    quietly nnsreg y `v', order(2) noplot
    matrix S = e(segments)
    assert S[1, 5] == 20 & S[2, 5] == 40 & S[3, 5] == 40
}

* every cluster alone determines its part of the curve: all variances are zero,
* and so are the rank and the number of terms, also after method(ols)
clear
quietly {
    set obs 60
    set seed 5
    generate int center = ceil(_n / 10)
    generate double dose = 10 * center
    generate double y = 3 + .1 * dose + rnormal()
}
foreach how in connect ols {
    foreach v in "cluster center" "hc3 center" {
        quietly nnsreg y dose, method(`how') vce(`v') noplot
        assert e(rank) == 0 & e(df_m) == 0
    }
}
* a perfect fit: as after regress, e(V) is zero, apart from rounding, and has rank 0
clear
quietly {
    set obs 30
    generate x = ceil(_n / 3)
    generate y = 2 * x
}
foreach how in connect ols {
    foreach v in "" "vce(robust)" {
        quietly nnsreg y x, method(`how') `v' noplot
        assert e(rank) == 0
        mata: assert(max(abs(st_matrix("e(V)"))) < 1e-20)
    }
}

* balanced data with one leverage repeated many times: vce(hc3) does not depend
* on the order of the observations
forvalues r = 1/8 {
    sysuse bplong, clear
    quietly {
        set seed `r'
        generate double u = runiform()
        sort u
        nnsreg bp patient, method(ols) partition(xy) order(5) minobs(2) vce(hc3) noplot
    }
    matrix S = e(segments)
    assert e(rank) == 105 & e(N_exact) == 0 & reldif(S[102, 4], 8.746) < 1e-3
}

* basis() names the variables to add up where the data cannot tell the slopes on
* the two sides of a knot apart, and regress on these sums gives the slopes
foreach how in connect ols {
    sysuse auto, clear
    log using `"`lg'"', text replace name(chk)
    nnsreg price mpg, method(`how') partition(xy) basis(b_) noplot notable
    quietly log close chk
    quietly nnsreg price mpg, method(ols) partition(xy) noplot
    matrix S = e(segments)
    matrix b = e(b)
    local m = rowsof(S)
    local k = 0
    local sums ""
    local dropped = 0
    forvalues s = 1/`m' {
        if `s' == 1 | b[1, `s'] != 0 {
            local ++k
            quietly generate double m_`k' = b_`s'
            local one "b_`s'"
        }
        else {
            quietly replace m_`k' = m_`k' + b_`s'
            local one "`one' + b_`s'"
            local ++dropped
        }
        local at_`s' = `k'
        local last = (`s' == `m')
        if !`last' local last = (b[1, `s' + 1] != 0)
        if `last' & strpos("`one'", "+") {
            local sums "`sums'`=cond("`sums'" == "", "", ", ")'`one'"
        }
    }
    assert `dropped' == 1
    tempname fh
    file open `fh' using `"`lg'"', read text
    local all ""
    file read `fh' line
    while r(eof) == 0 {
        local all = strtrim("`all' " + strtrim(`"`macval(line)'"'))
        file read `fh' line
    }
    file close `fh'
    assert strpos("`all'", "two sides of 1 knot apart")
    assert strpos("`all'", "in their place: `sums'.")
    quietly regress price m_*
    forvalues s = 1/`m' {
        assert reldif(S[`s', 3], _b[m_`at_`s'']) < 1e-9
    }
}
* a note advises to subtract a constant when the regressor is far from zero compared
* with its range, because regress then loses digits in robust standard errors
clear
quietly {
    set obs 361
    set seed 5
    generate double time = clock("24dec2026 08:00:00", "DMYhms") + 10000 * (_n - 1)
    generate double hours = (time - time[1]) / 3600000
    generate double y = sin(3 * hours) + rnormal()
}
foreach x in time hours {
    log using `"`lg'"', text replace name(chk)
    nnsreg y `x', method(ols) vce(robust) basis(`x'_) noplot
    quietly log close chk
    mata: t = cat(st_local("lg")); st_local("hit", strofreal(any(strpos(t, J(rows(t), 1, "far from zero")))))
    assert `hit' == ("`x'" == "time")
}
matrix S = e(segments)
quietly regress y hours_*, vce(robust)
forvalues s = 1/`=rowsof(S)' {
    assert reldif(S[`s', 3], _b[hours_`s']) < 1e-9 & reldif(S[`s', 4], _se[hours_`s']) < 1e-9
}

* the ends of the ranges are shown so that neighbors differ, without exponents
capture program drop shown
program define shown
    args text
    file open fh using `"$nns_log"', read text
    file read fh line
    local found = 0
    while r(eof) == 0 {
        if strpos(`"`macval(line)'"', "`text'") local found = 1
        file read fh line
    }
    file close fh
    assert `found'
end
tempfile lg
global nns_log `"`lg'"'
clear
quietly {
    set obs 200
    set seed 11
    generate double u = runiform()
    generate double y = 10 * u + rnormal()
    generate long x = 1234567 + floor(500 * u)
    log using `"`lg'"', text replace name(chk)
    noisily nnsreg y x, order(3) basis(b_) noplot
    log close chk
    summarize x
}
shown "1234568 to   1234635"
assert "`: variable label b_1'" == "x from 1234568 to 1234635"
clear
quietly {
    set obs 20
    generate double x = round(2000.08 + .01 * mod(_n, 5), .01)
    generate double y = mod(_n, 5)^2 + mod(_n, 3)
    log using `"`lg'"', text replace name(chk)
    noisily nnsreg y x, order(2) minobs(2) noplot
    log close chk
}
shown "2000.115 to   2000.12"
macro drop nns_log

* predict: an extreme value at one end does not hide values below the other end
clear
quietly {
    set obs 100
    generate double x = _n
    generate double y = _n + mod(_n, 7)
    replace x = 1e8 in 100
    nnsreg y x, noplot
    replace x = 1 - _n / 10 in 1/50
    log using `"`lg'"', text replace name(chk)
    noisily predict double fit
    log close chk
}
global nns_log `"`lg'"'
shown "note: 50 observation(s) scored outside"
macro drop nns_log

* with many narrow segments, terms are almost collinear.  In exact fractions, 12
* of these 300 observations alone support part of the curve, and the HC3
* standard error of the slope from 32.648 to 32.828 is 8.2359.
clear
quietly {
    set seed 61487
    set obs 300
    generate double x = exp(rnormal() / 2 + 3)
    generate double y = 8 + .3 * max(0, x - 35) + 2.5 * rnormal()
    generate id = _n
    foreach v in robust hc3 "cluster id" "hc3 id" {
        nnsreg y x, method(ols) partition(xy) order(5) vce(`v') noplot
        assert e(N_exact) == 12
        if "`v'" != "hc3" continue
        matrix S = e(segments)
        local found = 0
        forvalues s = 1/`=rowsof(S)' {
            if abs(S[`s', 1] - 32.648) < .001 & abs(S[`s', 2] - 32.828) < .001 {
                assert reldif(S[`s', 4], 8.2359) < 1e-5
                local ++found
            }
        }
        assert `found' == 1
    }
}

* the note of predict about values outside the range allows for the rounding of
* values stored as float, and only for that: clock times that follow the last
* reading by 4 minutes and whole numbers with 8 digits are outside
capture program drop outside
program define outside
    args want
    tempfile lg
    tempvar p
    quietly log using `"`lg'"', text replace name(chk)
    predict double `p'
    quietly log close chk
    local got = 0
    tempname fh
    file open `fh' using `"`lg'"', read text
    file read `fh' line
    while r(eof) == 0 {
        if regexm(`"`macval(line)'"', "note: ([0-9]+) observation") local got = real(regexs(1))
        file read `fh' line
    }
    file close `fh'
    assert `got' == `want'
end
clear
quietly {
    set obs 302
    generate double y = _n / 100 + mod(_n, 7) in 1/300
    generate double t = clock("24dec2026 08:00:00", "DMYhms") + 1000 * _n
    replace t = t[300] + 240000 in 301
    replace t = . in 302
    nnsreg y t, noplot
}
outside 1
quietly {
    generate long k = 20260000 + _n
    nnsreg y k, noplot
}
outside 2
foreach a in float double {
    foreach b in float double {
        capture drop x
        quietly generate `a' x = 20 + _n / 10 in 1/300
        quietly nnsreg y x, noplot
        drop x
        quietly generate `b' x = 20 + _n / 10
        outside 2
    }
}

* limits with 7, 8, and 9 digits need no exponents
sysuse census, clear
quietly {
    log using `"`lg'"', text replace name(chk)
    noisily nnsreg medage pop, noplot
    replace pop = 10 * pop
    noisily nnsreg medage pop, noplot
    log close chk
}
global nns_log `"`lg'"'
shown "677242 to  1331415"
shown "2758053 to  4030944"
shown "14184219 to 23667902"
shown "141842189 to 236679020"
* and neither do limits that need 7 digits and a decimal
clear
quietly {
    set obs 144
    generate double jd = 2459580.5 + (_n - 1) / 24
    generate double temp = 10 * sin(2 * _pi * jd) + mod(7 * _n, 5)
    log using `"`lg'"', text replace name(chk)
    noisily nnsreg temp jd, noplot
    log close chk
}
shown "2459580.5 to 2459580.9"
shown "2459586.1 to 2459586.5"

* limits between whole numbers, as with years, are shown with decimals, also in
* the labels of basis(); limits that rounding hardly moves are not
clear
quietly {
    set obs 250
    generate int year = 2000 + mod(_n, 17)
    generate long cost = 1000 * year
    generate double y = mod(7 * _n, 11)
    log using `"`lg'"', text replace name(chk)
    noisily nnsreg y year, order(3) noplot basis(b_)
    log close chk
}
shown "2001.53 to   2005.50"
assert "`: variable label b_2'" == "year from 2001.53 to 2005.50"
replace year = 1000 + 40 * _n
quietly log using `"`lg'"', text replace name(chk)
nnsreg y year, order(2) noplot
quietly log close chk
shown "1040 to     3520"
macro drop nns_log

* a fit without interior knots is a straight line, and predict scores it
clear
quietly {
    set obs 200
    generate double x = cond(_n <= 110, 0, cond(_n <= 140, 1, 2))
    generate double y = x + mod(_n, 7)
    foreach m in connect ols {
        nnsreg y x, noise(median) method(`m') generate(fit) noplot
        assert "`e(knotlist)'" == "" & rowsof(e(segments)) == 1
        predict double p
        predict double r, residuals
        assert reldif(p, fit) < 1e-12 & reldif(p + r, y) < 1e-12
        if "`m'" == "ols" {
            predict double s, stdp
            regress y x
            predict double s_reg, stdp
            assert reldif(s, s_reg) < 1e-7
        }
        drop fit p r
    }
}

* quotation marks in graph_opts() reach the graph, also with several texts, and
* a level with decimals takes a decimal comma where the other numbers have one
clear
quietly {
    set obs 60
    generate double x = _n
    generate double y = sqrt(x) + mod(_n, 5) / 5
    nnsreg y x, graph_opts(title("two" "lines") xlabel(0 "low" 60 "high"))
    nnsreg, slopeplot graph_opts(title("two" "lines") xlabel(0 "low" 60 "high"))
    * so do quotation marks in the labels of the variables
    mata: st_varlabel("x", char(96) + "x" + char(34) + " and " + char(34) + "x" + char(96))
    mata: st_varlabel("y", "the person" + char(96) + "s y")
    nnsreg y x
    nnsreg, slopeplot
    mata: st_varlabel("x", "x" + char(96))
    mata: st_varlabel("y", char(96))
    nnsreg y x
    nnsreg, slopeplot
    log using `"`lg'"', text replace name(chk)
    set dp comma
    noisily nnsreg y x, level(92.5) noplot
    set dp period
    log close chk
}
graph close _all
global nns_log `"`lg'"'
shown "[92,5% conf. int.]"
macro drop nns_log

* a graph that stops with an error leaves the data and earlier results alone
quietly {
    regress y x in 1/30
    scalar ll = e(ll)
    foreach g in "" slopeplot {
        capture nnsreg y x, `g' generate(fit) basis(b_) graph_opts(nosuch(1))
        assert _rc == 198 & "`e(cmd)'" == "regress" & e(ll) == ll
        count if e(sample)
        assert r(N) == 30 & _N == 60
        confirm new variable fit b_1
    }
    nnsreg y x, generate(fit) basis(b_)
    assert "`e(basis)'" == "b_" & fit < . & b_1 < .
    count if e(sample)
    assert r(N) == 60 & _N == 60
}
graph close _all

* ---------------------------------------------------------------------------
* 9. order(cv): the same cross-validation, written out
* ---------------------------------------------------------------------------
* Folds are drawn as the help file describes: the observations
* with the smallest and the largest x are always in the fits, and the others are
* put in a random order and dealt out to the folds in turn.
quietly {
    foreach m in connect ols {
        use data/clustered_peak_dip, clear
        generate long id = _n
        nnsreg outcome_index cluster_score, method(`m') noplot ///
            order(cv, orders(2 5 3) folds(4) repeats(2) seed(20))
        assert id == _n
        matrix T = e(cv)
        scalar chosen = e(order)
        scalar chosen_segments = rowsof(e(segments))
        assert e(cv_folds) == 4 & e(cv_repeats) == 2
        assert "`e(order_select)'" == "cv"
        matrix G = e(segments)
        matrix V = e(V)
        nnsreg outcome_index cluster_score, method(`m') order(`=chosen') noplot
        assert mreldif(G, e(segments)) == 0 & mreldif(V, e(V)) == 0
        assert "`e(order_select)'" == "" & e(cv_folds) == .
        set seed 20
        matrix S = J(3, 1, 0)
        forvalues r = 1/2 {
            generate double u = runiform()
            sort cluster_score u
            replace u = cond(_n == _N, -2, -1) if inlist(_n, 1, _N)
            sort u
            generate byte k = cond(_n <= 2, 0, 1 + mod(_n, 4))
            local row 0
            foreach o in 2 3 5 {
                local ++row
                forvalues f = 1/4 {
                    nnsreg outcome_index cluster_score if k != `f', ///
                        order(`o') method(`m') noplot
                    matrix B = e(b)
                    * the fitted line from equation (1), term by term
                    generate double p = B[1, colsof(B)] + B[1, 1] * cluster_score
                    forvalues j = 1/`=colsof(B) - 2' {
                        replace p = p + B[1, `j' + 1] * ///
                            max(0, cluster_score - real(word("`e(knotlist)'", `j')))
                    }
                    generate double e2 = (outcome_index - p)^2 if k == `f'
                    summarize e2
                    matrix S[`row', 1] = S[`row', 1] + r(sum) / (2 * (_N - 2))
                    drop p e2
                }
            }
            drop u k
        }
        local best = 1
        forvalues i = 1/3 {
            assert T[`i', 1] == real(word("2 3 5", `i'))
            assert reldif(T[`i', 3], sqrt(S[`i', 1])) < 1e-6
            nnsreg outcome_index cluster_score, order(`=T[`i', 1]') method(`m') noplot
            assert T[`i', 2] == rowsof(e(segments))
            if S[`i', 1] < S[`best', 1] local best = `i'
        }
        assert chosen == T[`best', 1] & chosen_segments == T[`best', 2]
    }

    * equal errors: the smaller order; the same seed, the same results
    use data/texas_education, clear
    nnsreg staar_pass spend_pupil, minobs(300) order(cv, repeats(1) seed(1)) noplot
    assert e(order) == 1 & rowsof(e(segments)) == 2
    nnsreg staar_pass spend_pupil, order(cv, repeats(1) seed(5) orders(3/5)) noplot
    matrix A = e(cv)
    set dots off
    nnsreg staar_pass spend_pupil, order(cv, repeats(1) seed(5) orders(3/5)) ///
        noplot vce(robust)
    set dots on
    assert mreldif(A, e(cv)) == 0

    * errors that differ only in the last digits: the smaller order
    generate byte three = 1 + (spend_pupil > 11) + (spend_pupil > 14)
    forvalues s = 1/10 {
        nnsreg staar_pass three, method(ols) order(cv, repeats(1) seed(`s')) noplot
        matrix A = e(cv)
        forvalues i = 1/`=e(order) - 1' {
            assert reldif(A[`i', 3], A[e(order), 3]) > 1e-10
        }
    }
    drop three

    * new variables come from the fit at the chosen order
    nnsreg staar_pass spend_pupil, order(cv, repeats(1) seed(5)) noplot ///
        generate(fit) basis(b_)
    predict double fit2
    assert reldif(fit, fit2) < 1e-10
    local k = rowsof(e(segments))
    confirm variable b_`k'
    capture confirm variable b_`=`k' + 1'
    assert _rc == 111
    drop fit fit2 b_*

    * observations without a cluster are left out of the cross-validation too
    generate c = mod(_n, 50) if _n > 30
    nnsreg staar_pass spend_pupil, order(cv, repeats(1) seed(5)) vce(cluster c) noplot
    matrix A = e(cv)
    nnsreg staar_pass spend_pupil if c < ., order(cv, repeats(1) seed(5)) noplot
    assert mreldif(A, e(cv)) == 0
    drop c

    * errors leave the data and earlier results alone
    regress staar_pass spend_pupil
    scalar ll = e(ll)
    describe, short
    local vars = r(k)
    foreach o in "cv, folds(1)" "cv, repeats(0)" "cv, orders(0)" ///
        "cv, nosuch(3)" "cv, noise(mean)" "cv 3" "cvx" "0" "-1" "4 5" "4.5" ///
        "." "4, seed(1)" "" " " {
        capture nnsreg staar_pass spend_pupil, order(`o') noplot
        assert inlist(_rc, 101, 125, 198)
        assert "`e(cmd)'" == "regress" & e(ll) == ll
    }
    generate b_1 = 1
    capture nnsreg staar_pass spend_pupil, order(cv) basis(b_) noplot
    assert _rc == 110
    drop b_1
    capture nnsreg staar_pass spend_pupil in 1/19, order(cv) noplot
    assert _rc == 2001
    * a fit inside the cross-validation that fails
    capture nnsreg staar_pass spend_pupil in 1/20, noplot ///
        order(cv, orders(7) repeats(1) seed(1)) minobs(2) partition(xy)
    assert inlist(_rc, 0, 198)
    if _rc == 0 regress staar_pass spend_pupil
    * a regressor that nnsreg cannot use stops the command before any random
    * number is drawn, also with seed()
    generate byte two = mod(_n, 2)
    local state = c(rngstate)
    capture nnsreg staar_pass two, order(cv, seed(4)) noplot
    assert _rc == 198 & c(rngstate) == "`state'"
    drop two
    generate c = _n if _n <= 19
    capture nnsreg staar_pass spend_pupil, order(cv) vce(cluster c) noplot
    assert _rc == 2001
    drop c
    describe, short
    assert r(k) == `vars' & "`e(cmd)'" == "regress" & e(ll) == ll

    * other ways to write a whole number
    foreach o in 5 +5 5.0 5e0 005 {
        nnsreg staar_pass spend_pupil, order(`o') noplot
        assert e(order) == 5
    }
    nnsreg staar_pass spend_pupil, graph_opts(legend(order())) noplot
    assert e(order) == 4

    * an if condition may use results in r()
    foreach o in 4 5 "cv, repeats(1) seed(1)" {
        summarize spend_pupil
        local mean = r(mean)
        nnsreg staar_pass spend_pupil if spend_pupil < r(mean), order(`o') noplot
        scalar n1 = e(N)
        count if spend_pupil < `mean'
        assert n1 == r(N)
    }

    * an exact straight line: all errors are zero, so the lowest order
    generate double line = 3 + .1 * spend_pupil
    nnsreg line spend_pupil, order(cv, repeats(1) seed(1)) noplot
    assert e(order) == 1
    drop line

    * a clash of names stops the command before the cross-validation
    generate b_2 = 1
    log using `"`lg'"', text replace name(chk)
    capture noisily nnsreg staar_pass spend_pupil, order(cv) basis(b_) noplot
    assert _rc == 110
    capture noisily nnsreg staar_pass spend_pupil, order(cv) basis(c_) ///
        generate(c_1) noplot
    assert _rc == 110
    log close chk
    drop b_2

    * replications would choose orders of their own
    foreach p in "bootstrap _b" "jackknife _b" "permute staar_pass e(r2)" {
        capture `p': nnsreg staar_pass spend_pupil, order(cv) noplot
        assert _rc == 198
    }
}

di as result _n "All nnsreg checks passed."
