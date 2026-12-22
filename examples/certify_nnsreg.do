*! version 1.0.0  22dec2026  Eric A. Booth, Sr Researcher, Texas 2036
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
if _rc == 0 adopath ++ "code"
which nnsreg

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
*   central point: x = (3 + 7.5)/2 = 5.25; y = mean of 3 5 9 7 8 = 6.4
quietly nnsreg y x, order(2) partition(xonly) noplot
checkpoints "(1, 2 \ 3, 4.6 \ 5.25, 6.4 \ 7.5, 9.25 \ 9, 12)"
assert e(N_groups) == 2
matrix S = e(segments)
assert reldif(S[1, 3], 1.3) < 1e-12 & reldif(S[4, 3], 2.75/1.5) < 1e-12
assert S[1, 5] == 2 & S[2, 5] == 3 & S[3, 5] == 2 & S[4, 5] == 2

* order(2) partition(xy): the center is (5, 6.667).
*   lower left x = 1..4: (2.5, 3.5)    upper left x = 5: (5, 9)
*   upper right x = 6..9: (7.5, 9.25)  the lower right quadrant is empty
*   three regression points, so the middle one is the central point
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
* to (1.5, 5.5).  Central point: x = 2.5, y = mean of 2 1 10 9 11 12 = 7.5.
* Boundary values: means of y at x = 1 and at x = 4.
quietly nnsreg y x, order(2) noplot
checkpoints "(1, 5.5 \ 1.5, 5.5 \ 2.5, 7.5 \ 3.5, 11.5 \ 4, 11.5)"

* the answer does not depend on the sort seed or on the sort order
matrix b0 = e(b)
forvalues r = 1/20 {
    quietly nnsreg y x, order(2) noplot
    assert mreldif(e(b), b0) == 0
}

* unequal group sizes: a yes/no outcome at six values of x, share of ones known
clear
set obs 600
gen x = 1 + mod(_n, 6)
bysort x: gen byte y = _n <= 10 * x
quietly nnsreg y x, order(5) noplot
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
    assert wordcount("`e(knots)'") == `want' + (`want' > 1)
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
assert reldif(P[5, 1], 13) < 1e-12 & reldif(P[5, 2], 171) < 1e-12
assert reldif(P[6, 1], 18) < 1e-12 & reldif(P[6, 2], 326) < 1e-12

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

* ---------------------------------------------------------------------------
* 6. Clusters, replay, prefix commands, errors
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
nnsreg

* a call that stops with an error leaves earlier results alone
quietly nnsreg y x, order(2) noplot
matrix b0 = e(b)
gen byte one = 1
capture nnsreg y x, method(ols) vce(cluster one) noplot
assert _rc == 2001 & e(cmd) == "nnsreg" & mreldif(e(b), b0) == 0
* four observations and five fit points: the spline has more terms than data
preserve
quietly keep in 1/4
quietly replace x = _n
capture nnsreg y x, order(2) partition(xonly) minobs(2) noplot
assert _rc == 198 & e(cmd) == "nnsreg" & mreldif(e(b), b0) == 0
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
capture nnsreg y x, vce(robust) noplot
assert _rc == 198
capture nnsreg y x if x > 100, noplot
assert _rc == 2000
capture estat summarize
assert _rc == 321

* decimal comma
quietly nnsreg y x, method(ols) noplot
matrix b0 = e(b)
set dp comma
quietly nnsreg y x, method(ols) noplot
assert mreldif(e(b), b0) == 0
set dp period

di as result _n "All nnsreg checks passed."
