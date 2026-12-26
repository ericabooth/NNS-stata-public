*! version 2.2.0  25dec2026
*! Real-data illustration: the motorcycle crash-helmet data.
*!
*! The data are 133 accelerometer readings against time after impact, first
*! used by Silverman (1985, JRSS-B 47: 1-52), reprinted in Fan and Gijbels
*! (1996), and shipped by Stata Press (webuse motorcycle).  Many readings share
*! a time (94 distinct values), the mean is flat for about the first 13
*! milliseconds and then falls and rebounds sharply, and the spread differs a
*! lot along the curve.
*!
*!   1. Fits in the full sample, with the slope of every segment.  The spread of
*!      the readings changes with time, and the segments have few readings, so
*!      the standard errors are those of vce(hc3).
*!   2. Repeated five-fold cross-validation, with folds of readings and with
*!      folds of times.  Knots are always chosen in the training folds.
*!
*! nnsreg is shown at its default order and at the order that five-fold
*! cross-validation chooses (choose_order), and the two splines with a fixed
*! number of knots and with the number chosen by the same rule.  In part 2, the
*! orders and the numbers of knots are chosen again inside every training
*! sample, with the same folds of readings for every method.  npregress chooses
*! its bandwidth or its number of knots itself.
*!
*! It takes about an hour and a half.  With SETSCV = 1 below, it takes about
*! seven minutes.
*!
*! Run it from the top folder of the repository; it needs an internet
*! connection.  Tables and graphs go to examples/output/, and the fitted values
*! that r_fidelity.R reads go to examples/moto_for_r.csv.
clear all
set more off
capture set scheme stsj
if _rc set scheme sj
// Use the copy of the command in this repository, ahead of any installed copy.
// The absolute path keeps working if a later line changes the folder.
adopath ++ "`c(pwd)'/code"
capture mkdir "examples/output"
local out "examples/output"
which nnsreg

local REPEATS 20
local SEED    90210
// sets of folds behind a choice: full sample, and each training sample
local SETS    100
global SETSCV 20

// Defines choose_knots.  choose_order comes with nnsreg.
do "examples/choose_knots.do"

// ---------------------------------------------------------------------------
// Fit one method to the observations with train == 1 and predict for all.
// The global macro INNER is the seed for the folds behind a choice.
// ---------------------------------------------------------------------------
capture program drop fit_train
program define fit_train
    args method new
    if substr("`method'", 1, 5) == "cubic" {
        // restricted cubic spline: cubic5, or cubiccv for the chosen number of
        // knots.  mkspline counts every observation when it places the outer
        // knots, so the others are dropped while it does.
        local k = substr("`method'", 6, .)
        if "`k'" == "cv" {
            choose_knots accel time if train, cubic repeats($SETSCV) seed($INNER)
            local k = r(knots)
        }
        preserve
        keep if train
        mkspline _s = time, cubic nknots(`k')
        matrix _k = r(knots)
        restore
        local knots
        forvalues j = 1/`k' {
            local knots `knots' `=_k[1, `j']'
        }
        mkspline _s = time, cubic knots(`knots')
        regress accel _s* if train
        predict double `new', xb
        drop _s*
    }
    else if substr("`method'", 1, 6) == "pctile" {
        // linear spline with knots at percentiles of the training data: pctile8,
        // or pctilecv for the chosen number of knots
        local k = substr("`method'", 7, .)
        if "`k'" == "cv" {
            choose_knots accel time if train, repeats($SETSCV) seed($INNER)
            local k = r(knots)
        }
        local percent
        forvalues j = 1/`k' {
            local percent `percent' `=100 * `j' / (`k' + 1)'
        }
        centile time if train, centile(`percent')
        local knots
        forvalues j = 1/`k' {
            local knots `knots' `=r(c_`j')'
        }
        local knots : list uniq knots
        local j 0
        foreach k of local knots {
            local ++j
            generate double _s`j' = max(0, time - `k')
        }
        regress accel time _s* if train
        predict double `new', xb
        drop _s*
    }
    else if "`method'" == "kernel" {
        // predictions at the held-out times come from margins
        generate double `new' = .
        npregress kernel accel time if train
        levelsof time if !train, local(times)
        margins, at(time = (`times')) predict(mean)
        matrix _p = r(b)
        local j 0
        foreach t of local times {
            local ++j
            replace `new' = _p[1, `j'] if !train & abs(time - `t') < .001
        }
    }
    else if "`method'" == "series" {
        npregress series accel time if train
        predict double `new', mean tolerance(100)
    }
    else {
        // connect3 to connect5, ols3 to ols5, connectcv, olscv
        local m = cond(substr("`method'", 1, 3) == "ols", "ols", "connect")
        local o = substr("`method'", strlen("`m'") + 1, .)
        if "`o'" == "cv" {
            choose_order accel time if train, method(`m') repeats($SETSCV) ///
                seed($INNER)
            local o = r(order)
        }
        nnsreg accel time if train, method(`m') order(`o') noplot
        predict double `new'
    }
end

local methods cubic5 cubiccv pctile8 pctilecv kernel series ///
    connect4 connectcv ols4 olscv connect3 connect5 ols3 ols5
local lab_cubic5   "Restricted cubic spline, 5 knots"
local lab_cubiccv  "Restricted cubic spline, chosen number of knots"
local lab_pctile8  "Linear spline, 8 percentile knots"
local lab_pctilecv "Linear spline, chosen number of knots"
local lab_kernel   "npregress kernel"
local lab_series   "npregress series"
local lab_connect4  "nnsreg"
local lab_connectcv "nnsreg, chosen order"
local lab_ols4      "nnsreg, method(ols)"
local lab_olscv     "nnsreg, method(ols), chosen order"
foreach o in 3 5 {
    local lab_connect`o' "nnsreg, order(`o')"
    local lab_ols`o'     "nnsreg, method(ols) order(`o')"
}

// ---------------------------------------------------------------------------
// 1. Fits in the full sample
// ---------------------------------------------------------------------------
webuse motorcycle, clear
quietly levelsof time
di as text "Readings: " _N ", distinct times: " r(r)

nnsreg accel time, vce(hc3) noplot
nnsreg, slopeplot graph_opts(name(slopes, replace) ///
    ytitle("Slope (g per millisecond)") xtitle("Time after impact (milliseconds)"))
graph export "`out'/motorcycle_slopes.pdf", replace
graph export "`out'/motorcycle_slopes.png", replace width(2000)

// the order that cross-validation chooses, and the slopes at that order
foreach m in connect ols {
    di _n as text "method(`m')" _c
    choose_order accel time, method(`m') repeats(`SETS') seed(1)
    local o_`m'cv = r(order)
}
nnsreg accel time, order(`o_connectcv') vce(hc3) noplot
nnsreg, slopeplot graph_opts(name(slopes_chosen, replace) ///
    ytitle("Slope (g per millisecond)") xtitle("Time after impact (milliseconds)"))
graph export "`out'/motorcycle_slopes_chosen.pdf", replace
graph export "`out'/motorcycle_slopes_chosen.png", replace width(2000)

quietly {
    npregress kernel accel time
    predict double f_kernel, mean
    npregress series accel time
    predict double f_series, mean
    foreach m in connect ols {
        nnsreg accel time, method(`m') noplot
        predict double f_`m'4
        nnsreg accel time, method(`m') order(`o_`m'cv') noplot
        predict double f_`m'cv
    }
}
local panels
foreach m in kernel connect4 connectcv series ols4 olscv {
    local title "`lab_`m''"
    if "`m'" == "connectcv" local title "nnsreg, order(`o_`m'')"
    if "`m'" == "olscv"     local title "nnsreg, method(ols) order(`o_`m'')"
    twoway (scatter accel time, msymbol(Oh) msize(small) mcolor(gs10)) ///
        (line f_`m' time, sort lcolor(black) lpattern(solid) lwidth(medthick)), ///
        title("`title'", size(medsmall)) ytitle("") xtitle("") legend(off) ///
        name(g_`m', replace) nodraw
    local panels `panels' g_`m'
}
graph combine `panels', cols(3) imargin(small) iscale(*1.15) ///
    l1title("Acceleration (g)", size(small)) ///
    b1title("Time after impact (milliseconds)", size(small)) ///
    note("nnsreg is at its default, order(4), in the middle and at the order chosen by cross-validation on the right.", ///
        size(small)) xsize(9) ysize(5.6) name(fits, replace)
graph export "`out'/motorcycle_fits.pdf", replace
graph export "`out'/motorcycle_fits.png", replace width(2000)

// fitted values for r_fidelity.R
preserve
rename (f_connect4 f_ols4) (connect_fit ols_fit)
export delimited time accel connect_fit ols_fit using "examples/moto_for_r.csv", replace
restore

// ---------------------------------------------------------------------------
// 2. Cross-validation
//    Readings at the smallest and largest time always stay in the training
//    data, so no method has to predict outside its range.  With folds of
//    readings, a held-out reading can share its time with a training reading.
//    With folds of times, it cannot.
// ---------------------------------------------------------------------------
di _n "=== Five-fold cross-validation, `REPEATS' repeats ==="
webuse motorcycle, clear
quietly summarize time, meanonly
generate byte ends = time == r(min) | time == r(max)
tempname cv
postfile `cv' str8 folds int repeat byte morder str48 method ///
    double rmse int(predicted heldout) using "`out'/motorcycle_cv.dta", replace
foreach kind in reading time {
    forvalues r = 1/`REPEATS' {
        set seed `=`SEED' + `r''
        quietly {
            capture drop u fold
            generate double u = runiform()
            if "`kind'" == "time" bysort time (u): replace u = u[1]
            egen fold = group(u) if !ends
            summarize fold, meanonly
            replace fold = 1 + mod(fold, 5) if !ends
            replace fold = 0 if ends
            foreach m of local methods {
                capture drop p_`m'
                generate double p_`m' = .
            }
            forvalues k = 1/5 {
                capture drop train
                generate byte train = fold != `k'
                global INNER = 700000 + 1000 * ("`kind'" == "time") + 10 * `r' + `k'
                foreach m of local methods {
                    capture drop _new
                    capture fit_train `m' _new
                    if _rc == 0 replace p_`m' = _new if !train
                    capture drop _s*
                }
            }
        }
        local j 0
        foreach m of local methods {
            local ++j
            tempvar e2
            quietly generate double `e2' = (accel - p_`m')^2 if !ends
            quietly summarize `e2', meanonly
            local mse = r(mean)
            local n = r(N)
            quietly count if !ends
            post `cv' ("`kind'") (`r') (`j') ("`lab_`m''") (sqrt(`mse')) (`n') (r(N))
            drop `e2'
        }
    }
    di as text "  folds of `kind's: done"
}
postclose `cv'

use "`out'/motorcycle_cv.dta", clear
generate share = predicted / heldout
collapse (mean) mean_rmse = rmse share_predicted = share (sd) sd_rmse = rmse ///
    (count) repeats = rmse, by(folds morder method)
label variable mean_rmse "Held-out RMSE, mean over repeats"
label variable sd_rmse "Held-out RMSE, SD over repeats"
label variable share_predicted "Share of held-out readings with a prediction"
format mean_rmse sd_rmse %5.1f
format share_predicted %5.3f
list folds method mean_rmse sd_rmse share_predicted repeats, sepby(folds) noobs
export delimited folds method mean_rmse sd_rmse share_predicted repeats using ///
    "`out'/motorcycle_cv.csv", replace

di _n "Motorcycle example completed."
