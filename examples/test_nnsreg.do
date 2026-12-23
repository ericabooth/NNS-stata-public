*! version 3.0.0  23dec2026
*! Tests, worked examples, and a small simulation study for nnsreg.
*!
*!   1. Tests of stored results, predict, the estimation sample, and errors
*!   2. The three simulated examples: fitted curves, slopes, and other orders
*!   3. Simulation study: 100 new samples from each of the three designs
*!
*! Run it from the top folder of the repository.  Every table and graph goes
*! to examples/output/.  Checks that can be worked by hand are in
*! certify_nnsreg.do.
clear all
set more off
// Stata Journal graph scheme, or its older version if Stata does not have it
capture set scheme stsj
if _rc set scheme sj

// Use the copy of the command in this repository, ahead of any installed copy.
// The absolute path keeps working if a later line changes the folder.
adopath ++ "`c(pwd)'/code"
capture mkdir "examples/output"
local out "examples/output"
which nnsreg
which nnsreg_p

// Number of samples per design in section 3
local MCREPS = 100

// Writes the three example datasets and defines nns_simdata.
do "examples/simulated_data.do"

// ---------------------------------------------------------------------------
// Helper programs
// ---------------------------------------------------------------------------

// RMSE of a fitted variable from the outcome and from the true curve, and R2
capture program drop calc_metrics
program define calc_metrics, rclass
    args fit y true
    tempvar e2 d2
    quietly generate double `e2' = (`y' - `fit')^2
    quietly generate double `d2' = (`true' - `fit')^2
    quietly summarize `e2', meanonly
    return scalar rmse_obs = sqrt(r(mean))
    local rss = r(sum)
    quietly summarize `d2', meanonly
    return scalar rmse_true = sqrt(r(mean))
    quietly summarize `y'
    return scalar r2 = 1 - `rss' / (r(Var) * (r(N) - 1))
end

// Fitted values of one method.  The percentile spline has 8 knots, as many as
// nnsreg places at its default order.
capture program drop fit_one
program define fit_one
    args method new y x
    if "`method'" == "linear" {
        quietly regress `y' `x'
        quietly predict double `new', xb
    }
    else if inlist("`method'", "kernel", "series") {
        quietly npregress `method' `y' `x'
        quietly predict double `new', mean
    }
    else if "`method'" == "pctile" {
        quietly mkspline _s 9 = `x', pctile
        quietly regress `y' _s*
        quietly predict double `new', xb
        drop _s*
    }
    else {
        // connect3, connect4, connect5, ols3, ols4, ols5
        local m = substr("`method'", 1, strlen("`method'") - 1)
        local o = substr("`method'", -1, 1)
        quietly nnsreg `y' `x', method(`m') order(`o') noplot
        quietly predict double `new'
    }
end

local lab_linear   "Linear regression"
local lab_kernel   "npregress kernel"
local lab_series   "npregress series"
local lab_pctile   "Linear spline, 8 percentile knots"
local lab_connect3 "nnsreg, order(3)"
local lab_connect4 "nnsreg"
local lab_ols3     "nnsreg, method(ols) order(3)"
local lab_ols4     "nnsreg, method(ols)"
local methods linear kernel series pctile connect4 ols4 connect3 ols3

local y_education staar_pass
local x_education spend_pupil
local t_education true_staar
local d_education texas_education
local n_education "Education: smooth S-curve"
local y_water water_loss
local x_water pipe_age
local t_water true_loss
local d_water texas_water
local n_water "Water: flat, then rising"
local y_clustered outcome_index
local x_clustered cluster_score
local t_clustered true_index
local d_clustered clustered_peak_dip
local n_clustered "Clustered: peak and dip"

// ---------------------------------------------------------------------------
// 1. Tests
// ---------------------------------------------------------------------------
di _n "=== Section 1: tests ==="
use "examples/texas_education.dta", clear

quietly nnsreg staar_pass spend_pupil, noplot generate(chk_fit)
assert e(cmd) == "nnsreg"
assert e(N) == 250
assert e(order) == 4
assert "`e(method)'" == "connect"
assert "`e(model)'" == "connect"
assert "`e(vce)'" == "ols"
assert "`e(partition)'" == "xonly"
assert "`e(indepvar)'" == "spend_pupil"
assert "`e(knotlist)'" != ""
assert strpos("`e(cmdline)'", "nnsreg ") == 1
assert "`e(marginsnotok)'" == "_ALL"
matrix chk_beta = e(beta)
quietly summarize staar_pass
local ysd = r(sd)
quietly summarize spend_pupil
assert abs(chk_beta[1,1] - e(b)[1,1] * r(sd) / `ysd') < 1e-10
capture estat summarize
assert _rc == 321
capture margins, at(spend_pupil = (5 10 15))
assert _rc == 322

// predict gives the same values as generate(), and residuals add up
quietly predict double chk_p
assert abs(chk_p - chk_fit) < 1e-8
quietly predict double chk_r, residuals
assert abs(staar_pass - chk_p - chk_r) < 1e-8
quietly generate double chk_r2 = chk_r^2
quietly summarize chk_r2, meanonly
assert reldif(e(rss), r(sum)) < 1e-8
assert missing(e(F)) & missing(e(ll)) & missing(e(ll_0))

// if restricts the estimation sample; abbreviated options work
quietly nnsreg staar_pass spend_pupil if spend_pupil < 15, order(2) noplot
quietly count if spend_pupil < 15
assert e(N) == r(N)
quietly nnsreg staar_pass spend_pupil, ord(2) meth(ols) part(xonly) ///
    noi(median) nop gen(chk_abbrev)
assert e(order) == 2 & "`e(method)'" == "ols" & "`e(noise)'" == "median"

// invalid options stop with error 198
foreach bad in "method(bogus)" "noise(bogus)" "partition(bogus)" "order(0)" ///
    "method(ols) vce(hc2)" "method(ols) vce(bootstrap)" ///
    "method(ols) vce(jackknife)" "partition(xy) vce(robust)" {
    capture nnsreg staar_pass spend_pupil, `bad' noplot
    assert _rc == 198
}
foreach v in robust hc3 {
    quietly nnsreg staar_pass spend_pupil, vce(`v') noplot
    assert "`e(vce)'" == "`v'"
}

// observations without a cluster identifier are left out of everything
generate long chk_cluster = ceil(_n / 10)
quietly replace chk_cluster = . in 1/10
quietly nnsreg staar_pass spend_pupil, vce(cluster chk_cluster) noplot ///
    generate(chk_cluster_fit)
assert e(N) == 240 & e(N_clust) == 24
quietly count if e(sample)
assert r(N) == 240
quietly count if !missing(chk_cluster_fit)
assert r(N) == 240
matrix chk_segments = e(segments)
mata: st_numscalar("chk_n", sum(st_matrix("chk_segments")[., 5]))
assert chk_n == 240

// a deeper partition gives more knots
quietly nnsreg staar_pass spend_pupil, order(1) noplot
local k1 : word count `e(knotlist)'
quietly nnsreg staar_pass spend_pupil, order(2) noplot
local k2 : word count `e(knotlist)'
assert `k2' > `k1'
di "Section 1 tests passed."

// ---------------------------------------------------------------------------
// 2. The three simulated examples
//    One sample per design.  The true curve is known, so the RMSE from the
//    true curve shows how well each method recovers it.
// ---------------------------------------------------------------------------
di _n "=== Section 2: simulated examples ==="
tempname single
postfile `single' str12 design str36 method double(r2 rmse_obs rmse_true) ///
    using "`out'/single_sample.dta", replace

foreach d in education water clustered {
    local y `y_`d''
    local x `x_`d''
    local t `t_`d''
    use "examples/`d_`d''.dta", clear
    di _n "--- `n_`d'' ---"
    nnsreg `y' `x', slopes noplot

    foreach m of local methods {
        fit_one `m' f_`m' `y' `x'
        calc_metrics f_`m' `y' `t'
        local r_`m' : di %5.2f r(rmse_true)
        post `single' ("`d'") ("`lab_`m''") (r(r2)) (r(rmse_obs)) (r(rmse_true))
    }
    fit_one connect5 f_connect5 `y' `x'

    // fitted curves, one method per panel
    local panels
    foreach m in linear kernel connect4 ols4 {
        twoway (scatter `y' `x', msymbol(Oh) msize(tiny) mcolor(gs11)) ///
            (line f_`m' `x', sort lcolor(gs9) lpattern(solid) lwidth(vthick)) ///
            (line `t' `x', sort lcolor(black) lpattern(solid) lwidth(medthin)), ///
            title("`lab_`m''", size(medsmall)) ///
            subtitle("RMSE from the true curve: `=strtrim("`r_`m''")'", size(small)) ///
            ytitle("") xtitle("") legend(off) name(g_`m', replace) nodraw
        local panels `panels' g_`m'
    }
    graph combine `panels', cols(2) imargin(small) ///
        l1title("`: variable label `y''", size(small)) ///
        b1title("`: variable label `x''", size(small)) ///
        note("Dots: simulated observations.  Thin black line: true curve.  Thick gray line: fitted values.", ///
            size(vsmall)) xsize(7.5) ysize(6) name(fits_`d', replace)
    graph export "`out'/`d'_fits.pdf", replace
    graph export "`out'/`d'_fits.png", replace width(2000)

    // slope of every segment
    quietly nnsreg `y' `x', slopeplot
    graph export "`out'/`d'_slopes.pdf", replace
    graph export "`out'/`d'_slopes.png", replace width(2000)

    // other orders, one per panel
    local panels
    forvalues o = 3/5 {
        twoway (scatter `y' `x', msymbol(Oh) msize(tiny) mcolor(gs11)) ///
            (line f_connect`o' `x', sort lcolor(gs9) lpattern(solid) lwidth(vthick)) ///
            (line `t' `x', sort lcolor(black) lpattern(solid) lwidth(medthin)), ///
            title("order(`o')", size(medium)) ytitle("") xtitle("") ///
            legend(off) name(o_`o', replace) nodraw
        local panels `panels' o_`o'
    }
    graph combine `panels', cols(3) imargin(small) ///
        l1title("`: variable label `y''", size(small)) ///
        b1title("`: variable label `x''", size(small)) ///
        note("Thin black line: true curve.  Thick gray line: nnsreg, default method.", ///
            size(vsmall)) xsize(9) ysize(3.6) name(orders_`d', replace)
    graph export "`out'/`d'_orders.pdf", replace
    graph export "`out'/`d'_orders.png", replace width(2000)

    // the slope of the last segment is the sum of the first slope and every
    // change in slope, so lincom gives the last row of the table
    quietly nnsreg `y' `x', noplot
    matrix S = e(segments)
    local terms `x'
    foreach name in `: colnames e(b)' {
        if substr("`name'", 1, 4) == "knot" local terms `terms' + `name'
    }
    lincom `terms'
    assert reldif(r(estimate), S[rowsof(S), 3]) < 1e-7
    assert reldif(r(se), S[rowsof(S), 4]) < 1e-7
}
postclose `single'

// The slope of the water curve changes at a pipe age of 35.  Knots are group
// means, so they do not mark that point.
use "examples/texas_water.dta", clear
quietly nnsreg water_loss pipe_age, knotlines ///
    graph_opts(xline(35, lcolor(black) lwidth(medthick)) ///
    note("Dashed lines: knots.  Solid line: the age at which the true slope changes."))
graph export "`out'/water_knots.pdf", replace
graph export "`out'/water_knots.png", replace width(2000)

use "`out'/single_sample.dta", clear
format r2 rmse_obs rmse_true %6.3f
list, sepby(design) noobs
export delimited using "`out'/single_sample.csv", replace

// ---------------------------------------------------------------------------
// 3. Simulation study
//    One sample can favor any method by chance.  Each design is drawn again
//    `MCREPS' times, with new values of the regressor and new errors.  The
//    seed is 10000 + 3*(sample - 1) + number of the design.
// ---------------------------------------------------------------------------
di _n "=== Section 3: simulation study, `MCREPS' samples per design ==="
tempname mc
postfile `mc' str12 design int sample str10 mcode byte morder ///
    double(rmse_obs rmse_true) using "`out'/simulation.dta", replace
local failures 0
forvalues r = 1/`MCREPS' {
    local i 0
    foreach d in education water clustered {
        local ++i
        nns_simdata, design(`d') seed(`=10000 + 3*(`r' - 1) + `i'')
        local j 0
        foreach m of local methods {
            local ++j
            capture fit_one `m' f_`m' `y_`d'' `x_`d''
            if _rc {
                local ++failures
                post `mc' ("`d'") (`r') ("`m'") (`j') (.) (.)
                continue
            }
            calc_metrics f_`m' `y_`d'' `t_`d''
            post `mc' ("`d'") (`r') ("`m'") (`j') (r(rmse_obs)) (r(rmse_true))
        }
    }
    if mod(`r', 10) == 0 di as text "  sample `r' of `MCREPS'"
}
postclose `mc'
di "Fits that stopped with an error: `failures'"
assert `failures' == 0

use "`out'/simulation.dta", clear
generate str36 method = ""
foreach m of local methods {
    quietly replace method = "`lab_`m''" if mcode == "`m'"
}
preserve
collapse (mean) mean_rmse_true = rmse_true (sd) sd_rmse_true = rmse_true ///
    (mean) mean_rmse_obs = rmse_obs (count) samples = rmse_true, ///
    by(design morder method)
sort design morder
format mean_rmse_true sd_rmse_true mean_rmse_obs %6.3f
list design method mean_rmse_true sd_rmse_true samples, sepby(design) noobs
export delimited design method mean_rmse_true sd_rmse_true mean_rmse_obs ///
    samples using "`out'/simulation.csv", replace
restore

// Linear regression is left out of the graph: its RMSE is several times larger.
drop if mcode == "linear"
generate byte which = morder - 1
label define which 1 "kernel" 2 "series" 3 "percentile spline" 4 "nnsreg" ///
    5 "nnsreg, ols" 6 "nnsreg, order(3)" 7 "nnsreg, ols order(3)"
label values which which
generate byte dnum = cond(design == "education", 1, cond(design == "water", 2, 3))
label define dnum 1 "`n_education'" 2 "`n_water'" 3 "`n_clustered'"
label values dnum dnum
graph hbox rmse_true, over(which, label(labsize(small))) ///
    by(dnum, xrescale cols(3) note("")) ///
    ytitle("RMSE from the true curve", size(small)) ///
    xsize(9) ysize(4) name(simulation, replace)
graph export "`out'/simulation.pdf", replace
graph export "`out'/simulation.png", replace width(2400)

di _n "All tests, examples, and simulations completed."
