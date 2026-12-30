*! version 3.3.0  26dec2026
*! Tests, worked examples, and a small simulation study for nnsreg.
*!
*!   1. Tests of stored results, predict, the estimation sample, and errors
*!   2. The three simulated examples: fitted curves, slopes, and other orders
*!   3. Simulation study: 100 new samples from each of the three designs
*!
*! Every comparison shows nnsreg at its default order and at the order that
*! five-fold cross-validation chooses, order(cv).  A linear spline with
*! knots at percentiles is shown with as many knots as nnsreg has at its
*! default order and with the number of knots chosen by the same rule and with
*! the same folds.  npregress chooses its bandwidth or its number of knots
*! itself, by leaving out one observation at a time.
*!
*! Sections 1 and 2 take about ten minutes and section 3 about two hours, nearly
*! all of it for choosing the orders.  With SETSMC = 1 below, section 3 takes
*! about a quarter of an hour.
*!
*! Run it from the top folder of the repository.  Every table and graph goes
*! to examples/output/.  Checks that can be worked by hand are in
*! certify_nnsreg.do.
clear all
set more off
set linesize 90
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

// Number of sets of folds behind the chosen order in section 2.  With one set,
// the choice can depend on the draw of the folds.
local SETS = 100
// Number of samples per design in section 3, and sets of folds per sample
local MCREPS = 100
local SETSMC = 20

// Writes the three example datasets and defines nns_simdata.
do "examples/simulated_data.do"
// Defines choose_knots.
do "examples/choose_knots.do"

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

// Fitted values of one method.  pctile8 is a spline with 8 knots, as many as
// nnsreg places at its default order.  For pctilecv, connectcv, and olscv, the
// number of knots or the order is chosen by cross-validation with the given
// number of sets of folds.
capture program drop fit_one
program define fit_one, rclass
    args method new y x sets seed
    if inlist("`method'", "kernel", "series") {
        quietly npregress `method' `y' `x'
        quietly predict double `new', mean
    }
    else if substr("`method'", 1, 6) == "pctile" {
        // pctile followed by the number of knots, or pctilecv
        local k = substr("`method'", 7, .)
        if "`k'" == "cv" {
            quietly choose_knots `y' `x', repeats(`sets') seed(`seed')
            local k = r(knots)
        }
        quietly mkspline _s `=`k' + 1' = `x', pctile
        quietly regress `y' _s*
        quietly predict double `new', xb
        drop _s*
        return scalar knots = `k'
    }
    else {
        // connect3 to connect6, ols3 to ols6, connectcv, olscv
        local m = cond(substr("`method'", 1, 3) == "ols", "ols", "connect")
        local o = substr("`method'", strlen("`m'") + 1, .)
        if "`o'" == "cv" local o cv, repeats(`sets') seed(`seed')
        quietly nnsreg `y' `x', method(`m') order(`o') noplot
        return scalar order = e(order)
        quietly predict double `new'
    }
end

local lab_kernel   "npregress kernel"
local lab_series   "npregress series"
local lab_pctile8  "Linear spline, 8 percentile knots"
local lab_pctilecv "Linear spline, chosen number of knots"
local lab_connect4  "nnsreg"
local lab_connectcv "nnsreg, chosen order"
local lab_ols4      "nnsreg, method(ols)"
local lab_olscv     "nnsreg, method(ols), chosen order"
foreach o in 3 5 6 {
    local lab_connect`o' "nnsreg, order(`o')"
    local lab_ols`o'     "nnsreg, method(ols) order(`o')"
}
local methods kernel series pctile8 pctilecv connect4 connectcv ols4 olscv ///
    connect3 connect5 connect6 ols3 ols5 ols6

local y_education staar_pass
local x_education spend_pupil
local t_education true_staar
local d_education texas_education
local n_education "Education: smooth S-curve"
local s_education "Slope (percentage points per thousand dollars)"
local y_water water_loss
local x_water pipe_age
local t_water true_loss
local d_water texas_water
local n_water "Water: flat, then rising"
local s_water "Slope (percentage points per year of age)"
local y_clustered outcome_index
local x_clustered cluster_score
local t_clustered true_index
local d_clustered clustered_peak_dip
local n_clustered "Clustered: peak and dip"
local s_clustered "Slope (index points per point of the score)"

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

// Draws the slopes of the fit in memory with their intervals, over the slope
// of the true curve.
capture program drop slope_panel
program define slope_panel
    args design name
    if "`design'" == "education" local f ///
        36 * exp(-.8 * (x - 11)) / (1 + exp(-.8 * (x - 11)))^2
    if "`design'" == "water" local f (x > 35) * (.4 + .02 * (x - 35))
    local axis
    if "`design'" == "water" local axis xlabel(0(10)80) xmtick(0(5)80)
    if "`design'" == "clustered" local f .18 ///
        - 20 / 35 * (x - 24) * exp(-((x - 24)^2) / 35) ///
        + 32 / 18 * (x - 35) * exp(-((x - 35)^2) / 18) ///
        - 16 / 50 * (x - 58) * exp(-((x - 58)^2) / 50)
    tempname S
    matrix `S' = e(segments)
    local order = e(order)
    local t = invttail(e(df_r), .025)
    preserve
    drop _all
    quietly svmat double `S', names(s)
    quietly generate mid = (s1 + s2) / 2
    quietly generate low = s3 - `t' * s4
    quietly generate high = s3 + `t' * s4
    local from = s1[1]
    local to = s2[_N]
    twoway (function y = `f', range(`from' `to') n(600) ///
            lcolor(black) lpattern(solid) lwidth(medthin)) ///
        (pcspike s3 s1 s3 s2, lcolor(gs7) lpattern(solid) lwidth(vthick)) ///
        (rcap low high mid, lcolor(gs7) lpattern(solid) lwidth(medthin)), ///
        title("nnsreg, order(`order')", size(medium)) ///
        ytitle("") xtitle("") `axis' legend(off) name(`name', replace) nodraw
    restore
end

// ---------------------------------------------------------------------------
// 2. The three simulated examples
//    One sample per design.  The true curve is known, so the RMSE from the
//    true curve shows how well each method recovers it.  The graphs call it the
//    distance from the true curve.
// ---------------------------------------------------------------------------
di _n "=== Section 2: simulated examples ==="
tempname single
postfile `single' str12 design str40 method byte(order knots) ///
    double(r2 rmse_obs rmse_true) using "`out'/single_sample.dta", replace

foreach d in education water clustered {
    local y `y_`d''
    local x `x_`d''
    local t `t_`d''
    use "examples/`d_`d''.dta", clear
    di _n "--- `n_`d'' ---"
    nnsreg `y' `x', noplot

    // the order that cross-validation chooses for each method
    foreach m in connect ols {
        di _n as text "method(`m')" _c
        nnsreg `y' `x', method(`m') order(cv, repeats(`SETS') seed(1)) ///
            noplot noheader notable
        local chosen_`m' = e(order)
    }
    di _n as text "Linear spline with knots at percentiles" _c
    choose_knots `y' `x', repeats(`SETS') seed(1)
    local chosen_knots = r(knots)

    foreach m of local methods {
        local fit `m'
        if "`m'" == "connectcv" local fit connect`chosen_connect'
        if "`m'" == "olscv"     local fit ols`chosen_ols'
        if "`m'" == "pctilecv"  local fit pctile`chosen_knots'
        fit_one `fit' f_`m' `y' `x'
        local o_`m' = r(order)
        local k = r(knots)
        calc_metrics f_`m' `y' `t'
        local r_`m' : di %5.2f r(rmse_true)
        post `single' ("`d'") ("`lab_`m''") (`o_`m'') (`k') (r(r2)) ///
            (r(rmse_obs)) (r(rmse_true))
    }

    // fitted curves, one method per panel
    local panels
    foreach m in kernel connect4 connectcv series ols4 olscv {
        local title "`lab_`m''"
        if "`m'" == "connectcv" local title "nnsreg, order(`o_`m'')"
        if "`m'" == "olscv"     local title "nnsreg, method(ols) order(`o_`m'')"
        twoway (scatter `y' `x', msymbol(Oh) msize(tiny) mcolor(gs11)) ///
            (line f_`m' `x', sort lcolor(gs9) lpattern(solid) lwidth(vthick)) ///
            (line `t' `x', sort lcolor(black) lpattern(solid) lwidth(medthin)), ///
            title("`title'", size(medsmall)) ///
            subtitle("Distance from the true curve: `=strtrim("`r_`m''")'", size(small)) ///
            ytitle("") xtitle("") legend(off) name(g_`m', replace) nodraw
        local panels `panels' g_`m'
    }
    graph combine `panels', cols(3) imargin(small) iscale(*1.15) ///
        l1title("`: variable label `y''", size(small)) ///
        b1title("`: variable label `x''", size(small)) ///
        note("Dots: simulated observations.  Thin black line: true curve.  Thick gray line: fitted values." ///
            "nnsreg is at its default, order(4), in the middle and at the order chosen by cross-validation on the right.", ///
            size(small)) xsize(9) ysize(5.6) name(fits_`d', replace)
    graph export "`out'/`d'_fits.pdf", replace
    graph export "`out'/`d'_fits.png", replace width(2000)

    // slope of every segment at the default and at the chosen order, with the
    // slope of the true curve
    local panels
    foreach o of numlist 4 `chosen_connect' {
        if `o' == 4 & "`panels'" != "" continue, break
        quietly nnsreg `y' `x', order(`o') noplot
        slope_panel `d' s_`o'
        local panels `panels' s_`o'
    }
    local one = "`panels'" == "s_4"
    local which "Left: the default, order(4).  Right: the order chosen by cross-validation."
    if `one' local which "Cross-validation chooses the default, order(4)."
    graph combine `panels', cols(2) imargin(small) ycommon ///
        iscale(`=cond(`one', "*.8", "*1.3")') ///
        l1title("`s_`d''", size(small)) ///
        b1title("`: variable label `x''", size(small)) ///
        note("Thick bars: slope of each segment, with 95% confidence intervals.  Thin line: slope of the true curve." ///
            "`which'", size(`=cond(`one', "vsmall", "small")')) ///
        xsize(`=cond(`one', 5, 7.5)') ysize(4) name(slopes_`d', replace)
    graph export "`out'/`d'_slopes.pdf", replace
    graph export "`out'/`d'_slopes.png", replace width(2000)

    // orders 3 to 6, one per panel
    local panels
    foreach m in connect ols {
        forvalues o = 3/6 {
            twoway (scatter `y' `x', msymbol(Oh) msize(tiny) mcolor(gs11)) ///
                (line f_`m'`o' `x', sort lcolor(gs9) lpattern(solid) lwidth(vthick)) ///
                (line `t' `x', sort lcolor(black) lpattern(solid) lwidth(medthin)), ///
                title("`m', order(`o')", size(medium)) ///
                subtitle("`=strtrim("`r_`m'`o''")'", size(medsmall)) ///
                ytitle("") xtitle("") xlabel(#4) legend(off) ///
                name(o_`m'`o', replace) nodraw
            local panels `panels' o_`m'`o'
        }
    }
    graph combine `panels', cols(4) imargin(small) iscale(*1.25) ///
        l1title("`: variable label `y''", size(small)) ///
        b1title("`: variable label `x''", size(small)) ///
        note("Upper row: method(connect).  Lower row: method(ols).  Numbers: distance from the true curve." ///
            "Thin black line: true curve.  Thick gray line: fitted values.", ///
            size(small)) xsize(9) ysize(5.4) name(orders_`d', replace)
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
    xlabel(0(10)80) xmtick(0(5)80) ///
    note("Dashed lines: knots.  Solid vertical line: the age at which the true curve starts to rise."))
graph export "`out'/water_knots.pdf", replace
graph export "`out'/water_knots.png", replace width(2000)

use "`out'/single_sample.dta", clear
format r2 rmse_obs rmse_true %6.3f
generate int row = _n
by design (row), sort: list method order knots r2 rmse_obs rmse_true, ///
    noobs separator(0) abbreviate(9)
sort row
drop row
export delimited using "`out'/single_sample.csv", replace

// ---------------------------------------------------------------------------
// 3. Simulation study
//    One sample can favor any method by chance.  Each design is drawn again
//    `MCREPS' times, with new values of the regressor and new errors.  The
//    seed is 10000 + 3*(sample - 1) + number of the design, and the seed for
//    the folds is 500000 + sample.
// ---------------------------------------------------------------------------
di _n "=== Section 3: simulation study, `MCREPS' samples per design ==="
tempname mc
postfile `mc' str12 design int sample str10 mcode byte(morder order knots) ///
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
            capture fit_one `m' f_`m' `y_`d'' `x_`d'' `SETSMC' `=500000 + `r''
            if _rc {
                local ++failures
                post `mc' ("`d'") (`r') ("`m'") (`j') (.) (.) (.) (.)
                continue
            }
            local o = r(order)
            local k = r(knots)
            calc_metrics f_`m' `y_`d'' `t_`d''
            post `mc' ("`d'") (`r') ("`m'") (`j') (`o') (`k') (r(rmse_obs)) ///
                (r(rmse_true))
        }
    }
    if mod(`r', 10) == 0 di as text "  sample `r' of `MCREPS'"
}
postclose `mc'
di "Fits that stopped with an error: `failures'"
assert `failures' == 0

use "`out'/simulation.dta", clear
generate str40 method = ""
foreach m of local methods {
    quietly replace method = "`lab_`m''" if mcode == "`m'"
}
// orders and numbers of knots that cross-validation chose, in number of samples
di _n as text "Chosen order, nnsreg:"
tabulate order design if mcode == "connectcv"
di _n as text "Chosen order, nnsreg, method(ols):"
tabulate order design if mcode == "olscv"
di _n as text "Chosen number of percentile knots, linear spline:"
tabulate knots design if mcode == "pctilecv"
preserve
keep if inlist(mcode, "connectcv", "olscv", "pctilecv")
contract design method order knots, freq(samples)
export delimited using "`out'/simulation_chosen.csv", replace
restore

// In every sample, each method is compared with the kernel: the mean paired
// difference in RMSE with its simulation standard error, and the number of
// samples in which the method is closer to the true curve.
bysort design sample: egen double kernel = total(cond(mcode == "kernel", rmse_true, .))
generate double diff = rmse_true - kernel if mcode != "kernel"
generate byte closer = diff < 0 if mcode != "kernel"
preserve
collapse (mean) mean = rmse_true (sd) sd = rmse_true (mean) diff ///
    (semean) se_diff = diff (sum) closer (mean) mean_rmse_obs = rmse_obs ///
    (count) samples = rmse_true, by(design morder method)
quietly replace closer = . if method == "`lab_kernel'"
sort design morder
format mean sd diff se_diff %6.3f
di as text "diff, se_diff: mean difference from the kernel and its standard error"
di as text "closer: number of the `MCREPS' samples in which a method is closer than the kernel"
by design: list method mean sd diff se_diff closer, noobs separator(0)
rename (mean sd diff se_diff closer) (mean_rmse_true sd_rmse_true ///
    diff_from_kernel se_diff closer_than_kernel)
export delimited design method mean_rmse_true sd_rmse_true diff_from_kernel ///
    se_diff closer_than_kernel mean_rmse_obs samples ///
    using "`out'/simulation.csv", replace
restore

// The graph shows nnsreg at the default and at the chosen order.
keep if morder <= 8
generate byte which = morder
label define which 1 "kernel" 2 "series" 3 "spline, 8 knots" ///
    4 "spline, chosen knots" 5 "nnsreg" 6 "nnsreg, chosen order" ///
    7 "nnsreg, ols" 8 "nnsreg, ols, chosen order"
label values which which
local labels "label(labsize(medsmall))"
local width 62
foreach d in education water clustered {
    graph hbox rmse_true if design == "`d'", over(which, `labels') ///
        box(1, fcolor(gs13) lcolor(black)) medtype(line) ///
        medline(lcolor(black) lwidth(medthick)) ///
        marker(1, msymbol(Oh) msize(small) mcolor(black)) ///
        title("`=proper("`d'")'", size(medium)) ytitle("") ///
        ylabel(#4, labsize(medsmall)) fxsize(`width') ///
        name(sim_`d', replace) nodraw
    local labels "label(nolabels)"
    local width 38
}
graph combine sim_education sim_water sim_clustered, cols(3) ///
    b1title("Distance from the true curve", size(small)) ///
    xsize(8) ysize(4.2) name(simulation, replace)
graph export "`out'/simulation.pdf", replace
graph export "`out'/simulation.png", replace width(2400)

di _n "All tests, examples, and simulations completed."
