*! version 3.0.0  23dec2026
*! How often do the 95% intervals of nnsreg contain the slope they describe?
*!
*!   1. Independent errors with the same variance: every segment, orders 3
*!      and 4, 1,000 samples from each of the three designs
*!   2. Errors that are correlated within clusters: vce(cluster) and
*!      vce(hc3 clustvar) with 30 and 300 clusters, 1,000 samples each
*!   3. A noisier version of the clustered design: distance from the true
*!      curve for nnsreg, npregress, and a spline with percentile knots
*!
*! Every sample has new values of the regressor and the outcome, and the knots
*! are chosen again.  With partition(xonly) the knots do not depend on the
*! outcome, so the slope that an interval describes is the one nnsreg returns
*! when the outcome is replaced by its expected value.
*!
*! Run it from the top folder of the repository.  Tables go to
*! examples/output/.
clear all
set more off
// Use the copy of the command in this repository, ahead of any installed copy.
// The absolute path keeps working if a later line changes the folder.
adopath ++ "`c(pwd)'/code"
capture mkdir "examples/output"
local out "examples/output"

// Writes the three example datasets and defines nns_simdata.
do "examples/simulated_data.do"

// ---------------------------------------------------------------------------
// 1. Every segment, independent errors
// ---------------------------------------------------------------------------
di _n "=== Section 1: independent errors, 1,000 samples per design ==="
tempname cov
postfile `cov' str12 design byte order str8 method int sample ///
    byte(segment covered) using "`out'/coverage.dta", replace
forvalues r = 1/1000 {
    local i 0
    foreach d in education water clustered {
        local ++i
        if "`d'" == "education" local v staar_pass spend_pupil true_staar
        if "`d'" == "water"     local v water_loss pipe_age true_loss
        if "`d'" == "clustered" local v outcome_index cluster_score true_index
        tokenize `v'
        quietly nns_simdata, design(`d') seed(`=20000 + 3*(`r' - 1) + `i'')
        foreach o in 3 4 {
            foreach m in connect ols {
                quietly nnsreg `3' `2', order(`o') method(`m') noplot
                matrix T = e(segments)
                quietly nnsreg `1' `2', order(`o') method(`m') noplot
                matrix S = e(segments)
                local tcrit = invttail(e(df_r), .025)
                forvalues s = 1/`=rowsof(S)' {
                    post `cov' ("`d'") (`o') ("`m'") (`r') (`s') ///
                        (abs(S[`s', 3] - T[`s', 3]) <= `tcrit' * S[`s', 4])
                }
            }
        }
    }
    if mod(`r', 250) == 0 di as text "  sample `r' of 1,000"
}
postclose `cov'

// Share of samples whose interval contains the slope, by segment.  A segment
// number can be missing in a sample that has fewer segments.
use "`out'/coverage.dta", clear
collapse (mean) share = covered (count) samples = covered, ///
    by(design order method segment)
generate mc_se = sqrt(share * (1 - share) / samples)
format share mc_se %5.3f
export delimited using "`out'/coverage.csv", replace
drop samples mc_se
quietly reshape wide share, i(design order method) j(segment)
list, sepby(design) noobs

// ---------------------------------------------------------------------------
// 2. Errors correlated within clusters of 8 observations
//    Half of the variation in the regressor and .3 of the error variance lie
//    between clusters.
// ---------------------------------------------------------------------------
di _n "=== Section 2: clusters of 8 observations ==="
set seed 40404
tempname clu
postfile `clu' int clusters str8 method str8 vce int sample ///
    byte(segment covered) using "`out'/coverage_clusters.dta", replace
foreach g in 30 300 {
    forvalues r = 1/1000 {
        quietly {
            clear
            set obs `g'
            generate id = _n
            generate double zc = rnormal()
            generate double ec = rnormal()
            expand 8
            generate double x = 5 + 15 * normal(sqrt(.5) * zc + sqrt(.5) * rnormal())
            generate double ey = 40 + 45 / (1 + exp(-.8 * (x - 11)))
            generate double y = ey + 4 * (sqrt(.3) * ec + sqrt(.7) * rnormal())
            foreach m in connect ols {
                nnsreg ey x, method(`m') noplot
                matrix T = e(segments)
                foreach v in cluster hc3 {
                    nnsreg y x, method(`m') vce(`v' id) noplot
                    matrix S = e(segments)
                    local tcrit = invttail(e(df_r), .025)
                    forvalues s = 1/`=rowsof(S)' {
                        post `clu' (`g') ("`m'") ("`v'") (`r') (`s') ///
                            (abs(S[`s', 3] - T[`s', 3]) <= `tcrit' * S[`s', 4])
                    }
                }
            }
        }
    }
    di as text "  `g' clusters: done"
}
postclose `clu'
use "`out'/coverage_clusters.dta", clear
collapse (mean) share = covered (count) samples = covered, ///
    by(clusters method vce segment)
generate mc_se = sqrt(share * (1 - share) / samples)
format share mc_se %5.3f
export delimited using "`out'/coverage_clusters.csv", replace
drop samples mc_se
quietly reshape wide share, i(clusters method vce) j(segment)
list, sepby(clusters) noobs

// ---------------------------------------------------------------------------
// 3. The clustered design with a larger error (SD 2.0 instead of 1.2)
// ---------------------------------------------------------------------------
di _n "=== Section 3: clustered design, error SD 2.0, 100 samples ==="
tempname alt
postfile `alt' byte morder str36 method int sample double rmse ///
    using "`out'/clustered_sd2.dta", replace
capture program drop post_rmse
program define post_rmse
    args post morder method sample fit
    tempvar d2
    quietly generate double `d2' = (`fit' - ey)^2
    quietly summarize `d2', meanonly
    post `post' (`morder') ("`method'") (`sample') (sqrt(r(mean)))
    drop `fit'
end
forvalues r = 1/100 {
    quietly {
        clear
        set seed `=30000 + `r''
        set obs 260
        generate mix = runiform()
        generate double x = cond(mix < .45, rnormal(22, 3), ///
            cond(mix < .75, rnormal(36, 2.2), rnormal(58, 4)))
        replace x = max(5, min(70, x))
        generate double ey = 18 + .18 * x + 10 * exp(-((x - 24)^2) / 35) ///
            - 16 * exp(-((x - 35)^2) / 18) + 8 * exp(-((x - 58)^2) / 50)
        generate double y = ey + rnormal(0, 2)

        npregress kernel y x
        predict double f, mean
        post_rmse `alt' 1 "npregress kernel" `r' f
        npregress series y x
        predict double f, mean
        post_rmse `alt' 2 "npregress series" `r' f
        local j 2
        foreach k in 4 8 {
            local ++j
            mkspline sp `=`k' + 1' = x, pctile
            regress y sp*
            predict double f, xb
            post_rmse `alt' `j' "Linear spline, `k' percentile knots" `r' f
            drop sp*
        }
        foreach o in 3 4 {
            foreach m in connect ols {
                local ++j
                nnsreg y x, order(`o') method(`m') noplot
                predict double f
                post_rmse `alt' `j' "nnsreg, method(`m') order(`o')" `r' f
            }
        }
    }
}
postclose `alt'
use "`out'/clustered_sd2.dta", clear
collapse (mean) mean_rmse = rmse (sd) sd_rmse = rmse (count) samples = rmse, ///
    by(morder method)
format mean_rmse sd_rmse %6.3f
list method mean_rmse sd_rmse samples, noobs
export delimited method mean_rmse sd_rmse samples ///
    using "`out'/clustered_sd2.csv", replace

di _n "All coverage checks completed."
