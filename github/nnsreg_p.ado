*! version 1.2.0  22dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! nnsreg_p: Post-estimation predict program for nnsreg
*! Support: eric.a.booth@gmail.com
*! 1.2.0: compare the regressor with e(xmin) and e(xmax) at full precision,
*!        so observations at the ends of the estimation sample are no longer
*!        reported as out of range; build the basis from e(knotmat).
*! 1.1.0: note out-of-range scoring, since the terminal spline segments
*!        extrapolate linearly beyond the estimation-sample range of the
*!        regressor.

program define nnsreg_p
    version 16.0
    
    // Check if called after nnsreg
    if "`e(cmd)'" != "nnsreg" {
        error 301
    }
    
    syntax newvarname [if] [in] [, xb residuals]
    
    // Default is xb (fitted values)
    if "`xb'" == "" & "`residuals'" == "" {
        local xb "xb"
    }
    if "`xb'" != "" & "`residuals'" != "" {
        di as error "options xb and residuals are mutually exclusive"
        exit 198
    }

    // Retrieve model info from e()
    local knots "`e(knots)'"
    local indepvar "`e(indepvar)'"
    local depvar "`e(depvar)'"
    
    // Mark sample
    marksample touse, novarlist
    quietly replace `touse' = 0 if missing(`indepvar')

    // Recreate the spline basis locally
    local num_knots : word count `knots'
    
    tempvar sp_1
    quietly gen double `sp_1' = `indepvar' if `touse'
    local sp_vars `sp_1'
    
    if `num_knots' > 0 {
        tempname K
        matrix `K' = e(knotmat)
    }
    forvalues j = 1/`num_knots' {
        tempvar sp_`=`j'+1'
        quietly gen double `sp_`=`j'+1'' = cond(`indepvar' > `K'[`j', 1], `indepvar' - `K'[`j', 1], 0) if `touse'
        local sp_vars `sp_vars' `sp_`=`j'+1''
    }

    // Score the prediction using e(b)
    tempname b
    matrix `b' = e(b)
    
    // Rename columns of b to match our new temporary spline variables
    matrix colnames `b' = `sp_vars' _cons
    
    // Note out-of-range scoring: the terminal segments extrapolate linearly
    // beyond the estimation-sample range stored in e(xmin)/e(xmax).
    if "`e(xmin)'" != "" & "`e(xmax)'" != "" {
        tempname xlo xhi
        scalar `xlo' = e(xmin)
        scalar `xhi' = e(xmax)
        quietly count if `touse' & (`indepvar' < scalar(`xlo') | `indepvar' > scalar(`xhi'))
        if r(N) > 0 {
            di as text "note: `r(N)' observation(s) scored outside the " ///
                "estimation-sample range of `indepvar'; the terminal " ///
                "segments extrapolate linearly."
        }
    }

    if "`xb'" != "" {
        // Fitted values
        matrix score `typlist' `varlist' = `b' if `touse'
        label variable `varlist' "NNS fitted values for `depvar'"
    }
    else if "`residuals'" != "" {
        // Residuals
        tempvar yhat
        matrix score double `yhat' = `b' if `touse'
        gen `typlist' `varlist' = `depvar' - `yhat' if `touse'
        label variable `varlist' "NNS residuals for `depvar'"
    }
end
