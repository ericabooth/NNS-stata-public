*! version 1.3.0  23dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! nnsreg_p: Post-estimation predict program for nnsreg
*! Support: eric.a.booth@gmail.com
*! 1.3.0: new option stdp, the standard error of the fitted value, taking the
*!        knots as given; the residuals option can be abbreviated, as after
*!        regress.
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
    
    syntax newvarname [if] [in] [, XB Residuals STDP]
    
    // Default is xb (fitted values)
    local nstat : word count `xb' `residuals' `stdp'
    if `nstat' == 0 local xb "xb"
    if `nstat' > 1 {
        di as error "only one of xb, residuals, and stdp may be specified"
        exit 198
    }
    if "`stdp'" != "" {
        capture confirm matrix e(V)
        if _rc {
            di as error "stdp is not available: this fit reports no standard errors"
            exit 321
        }
    }

    // Retrieve model info from e()
    local knots "`e(knotlist)'"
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
            di as text "{p 0 6 2}note: `r(N)' observation(s) scored outside the estimation-sample range of `indepvar'; the terminal segments extrapolate linearly.{p_end}"
        }
    }

    if "`stdp'" != "" {
        // Standard error of the fitted value
        gen `typlist' `varlist' = .
        mata: nns_stdp("`sp_vars'", "`touse'", "`varlist'")
        label variable `varlist' "S.E. of the NNS fitted values for `depvar'"
    }
    else if "`xb'" != "" {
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

version 16.0
mata:
// Standard error of each fitted value, from the current e(V)
void nns_stdp(string scalar xvars, string scalar touse, string scalar outvar)
{
    real matrix X
    real colvector v

    X = st_data(., tokens(xvars), touse)
    if (rows(X) == 0) return
    X = X, J(rows(X), 1, 1)
    v = rowsum((X * st_matrix("e(V)")) :* X)
    st_store(., outvar, touse, sqrt(v :* (v :> 0)))
}
end
