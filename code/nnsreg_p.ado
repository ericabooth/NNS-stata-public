*! version 1.3.1  25dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! nnsreg_p: predict after nnsreg
*! Support: eric.a.booth@gmail.com
* Versions
* 1.3.1  25dec2026  Reads decimals stored as float as exact decimals, as nnsreg
*                   does.  The note about values outside the range allows for
*                   rounding error, including that of float storage.
* 1.3.0  23dec2026  Option stdp, the standard error of the fitted value, taking
*                   the knots as given; residuals can be abbreviated.
* 1.2.0  22dec2026  Builds the basis from e(knotmat).
* 1.1.0  18jul2026  Notes values of the regressor outside the estimation sample.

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
    
    // The regressor may have a longer name now, if variable abbreviation is on
    unab indepvar : `indepvar', max(1)

    // Mark sample
    marksample touse, novarlist
    quietly replace `touse' = 0 if missing(`indepvar')

    // Recreate the spline basis locally.  If nnsreg took the rounding error of
    // float storage out of the values, do the same here; see nns_multiples()
    // and nns_nearest() in nnsreg.ado.  Values that are further away stay as
    // they are.
    local num_knots : word count `knots'
    
    tempvar sp_1
    quietly gen double `sp_1' = `indepvar' if `touse'
    if !missing(e(grid_n)) {
        local c e(grid_0)
        local p e(grid_n)
        if `p' == 365.2425 {
            // days as parts of calendar years
            local c floor(`indepvar')
            local p (365 + (mod(`c', 4) == 0 & (mod(`c', 100) != 0 | mod(`c', 400) == 0)))
        }
        quietly replace `sp_1' = `c' + round((`indepvar' - `c') * `p') / `p' if `touse'
        quietly replace `sp_1' = `indepvar' if `touse' & abs(`indepvar' - `sp_1') > max(e(grid_e), 1.8e-7 * abs(`indepvar'))
    }
    local sp_vars `sp_1'
    
    if `num_knots' > 0 {
        tempname K
        matrix `K' = e(knotmat)
    }
    forvalues j = 1/`num_knots' {
        tempvar sp_`=`j'+1'
        quietly gen double `sp_`=`j'+1'' = cond(`sp_1' > `K'[`j', 1], `sp_1' - `K'[`j', 1], 0) if `touse'
        local sp_vars `sp_vars' `sp_`=`j'+1''
    }

    // Score the prediction using e(b)
    tempname b
    matrix `b' = e(b)
    
    // Rename columns of b to match our new temporary spline variables
    matrix colnames `b' = `sp_vars' _cons
    
    // Note out-of-range scoring: the terminal segments extrapolate linearly
    // beyond the estimation-sample range.  Its ends are e(xmin) and e(xmax),
    // or the same without the rounding error of float storage.  Values that
    // differ from the ends only by rounding error are in range, as they are for
    // nnsreg.  e(floaterr) is the relative error it found in the values, and the
    // values here can have that of float as well.  Each end has its own
    // allowance, so that an extreme value at one end does not affect the other.
    // The nearest knot gives the size of the values there when the end itself
    // is 0.
    tempname xlo xhi
    scalar `xlo' = e(xmin)
    scalar `xhi' = e(xmax)
    if !missing(e(grid_n)) {
        scalar `xlo' = el(e(segments), 1, 1)
        scalar `xhi' = el(e(segments), rowsof(e(segments)), 2)
    }
    if !missing(scalar(`xlo'), scalar(`xhi')) {
        tempname klo khi ferr
        mata: st_numscalar("`ferr'", nns_unit("`indepvar'", st_data(., "`indepvar'", "`touse'")))
        scalar `ferr' = 2 * max(scalar(`ferr'), cond(missing(e(floaterr)), 6e-8, e(floaterr)))
        scalar `klo' = abs(scalar(`xhi'))
        scalar `khi' = abs(scalar(`xlo'))
        if `num_knots' > 0 {
            scalar `klo' = abs(`K'[1, 1])
            scalar `khi' = abs(`K'[`num_knots', 1])
        }
        quietly count if `touse' & ///
            (`sp_1' < scalar(`xlo') - scalar(`ferr') * abs(scalar(`xlo')) - 8 * c(epsdouble) * scalar(`klo') | ///
             `sp_1' > scalar(`xhi') + scalar(`ferr') * abs(scalar(`xhi')) + 8 * c(epsdouble) * scalar(`khi'))
        if r(N) > 0 {
            di as text "{p 0 6 2}note: `r(N)' observation(s) scored outside the estimation-sample range of `indepvar'; the terminal segments extrapolate linearly.{p_end}"
        }
    }

    if "`stdp'" != "" {
        // Standard error of the fitted value
        quietly gen `typlist' `varlist' = .
        mata: nns_stdp("`sp_vars'", "`touse'", "`varlist'", st_numscalar("`xlo'"), st_numscalar("`xhi'"))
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
// Relative rounding error of the values of a variable.  A float keeps 24 binary
// digits, so decimal values have a relative error of up to 6e-8 in that type,
// and still have it if the variable is double now.  So can whole numbers above
// 2^24 in a float.  Other values are exact: whole numbers, values with more
// digits than a float has, and binary fractions such as quarters and eighths.
// Such fractions leave the last binary digits of all values empty, counted from
// the last digit that a float has for the largest one; rounded decimals do so
// only by chance.  The more values are not whole numbers, the fewer digits have
// to be empty: 12 in one value, 4 in each of three, 1 in each of 12 or more.
real scalar nns_unit(string scalar varname, real colvector v)
{
    real colvector s, part
    real scalar n, isfloat, last

    if (rows(v) == 0) return(0)
    if (any(v :!= floatround(v))) return(0)
    isfloat = (st_vartype(varname) == "float")
    if (all(v :== trunc(v)) & (!isfloat | max(abs(v)) <= 2^24)) return(0)
    last = 2^(floor(ln(max(abs(v))) / ln(2) + 1e-9) - 23)
    if (all(v / (2 * last) :== trunc(v / (2 * last)))) {
        s = uniqrows(v)
        part = select(s, s :!= trunc(s))
        n = (rows(part) > 0 & cols(part) > 0 ? rows(part) : rows(s))
        last = last * 2^ceil(12 / n)
        if (all(s / last :== trunc(s / last))) return(0)
    }
    return(6e-8)
}

// Standard error of each fitted value.  e(V_points) is the covariance matrix
// of the fitted values at the smallest x, the knots, and the largest x, and the
// curve is a straight line between them.  After bootstrap or jackknife, which
// replace e(V), the standard errors come from e(V).
void nns_stdp(string scalar xvars, string scalar touse, string scalar outvar,
              real scalar xlo, real scalar xhi)
{
    real matrix X, P
    real colvector x, t, i, w, v
    real scalar j, k

    X = st_data(., tokens(xvars), touse)
    if (rows(X) == 0) return
    P = st_matrix("e(V_points)")
    if (rows(P) == 0 | anyof(("bootstrap", "jackknife"), st_global("e(vce)"))) {
        X = X, J(rows(X), 1, 1)
        v = rowsum((X * st_matrix("e(V)")) :* X)
    }
    else {
        x = X[., 1]
        v = J(rows(x), 1, .)
        k = rows(P) - 1
        t = xlo \ (k > 1 ? st_matrix("e(knotmat)") : J(0, 1, .)) \ xhi
        for (j = 1; j <= k; j++) {
            i = J(rows(x), 1, 1)
            if (j > 1) i = i :& (x :> t[j])
            if (j < k) i = i :& (x :<= t[j + 1])
            i = selectindex(i)
            if (rows(i) == 0 | cols(i) == 0) continue
            w = (x[i] :- t[j]) / (t[j + 1] - t[j])
            v[i] = P[j, j] * (1 :- w):^2 + 2 * P[j, j + 1] * w :* (1 :- w) + P[j + 1, j + 1] * w:^2
        }
    }
    st_store(., outvar, touse, sqrt(v :* (v :> 0)))
}
end
