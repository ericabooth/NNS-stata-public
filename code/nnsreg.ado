*! version 1.5.0  23dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! nnsreg: Nonlinear Nonparametric Statistics using Partial Moments in Stata
*! Support: eric.a.booth@gmail.com
*! 1.5.0: DEFAULT RESULTS CHANGE.  partition(xonly) is now the default, so the
*!        knots depend on the regressor alone, and the default depth is
*!        order(4), which gives up to nine segments; type partition(xy)
*!        order(3) for the earlier defaults.  method(connect) with
*!        partition(xonly) and noise(mean) now reports standard errors that
*!        take the regressor as given, and accepts vce().  In its other
*!        forms method(connect) reports no standard errors, because the
*!        earlier ones were unreliable.
*!        Earlier versions also added a point halfway between the two middle
*!        regression points; it is no longer added.  New: fitted lists the
*!        fitted value at the ends of each segment; slopeplot draws the slope
*!        of each segment; vce(hc3) and vce(hc3 clustvar) are for small
*!        samples and few clusters; basis() saves one variable per segment,
*!        whose coefficients in another command are the segment slopes;
*!        predict has option stdp; the slopes table shows confidence
*!        intervals; noheader and notable leave out parts of the output.
*!        The list of knots is now in e(knotlist); under its earlier name,
*!        e(knots), it stopped npregress series.
*! 1.4.0: RESULTS CHANGE at order(3) and above, and wherever the outcome or
*!        the regressor has tied values.  Every group in the recursive
*!        partition now has its own identifier; before, some groups were
*!        pooled from the third generation on.  Regression points that share
*!        an x value are merged with weights equal to their group sizes, and
*!        a boundary value taken from the observations at the smallest or
*!        largest x is their mean (or median), not the mean of the distinct
*!        values.  Tied regression points no longer depend on the sort seed.
*!        New: typing nnsreg without arguments redisplays the results, so
*!        the bootstrap prefix works; e(order_used) and e(N_groups).  Fixed:
*!        string cluster variables; the message for a single cluster; false
*!        out-of-range notes from predict; earlier e() results are kept when
*!        nnsreg stops with an error; generate() and the graph no longer need
*!        nnsreg_p.ado, and a note says so when that file is missing.
*! 1.3.3: knots are written with %21.0g and a period decimal point, so
*!        nnsreg runs under -set dp comma- and keeps full knot precision on
*!        any scale of x; the default graph takes its colors from the graph
*!        scheme, and the Texas 2036 house colors are opt-in (tx2036style).
*! 1.3.2: label connect-fit covariance/model metadata as heuristic/connect;
*!        remove inherited regress postestimation flags that nnsreg does not
*!        support; reject unsupported estat/margins calls cleanly; refresh
*!        standardized coefficients after reposting; trim the stored
*!        independent-variable name.
*! 1.3.1: restrict vce() to robust/cluster; align cluster-missingness across
*!        partitioning, estimation, prediction, and segment counts; clarify
*!        order-depth implementation; warn on empty and thin x ranges; align
*!        all retained connect-fit statistics with connected predictions.
*! 1.3.0: new options minobs(), level(), vce() (method(ols) only), slopes,
*!        knotlines; new stored results e(segments), e(knotmat), e(xmin),
*!        e(xmax), e(minobs); guards for degenerate (near-constant) regressors
*!        and perfect-fit covariance scaling; generate() now validated at parse
*!        time and confirmed before estimation; predict notes out-of-range
*!        scoring.
*! 1.2.1: guard against missing regression-point coordinates when the
*!        regressor support is clustered or gapped (empty central interval);
*!        method(connect) e(r2), e(rmse), and e(V) scaling now use raw
*!        (uncentered) residual sums of squares; option abbreviations
*!        (ord, noi, meth, part, nop, gen) now accepted as documented

program define nnsreg, eclass
    version 16.0
    if replay() {
        if "`e(cmd)'" != "nnsreg" error 301
        syntax [, Level(cilevel) SLOPes FITted NOHEader NOTABle SLOPEPlot ///
            KNOTLines tx2036style graph_opts(string) ]
        // slopeplot on its own draws the graph and prints nothing
        if "`slopeplot'" == "" | "`slopes'`fitted'" != "" {
            nnsreg_display, level(`level') `slopes' `fitted' `noheader' `notable'
        }
        if "`slopeplot'" != "" {
            nnsreg_slopeplot, level(`level') `knotlines' `tx2036style' ///
                graph_opts(`graph_opts')
        }
        exit
    }
    local nns_cmdline "nnsreg `0'"
    syntax varlist(min=2 max=2 numeric) [if] [in] [, ///
        ORDer(integer 4) ///
        NOIse(string) ///
        METHod(string) ///
        PARTition(string) ///
        MINobs(integer 8) ///
        Level(cilevel) ///
        vce(passthru) ///
        SLOPes ///
        FITted ///
        NOHEader ///
        NOTABle ///
        NOPlot ///
        SLOPEPlot ///
        KNOTLines ///
        tx2036style ///
        graph_opts(string) ///
        GENerate(name) ///
        BASis(name) ]

    // 1. Validate options
    if "`noise'" == "" local noise "mean"
    if "`method'" == "" local method "connect"
    if "`partition'" == "" local partition "xonly"

    if !inlist("`noise'", "mean", "median") {
        di as error "noise() must be either mean or median"
        exit 198
    }
    if !inlist("`method'", "connect", "ols") {
        di as error "method() must be either connect or ols"
        exit 198
    }
    if !inlist("`partition'", "xy", "xonly") {
        di as error "partition() must be either xy or xonly"
        exit 198
    }
    if "`noplot'" != "" & "`slopeplot'" != "" {
        di as error "options noplot and slopeplot may not be combined"
        exit 198
    }
    gettoken yvar xvar : varlist
    local xvar = strtrim("`xvar'")
    if regexm("`xvar'", "^knot[0-9]+$") {
        di as error "{p 0 4 2}the regressor cannot be named `xvar', because nnsreg names its coefficients knot1, knot2, and so on; rename the variable{p_end}"
        exit 198
    }
    if `order' < 1 {
        di as error "order() must be a positive integer"
        exit 198
    }
    if `minobs' < 2 {
        di as error "minobs() must be at least 2"
        exit 198
    }
    // Standard errors.  With partition(xonly) the knots depend on x alone.
    // Every point of the connected fit is then a fixed weighted average of y
    // if noise(mean) is used, so its covariance matrix follows from the
    // weights.  Otherwise no valid covariance is known for the connected fit,
    // and none is reported.
    local exactv = "`method'" == "connect" & "`partition'" == "xonly" & "`noise'" == "mean"
    if `"`vce'"' != "" & "`method'" == "connect" & !`exactv' {
        di as error "vce() with method(connect) requires partition(xonly) and noise(mean)"
        exit 198
    }

    // vce(passthru) deliberately leaves parsing to this command.  Restrict it
    // to the documented choices so resampling VCEs cannot be mistaken for
    // valid inference with data-derived knots.
    local vcetype ""
    local clustvar ""
    local ishc3 = 0
    local vceopt ""
    if `"`vce'"' != "" {
        local vcebody = substr(`"`vce'"', 5, length(`"`vce'"') - 5)
        gettoken vcetype vcerest : vcebody
        local vcetype_l = lower("`vcetype'")
        local isrobust = strlen("`vcetype_l'") >= 1 & ///
            substr("robust", 1, strlen("`vcetype_l'")) == "`vcetype_l'"
        local iscluster = strlen("`vcetype_l'") >= 2 & ///
            substr("cluster", 1, strlen("`vcetype_l'")) == "`vcetype_l'"
        local ishc3 = "`vcetype_l'" == "hc3"
        if `isrobust' {
            if `"`vcerest'"' != "" {
                di as error "vce(robust) does not take an additional argument"
                exit 198
            }
            local vceopt "vce(robust)"
        }
        else if `iscluster' {
            gettoken clustvar vceextra : vcerest
            if "`clustvar'" == "" | `"`vceextra'"' != "" {
                di as error "vce(cluster) requires one cluster variable"
                exit 198
            }
            confirm variable `clustvar'
            unab clustvar : `clustvar', max(1)
            local vceopt "vce(cluster `clustvar')"
        }
        else if `ishc3' {
            gettoken clustvar vceextra : vcerest
            if `"`vceextra'"' != "" {
                di as error "vce(hc3) takes at most one cluster variable"
                exit 198
            }
            if "`clustvar'" != "" {
                confirm variable `clustvar'
                unab clustvar : `clustvar', max(1)
            }
            local vceopt "vce(hc3)"
        }
        else {
            di as error "vce() must be robust, cluster clustvar, hc3, or hc3 clustvar"
            exit 198
        }
    }

    // 2. Mark the estimation sample
    marksample touse
    // The partition, spline regression, stored range, generated values, and
    // segment counts must use the same observations.  regress drops missing
    // cluster identifiers, so remove them before the partition is built.
    if "`clustvar'" != "" markout `touse' `clustvar', strok
    gettoken depvar indepvar : varlist
    local indepvar = strtrim("`indepvar'")

    // Confirm the generate() target now, before any estimation work, so a
    // name clash fails fast instead of after the fit.
    if "`generate'" != "" confirm new variable `generate'

    // Count observations
    quietly count if `touse'
    local N = r(N)
    if `N' == 0 {
        error 2000
    }
    if `N' < 3 {
        di as error "nnsreg needs at least 3 observations"
        exit 2001
    }

    // 3. Run partitioning and compute knots and NNS coefficients in Mata
    tempname b_nns knotmat pointmap
    tempvar gid w_lo w_hi
    foreach v in gid w_lo w_hi {
        quietly gen double ``v'' = 0 if `touse'
    }
    local knots ""
    local nnsfail ""
    local order_used ""
    local n_groups ""
    mata: nns_reg_mata("`depvar'", "`indepvar'", "`touse'", `order', `minobs', "`noise'", "`partition'", "`b_nns'", "knots", "`knotmat'", "nnsfail", "order_used", "n_groups", "`gid' `w_lo' `w_hi'", "`pointmap'", `exactv')

    // Degenerate support (near-constant regressor, or a partition that
    // collapses to a single point) is reported by the Mata core as a
    // friendly message rather than an opaque subscript error.
    if "`nnsfail'" != "" {
        di as error "`nnsfail'"
        exit 198
    }

    // 4. Generate spline basis variables in Stata
    local num_knots : word count `knots'

    // The names for basis() can be checked only now that the number of knots
    // is known, but still before any result is replaced.
    if "`basis'" != "" {
        forvalues j = 1/`=`num_knots' + 1' {
            confirm new variable `basis'`j'
            if "`basis'`j'" == "`generate'" {
                di as error "generate() and basis() would both create variable `generate'"
                exit 110
            }
        }
    }

    // Temporary variables for spline basis
    tempvar sp_1
    quietly gen double `sp_1' = `indepvar' if `touse'
    local sp_vars `sp_1'
    local coef_names `indepvar'

    forvalues j = 1/`num_knots' {
        tempvar sp_`=`j'+1'
        quietly gen double `sp_`=`j'+1'' = cond(`indepvar' > `knotmat'[`j', 1], `indepvar' - `knotmat'[`j', 1], 0) if `touse'
        local sp_vars `sp_vars' `sp_`=`j'+1''
        local coef_names `coef_names' knot`j'
    }

    // 5. Fit the linear spline by least squares.  For method(ols) this is the
    // reported fit.  For method(connect) it supplies the residuals, the error
    // variance, and the degrees of freedom for the standard errors.  Earlier
    // e() results are held until the fit succeeds, so a call that stops with
    // an error leaves them in place.
    //
    // regress runs on a local basis with one tent-shaped term per knot: 1 at
    // that knot, falling to 0 at the knots on either side.  It describes the
    // same curves as the spline terms above, but its terms stay far from
    // collinear when the regressor is very skewed or has an extreme value,
    // where regress would drop some of the spline terms.  The matrix made
    // by nns_tents() turns its coefficients into the first slope and the
    // changes in slope.
    // A partition(xy) knot can lie where no observation supports a tent; the
    // spline terms are used then, and regress marks what it omits.
    local tents ""
    forvalues j = 1/`=`num_knots' + 1' {
        tempvar tent_`j'
        quietly gen double `tent_`j'' = 0 if `touse'
        local tents `tents' `tent_`j''
    }
    tempname tmap
    mata: nns_tents("`indepvar'", "`touse'", "`knotmat'", `num_knots', "`tents'", "`tmap'")

    tempname prior
    _estimates hold `prior', restore nullok
    local fitvars `tents'
    quietly regress `depvar' `fitvars' if `touse'
    local usetents = e(rank) == `num_knots' + 2
    if !`usetents' {
        local fitvars `sp_vars'
        quietly regress `depvar' `fitvars' if `touse'
    }
    // Residual degrees of freedom of the spline, taken before any vce() is
    // applied: with clustered errors, regress sets e(df_r) to the number of
    // clusters less one, and e(rank) can be limited by the clusters as well.
    local dfres = e(df_r)

    // A saturated spline leaves no residual degrees of freedom; stop with a
    // clear message rather than dividing by zero below.
    if `dfres' <= 0 {
        di as error "{p 0 4 2}the spline has as many coefficients as there are observations, which leaves no residual degrees of freedom; lower order(), raise minobs(), or use more observations{p_end}"
        exit 198
    }
    if "`clustvar'" != "" {
        tempvar cl
        quietly egen long `cl' = group(`clustvar') if `touse'
    }
    // Observations or clusters that alone support part of the curve have no
    // residual there, which makes every residual-based standard error next to
    // them too small.  Count them, so that the output can say so.
    local n_exact = 0
    if `"`vce'"' != "" {
        mata: st_local("n_exact", strofreal(nns_exactfit("`touse'", "`fitvars'", "`cl'")))
    }
    if `ishc3' {
        // residuals adjusted for leverage, by observation or by cluster
        tempvar u_raw u_hc3
        tempname V_hc3
        quietly predict double `u_raw' if `touse', residuals
        quietly gen double `u_hc3' = 0 if `touse'
        mata: nns_hc3("`touse'", "`fitvars'", "`u_raw'", "`cl'", "`u_hc3'", "`V_hc3'")
    }
    if `ishc3' {
        // The covariance matrix comes from nns_hc3().  regress accepts
        // vce(hc3 clustvar) only in Stata 18 or later, and its vce(hc3) has no
        // standard errors when one observation alone supports part of the curve.
        if "`clustvar'" != "" quietly regress `depvar' `fitvars' if `touse', vce(cluster `clustvar')
        else quietly regress `depvar' `fitvars' if `touse', vce(hc3)
        local vnames : colfullnames e(V)
        matrix colnames `V_hc3' = `vnames'
        matrix rownames `V_hc3' = `vnames'
        ereturn repost V = `V_hc3'
        ereturn local vce "hc3"
        ereturn local vcetype "Robust HC3"
    }
    else if "`vceopt'" != "" {
        quietly regress `depvar' `fitvars' if `touse', `vceopt'
    }
    local df_m = e(df_m)
    local df_r = e(df_r)
    local r2_ols = e(r2)
    local rmse_ols = e(rmse)

    if "`clustvar'" != "" {
        if e(N_clust) < 2 {
            di as error "vce(cluster `clustvar') needs at least 2 clusters in the estimation sample"
            exit 2001
        }
    }

    _estimates unhold `prior', not

    // 6. Handle estimation methods
    if "`method'" == "connect" {
        // Set column names for the NNS coefficient matrix
        matrix colnames `b_nns' = `coef_names' _cons

        // Calculate NNS fitted values and scale e(V)
        tempvar y_hat res
        quietly gen double `y_hat' = .
        mata: nns_calc_fitted("`sp_vars'", "`b_nns'", "`touse'", "`y_hat'")
        quietly gen double `res' = `depvar' - `y_hat' if `touse'

        // Use raw (uncentered) sums of squared residuals: the connected fit
        // is not least squares, so its residuals need not have mean zero and
        // a centered variance would overstate fit
        tempvar res2
        quietly gen double `res2' = `res'^2 if `touse'
        quietly sum `res2' if `touse', meanonly
        local rss = r(sum)
        local s2_nns = `rss' / `dfres'
        local s2_ols = `rmse_ols'^2

        if `exactv' {
            // Covariance matrix from the weight of each observation in each
            // coefficient, with x taken as given.  The error variance (or the
            // squared residuals, for robust and clustered errors) comes from
            // the least-squares spline on the same knots.
            tempname V_nns V_inv
            tempvar u_ols
            if `ishc3' quietly gen double `u_ols' = `u_hc3' if `touse'
            else quietly predict double `u_ols' if `touse', residuals
            mata: nns_exact_v("`touse'", "`gid' `w_lo' `w_hi'", "`pointmap'", "`u_ols'", "`cl'", "`vcetype_l'", `s2_ols', `dfres', "`V_nns'")
            matrix colnames `V_nns' = `coef_names' _cons
            matrix rownames `V_nns' = `coef_names' _cons
            ereturn repost b = `b_nns' V = `V_nns', rename
            matrix `V_inv' = invsym(e(V))
            ereturn scalar rank = colsof(`V_inv') - diag0cnt(`V_inv')
        }
        else {
            // No valid covariance: post the coefficients without one
            tempvar esamp
            quietly gen byte `esamp' = `touse'
            ereturn post `b_nns', esample(`esamp') depname(`depvar') obs(`N')
            ereturn scalar df_m = `df_m'
            ereturn scalar df_r = `df_r'
            ereturn scalar rank = `df_m' + 1
        }

        // Re-compute R-squared for NNS connect fit
        quietly sum `depvar' if `touse'
        local tss = r(Var) * (`N' - 1)
        if `tss' == 0 local r2 = .
        else local r2 = 1 - (`rss' / `tss')

        ereturn scalar r2 = `r2'
        ereturn scalar rmse = sqrt(`s2_nns')
        ereturn scalar rss = `rss'
        ereturn scalar mss = `tss' - `rss'
        ereturn scalar r2_a = 1 - (`rss' / `dfres') / (`tss' / (`N' - 1))
        // The OLS scaffold's F statistic and likelihood values do not
        // describe the connected coefficients.  Overwrite them rather than
        // leaving stale regress results available to collect/user code.
        ereturn scalar F = .
        ereturn scalar ll = .
        ereturn scalar ll_0 = .
        if !`exactv' ereturn local vce "none"
        ereturn local model "connect"
    }
    else {
        // method(ols) - keep the standard OLS coefficients and V
        local r2 = `r2_ols'
        tempname b_ols V_ols
        matrix `b_ols' = e(b)
        matrix `V_ols' = e(V)
        if `usetents' {
            matrix `b_ols' = `b_ols' * `tmap''
            matrix `V_ols' = `tmap' * `V_ols' * `tmap''
            matrix `V_ols' = (`V_ols' + `V_ols'') / 2
        }
        matrix colnames `b_ols' = `coef_names' _cons
        matrix colnames `V_ols' = `coef_names' _cons
        matrix rownames `V_ols' = `coef_names' _cons
        ereturn repost b = `b_ols' V = `V_ols', rename
        if `ishc3' {
            // like regress, no F statistic with fewer clusters than slopes
            quietly test `coef_names'
            ereturn scalar F = cond(r(df) < `num_knots' + 1, ., r(F))
        }
    }

    // regress with vce() leaves e(V_modelbased), the covariance matrix of its
    // own fit under temporary variable names; it does not belong to nnsreg.
    capture confirm matrix e(V_modelbased)
    if _rc == 0 mata: st_matrix("e(V_modelbased)", J(0, 0, .))

    // regress stores standardized coefficients in e(beta).  Reposting e(b)
    // does not refresh that matrix, so rebuild it for the final coefficients
    // and apply the public coefficient names.
    tempname beta_std
    local ncoef = `num_knots' + 1
    matrix `beta_std' = J(1, `ncoef', .)
    quietly summarize `depvar' if `touse'
    local ysd = sqrt(r(Var))
    forvalues j = 1/`ncoef' {
        local spj : word `j' of `sp_vars'
        quietly summarize `spj' if `touse'
        if `ysd' > 0 & r(Var) > 0 {
            matrix `beta_std'[1, `j'] = e(b)[1, `j'] * sqrt(r(Var)) / `ysd'
        }
    }
    matrix colnames `beta_std' = `coef_names'
    ereturn matrix beta = `beta_std'

    // 7. Save additional post-estimation results
    ereturn local cmd "nnsreg"
    ereturn local cmdline `"`nns_cmdline'"'
    ereturn local title "Nonlinear Nonparametric Statistics (NNS) regression"
    ereturn local predict "nnsreg_p"
    ereturn local depvar "`depvar'"
    ereturn local indepvar "`indepvar'"
    ereturn local method "`method'"
    ereturn local noise "`noise'"
    ereturn local partition "`partition'"
    ereturn scalar order = `order'
    ereturn scalar order_used = `order_used'
    ereturn scalar N_groups = `n_groups'
    ereturn scalar minobs = `minobs'
    if `"`vce'"' != "" ereturn scalar N_exact = `n_exact'
    // Not e(knots): npregress series reads a macro of that name from whatever
    // results are in memory and would stop with an error after nnsreg.
    ereturn local knotlist "`knots'"
    // regress supplies postestimation hooks for its original spline terms.
    // Those terms are temporary and no longer exist after nnsreg returns, so
    // advertising regress estat or margins support produces invalid calls.
    ereturn local estat_cmd "nnsreg_estat"
    ereturn local marginsok ""
    ereturn local marginsnotok "_ALL"

    // Range of the regressor over the estimation sample, so predict can flag
    // out-of-range extrapolation.
    quietly summarize `indepvar' if `touse', meanonly
    ereturn scalar xmin = r(min)
    ereturn scalar xmax = r(max)

    // Full-precision interior knot locations as a column vector.
    if `num_knots' > 0 {
        matrix colnames `knotmat' = knot
        ereturn matrix knotmat = `knotmat'
    }

    // 8. Per-segment slopes: cumulative sums of the spline coefficients, with
    // delta-method standard errors from e(V).  Same conditional-on-knots
    // caveat as the coefficient standard errors.
    tempname segmat
    mata: nns_build_segments("`touse'", "`indepvar'", "`segmat'")
    matrix colnames `segmat' = x_lo x_hi slope se n

    // Fitted value and standard error at the smallest x, each knot, and the
    // largest x, from the same e(b) and e(V)
    tempname fitmat
    matrix `fitmat' = J(`num_knots' + 2, 3, .)
    matrix `fitmat'[1, 1] = `segmat'[1, 1]
    forvalues j = 1/`=`num_knots' + 1' {
        matrix `fitmat'[`j' + 1, 1] = `segmat'[`j', 2]
    }
    mata: nns_fitted_now("`fitmat'")
    matrix colnames `fitmat' = x fitted se
    ereturn matrix segments = `segmat'
    ereturn matrix fitted = `fitmat'

    // 9. Generate fitted values if requested.  They come from the spline terms
    // still in memory, so neither generate() nor the graph needs predict.
    if "`generate'" != "" {
        quietly gen double `generate' = .
        mata: nns_calc_fitted("`sp_vars'", "e(b)", "`touse'", "`generate'")
        label variable `generate' "NNS fitted values for `depvar' (`method')"
    }

    // One variable per segment for use in another command, such as a
    // regression with covariates: the part of the regressor that lies in the
    // segment.  The coefficients on these variables are the segment slopes.
    // They are defined wherever the regressor is.
    if "`basis'" != "" {
        tempname SB
        matrix `SB' = e(segments)
        forvalues j = 1/`=`num_knots' + 1' {
            quietly gen double `basis'`j' = `indepvar'
            if `j' <= `num_knots' {
                quietly replace `basis'`j' = `SB'[`j', 2] if `indepvar' > `SB'[`j', 2] & !missing(`indepvar')
            }
            if `j' > 1 {
                quietly replace `basis'`j' = max(0, `basis'`j' - `SB'[`j', 1]) if !missing(`indepvar')
            }
            local lo = strtrim("`: display %8.4g `SB'[`j', 1]'")
            local hi = strtrim("`: display %8.4g `SB'[`j', 2]'")
            label variable `basis'`j' "`indepvar' from `lo' to `hi'"
        }
        ereturn local basis "`basis'"
    }

    // 10. Display regression output
    nnsreg_display, level(`level') `slopes' `fitted' `noheader' `notable'

    // predict after nnsreg runs nnsreg_p.ado; say so now if it is missing
    capture which nnsreg_p
    if _rc {
        capture program list nnsreg_p
        if _rc {
            di as text "{p 0 6 2}note: nnsreg_p.ado was not found on the ado-path, so predict will not run after nnsreg; install the whole package, or keep its files together in a folder on the ado-path.{p_end}"
        }
    }

    // 11. Draw one graph: the slopes, or the data and the fit
    if "`slopeplot'" != "" {
        nnsreg_slopeplot, level(`level') `knotlines' `tx2036style' ///
            graph_opts(`graph_opts')
    }
    else if "`noplot'" == "" {
        local ylab : variable label `depvar'
        if `"`ylab'"' == "" local ylab "`depvar'"
        local xlab : variable label `indepvar'
        if `"`xlab'"' == "" local xlab "`indepvar'"
        // graph cannot always parse a double quote inside a title
        local ylab : subinstr local ylab `"""' "'", all
        local xlab : subinstr local xlab `"""' "'", all

        tempvar yfit
        quietly gen double `yfit' = .
        mata: nns_calc_fitted("`sp_vars'", "e(b)", "`touse'", "`yfit'")

        // Colors come from the current graph scheme; the markers are half
        // transparent so that the line stays visible in large samples.  The
        // opt-in tx2036style option applies the Texas 2036 house colors:
        // muted gray "108 122 141" markers and knot lines, an orange
        // "212 69 0" fit line, and a light "245 247 250" background.
        local mcol "mcolor(%50)"
        local lcol ""
        local kcol "lcolor(gs8)"
        local bgopt ""
        if "`tx2036style'" != "" {
            local mcol `"mcolor("108 122 141")"'
            local lcol `"lcolor("212 69 0")"'
            local kcol `"lcolor("108 122 141")"'
            local bgopt `"graphregion(color("245 247 250"))"'
        }

        // Optional vertical lines at the interior knots.
        local knotopt ""
        if "`knotlines'" != "" & `num_knots' > 0 {
            local knotopt xline(`knots', `kcol' lpattern(shortdash) lwidth(vthin))
        }

        twoway ///
            (scatter `depvar' `indepvar' if `touse', ///
                `mcol' msymbol(Oh) msize(small)) ///
            (line `yfit' `indepvar' if `touse', sort ///
                `lcol' lpattern(solid) lwidth(medthick)), ///
            `knotopt' ///
            title("NNS regression fit, order `order'", size(medsmall)) ///
            subtitle("method(`method'), partition(`partition'), noise(`noise')", size(small)) ///
            xtitle(`"`xlab'"', size(small)) ytitle(`"`ylab'"', size(small)) ///
            xlabel(, labsize(small)) ylabel(, labsize(small) angle(horizontal)) ///
            legend(label(1 "Observed") label(2 "NNS fit") ring(0) position(11) ///
                rows(2) size(small) region(lcolor(none))) ///
            `bgopt' `graph_opts'
    }
end

// Display the current nnsreg results (after estimation and on replay).
program define nnsreg_display
    syntax [, Level(cilevel) SLOPes FITted NOHEader NOTABle]

    local resampled = inlist("`e(vce)'", "bootstrap", "jackknife")
    if "`noheader'" == "" {
        local order_used = e(order_used)
        local early ""
        if `order_used' < e(order) local early " (splitting ended at order `order_used')"
        di ""
        di as text "Nonlinear Nonparametric Statistics (NNS) Regression"
        di as text "Dependent variable:   " as result "`e(depvar)'"
        di as text "Independent variable: " as result "`e(indepvar)'"
        di as text "Method:               " as result "`e(method)'"
        di as text "Noise reduction:      " as result "`e(noise)'"
        di as text "Partition:            " as result "`e(partition)'"
        di as text "Order:                " as result e(order) as text "`early'"
        di as text "Number of obs:        " as result e(N)
        if `resampled' & !missing(e(N_reps)) {
            local left ""
            if e(N_misreps) > 0 & !missing(e(N_misreps)) local left " (`=e(N_misreps)' left out: different number of knots, or error)"
            di as text "Replications:         " as result e(N_reps) as text "`left'"
        }
        di as text "R-squared:            " as result %6.4f e(r2)
        di as text "Root MSE:             " as result strtrim("`: display %9.0g e(rmse)'")
    }
    if "`notable'" == "" {
        di ""
        ereturn display, level(`level')
    }
    if "`e(vce)'" == "none" {
        di as text "{p 0 6 2}note: no standard errors are reported, because the points of this fit depend on the outcome in a way that ordinary formulas ignore.  Use partition(xonly) with noise(mean), or method(ols), if you need them.{p_end}"
    }
    else if "`e(vce)'" == "bootstrap" & "`e(method)'" == "connect" & ("`e(partition)'" == "xy" | "`e(noise)'" == "median") {
        di as text "{p 0 6 2}note: for this fit, bootstrap keeps resamples that have more knots than the original sample, although their coefficients belong to other knots; see {help nnsreg##edge:help nnsreg}.{p_end}"
    }
    else if "`e(partition)'" == "xy" & !`resampled' {
        di as text "{p 0 6 2}note: with partition(xy) the knots depend on the outcome; the standard errors ignore that.{p_end}"
    }

    if e(N_exact) > 0 & !missing(e(N_exact)) & !`resampled' {
        local unit = cond("`e(clustvar)'" == "", "observation", "cluster")
        if e(N_exact) == 1 local who "1 `unit' alone supports"
        else local who "`e(N_exact)' `unit's each alone support"
        local beside = cond(e(N_exact) == 1, "it", "them")
        di as text "{p 0 6 2}note: `who' part of this curve, so the standard errors beside `beside' are too small; see {help nnsreg##small:help nnsreg}.{p_end}"
    }

    // Optional tables: slope of each segment, fitted value at its ends.
    if "`slopes'" != "" {
        nnsreg_slopes, level(`level')
    }
    if "`fitted'" != "" {
        nnsreg_fitted, level(`level')
    }
end

// Display the stored e(segments) matrix as a per-segment slope table.
program define nnsreg_slopes
    syntax [, Level(cilevel)]
    if "`e(cmd)'" != "nnsreg" {
        di as error "nnsreg_slopes works only after nnsreg"
        exit 301
    }
    tempname S
    matrix `S' = e(segments)
    mata: nns_slopes_now("`S'")
    local nseg = rowsof(`S')
    if missing(e(df_r)) local tcrit = invnormal(1 - (100 - `level') / 200)
    else local tcrit = invttail(e(df_r), (100 - `level') / 200)
    local nempty = 0
    local nthin = 0
    local minobs : display %9.0g e(minobs)
    local minobs = strtrim("`minobs'")

    capture confirm matrix e(V)
    local hasv = _rc == 0
    di ""
    di as text "Slope of each segment" _c
    if `hasv' di as text ", taking the knots as given" _c
    di ""
    di as text "{hline 78}"
    di as text "Segment" _col(9) %20s "Range of `=abbrev("`e(indepvar)'", 11)'" _col(30) %7s "n" _col(39) %9s "Slope" _c
    if `hasv' di as text _col(50) %9s "Std. err." _col(61) %18s "[`level'% conf. int.]" _c
    di ""
    di as text "{hline 78}"
    forvalues s = 1/`nseg' {
        local lo = `S'[`s', 1]
        local hi = `S'[`s', 2]
        local n  = `S'[`s', 5]
        if `n' == 0 local ++nempty
        if `n' < e(minobs) local ++nthin
        local rng : di %8.4g `lo' " to " %8.4g `hi'
        di as result %5.0f `s' _col(9) as text %20s "`rng'" _col(30) as result %7.0fc `n' ///
            _col(39) %9.0g `S'[`s', 3] _c
        if `hasv' {
            di as result _col(50) %9.0g `S'[`s', 4] _col(61) %8.0g `S'[`s', 3] - `tcrit' * `S'[`s', 4] ///
                _col(71) %8.0g `S'[`s', 3] + `tcrit' * `S'[`s', 4] _c
        }
        di ""
    }
    di as text "{hline 78}"
    if `nthin' > 0 {
        local has = cond(`nthin' == 1, "has", "have")
        di as text "{p 0 6 2}note: `nthin' of the `nseg' ranges `has' fewer than `minobs' observations, the value of {bf:minobs()}.{p_end}"
    }
    if `nempty' > 0 {
        local has = cond(`nempty' == 1, "has no observations; its slope describes", "have no observations; their slopes describe")
        di as text "{p 0 6 2}note: `nempty' of the `nseg' ranges `has' the line between two knots.{p_end}"
    }
    if `hasv' & "`e(method)'" == "ols" {
        local ndrop = 0
        tempname V
        matrix `V' = e(V)
        forvalues s = 1/`nseg' {
            if `V'[`s', `s'] == 0 local ++ndrop
        }
        if `ndrop' > 0 {
            local s = cond(`ndrop' == 1, "", "s")
            di as text "{p 0 6 2}note: the data cannot tell the slopes on the two sides of `ndrop' knot`s' apart, so least squares gives both ranges the same slope.{p_end}"
        }
    }
end

// Display the fitted values at the ends of the segments.
program define nnsreg_fitted
    syntax [, Level(cilevel)]
    if "`e(cmd)'" != "nnsreg" {
        di as error "nnsreg_fitted works only after nnsreg"
        exit 301
    }
    tempname F
    matrix `F' = e(fitted)
    mata: nns_fitted_now("`F'")
    local npt = rowsof(`F')
    if missing(e(df_r)) local tcrit = invnormal(1 - (100 - `level') / 200)
    else local tcrit = invttail(e(df_r), (100 - `level') / 200)

    capture confirm matrix e(V)
    local hasv = _rc == 0
    di ""
    di as text "Fitted value at the ends of each segment" _c
    if `hasv' di as text ", taking the knots as given" _c
    di ""
    di as text "{hline 78}"
    di as text "Point" _col(9) %20s "`=abbrev("`e(indepvar)'", 20)'" _col(39) %9s "Fitted" _c
    if `hasv' di as text _col(50) %9s "Std. err." _col(61) %18s "[`level'% conf. int.]" _c
    di ""
    di as text "{hline 78}"
    forvalues i = 1/`npt' {
        local pt = cond(`i' == 1, "Lowest", cond(`i' == `npt', "Highest", "Knot `=`i' - 1'"))
        local x = `F'[`i', 1]
        local x : display %8.4g `x'
        di as text "`pt'" _col(9) %20s "`x'" _col(39) as result %9.0g `F'[`i', 2] _c
        if `hasv' {
            di as result _col(50) %9.0g `F'[`i', 3] _col(61) %8.0g `F'[`i', 2] - `tcrit' * `F'[`i', 3] ///
                _col(71) %8.0g `F'[`i', 2] + `tcrit' * `F'[`i', 3] _c
        }
        di ""
    }
    di as text "{hline 78}"
end

// Graph the slope of each segment over its range, with confidence intervals.
program define nnsreg_slopeplot
    syntax [, Level(cilevel) KNOTLines tx2036style graph_opts(string)]
    if "`e(cmd)'" != "nnsreg" {
        di as error "nnsreg_slopeplot works only after nnsreg"
        exit 301
    }
    tempname S
    matrix `S' = e(segments)
    mata: nns_slopes_now("`S'")
    matrix colnames `S' = x_lo x_hi slope se n
    if missing(e(df_r)) local tcrit = invnormal(1 - (100 - `level') / 200)
    else local tcrit = invttail(e(df_r), (100 - `level') / 200)
    capture confirm matrix e(V)
    local hasv = _rc == 0

    local xlab ""
    capture local xlab : variable label `e(indepvar)'
    if `"`xlab'"' == "" local xlab "`e(indepvar)'"
    local xlab : subinstr local xlab `"""' "'", all
    local minobs = strtrim("`: display %9.0g e(minobs)'")

    // Colors come from the graph scheme unless tx2036style is specified
    local lcol ""
    local kcol "lcolor(gs8)"
    local bgopt ""
    if "`tx2036style'" != "" {
        local lcol `"lcolor("212 69 0")"'
        local kcol `"lcolor("108 122 141")"'
        local bgopt `"graphregion(color("245 247 250"))"'
    }
    local knotopt ""
    if "`knotlines'" != "" & "`e(knotlist)'" != "" {
        local knotopt xline(`e(knotlist)', `kcol' lpattern(shortdash) lwidth(vthin))
    }

    tempname gr
    frame create `gr'
    frame `gr' {
        quietly svmat double `S', names(col)
        quietly gen double mid = (x_lo + x_hi) / 2
        quietly gen double lb = slope - `tcrit' * se
        quietly gen double ub = slope + `tcrit' * se
        quietly gen byte thin = n < e(minobs)
        quietly count if thin
        local anythin = r(N) > 0
        // slopes of ranges with few observations are dashed
        local plots (pcspike slope x_lo slope x_hi if !thin, pstyle(p1line) `lcol' lpattern(solid) lwidth(thick))
        local order 1 "Slope"
        if `anythin' {
            local plots `plots' (pcspike slope x_lo slope x_hi if thin, pstyle(p1line) `lcol' lpattern(shortdash) lwidth(medthick))
            local order `order' 2 "Slope, n < `minobs'"
        }
        if `hasv' {
            local plots `plots' (rcap lb ub mid, pstyle(p1line) `lcol' lpattern(solid) lwidth(medthin) msize(small))
            local order `order' `=2 + `anythin'' "`level'% conf. interval"
        }
        twoway `plots', yline(0, lcolor(gs8) lpattern(solid) lwidth(thin)) `knotopt' ///
            title("Slope of each NNS segment, order `e(order)'", size(medsmall)) ///
            subtitle("method(`e(method)'), partition(`e(partition)'), noise(`e(noise)')", size(small)) ///
            xtitle(`"`xlab'"', size(small)) ///
            ytitle("Change in `e(depvar)' per unit of `e(indepvar)'", size(small)) ///
            xlabel(, labsize(small)) ylabel(, labsize(small) angle(horizontal)) ///
            legend(on order(`order') rows(1) size(small) position(6) region(lcolor(none))) ///
            `bgopt' `graph_opts'
    }
end

// =============================================================================
// Mata Implementation of the NNS Core
// =============================================================================
version 16.0
mata:

// Median calculator
real scalar nns_median(real colvector v)
{
    real colvector sorted
    real scalar n, mid
    sorted = sort(v, 1)
    n = rows(sorted)
    if (n == 0) return(.)
    if (n - 2 * floor(n / 2) == 1) {
        return(sorted[(n+1)/2])
    }
    else {
        mid = n / 2
        return((sorted[mid] + sorted[mid+1]) / 2)
    }
}

// Simple Mean calculator.  The quad-precision sum keeps the mean, and so the
// partition, from depending on the sort order of the data.
real scalar nns_mean(real colvector v)
{
    if (rows(v) == 0) return(.)
    return(quadsum(v) / rows(v))
}

// Center chosen by noise(): mean or median
real scalar nns_center(real colvector v, string scalar noise)
{
    if (noise == "median") return(nns_median(v))
    return(nns_mean(v))
}

// Two values of v closer than this differ only by rounding in a computed mean
real scalar nns_roundoff(real colvector v)
{
    return(8 * epsilon(max(abs(v))))
}

// Simple Linear Regression (returns intercept, slope)
real rowvector nns_fast_lm(real colvector x, real colvector y)
{
    real scalar b, a, mx, my, var_x
    real colvector diff_x, diff_y
    real rowvector res

    mx = nns_mean(x)
    my = nns_mean(y)
    diff_x = x :- mx
    diff_y = y :- my
    var_x = sum(diff_x :* diff_x)
    if (var_x == 0) {
        b = 0
    }
    else {
        b = sum(diff_x :* diff_y) / var_x
    }
    a = my - b * mx

    res = J(1, 2, .)
    res[1] = a
    res[2] = b
    return(res)
}

// Merge points that share an x value: one point per distinct x, with y the
// average weighted by w.  Values of x within tol of each other differ only by
// rounding and count as equal.  With needmap, map holds the weights that turn
// ry into ury; it is skipped otherwise because it can be large.
void nns_consolidate(real colvector rx, real colvector ry, real colvector w,
                     real scalar tol, real colvector urx, real colvector ury,
                     real colvector uw, real scalar needmap, real matrix map)
{
    real colvector idx, sx, sy, sw
    real scalar i, first, n, count

    idx = order((rx, ry), (1, 2))
    sx = rx[idx]
    sy = ry[idx]
    sw = w[idx]
    n = rows(sx)

    urx = J(n, 1, .)
    ury = J(n, 1, .)
    uw  = J(n, 1, .)
    map = J(needmap ? n : 0, needmap ? n : 0, 0)
    count = 0
    first = 1
    for (i = 1; i <= n; i++) {
        if (i == n || sx[min((i + 1, n))] - sx[first] > tol) {
            count = count + 1
            urx[count] = sx[first]
            uw[count]  = quadsum(sw[|first \ i|])
            ury[count] = quadsum(sw[|first \ i|] :* sy[|first \ i|]) / uw[count]
            if (needmap) map[count, idx[|first \ i|]'] = (sw[|first \ i|] / uw[count])'
            first = i + 1
        }
    }

    urx = urx[|1 \ count|]
    ury = ury[|1 \ count|]
    uw  = uw[|1 \ count|]
    if (needmap) map = map[|1, 1 \ count, n|]
}

// Weights on y of the least-squares prediction at x0 from the rows in mask
real colvector nns_lm_weights(real colvector x, real colvector mask, real scalar x0)
{
    real scalar n, mx, sxx

    n = sum(mask)
    mx = quadsum(x :* mask) / n
    sxx = quadsum(mask :* (x :- mx):^2)
    if (sxx == 0) return(mask / n)
    return(mask :* (1 / n :+ (x0 - mx) * (x :- mx) / sxx))
}

// Endpoint Y estimation
real scalar nns_endpoint_y(real colvector x, real colvector y, real colvector rp_x,
                           real scalar low, string scalar noise, real scalar tol,
                           real colvector w)
{
    real scalar boundary, reg_range, mid_range, y_boundary_val
    real colvector boundary_mask, mid_mask, y_boundary, x_mid, y_mid, boundary_y_val
    real rowvector fit_boundary, fit_mid

    if (low) {
        boundary = min(x)
        reg_range = min(rp_x)
    }
    else {
        boundary = max(x)
        reg_range = max(rp_x)
    }
    mid_range = nns_mean((boundary \ reg_range))

    if (low) {
        boundary_mask = (x :<= reg_range + tol)
        mid_mask = (x :<= mid_range + tol)
    }
    else {
        boundary_mask = (x :>= reg_range - tol)
        mid_mask = (x :>= mid_range - tol)
    }

    y_boundary = select(y, boundary_mask)
    y_mid = select(y, mid_mask)
    x_mid = select(x, mid_mask)

    if (rows(uniqrows(x_mid)) > 1 && rows(y_boundary) > 5) {
        fit_boundary = nns_fast_lm(select(x, boundary_mask), y_boundary)
        fit_mid = nns_fast_lm(x_mid, y_mid)

        w = (nns_lm_weights(x, boundary_mask, boundary) * rows(y_boundary) +
             nns_lm_weights(x, mid_mask, boundary) * rows(y_mid)) / (rows(y_boundary) + rows(y_mid))
        y_boundary_val = fit_boundary[1] + fit_boundary[2] * boundary
        y_boundary_val = (y_boundary_val * rows(y_boundary) + (fit_mid[1] + fit_mid[2] * boundary) * rows(y_mid)) / (rows(y_boundary) + rows(y_mid))
        return(y_boundary_val)
    }

    // Too little data for the local fits: use the observations at the boundary
    w = (x :== boundary) / sum(x :== boundary)
    boundary_y_val = select(y, x :== boundary)
    return(nns_center(boundary_y_val, noise))
}

// Main NNS Regression Mata wrapper
void nns_reg_mata(string scalar depvar, string scalar indepvar, string scalar touse,
                  real scalar order, real scalar minobs, string scalar noise, string scalar partition,
                  string scalar b_name, string scalar knots_name, string scalar knotmat_name,
                  string scalar fail_name, string scalar depth_name, string scalar ngroups_name,
                  string scalar wvars, string scalar map_name, real scalar exactv)
{
    real colvector w_lo, w_hi
    real matrix map1, map2, T, C, W

    real colvector x, y, id, open, children, idx, xg, yg, side, u, groups
    real scalar N, depth, depth_used, nextid, i, K, tolx, toly
    real colvector rp_x, rp_y, rp_n, px, py, pn
    real scalar min_x, max_x, min_y, max_y
    real colvector combined_x, combined_y, sorted_x, sorted_y, sorted_w
    real colvector knots, okpts
    string scalar knots_str
    real colvector rise, run, slope, beta
    real scalar alpha, M
    real matrix b_nns

    // Load data from Stata
    x = st_data(., indepvar, touse)
    y = st_data(., depvar, touse)
    N = rows(x)

    // Degenerate support: the partition needs at least a few distinct
    // regressor values to form quadrants.  Report a friendly message.
    if (rows(uniqrows(x)) < 3) {
        st_local(fail_name, "the regressor has fewer than 3 distinct values in the estimation sample")
        return
    }

    tolx = nns_roundoff(x)
    toly = nns_roundoff(y)

    // Recursive partition.  Order 1 is the full sample as one group; each
    // higher order splits every group that holds more than minobs
    // observations.  A split sends an observation to one of up to four new
    // groups (two with xonly), and values equal to the center go to the lower
    // side.  New groups take identifiers from a running counter, so no two
    // groups can share one.  A group whose observations all fall on the same
    // side of the center cannot be split and stays as it is.
    id = J(N, 1, 1)
    nextid = 1
    open = 1
    depth_used = 1
    for (depth = 2; depth <= order; depth++) {
        children = J(0, 1, .)
        for (i = 1; i <= rows(open); i++) {
            idx = selectindex(id :== open[i])
            if (rows(idx) <= minobs) continue
            xg = x[idx]
            yg = y[idx]
            side = 1 :+ (xg :> nns_center(xg, noise) + tolx)
            if (partition == "xy") {
                side = side + 2 :* (yg :> nns_center(yg, noise) + toly)
            }
            u = uniqrows(side)
            if (rows(u) < 2) continue
            id[idx] = nextid :+ side
            children = children \ (nextid :+ u)
            nextid = nextid + 4
        }
        if (rows(children) == 0) break
        depth_used = depth
        open = children
    }

    // One regression point per final group: its center in x and y
    groups = uniqrows(id)
    K = rows(groups)
    rp_x = J(K, 1, .)
    rp_y = J(K, 1, .)
    rp_n = J(K, 1, .)
    for (i = 1; i <= K; i++) {
        idx = selectindex(id :== groups[i])
        rp_x[i] = nns_center(x[idx], noise)
        rp_y[i] = nns_center(y[idx], noise)
        rp_n[i] = rows(idx)
    }
    st_local(depth_name, strofreal(depth_used))
    st_local(ngroups_name, strofreal(K))

    // Merge regression points that share an x value, weighting by group size
    nns_consolidate(rp_x, rp_y, rp_n, tolx, px=., py=., pn=., exactv, map1=.)

    // Boundary points at the smallest and largest x
    min_x = min(x)
    max_x = max(x)
    min_y = nns_endpoint_y(x, y, px, 1, noise, tolx, w_lo=.)
    max_y = nns_endpoint_y(x, y, px, 0, noise, tolx, w_hi=.)

    // Combine all points
    combined_x = (min_x \ max_x \ px)
    combined_y = (min_y \ max_y \ py)

    // Guard: drop any candidate regression point with a missing coordinate
    // so a degenerate partition cannot propagate missing values into e(b)
    okpts = (combined_x :< .) :& (combined_y :< .)
    combined_x = select(combined_x, okpts)
    combined_y = select(combined_y, okpts)

    // A boundary point can fall on a regression point; average them
    nns_consolidate(combined_x, combined_y, J(rows(combined_x), 1, 1), tolx,
                    sorted_x=., sorted_y=., sorted_w=., exactv, map2=.)

    // If consolidation collapses to a single fit point, the segment
    // construction below has no run to work with; report cleanly.
    if (rows(sorted_x) < 2) {
        st_local(fail_name, "the partition produced fewer than two distinct fit points; the regressor may be nearly constant")
        return
    }
    sorted_x[1] = min_x
    sorted_x[rows(sorted_x)] = max_x

    // The interior knots are sorted_x[2..M+1] where M = rows(sorted_x) - 2
    M = rows(sorted_x) - 2
    if (M > 0) {
        knots = sorted_x[2..M+1]
        knots_str = ""
        for (i = 1; i <= M; i++) {
            // %21.0g keeps full precision at any scale of x; sprintf()
            // follows -set dp-, so turn a decimal comma back into a
            // period before the knots go into gen expressions
            knots_str = knots_str + " " +
                subinstr(strtrim(sprintf("%21.0g", knots[i])), ",", ".")
        }
        st_local(knots_name, strtrim(knots_str))
        st_matrix(knotmat_name, knots)
    }
    else {
        st_local(knots_name, "")
    }

    // Compute coefficients for connect method
    // slopes are dy/dx
    rise = sorted_y[2..rows(sorted_y)] - sorted_y[1..rows(sorted_y)-1]
    run = sorted_x[2..rows(sorted_x)] - sorted_x[1..rows(sorted_x)-1]
    slope = J(rows(run), 1, 0)
    for (i = 1; i <= rows(run); i++) {
        if (run[i] == 0) {
            slope[i] = 0
        }
        else {
            slope[i] = rise[i] / run[i]
        }
    }

    // constant alpha
    alpha = sorted_y[1] - slope[1] * sorted_x[1]

    // beta
    beta = J(rows(slope), 1, 0)
    beta[1] = slope[1]
    for (i = 2; i <= rows(slope); i++) {
        beta[i] = slope[i] - slope[i-1]
    }

    // construct b_nns matrix (row vector)
    b_nns = (beta' , alpha)
    st_matrix(b_name, b_nns)

    // The coefficients as a linear map of the group centers and the two
    // boundary points: b = C * T * (centers \ low end \ high end).  Used
    // only when the weights on y do not depend on y.
    if (exactv) {
        T = map2 * ((J(2, K, 0), I(2)) \ (map1, J(rows(map1), 2, 0)))
        W = J(M + 1, M + 2, 0)                       // slopes from points
        for (i = 1; i <= M + 1; i++) W[i, (i, i + 1)] = (-1, 1) / run[i]
        C = W \ J(1, M + 2, 0)
        for (i = 2; i <= M + 1; i++) C[i, .] = W[i, .] - W[i - 1, .]
        C[M + 2, .] = -sorted_x[1] * W[1, .]
        C[M + 2, 1] = C[M + 2, 1] + 1
        st_matrix(map_name, C * T)
        for (i = 1; i <= K; i++) id[selectindex(id :== groups[i])] = J(rp_n[i], 1, -i)
        st_store(., tokens(wvars), touse, (-id, w_lo, w_hi))
    }
}

// Matrix R with R * R' = inverse of X'X, so that the hat matrix is Z * Z' for
// Z = X * R.  Directions that X does not span are left out.
real matrix nns_rootinv(real matrix X)
{
    real matrix XX, Q
    real rowvector L, d, keep

    XX = quadcross(X, X)
    d = sqrt(diagonal(XX))'
    d = 1 :/ (d + (d :== 0))
    symeigensystem(d' :* XX :* d, Q = ., L = .)
    keep = selectindex(L :> 1e-12 * max(L))
    return((d' :* Q[., keep]) :/ sqrt(L[keep]))
}

// Number of observations, or of clusters, without which part of the spline
// could not be estimated.  The fit passes through them, whatever their y.
real scalar nns_exactfit(string scalar touse, string scalar xvars, string scalar clvar)
{
    real matrix X, Z, info
    real colvector h, c, p, i
    real scalar g, count

    X = st_data(., tokens(xvars), touse)
    X = X, J(rows(X), 1, 1)
    Z = X * nns_rootinv(X)
    h = rowsum(Z:^2)
    if (clvar == "") return(sum(h :> 1 - 1e-10))
    c = st_data(., clvar, touse)
    p = order(c, 1)
    info = panelsetup(c[p], 1)
    count = 0
    for (g = 1; g <= rows(info); g++) {
        i = p[|info[g, 1] \ info[g, 2]|]
        if (sum(h[i]) < 1 - 1e-10) continue
        count = count + (max(symeigenvalues(quadcross(Z[i, .], Z[i, .]))) > 1 - 1e-10)
    }
    return(count)
}

// Residuals for vce(hc3): each residual is divided by one minus its leverage
// or, with clusters, the residuals of cluster g are multiplied by the inverse
// of I - H(g), where H(g) is the block of the hat matrix for that cluster.
// The result is the residual from a fit that leaves out the observation or the
// cluster.  Where that fit does not exist, because the observation or cluster
// alone supports part of the curve, its residual there is zero.  V_name
// receives the covariance matrix of the least-squares fit.
void nns_hc3(string scalar touse, string scalar xvars, string scalar uvar,
             string scalar clvar, string scalar outvar, string scalar V_name)
{
    real matrix X, R, Z, Zg, A, Q, M, V, info
    real colvector u, v, h, c, p, i, sg, zu, w
    real rowvector L, keep
    real scalar g, k

    X = st_data(., tokens(xvars), touse)
    X = X, J(rows(X), 1, 1)
    u = st_data(., uvar, touse)
    R = nns_rootinv(X)
    Z = X * R
    k = cols(Z)
    if (clvar == "") {
        h = rowsum(Z:^2)
        i = h :> 1 - 1e-10
        v = (1 :- i) :* u :/ (1 :- h :* (1 :- i))
        M = quadcross(Z, v:^2, Z)
    }
    else {
        c = st_data(., clvar, touse)
        p = order(c, 1)
        info = panelsetup(c[p], 1)
        v = J(rows(X), 1, 0)
        M = J(k, k, 0)
        for (g = 1; g <= rows(info); g++) {
            i = p[|info[g, 1] \ info[g, 2]|]
            Zg = Z[i, .]
            A = quadcross(Zg, Zg)
            zu = quadcross(Zg, u[i])
            if (trace(A) < .5) w = cholsolve(I(k) - A, zu)
            else {
                symeigensystem(A, Q = ., L = .)
                keep = selectindex(L :< 1 - 1e-10)
                w = Q[., keep] * ((Q[., keep]' * zu) :/ (1 :- L[keep])')
            }
            v[i] = u[i] + Zg * w
            sg = quadcross(Zg, v[i])
            M = M + sg * sg'
        }
    }
    st_store(., outvar, touse, v)
    V = R * M * R'
    st_matrix(V_name, (V + V') / 2)
}

// Covariance of the connected fit given x: map * (B' Omega B) * map', where
// the columns of B are the group averages and the two boundary points.
void nns_exact_v(string scalar touse, string scalar wvars, string scalar map_name,
                 string scalar uvar, string scalar clvar, string scalar vcetype,
                 real scalar s2, real scalar df, string scalar V_name)
{
    real matrix Z, D, A, Q, S, V, info
    real colvector g, u, om, idx, c, cg, ug
    real scalar K, N, i, j, G, r

    Z = st_data(., tokens(wvars), touse)
    g = Z[., 1]
    D = Z[., (2, 3)]
    A = st_matrix(map_name)
    u = st_data(., uvar, touse)
    N = rows(u)
    K = max(g)

    if (clvar == "") {
        if (vcetype == "") om = J(N, 1, s2)
        else om = u:^2 * (vcetype == "hc3" ? 1 : N / df)
        Q = J(K + 2, K + 2, 0)
        for (i = 1; i <= K; i++) {
            idx = selectindex(g :== i)
            Q[i, i] = quadsum(om[idx]) / rows(idx)^2
            for (j = 1; j <= 2; j++) {
                Q[i, K + j] = quadsum(om[idx] :* D[idx, j]) / rows(idx)
                Q[K + j, i] = Q[i, K + j]
            }
        }
        Q[|K + 1, K + 1 \ K + 2, K + 2|] = quadcross(D, om, D)
    }
    else {
        c = st_data(., clvar, touse)
        G = max(c)
        S = J(G, K + 2, 0)
        for (i = 1; i <= K + 2; i++) {
            idx = (i <= K ? selectindex(g :== i) : (1::N))
            ug = (i <= K ? u[idx] / rows(idx) : u :* D[., i - K])
            cg = c[idx]
            j = 0
            Z = sort((cg, ug), 1)
            info = panelsetup(Z, 1)
            for (r = 1; r <= rows(info); r++) {
                S[Z[info[r, 1], 1], i] = quadsum(Z[|info[r, 1], 2 \ info[r, 2], 2|])
            }
        }
        Q = quadcross(S, S) * (vcetype == "hc3" ? 1 : (G / (G - 1)) * ((N - 1) / df))
    }
    V = A * Q * A'
    st_matrix(V_name, (V + V') / 2)
}

// Calculate NNS fitted values (Mata helper)
void nns_tents(string scalar xvar, string scalar touse, string scalar knotmat_name,
               real scalar M, string scalar tentvars, string scalar map_name)
{
    // Tent-shaped terms at knots t[2], ..., t[M+2], where t holds the smallest
    // x, the M interior knots, and the largest x.  The tent at t[1] is left
    // out, because regress adds a constant.  The map turns the coefficients
    // d[1..M+1] and the constant c into the first slope, the M changes in
    // slope, and the intercept at x = 0.
    real colvector x, t, h, i
    real matrix T, map, D
    real scalar j, K

    x = st_data(., xvar, touse)
    t = min(x) \ (M > 0 ? st_matrix(knotmat_name) : J(0, 1, .)) \ max(x)
    K = M + 1
    h = t[|2 \ K + 1|] - t[|1 \ K|]
    T = J(rows(x), K, 0)
    for (j = 1; j <= K; j++) {
        i = (j < K ? selectindex((x :>= t[j]) :& (x :< t[j + 1])) :
                     selectindex((x :>= t[j]) :& (x :<= t[j + 1])))
        if (rows(i) == 0 | cols(i) == 0) continue
        T[i, j] = (x[i] :- t[j]) / h[j]
        if (j > 1) T[i, j - 1] = (t[j + 1] :- x[i]) / h[j]
    }
    st_store(., tokens(tentvars), touse, T)

    D = J(K, K + 1, 0)
    for (j = 1; j <= K; j++) {
        D[j, j] = 1 / h[j]
        if (j > 1) D[j, j - 1] = -1 / h[j]
    }
    map = J(K + 1, K + 1, 0)
    map[1, .] = D[1, .]
    for (j = 2; j <= K; j++) map[j, .] = D[j, .] - D[j - 1, .]
    map[K + 1, .] = -t[1] :* D[1, .]
    map[K + 1, K + 1] = 1
    st_matrix(map_name, map)
}

// Square root of a variance; rounding can leave a zero variance negative
real scalar nns_root(real scalar v)
{
    return(v < 0 ? 0 : sqrt(v))
}

// Fitted value and standard error at each point in column 1 of F_name, which
// lists the smallest x, the knots, and the largest x, from the current e(b)
// and e(V)
void nns_fitted_now(string scalar F_name)
{
    real matrix F, V
    real rowvector b, a
    real scalar i, j, M

    F = st_matrix(F_name)
    b = st_matrix("e(b)")
    V = st_matrix("e(V)")
    M = rows(F) - 2
    for (i = 1; i <= M + 2; i++) {
        a = J(1, M + 2, 0)
        a[1] = F[i, 1]
        for (j = 1; j <= M; j++) a[j + 1] = max((0, F[i, 1] - F[j + 1, 1]))
        a[M + 2] = 1
        F[i, 2] = a * b'
        F[i, 3] = (rows(V) > 0 ? nns_root(a * V * a') : .)
    }
    st_replacematrix(F_name, F)
}

void nns_slopes_now(string scalar S_name)
{
    // Slopes and standard errors of the segments from the current e(b) and
    // e(V), which a prefix such as bootstrap may have replaced
    real matrix S, V
    real rowvector b, a
    real scalar s

    S = st_matrix(S_name)
    b = st_matrix("e(b)")
    V = st_matrix("e(V)")
    for (s = 1; s <= rows(S); s++) {
        a = J(1, cols(b), 0)
        a[|1 \ s|] = J(1, s, 1)
        S[s, 3] = a * b'
        S[s, 4] = (rows(V) > 0 ? nns_root(a * V * a') : .)
    }
    st_replacematrix(S_name, S)
}

void nns_calc_fitted(string scalar sp_vars, string scalar b_name, string scalar touse, string scalar y_hat_var)
{
    real matrix X_spline
    real rowvector b
    real colvector y_hat
    string rowvector vars

    vars = tokens(sp_vars)
    X_spline = st_data(., vars, touse)
    X_spline = X_spline , J(rows(X_spline), 1, 1) // add constant column

    b = st_matrix(b_name)
    y_hat = X_spline * b'

    st_store(., y_hat_var, touse, y_hat)
}

// Build the per-segment slope matrix: [x_lo, x_hi, slope, se, n], one row per
// segment.  Slope in segment s is the cumulative sum of the first s spline
// coefficients (first-segment slope plus the changes at earlier knots); its
// standard error is a' V a for the cumulative selector a, the matrix analogue
// of the lincom the article performs by hand.
void nns_build_segments(string scalar touse, string scalar xvar, string scalar outname)
{
    real colvector x, knots
    real matrix b, V, out
    real scalar M, s, i, xmin, xmax, lo, hi
    real rowvector a

    x = st_data(., xvar, touse)
    xmin = min(x)
    xmax = max(x)
    b = st_matrix("e(b)")   // 1 x (M+2): [indepvar, knot1..knotM, _cons]
    V = st_matrix("e(V)")   // (M+2) x (M+2), or empty if none was posted

    M = cols(b) - 2
    if (M > 0) knots = st_matrix("e(knotmat)")
    else knots = J(0, 1, .)

    out = J(M + 1, 5, .)
    for (s = 1; s <= M + 1; s++) {
        if (s == 1) lo = xmin
        else lo = knots[s - 1]
        if (s == M + 1) hi = xmax
        else hi = knots[s]

        a = J(1, cols(b), 0)
        for (i = 1; i <= s; i++) a[i] = 1

        out[s, 1] = lo
        out[s, 2] = hi
        out[s, 3] = (a * b')[1, 1]
        if (rows(V) > 0) out[s, 4] = nns_root(a * V * a')
        if (s < M + 1) out[s, 5] = sum((x :>= lo) :& (x :< hi))
        else out[s, 5] = sum((x :>= lo) :& (x :<= hi))
    }
    st_matrix(outname, out)
}

end
