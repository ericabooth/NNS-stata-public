*! version 1.7.0  26dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! nnsreg: Nonlinear Nonparametric Statistics using Partial Moments in Stata
*! Support: eric.a.booth@gmail.com
* Versions
* 1.7.0  26dec2026  order(cv) chooses the order by cross-validation.
* 1.6.0  25dec2026  The output is the table of segments, and coefficients adds
*                   the table of changes in slope.  Decimals stored as float are
*                   read as exact decimals.  The legend is below the graph.
*                   Results can differ from 1.5.0 with decimal values, with
*                   whole numbers above 2^24 stored as float, with
*                   partition(xy), with vce(), and when the regressor has
*                   extreme values or is far from zero compared with its range.
*                   e(rank) can differ when the regressor has much larger
*                   values than the outcome.
* 1.5.0  23dec2026  partition(xonly) and order(4) are the defaults.  Standard
*                   errors and vce() for method(connect); vce(hc3); options
*                   fitted, slopeplot, basis(), noheader, and notable; knots in
*                   e(knotlist).  Results differ from 1.4.0, whose defaults
*                   were partition(xy) and order(3) and which also added a point
*                   halfway between the two middle regression points.
* 1.4.0  22dec2026  Every group has its own identifier, and regression points
*                   with the same x are merged.  nnsreg alone redisplays the
*                   results, so the bootstrap prefix works; e(order_used) and
*                   e(N_groups).  Results can differ from 1.3.3 at order(3) and
*                   above and with tied values.
* 1.3.3  09nov2026  Works with set dp comma.  The graph uses the colors of the
*                   graph scheme; option tx2036style.
* 1.3.2  18jul2026  First version on GitHub, with minobs(), level(), vce(),
*                   slopes, knotlines, e(segments), and e(knotmat).

program define nnsreg, eclass
    version 16.0
    if replay() {
        if "`e(cmd)'" != "nnsreg" error 301
        syntax [, Level(cilevel) COEFficients SLOPes FITted NOHEader NOTABle ///
            SLOPEPlot KNOTLines tx2036style graph_opts(string asis) ]
        // slopeplot on its own draws the graph and prints nothing
        tempname rtable
        if "`slopeplot'" == "" | "`coefficients'`slopes'`fitted'" != "" {
            nnsreg_display, level(`level') `coefficients' `slopes' `fitted' ///
                `noheader' `notable' rtable(`rtable')
        }
        if "`slopeplot'" != "" {
            nnsreg_slopeplot, level(`level') `knotlines' `tx2036style' ///
                graph_opts(`graph_opts')
        }
        nnsreg_rtable, level(`level') `coefficients' rtable(`rtable')
        exit
    }
    local nns_cmdline "nnsreg `0'"
    syntax varlist(min=2 max=2 numeric) [if] [in] [, ///
        ORDer(passthru) ///
        NOIse(string) ///
        METHod(string) ///
        PARTition(string) ///
        MINobs(integer 8) ///
        Level(cilevel) ///
        vce(passthru) ///
        COEFficients ///
        SLOPes ///
        FITted ///
        NOHEader ///
        NOTABle ///
        NOPlot ///
        SLOPEPlot ///
        KNOTLines ///
        tx2036style ///
        graph_opts(string asis) ///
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
    // order(#), or order(cv [, suboptions]) for the order that
    // cross-validation chooses in step 2
    local usecv = 0
    local cvopts ""
    // syntax treats order(), as from an undefined macro, as no option
    if `"`order'"' == "" & regexm(`"`nns_cmdline'"', "[ ,)]ord(e|er)?\(\)") {
        di as error "order() must be a positive integer or cv"
        exit 198
    }
    if `"`order'"' == "" local order 4
    else {
        local typed = substr(`"`order'"', 7, length(`"`order'"') - 7)
        gettoken first cvopts : typed, parse(" ,")
        if `"`first'"' == "cv" local usecv = 1
        else {
            capture nnsreg_order typed, `order'
            if _rc {
                di as error "order() must be a positive integer or cv"
                exit 198
            }
            local order `typed'
        }
    }
    // The coefficients belong to the segments, so replications that choose
    // orders of their own cannot be combined
    local prefix `c(prefix)'
    local resample bootstrap jackknife permute
    local prefix : list prefix & resample
    if `usecv' & "`prefix'" != "" {
        di as error "{p 0 4 2}order(cv) is not allowed with bootstrap, jackknife, or permute, because every replication would choose its own order and could have other segments; type the chosen order as a number, such as order(5){p_end}"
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
        local vcebody = strtrim(substr(`"`vce'"', 5, length(`"`vce'"') - 5))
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
    // name clash fails fast instead of after the fit.  A reserved word, such as
    // _b, passes the first test.
    if "`generate'" != "" {
        confirm new variable `generate'
        nnsreg_newname `generate'
    }
    // The first two segment variables of basis() always exist; order(cv) takes
    // long, so a clash with their names should stop it before it starts.
    if `usecv' & "`basis'" != "" {
        confirm new variable `basis'1 `basis'2
        if inlist("`generate'", "`basis'1", "`basis'2") {
            di as error "generate() and basis() would create the same variable, `generate'"
            exit 110
        }
    }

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

    // order(cv): choose the order by cross-validation, with the same
    // settings and the same observations as the fit below
    if `usecv' {
        if "`basis'" != "" {
            confirm new variable `basis'1
            nnsreg_newname `basis'1
        }
        tempname cvtable
        nnsreg_cv `depvar' `indepvar' `touse' `noise' `method' `partition' `minobs' `cvopts'
        matrix `cvtable' = r(table)
        local order = r(order)
        local cv_folds = r(folds)
        local cv_repeats = r(repeats)
    }

    // 3. Run partitioning and compute knots and NNS coefficients in Mata
    tempname b_nns knotmat pointmap rounding grid floaterr
    tempvar gid w_lo w_hi sp_1
    quietly gen double `sp_1' = `indepvar' if `touse'
    foreach v in gid w_lo w_hi {
        quietly gen double ``v'' = 0 if `touse'
    }
    local knots ""
    local nnsfail ""
    local order_used ""
    local n_groups ""
    mata: nns_reg_mata("`depvar'", "`indepvar'", "`sp_1'", "`touse'", `order', `minobs', "`noise'", "`partition'", "`b_nns'", "knots", "`knotmat'", "nnsfail", "order_used", "n_groups", "`gid' `w_lo' `w_hi'", "`pointmap'", `exactv', "`rounding'", "`grid'", "`floaterr'")

    // Degenerate support (near-constant regressor, or a partition that
    // collapses to a single point) is reported by the Mata core as a
    // friendly message rather than an opaque subscript error.
    if "`nnsfail'" != "" {
        di as error "{p 0 4 2}`nnsfail'{p_end}"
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
        // with str as the stub, for example, the names are reserved words
        nnsreg_newname `basis'1
    }

    // Temporary variables for spline basis.  An observation that differs only
    // by rounding from a knot, or from the smallest or largest x, is placed
    // there.  sp_1 already has the values without the rounding error of float
    // storage, if nns_multiples() found one.
    if `num_knots' > 0 mata: nns_at_knots("`sp_1'", "`touse'", "`knotmat'", "`rounding'")
    local sp_vars `sp_1'
    local coef_names `indepvar'

    forvalues j = 1/`num_knots' {
        tempvar sp_`=`j'+1'
        quietly gen double `sp_`=`j'+1'' = cond(`sp_1' > `knotmat'[`j', 1], `sp_1' - `knotmat'[`j', 1], 0) if `touse'
        local sp_vars `sp_vars' `sp_`=`j'+1''
        local coef_names `coef_names' knot`j'
    }

    // 5. Fit the linear spline by least squares.  For method(ols) this is the
    // reported fit.  For method(connect) it supplies the residuals, the error
    // variance, and the degrees of freedom for the standard errors.  Earlier
    // e() results are held until the end, so a call that stops with an error,
    // also one in graph_opts(), leaves them in place.
    //
    // regress runs on a local basis with one tent-shaped term per knot: 1 at
    // that knot, falling to 0 at the knots on either side.  It describes the
    // same curves as the spline terms above, but its terms stay far from
    // collinear when the regressor is very skewed or has an extreme value,
    // where regress would drop some of the spline terms.  The matrix made
    // by nns_tents() turns its coefficients into the first slope and the
    // changes in slope.
    // With partition(xy), the observations may be unable to tell the slopes
    // on the two sides of a knot apart.  nns_tents() then builds the terms
    // without that knot, whose change in slope is 0, and fills the terms that
    // are left over with zeros, which regress omits.  When values of x nearly
    // coincide, the terms can still be almost collinear.  Then values closer
    // to each other or to a knot than some share of the distance between the
    // knots count as equal: 1/10,000, or as much more as it takes.  A share
    // of 1 leaves a straight line, so the last round always succeeds.
    //
    // The matrix tpoints has the values of these terms at the smallest x, the
    // knots, and the largest x.  It gives the covariance matrix of the fitted
    // values there, from which the standard errors in the tables come.
    local tents ""
    forvalues j = 1/`=`num_knots' + 1' {
        tempvar tent_`j'
        quietly gen double `tent_`j'' = 0 if `touse'
        local tents `tents' `tent_`j''
    }
    tempname tmap tpoints
    local n_tents ""
    mata: nns_tents("`sp_1'", "`touse'", "`knotmat'", "`rounding'", `num_knots', "`tents'", "`tmap'", "`tpoints'", "n_tents", .)

    tempname prior
    _estimates hold `prior', restore nullok
    quietly regress `depvar' `tents' if `touse'
    foreach near in 0 .0001 .001 .01 .1 1 {
        if e(N) - e(df_r) == `n_tents' + 1 continue, break
        mata: nns_tents("`sp_1'", "`touse'", "`knotmat'", "`rounding'", `num_knots', "`tents'", "`tmap'", "`tpoints'", "n_tents", `near')
        quietly regress `depvar' `tents' if `touse'
    }
    // ordinary variances of the fitted values at the same points, the scale
    // on which nns_rank() judges the variances of vce()
    tempname V_ord
    matrix `V_ord' = `tpoints' * e(V) * `tpoints''
    // Residual degrees of freedom of the spline, taken before any vce() is
    // applied: with clustered errors, regress sets e(df_r) to the number of
    // clusters less one, and e(rank) can be limited by the clusters as well.
    local dfres = e(df_r)
    // Knots that the data cannot use: coefficients less those estimated
    local n_noid = `num_knots' + 2 - (e(N) - e(df_r))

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
    if `"`vce'"' != "" & !`ishc3' {
        mata: st_local("n_exact", strofreal(nns_exactfit("`touse'", "`tents'", "`cl'")))
    }
    if `ishc3' {
        // residuals adjusted for leverage, by observation or by cluster
        tempvar u_raw u_hc3
        tempname V_hc3
        quietly predict double `u_raw' if `touse', residuals
        quietly gen double `u_hc3' = 0 if `touse'
        mata: st_local("n_exact", strofreal(nns_hc3("`touse'", "`tents'", "`u_raw'", "`cl'", "`u_hc3'", "`V_hc3'")))
    }
    if `ishc3' {
        // The covariance matrix comes from nns_hc3().  regress accepts
        // vce(hc3 clustvar) only in Stata 18 or later, and its vce(hc3) has no
        // standard errors when one observation alone supports part of the
        // curve, so it runs with vce(robust) or vce(cluster clustvar) here.
        if "`clustvar'" != "" quietly regress `depvar' `tents' if `touse', vce(cluster `clustvar')
        else quietly regress `depvar' `tents' if `touse', vce(robust)
        local vnames : colfullnames e(V)
        matrix colnames `V_hc3' = `vnames'
        matrix rownames `V_hc3' = `vnames'
        mata: nns_bound_v("`V_hc3'")
        ereturn repost V = `V_hc3'
        ereturn local vce "hc3"
        ereturn local vcetype "Robust HC3"
    }
    else if "`vceopt'" != "" {
        quietly regress `depvar' `tents' if `touse', `vceopt'
    }
    if `"`vce'"' != "" {
        // regress and test drop slopes when the variances are very small
        // numbers, as with an outcome in very large units
        tempname b_now V_now
        matrix `b_now' = e(b)
        matrix `V_now' = e(V)
        mata: st_local("F", strofreal(nns_F("`b_now'", "`V_now'"), "%21x"))
        ereturn scalar F = `F'
    }
    local df_m = e(df_m)
    local df_r = e(df_r)
    local r2_ols = e(r2)
    local rmse_ols = e(rmse)

    if "`clustvar'" != "" {
        if e(N_clust) < 2 {
            di as error "vce(`=cond(`ishc3', "hc3", "cluster")' `clustvar') needs at least 2 clusters in the estimation sample"
            exit 2001
        }
    }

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
            tempname V_nns V_points
            tempvar u_ols
            if `ishc3' quietly gen double `u_ols' = `u_hc3' if `touse'
            else quietly predict double `u_ols' if `touse', residuals
            mata: nns_exact_v("`touse'", "`gid' `w_lo' `w_hi'", "`pointmap'", "`u_ols'", "`cl'", "`vcetype_l'", `s2_ols', `dfres', "`V_nns'", "`V_points'")
            matrix colnames `V_nns' = `coef_names' _cons
            matrix rownames `V_nns' = `coef_names' _cons
            mata: nns_bound_v("`V_nns'")
            ereturn repost b = `b_nns' V = `V_nns', rename
            // like regress, rank 0 when e(V) is zero because the fit is perfect
            ereturn scalar rank = cond(`s2_ols' > 0, `num_knots' + 2, 0)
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
        tempname b_ols V_ols V_points
        matrix `b_ols' = e(b)
        matrix `V_ols' = e(V)
        matrix `V_points' = `tpoints' * `V_ols' * `tpoints''
        matrix `b_ols' = `b_ols' * `tmap''
        matrix `V_ols' = `tmap' * `V_ols' * `tmap''
        matrix `V_ols' = (`V_ols' + `V_ols'') / 2
        matrix colnames `b_ols' = `coef_names' _cons
        matrix colnames `V_ols' = `coef_names' _cons
        matrix rownames `V_ols' = `coef_names' _cons
        mata: nns_bound_v("`V_ols'")
        ereturn repost b = `b_ols' V = `V_ols', rename
    }

    // Rank of e(V), when vce() is specified.  Rounding can hide a lower rank,
    // so apply what is known about it as well: a clustered matrix is a sum of
    // one term per cluster, for least squares without HC3 these terms add up
    // to zero, and an observation or cluster that alone supports part of a
    // least-squares fit has no residual, which lowers the rank by one.  Like
    // regress, give no F statistic if the rank is below the number of
    // coefficients, or if there are not more clusters than coefficients.
    local k_used = `N' - `dfres'
    if `"`vce'"' != "" {
        local rank = `k_used'
        // Largest variance that rounding alone can cause, relative to the
        // ordinary variance: the outcome has a rounding error in proportion to
        // its size, and the least-squares fit has one in proportion to the
        // standard deviation of the outcome that grows with the sample
        quietly summarize `depvar' if `touse'
        local yround = `N' * c(epsdouble)^2 * ((10 * max(abs(r(min)), abs(r(max))))^2 + (2 * `N' * r(sd))^2) / `rmse_ols'^2
        mata: st_local("rank", strofreal(min((`rank', nns_rank("`V_points'", "`V_ord'", `yround')))))
        if "`method'" == "ols" local rank = min(`rank', `k_used' - `n_exact')
        local noF = 0
        if "`clustvar'" != "" {
            local rank = min(`rank', e(N_clust) - ("`method'" == "ols" & !`ishc3'))
            local noF = e(N_clust) <= `k_used'
        }
        ereturn scalar rank = `rank'
        ereturn scalar df_m = max(`rank' - 1, 0)
        if `rank' < `k_used' | `noF' ereturn scalar F = .
    }
    else if "`method'" == "ols" {
        // ereturn repost takes a small matrix for zero, as with an outcome in
        // very small units
        ereturn scalar rank = cond(e(rss) > 0, `k_used', 0)
    }

    // Covariance matrix of the fitted values at the smallest x, the knots, and
    // the largest x.  The standard errors of slopes and fitted values come from
    // it: e(V) gives them only as differences, which lose their digits when
    // the regressor is far from zero compared with its range, or when one
    // segment is far wider than another.
    capture confirm matrix `V_points'
    if _rc == 0 ereturn hidden matrix V_points = `V_points'

    // regress with vce() leaves e(V_modelbased), the covariance matrix of its
    // own fit under temporary variable names; it does not belong to nnsreg.
    capture confirm matrix e(V_modelbased)
    if _rc == 0 mata: st_matrix("e(V_modelbased)", J(0, 0, .))
    if !missing(e(sum_w)) ereturn hidden scalar sum_w = e(sum_w)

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
    if "`method'" == "ols" & `n_noid' > 0 ereturn hidden scalar N_noid = `n_noid'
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
    ereturn hidden scalar moved = `grid'[1, 1]
    if `grid'[1, 1] > 0 {
        ereturn hidden scalar grid_n = `grid'[1, 2]
        ereturn hidden scalar grid_0 = `grid'[1, 3]
        ereturn hidden scalar grid_e = `grid'[1, 4]
    }
    ereturn hidden scalar floaterr = scalar(`floaterr')

    // Full-precision interior knot locations as a column vector.
    if `num_knots' > 0 {
        matrix colnames `knotmat' = knot
        ereturn matrix knotmat = `knotmat'
    }

    // 8. Per-segment slopes: cumulative sums of the spline coefficients, with
    // standard errors from the covariance matrix of the fitted values at the
    // two ends of each segment.  Same conditional-on-knots caveat as the
    // coefficient standard errors.
    tempname segmat
    mata: nns_build_segments("`touse'", "`sp_1'", "`segmat'")
    matrix colnames `segmat' = x_lo x_hi slope se n

    // Fitted value and standard error at the smallest x, each knot, and the
    // largest x, from the same e(b) and covariance matrix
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

    if `usecv' {
        ereturn local order_select "cv"
        ereturn scalar cv_folds = `cv_folds'
        ereturn scalar cv_repeats = `cv_repeats'
        ereturn matrix cv = `cvtable'
    }

    // 9. Display the table of segments, and any other table asked for
    tempname rtable
    nnsreg_display, level(`level') `coefficients' `slopes' `fitted' ///
        `noheader' `notable' rtable(`rtable')

    // predict after nnsreg runs nnsreg_p.ado; say so now if it is missing
    capture which nnsreg_p
    if _rc {
        capture program list nnsreg_p
        if _rc {
            di as text "{p 0 6 2}note: nnsreg_p.ado was not found on the ado-path, so predict will not run after nnsreg; install the whole package, or keep its files together in a folder on the ado-path.{p_end}"
        }
    }

    // 10. Draw one graph: the slopes, or the data and the fit
    if "`slopeplot'" != "" {
        nnsreg_slopeplot, level(`level') `knotlines' `tx2036style' ///
            graph_opts(`graph_opts')
    }
    else if "`noplot'" == "" {
        tempvar yfit
        quietly gen double `yfit' = .
        mata: nns_calc_fitted("`sp_vars'", "e(b)", "`touse'", "`yfit'")
        nnsreg_fitplot `depvar' `indepvar' `yfit' `touse', `knotlines' ///
            `tx2036style' graph_opts(`graph_opts')
    }

    // 11. Generate fitted values if requested, after everything that can fail.
    // They come from the spline terms still in memory, so neither generate()
    // nor the graph needs predict.
    if "`generate'" != "" {
        quietly gen double `generate' = .
        mata: nns_calc_fitted("`sp_vars'", "e(b)", "`touse'", "`generate'")
        label variable `generate' "NNS fitted values for `depvar' (`method')"
    }

    // One variable per segment for use in another command, such as a
    // regression with covariates: the part of the regressor that lies in the
    // segment.  The coefficients on these variables are the segment slopes.
    // They are defined wherever the regressor is.  In the estimation sample
    // they come from the values used in the fit, where values that count as
    // equal are equal, and elsewhere from values without the same rounding
    // error of float storage.
    if "`basis'" != "" {
        tempname SB
        tempvar x_used
        quietly gen double `x_used' = cond(missing(`sp_1'), `indepvar', `sp_1')
        if `grid'[1, 1] > 0 {
            tempvar x_grid
            local c `grid'[1, 3]
            local p `grid'[1, 2]
            if `p' == 365.2425 {
                // days as parts of calendar years; see nns_nearest()
                local c floor(`indepvar')
                local p (365 + (mod(`c', 4) == 0 & (mod(`c', 100) != 0 | mod(`c', 400) == 0)))
            }
            quietly gen double `x_grid' = `c' + round((`indepvar' - `c') * `p') / `p' if missing(`sp_1')
            quietly replace `x_used' = `x_grid' if missing(`sp_1') & abs(`indepvar' - `x_grid') <= max(`grid'[1, 4], 1.8e-7 * abs(`indepvar'))
        }
        matrix `SB' = e(segments)
        mata: st_local("fmt", nns_limfmt(st_matrix("`SB'")[1, 1] \ st_matrix("`SB'")[., 2], 0))
        forvalues j = 1/`=`num_knots' + 1' {
            quietly gen double `basis'`j' = `x_used'
            if `j' <= `num_knots' {
                quietly replace `basis'`j' = `SB'[`j', 2] if `x_used' > `SB'[`j', 2] & !missing(`x_used')
            }
            if `j' > 1 {
                quietly replace `basis'`j' = max(0, `basis'`j' - `SB'[`j', 1]) if !missing(`x_used')
            }
            local lo = strtrim("`: display `fmt' `SB'[`j', 1]'")
            local hi = strtrim("`: display `fmt' `SB'[`j', 2]'")
            label variable `basis'`j' "`indepvar' from `lo' to `hi'"
        }
        ereturn local basis "`basis'"
    }

    _estimates unhold `prior', not
    nnsreg_rtable, level(`level') `coefficients' rtable(`rtable')
    if "`basis'" != "" & `n_noid' > 0 {
        mata: st_local("sums", nns_joined(st_matrix("`tmap'"), "`basis'"))
        local s = cond(`n_noid' == 1, "", "s")
        di as text "{p 0 6 2}note: the data cannot tell the slopes on the two sides of `n_noid' knot`s' apart, so regress would omit some of the new variables.  Use these sums in their place: `sums'.{p_end}"
    }
    // With clock times, for example, regress loses digits in robust and
    // clustered standard errors: they are off by up to about 5 percent when the
    // times span a day, and useless when they span minutes
    if "`basis'" != "" {
        local last = rowsof(`SB')
        if max(abs(`SB'[1, 1]), abs(`SB'[`last', 2])) > 1e4 * (`SB'[`last', 2] - `SB'[1, 1]) {
            di as text "{p 0 6 2}note: the values of `indepvar' are far from zero compared with their range, so standard errors from another command that uses the new variables can be wrong or missing.  Subtract a constant from `indepvar' first.{p_end}"
        }
    }
end

// Checks the number in order(#) and puts it in a local macro of the caller.
// The results in r() stay, because an if condition may use them.
program define nnsreg_order
    syntax name, order(integer)
    if `order' < 1 exit 198
    c_local `namelist' `order'
end

// Chooses the order by repeated cross-validation, for order(cv).  The sample
// is divided at random into folds, nnsreg is fitted without one fold at a time
// and predicts it, and the squared errors are averaged over the repeats.
program define nnsreg_cv, rclass sortpreserve
    foreach a in y x touse noise method partition {
        gettoken `a' 0 : 0
    }
    gettoken minobs 0 : 0, parse(" ,")
    capture noisily syntax [, ORDers(numlist integer >0 sort) ///
        FOLds(integer 5) REPeats(integer 20) SEED(string) noDOTS]
    if _rc {
        di as error "{p 0 4 2}in order(cv, ...); the suboptions are orders(), folds(), repeats(), seed(), and nodots{p_end}"
        exit _rc
    }
    if "`orders'" == "" local orders 1 2 3 4 5 6 7
    local orders : list uniq orders
    if `folds' < 2 | `repeats' < 1 {
        di as error "folds() must be at least 2 and repeats() at least 1"
        exit 198
    }
    if c(dots) == "off" local dots nodots
    quietly count if `touse'
    local n = r(N)
    if `n' < 4 * `folds' {
        di as error "{p 0 4 2}order(cv) with `folds' folds needs at least `=4 * `folds'' observations{p_end}"
        exit 2001
    }
    local settings noise(`noise') method(`method') ///
        partition(`partition') minobs(`minobs') noplot noheader notable

    tempname T held
    _estimates hold `held', restore nullok
    local rows : word count `orders'
    matrix `T' = J(`rows', 3, 0)
    matrix colnames `T' = order segments rmse
    matrix rownames `T' = `orders'

    // The segments in the whole sample.  If nnsreg cannot use these data at
    // all, its own message appears before the cross-validation starts.
    local i 0
    foreach o of local orders {
        local ++i
        capture noisily quietly nnsreg `y' `x' if `touse', order(`o') `settings'
        if _rc {
            local rc = _rc
            if `i' > 1 di as error "{p 0 4 2}order(cv) stopped at order `o', in the fit to the whole sample; leave out high orders in orders() or raise minobs(){p_end}"
            exit `rc'
        }
        matrix `T'[`i', 1] = `o'
        matrix `T'[`i', 2] = rowsof(e(segments))
    }

    if `"`seed'"' != "" set seed `seed'
    tempvar u fold h e
    quietly {
        generate double `u' = .
        generate int `fold' = .
        generate double `e' = .
    }
    di as text _n "Cross-validation of order(): `folds' folds, " ///
        "`repeats' " cond(`repeats' == 1, "repeat", "repeats") ", " ///
        `rows' * `folds' * `repeats' " fits"
    if "`dots'" == "" _dots 0, title(Repeats) reps(`repeats')
    forvalues r = 1/`repeats' {
        quietly nnsreg_folds `x' `touse' `u' `fold' `folds' `n'
        local i 0
        foreach o of local orders {
            local ++i
            quietly replace `e' = .
            forvalues k = 1/`folds' {
                capture noisily quietly nnsreg `y' `x' ///
                    if `touse' & `fold' != `k', order(`o') `settings'
                if _rc {
                    local rc = _rc
                    di as error "{p 0 4 2}order(cv) stopped at order `o', in a fit without one of the `folds' folds; use more folds(), leave out high orders in orders(), or raise minobs(){p_end}"
                    exit `rc'
                }
                quietly predict double `h' if `touse' & `fold' == `k'
                quietly replace `e' = (`y' - `h')^2 ///
                    if `touse' & `fold' == `k'
                drop `h'
            }
            summarize `e', meanonly
            // all but the two observations at the ends of the range
            assert r(N) == `n' - 2
            matrix `T'[`i', 3] = `T'[`i', 3] + r(mean) / `repeats'
        }
        if "`dots'" == "" _dots `r' 0
    }
    if "`dots'" == "" di ""

    // The order with the smallest error.  Differences in the last digits of a
    // double, also around an error of zero, count as ties, and the lower order
    // is used.
    quietly summarize `y' if `touse'
    local tiny = 1e-10 * r(sd)
    local best 1
    local i 0
    foreach o of local orders {
        local ++i
        matrix `T'[`i', 3] = sqrt(`T'[`i', 3])
        if `T'[`i', 3] < `T'[`best', 3] * (1 - 1e-10) - `tiny' local best `i'
    }
    di as text _n "order()   segments   held-out RMSE"
    forvalues i = 1/`rows' {
        di as result %7.0f `T'[`i', 1] %11.0f `T'[`i', 2] ///
            %16.5g `T'[`i', 3] as text cond(`i' == `best', "   smallest", "")
    }
    return scalar order = `T'[`best', 1]
    return scalar folds = `folds'
    return scalar repeats = `repeats'
    return matrix table = `T'
end

// Draws one set of folds.  The first and the last observation in the order of
// the regressor get fold 0, which is always in the training data.
program define nnsreg_folds
    args x touse u fold folds n
    replace `u' = cond(`touse', runiform(), .)
    sort `touse' `x' `u'
    replace `u' = cond(_n == _N, -2, -1) ///
        if `touse' & (_n == _N | _n == _N - `n' + 1)
    sort `touse' `u'
    replace `fold' = cond(`u' < 0, 0, 1 + mod(_n, `folds')) if `touse'
end

// Stop if a variable of this name cannot be made because the name is a reserved
// word
program define nnsreg_newname
    args name
    capture generate byte `name' = .
    if _rc >= 900 error _rc
    if _rc {
        di as error "`name' is a reserved word and cannot be the name of a variable"
        exit 198
    }
    drop `name'
end

// Graph the data and the fitted curve.  The variables are the outcome, the
// regressor, the fitted values, and the marker of the estimation sample.
program define nnsreg_fitplot
    syntax varlist(min=4 max=4) [, KNOTLines tx2036style ///
        graph_opts(string asis)]
    tokenize `varlist'
    args y x yfit touse
    // one pair of quotation marks around all graph options is left out
    local graph_opts `graph_opts'

    mata: st_local("ylab", nns_title("`y'"))
    mata: st_local("xlab", nns_title("`x'"))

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
    if "`knotlines'" != "" & "`e(knotlist)'" != "" {
        local knotopt xline(`e(knotlist)', `kcol' lpattern(shortdash) lwidth(vthin))
    }

    // The line has to pass through the ends of the segments as well as the
    // observations, or it would cut off a bend between two observations.  The
    // ends are added as rows, for the graph only.
    tempname P
    tempvar xd
    matrix `P' = e(fitted)
    preserve
    local n = _N
    quietly {
        generate double `xd' = `x'
        format `xd' `: format `x''
        label values `xd' `: value label `x''
        // twoway cannot read a label that ends in a left quote
        label variable `y' ""
        set obs `=`n' + rowsof(`P')'
        replace `touse' = 0 if _n > `n'
    }
    mata: st_store((`n' + 1, st_nobs()), ("`xd'", "`yfit'"), st_matrix("`P'")[., (1, 2)])
    twoway ///
        (scatter `y' `xd' if `touse', ///
            `mcol' msymbol(Oh) msize(small)) ///
        (line `yfit' `xd' if `touse' | _n > `n', sort ///
            `lcol' lpattern(solid) lwidth(medthick)), ///
        `knotopt' ///
        title("NNS regression fit, order `e(order)'", size(medsmall)) ///
        subtitle("method(`e(method)'), partition(`e(partition)'), noise(`e(noise)')", size(small)) ///
        xtitle(`"`xlab'"', size(small)) ytitle(`"`ylab'"', size(small)) ///
        xlabel(, labsize(small)) ylabel(, labsize(small) angle(horizontal)) ///
        legend(on label(1 "Observed") label(2 "NNS fit") rows(1) size(small) ///
            position(6) region(lcolor(none))) ///
        `bgopt' `graph_opts'
end

// Leave the coefficient table in r(table) and as the table that etable and
// collect read.  The visible table of option coefficients is kept instead of
// made again, because putexcel and putdocx export only a table that has been
// shown.
program define nnsreg_rtable
    syntax [, Level(cilevel) COEFficients rtable(name)]
    if "`coefficients'" != "" _return restore `rtable'
    else quietly ereturn display, level(`level')
end

// Display the current nnsreg results (after estimation and on replay): the
// table of segments, unless notable is used without slopes.  coefficients
// adds the table of the spline terms, which are changes in slope.
program define nnsreg_display
    syntax [, Level(cilevel) COEFficients SLOPes FITted NOHEader NOTABle ///
        rtable(name)]

    // etable and collect read the coefficient table that was made last, which
    // is that of the internal regression until ereturn display has run
    quietly ereturn display, level(`level')

    local resampled = inlist("`e(vce)'", "bootstrap", "jackknife")
    if "`noheader'" == "" {
        local order_used = e(order_used)
        local early ""
        if "`e(order_select)'" == "cv" local early " (chosen by cross-validation)"
        if `order_used' < e(order) local early "`early' (splitting ended at order `order_used')"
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
    if "`coefficients'" != "" {
        di ""
        ereturn display, level(`level')
        _return hold `rtable'
    }
    if "`notable'" == "" | "`slopes'" != "" {
        nnsreg_slopes, level(`level')
    }
    if "`e(order_select)'" == "cv" & "`e(vce)'" != "none" {
        di as text "{p 0 6 2}note: cross-validation used the outcome to choose the order; the standard errors do not account for that.{p_end}"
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

    // Optional table: the fitted value at the ends of the segments.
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
    local minobs = strtrim("`: display %9.0g e(minobs)'")
    local lev = strtrim("`: display %9.0g `level''")
    mata: st_local("fmt", nns_limfmt(st_matrix("`S'")[1, 1] \ st_matrix("`S'")[., 2], 1))

    capture confirm matrix e(V)
    local hasv = _rc == 0
    di ""
    di as text "Slope of each segment" _c
    if `hasv' & !inlist("`e(vce)'", "bootstrap", "jackknife") di as text ", taking the knots as given" _c
    di ""
    nnsreg_vcelabel
    di as text "Segment" _col(9) %20s "Range of `=abbrev("`e(indepvar)'", 11)'" _col(30) %7s "n" _col(39) %9s "Slope" _c
    if `hasv' di as text _col(50) %9s "Std. err." _col(61) %18s "[`lev'% conf. int.]" _c
    di ""
    di as text "{hline 78}"
    forvalues s = 1/`nseg' {
        local n  = `S'[`s', 5]
        if `n' == 0 local ++nempty
        if `n' < e(minobs) local ++nthin
        local rng : display `fmt' `S'[`s', 1] " to " `fmt' `S'[`s', 2]
        local rng = strtrim("`rng'")
        di as result %5.0f `s' _col(7) as text %22s "`rng'" _col(30) as result %7.0fc `n' ///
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
        local ndrop = cond(missing(e(N_noid)), 0, e(N_noid))
        if `ndrop' > 0 {
            local s = cond(`ndrop' == 1, "", "s")
            di as text "{p 0 6 2}note: the data cannot tell the slopes on the two sides of `ndrop' knot`s' apart, so least squares gives both ranges the same slope.{p_end}"
        }
    }
    // Robust standard errors are too small in a thin first or last segment.
    if `hasv' & "`e(vce)'" == "robust" & min(`S'[1, 5], `S'[`nseg', 5]) < 50 {
        local which "first and last ranges, which have"
        if `S'[1, 5] >= 50 local which "last range, which has"
        if `S'[`nseg', 5] >= 50 local which "first range, which has"
        if `nseg' == 1 local which "range, which has"
        di as text "{p 0 6 2}note: robust intervals tend to be too narrow in the `which' fewer than 50 observations; {bf:vce(hc3)} corrects most of that.{p_end}"
    }
end

// Top of a table: which standard errors it shows, as in the coefficient table.
program define nnsreg_vcelabel
    capture confirm matrix e(V)
    local hasv = _rc == 0
    if `hasv' & "`e(clustvar)'" != "" & !missing(e(N_clust)) {
        local g : display %9.0fc e(N_clust)
        di as text %78s "(Std. err. adjusted for `=strtrim("`g'")' clusters in `=abbrev("`e(clustvar)'", 20)')"
    }
    di as text "{hline 78}"
    if `hasv' & "`e(vcetype)'" != "" di as text _col(49) %10s "`e(vcetype)'"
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
    mata: st_local("fmt", nns_limfmt(st_matrix("`F'")[., 1], 0))
    local lev = strtrim("`: display %9.0g `level''")
    local npt = rowsof(`F')
    if missing(e(df_r)) local tcrit = invnormal(1 - (100 - `level') / 200)
    else local tcrit = invttail(e(df_r), (100 - `level') / 200)

    capture confirm matrix e(V)
    local hasv = _rc == 0
    di ""
    di as text "Fitted value at the ends of each segment" _c
    if `hasv' & !inlist("`e(vce)'", "bootstrap", "jackknife") di as text ", taking the knots as given" _c
    di ""
    nnsreg_vcelabel
    di as text "Point" _col(9) %20s "`=abbrev("`e(indepvar)'", 20)'" _col(39) %9s "Fitted" _c
    if `hasv' di as text _col(50) %9s "Std. err." _col(61) %18s "[`lev'% conf. int.]" _c
    di ""
    di as text "{hline 78}"
    forvalues i = 1/`npt' {
        local pt = cond(`i' == 1, "Lowest", cond(`i' == `npt', "Highest", "Knot `=`i' - 1'"))
        local x : display `fmt' `F'[`i', 1]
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
    syntax [, Level(cilevel) KNOTLines tx2036style graph_opts(string asis)]
    if "`e(cmd)'" != "nnsreg" {
        di as error "nnsreg_slopeplot works only after nnsreg"
        exit 301
    }
    local graph_opts `graph_opts'
    local lev = strtrim("`: display %9.0g `level''")
    tempname S
    matrix `S' = e(segments)
    mata: nns_slopes_now("`S'")
    matrix colnames `S' = x_lo x_hi slope se n
    if missing(e(df_r)) local tcrit = invnormal(1 - (100 - `level') / 200)
    else local tcrit = invttail(e(df_r), (100 - `level') / 200)
    capture confirm matrix e(V)
    local hasv = _rc == 0

    mata: st_local("xlab", nns_title("`e(indepvar)'"))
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
        // slopes of ranges with few observations are dashed
        quietly count if thin
        local nthin = r(N)
        local plots ""
        local order ""
        local k = 0
        if `nthin' < _N {
            local plots (pcspike slope x_lo slope x_hi if !thin, pstyle(p1line) `lcol' lpattern(solid) lwidth(thick))
            local order `++k' "Slope"
        }
        if `nthin' > 0 {
            local plots `plots' (pcspike slope x_lo slope x_hi if thin, pstyle(p1line) `lcol' lpattern(shortdash) lwidth(medthick))
            local order `order' `++k' "Slope, n < `minobs'"
        }
        if `hasv' {
            local plots `plots' (rcap lb ub mid, pstyle(p1line) `lcol' lpattern(solid) lwidth(medthin) msize(small))
            local order `order' `++k' "`lev'% conf. interval"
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
    return(nns_middle(sort(v, 1)))
}

// Median of values that are already sorted
real scalar nns_middle(real colvector sorted)
{
    real scalar n, mid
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

// Relative rounding error of the values of a variable.  A float keeps 24 binary
// digits, so decimal values have a relative error of up to 6e-8 in that type,
// and still have it if the variable is double now.  So can whole numbers above
// 2^24 in a float.  Other values are exact: whole numbers, values with more
// digits than a float has, and binary fractions such as quarters and eighths.
real scalar nns_unit(string scalar varname, real colvector v)
{
    real scalar isfloat

    if (rows(v) == 0) return(0)
    if (any(v :!= floatround(v))) return(0)
    isfloat = (st_vartype(varname) == "float")
    if (all(v :== trunc(v)) & (!isfloat | max(abs(v)) <= 2^24)) return(0)
    return(nns_empty(v) > 0 ? 0 : 6e-8)
}

// Binary fractions leave the last binary digits of all values empty, counted from
// the last digit that a float has for the largest one; rounded decimals do so
// only by chance.  The more values are not whole numbers, the fewer digits have
// to be empty: 12 in one value, 4 in each of three, 1 in each of 12 or more.
// Returns the largest power of 2 up to 1 of which all values are multiples, or 0 if
// the last digits are not empty.
real scalar nns_empty(real colvector v)
{
    real colvector s, part
    real scalar n, last

    last = 2^(floor(ln(max(abs(v))) / ln(2) + 1e-9) - 23)
    if (any(v / (2 * last) :!= trunc(v / (2 * last)))) return(0)
    s = uniqrows(v)
    part = select(s, s :!= trunc(s))
    n = (rows(part) > 0 & cols(part) > 0 ? rows(part) : rows(s))
    last = last * 2^ceil(12 / n)
    if (any(s / last :!= trunc(s / last))) return(0)
    while (last < 1 & all(s / (2 * last) :== trunc(s / (2 * last)))) last = 2 * last
    return(last)
}

// The error of values that were computed as the difference of two floats, such as
// deviations from a mean.  All differences between floats from 16 to 32, for example, are
// multiples of 2^-19, and they have an error of about that size, also near zero.
// Returns 0 for other values, and for exact fractions down to 1/512.
real scalar nns_step(real colvector v)
{
    real scalar step

    if (any(v :!= floatround(v)) | all(v :== trunc(v))) return(0)
    step = nns_empty(v)
    return(step < 2^-9 ? step : 0)
}

// The allowance for these errors in a value: unit has the relative error and the
// error that does not depend on the size of the value
real colvector nns_ferr(real colvector value, real rowvector unit)
{
    return(2 * rowmax((unit[1] * abs(value), J(rows(value), 1, unit[2]))))
}

// unit, or zeros if the values are so close to each other that this allowance could
// make different values equal, as with days stored as parts of a year.  If most
// neighbors are at least 200 times the allowance apart, the center of a group comes
// this close to one of the other values in no more than about 1 split in 200.
real rowvector nns_apart(real colvector v, real rowvector unit)
{
    real colvector s
    real scalar n

    if (unit == (0, 0)) return(unit)
    s = uniqrows(v)
    n = rows(s)
    if (n == 1) return((0, 0))
    return(2 * sum(s[|2 \ n|] - s[|1 \ n - 1|] :< 200 * nns_ferr(s[|2 \ n|], unit)) > n - 1 ? (0, 0) : unit)
}

// Median distance from the median, among the values that differ from it by more than
// rounding error.  The limit for such errors depends on the third largest distance,
// because the largest ones can belong to codes such as -99 or 999999999.  If the third
// largest is within the limit for the largest, its binary digits tell whether it is an
// error.  If times is given, it has the number of observations with each value in v.
real scalar nns_spread(real colvector v, | real colvector times)
{
    real matrix d
    real colvector upto, few
    real scalar i, k, n, limit, middle

    d = sort((v, (args() == 1 ? J(rows(v), 1, 1) : times)), 1)
    upto = runningsum(d[., 2])
    n = upto[rows(upto)]
    middle = nns_middle(d[sum(upto :< floor((n + 1) / 2)) + 1, 1] \ d[sum(upto :< floor(n / 2) + 1) + 1, 1])
    d[., 1] = abs(d[., 1] :- middle)
    d = select(d, d[., 1] :> 0)
    if (rows(d) == 0 | cols(d) == 0) return(0)
    d = sort(d, 1)
    i = rows(d)
    for (k = 1; k <= 2; k++) i = max((1, i - sum(d[., 1] :== d[i, 1])))
    limit = 8 * epsilon(4096 * d[rows(d), 1])
    if (d[i, 1] <= limit) {
        // subtraction leaves numbers with few binary digits, 17 at most
        upto = runningsum(d[., 2])
        few = J(25, 1, .)
        for (k = 1; k <= 25; k++) few[k] = d[sum(upto :< 1 + round((k - 1) * (upto[i] - 1) / 24)) + 1, 1]
        if (any(substr(strofreal(few, "%21x"), 8, 9) :!= 9 * "0")) limit = 8 * epsilon(4096 * d[i, 1])
    }
    else limit = 8 * epsilon(4096 * d[i, 1])
    d = select(d, d[., 1] :> limit)
    upto = runningsum(d[., 2])
    return(d[sum(upto :< floor((upto[rows(upto)] + 1) / 2)) + 1, 1])
}

// A typical size of the numbers behind the values in v, for nns_dtol().  A
// value near zero that was computed as a difference has the rounding error of
// the larger numbers.  These can be larger than all values in v: event time in
// years may be one decimal year minus another.  So numbers up to 4,096 times
// the median distance from the median are allowed for, which comes to about 7
// parts in a trillion of that distance.  Whole numbers are exact.
real scalar nns_size(real colvector v)
{
    real scalar size

    size = (min(v) < 0 & max(v) > 0 ? nns_median(abs(v)) : abs(nns_median(v)))
    if (all(v :== trunc(v))) return(size)
    return(max((size, 4096 * nns_spread(v))))
}

// Decimals stored as float, and values computed from them, have a rounding error
// that is far larger than that of double precision.  With event time in years,
// for example, year - 2010 is a multiple of 1/12 only up to .00004.  If all values
// are multiples of 1/p, plus a constant, except for such an error, for one of the
// numbers p in nns_parts(), this function returns the values without the error, and
// otherwise v itself.  nns_stored() recognizes decimals that were stored as float,
// and nns_fits() values computed from them.  Enough values must have an error to
// rule out chance; of several numbers p, the one for which chance is least likely
// counts.  Exact multiples stay as they are.  Dates stored as float are recognized as
// well if they are years and days as parts of the calendar year.
// grid receives the largest change of a value, which is 0 if v is returned, then p
// and the constant c, and the error allowed for a value near zero.  nns_nearest()
// gives the new values.
real colvector nns_multiples(real colvector v, real rowvector grid)
{
    real colvector s, d, e, few, tiny, s_part, d_part, tiny_part, chance, exact, times
    real vector part
    real rowvector P, tries, done, far
    real matrix E
    real scalar j, n, p, w, c, isfloat, stored, dates, mostly, fits, middle, digits, most
    pointer(real colvector) scalar S, D, T

    grid = (0, ., ., 0)
    if (all(v :== trunc(v))) return(v)
    P = nns_parts()
    // a few values rule out most numbers p
    few = nns_few(v)
    isfloat = all(v :== floatround(v))
    stored = isfloat & any(colmax(abs(few :- round(few * P) :/ P) - .50001 * nns_last(few) * J(1, cols(P), 1)) :<= 0)
    dates = isfloat & nns_isdates(few)
    few = few :- few[1]
    E = few :- round(few * P) :/ P
    // the differences have the rounding error of the largest value
    tries = selectindex((colmax(E) - colmin(E) :- 16 * epsilon(max(abs(few)))) :* P :<= .4)
    if (length(tries) == 0 & !stored & !dates) return(v)

    s = uniqrows(v, 1)
    times = s[., 2]
    s = s[., 1]
    n = rows(s)
    if (n < 3) return(v)
    // Calendar dates come first.  If all but a few of them lie in common years, they
    // are all close to multiples of 1/365.
    if (dates) {
        if (nns_isdates(s) & nns_digits(select(nns_last(s), s :!= trunc(s)), 365) > 5) {
            exact = nns_nearest(v, 365.2425, 0)
            grid = (max(abs(exact - v)), 365.2425, 0, 0)
            return(exact)
        }
    }
    done = far = J(1, 0, .)
    most = 0
    if (stored) {
        p = nns_stored(s, P, digits)
        stored = (p < .)
        if (stored) {
            most = digits
            grid = (0, p, 0, 0)
            done = p
            far = max(abs(s - round(s * p) / p))
        }
    }
    // distances from the value next to zero, which has the smallest error
    c = select(s, abs(s) :== min(abs(s)))[1]
    d = s :- c
    if (length(tries) > 0) {
        few = 0 \ nns_few(all(d :== trunc(d)) ? d : select(d, d :!= trunc(d)))
        E = few :- round(few * P[tries]) :/ P[tries]
        tries = select(tries, ((colmax(E) - colmin(E)) :* P[tries] :<= .4) :& (P[tries] * max(abs(d)) :>= .5))
    }

    tiny = 4 * epsilon(1) * rowmax((abs(s), J(n, 1, nns_size(v))))
    // Whole distances are multiples of 1/p for every whole number p.  If most are
    // whole, the median error is 0, and the others with zero and the largest
    // distances are enough.
    part = selectindex((d :!= trunc(d)) :| (d :== 0) :| (abs(d) :== max(abs(d))))
    mostly = (2 * length(part) < n)
    if (mostly) {
        s_part = s[part]
        d_part = d[part]
        tiny_part = tiny[part]
    }
    for (j = 1; j <= length(tries); j++) {
        p = P[tries[j]]
        // a multiple of a number that fits is no better if it has the same errors
        if (any((p :/ done :== trunc(p :/ done)) :& (p * far :< .5))) continue
        if (mostly & p == trunc(p)) {
            S = &s_part
            D = &d_part
            T = &tiny_part
        }
        else {
            S = &s
            D = &d
            T = &tiny
        }
        fits = nns_fits(*S, *D, p, *T, d, times, isfloat, stored, w)
        if (fits == 0) continue
        e = *D - round(*D * p) / p
        if (any(p :== (128, 256, 512)) | (stored & fits == 1)) {
            // all distances between large floats are multiples of such a fraction,
            // also when the values are decimals that were stored as float
            done = done, p
            far = far, max(abs(e))
            continue
        }
        if (fits == 1) {
            grid = (0, ., ., 0)
            return(v)
        }
        middle = (rows(e) < n ? 0 : nns_median(e))
        chance = select((fits == 2 ? 3.6e-7 * abs(*S) : J(rows(e), 1, 2 * w)), abs(e :- middle) :> *T)
        if (fits == 3) chance = J(length(nns_new(*D, w, p)), 1, 2 * w)
        digits = nns_digits(chance, p) - log10(tries[j])
        // the range of the errors comes from the values themselves
        if (fits > 2) digits = digits + log10(2 * w * p) - log10(n)
        if (digits <= (fits == 4 ? 5 : 8)) continue
        if (nns_other_step(*D, p, w, tries[j])) continue
        // the largest error of each value, and the values without the constant
        few = (fits == 2 ? 1.8e-7 * abs(*S) : J(rows(e), 1, 2 * w))
        if (nns_few_need(*S :- (fits == 2 ? 0 : c + middle), p, few, (fits == 2 ? 2 : 1) * few, P,
            nns_usual(p) ? 2 : 3)) continue
        done = done, p
        far = far, max(abs(e))
        if (digits <= most) continue
        most = digits
        grid = (0, p, (fits == 2 ? 0 : c + middle), (fits == 2 ? 0 : 2 * w))
    }
    if (most == 0) return(v)

    p = grid[2]
    if (all(abs(s - round(s * p) / p) :<= grid[4])) grid[3] = 0
    exact = nns_nearest(v, p, grid[3])
    grid[1] = max(abs(exact - v))
    return(exact)
}

// Are the multiples of 1/p certain, so that no float error is left?  Not if the last
// digit of a float is not much smaller than 1/p, as in large values after a change of
// unit.  Cents and other decimals are certain as long as floats tell them apart.
real scalar nns_certain(real colvector v, real rowvector grid)
{
    if (grid[1] == 0) return(0)
    return(grid[2] * max(nns_last(v)) <= (any(grid[2] :== 10 :^ (1..6)) ? .99 : .4))
}

// The multiples of 1/p, plus c, that are nearest to the values in v.  With 365.2425
// in place of p, the days as parts of the calendar year: 1/365, or 1/366 in a leap
// year.
real colvector nns_nearest(real colvector v, real scalar p, real scalar c)
{
    real colvector year, days

    if (p != 365.2425) return(c :+ round((v :- c) * p) / p)
    year = floor(v)
    days = 365 :+ (mod(year, 4) :== 0 :& (mod(year, 100) :!= 0 :| mod(year, 400) :== 0))
    return(year + round((v - year) :* days) :/ days)
}

// Are all values dates of this kind, except for the rounding error of a float?
real scalar nns_isdates(real colvector v)
{
    if (min(v) < 1000 | max(v) >= 4096) return(0)
    return(all(abs(v - nns_nearest(v, 365.2425, 0)) :<= .50001 * nns_last(v)))
}

// The numbers p for nns_multiples(): any whole number up to 1,000, the days of a
// year, 1,461 for days of 1/365.25 year in different years, the minutes and seconds
// of a day, the seconds of an hour, and more decimals
real rowvector nns_parts()
{
    return(((1..365), 365.25, (366..1000), 1440, 1461, 3600, 10^4, 86400, 10^5, 10^6))
}

// Up to 25 of the values, evenly spread over their places
real colvector nns_few(real colvector v)
{
    return(v[1 :+ round((0::24) * (rows(v) - 1) / 24), 1])
}

// The last digit of each value when it is stored as float, a power of 2.  The
// rounding error is up to half of it.
real colvector nns_last(real colvector v)
{
    real colvector k, half

    // in two steps, because Mata rounds the powers of 2 below 2^-64
    k = floor(ln(abs(v) + (v :== 0)) / ln(2) :+ 1e-9) :- 23
    half = floor(k / 2)
    return((v :!= 0) :* 2 :^ half :* 2 :^ (k :- half))
}

// Are the values s, which must all differ, multiples of 1/p that were stored as
// float?  Then storing the multiples as float gives the values in s.  Returns the
// smallest p that is not due to chance, or missing if there is none or no value has
// an error.  digits is minus the common logarithm of the chance.
real scalar nns_stored(real colvector s, real rowvector P, real scalar digits)
{
    real colvector parts, whole, last, lasts, count
    real vector few
    real matrix near
    real scalar j, k, p

    parts = select(s, s :!= trunc(s))
    whole = select(s, s :== trunc(s))
    last = nns_last(parts)
    lasts = uniqrows(last)
    count = J(rows(lasts), 1, .)
    for (k = 1; k <= rows(lasts); k++) count[k] = sum(last :== lasts[k])
    few = nns_few(1::rows(parts))
    near = abs(parts[few, 1] :- round(parts[few, 1] * P) :/ P) :<= .50001 * last[few, 1]
    for (j = 1; j <= cols(P); j++) {
        p = P[j]
        // the chance falls with every value, and rises with p
        digits = sum(-log10(lasts * p) :* (lasts * p :< 1) :* count) - log10(j)
        if (digits <= 3) return(.)
        if (any(near[., j] :== 0)) continue
        if (any(abs(parts - round(parts * p) / p) :> .50001 * last)) continue
        if (p != trunc(p) & rows(whole) > 0 & cols(whole) > 0) {
            if (any(abs(whole - round(whole * p) / p) :> .50001 * nns_last(whole))) continue
        }
        if (nns_few_need(parts, p, .50001 * last, last, P, 3)) continue
        // Floats from 16,384 to 32,768 are multiples of 1/512.  Sums of cents, which
        // can have a larger error, therefore look like multiples of 1/412 as well,
        // because 412 = 512 - 100.
        for (k = 10; k <= 100; k = 10 * k) {
            if (p <= k | !any(mod(1 :/ lasts :- p, k) :== 0)) continue
            if (all(abs(parts - round(parts * k) / k) :<= rowmin((2.5 * last, J(rows(parts), 1, .42 / k))))) p = k
        }
        return(all(parts :== round(parts * p) / p) ? . : p)
    }
    return(.)
}

// Are the values s, whose distances from one of them are d, multiples of 1/p, plus a
// constant?  Returns 0 if they are not, and otherwise
//   1  if the distances are exact multiples;
//   2  if the values are multiples of 1/p with an error that rounding them to float
//      up to three times leaves, as after a change of unit or a sum;
//   3  if the errors are as small as the largest of those in 2 and no larger than
//      1/1,000 of 1/p, as when a constant is subtracted before a change of unit;
//   4  if the values or their distances have the steps that adding and subtracting
//      floats leaves, and the errors fit to them and are no larger than 1/200 of the
//      spread; see nns_float_steps() and nns_float_sums().
// In double precision, errors that are much smaller than those of floats count only for
// 4.  The common logarithms of 2 and 5, for example, are .30103 and .69897 with an error
// of 4e-9, and those of a series of doses would be taken for decimals.
// The spread is that of the multiples themselves, because most observations can be at
// the same multiple, with nothing but errors between them.  every has the distances of
// all different values, and times the number of observations at each of them.
// Errors that grow or fall with d do not count, because they belong to values with
// another regular distance.  Neither do errors at a single multiple: values such as
// 2e-8, 5e-8, and 9e-8 beside whole numbers are not zeros with an error.  If the
// values may be other multiples that were stored as float, their last digits must show
// that floats were added or subtracted: four decimals, as in .3333, are not thirds.
// w receives half the range of the errors.
real scalar nns_fits(real colvector s, real colvector d, real scalar p, real colvector tiny, real colvector every, real colvector times, real scalar isfloat, real scalar stored, real scalar w)
{
    real colvector e, near
    real scalar fits, spread

    e = d - round(d * p) / p
    w = (max(e) - min(e)) / 2
    if (w * p > .2) return(0)
    if (all(abs(e) :<= tiny)) return(1)
    near = abs(s - round(s * p) / p)
    if (all(near :<= 1.8e-7 * abs(s)) & (isfloat | any(near :> 2e-8 * abs(s)))) fits = 2
    else {
        if (nns_one_place(s, p)) return(0)
        // the spread takes the most time, so it is computed only if all else fits
        fits = 0
        spread = .
        if (!stored & w <= 1.8e-7 * max(abs(s)) & w * p <= .001 & (isfloat | w > 1e-8 * max(abs(s)))) {
            spread = nns_spread(round(every * p) / p, times)
            if (w <= 1e-5 * spread) fits = 3
        }
        if (fits == 0) {
            if (stored ? 0 : nns_float_steps(s, d, p, w, isfloat)) fits = 4
            else if (w * p <= .05 ? nns_float_sums(s, p, tiny, w, isfloat) : 0) fits = 4
            else return(0)
            if (spread == .) spread = nns_spread(round(every * p) / p, times)
            if (w > .005 * spread) return(0)
        }
    }
    return(nns_trend(e, d) ? 0 : fits)
}

// Would different values become equal although all errors that rounding to float
// cannot explain are at that one multiple?  One tiny value next to 0 is such a case if
// it is an amount.  What a difference leaves in place of 0 has empty last digits.
real scalar nns_one_place(real colvector s, real scalar p)
{
    real colvector k, v

    k = round(s * p)
    v = selectindex(abs(s - k / p) :> 1.8e-7 * abs(s))
    if (length(v) == 0) return(0)
    k = k[v]
    if (any(k :!= k[1])) return(0)
    if (length(v) > 1) return(1)
    if (k[1] != 0 | !any(s :== 0)) return(0)
    v = abs(s[v]) / (256 * nns_last(abs(s[v])))
    return(v != trunc(v))
}

// Minus the common logarithm of the probability that values with these distances
// between their possible places are all multiples of 1/p by chance
real scalar nns_digits(real colvector distance, real scalar p)
{
    if (rows(distance) == 0 | cols(distance) == 0) return(0)
    return(sum(-log10(distance * p) :* (distance * p :< 1)))
}

// Do only a few of the values s need this p, so few that they may be close to a
// multiple of 1/p by chance?  Most decimals are multiples of 1/q as well, for a
// divisor q of p, but not the mean of a variable where it replaces missing values.
// error is the largest error of each value, and distance the range of such errors.
// least is the evidence needed: minus the common logarithm of the chance.
real scalar nns_few_need(real colvector s, real scalar p, real colvector error, real colvector distance, real rowvector P, real scalar least)
{
    real rowvector q
    real colvector rest, some
    real scalar j

    if (rows(s) > 1000) {
        some = 1 :+ round((0::999) * (rows(s) - 1) / 999)
        if (!nns_few_need(s[some], p, error[some], distance[some], P, least)) return(0)
    }
    q = select(P, (P :< p) :& (p :/ P :== trunc(p :/ P)))
    for (j = cols(q); j >= 1; j--) {
        rest = selectindex(abs(s - round(s * q[j]) / q[j]) :> error)
        if (length(rest) == 0 | 4 * length(rest) > rows(s)) continue
        if (nns_digits(distance[rest], p) <= least) return(1)
    }
    return(0)
}

// Is 1/p a decimal or a usual part of a year, a day, or an hour?
real scalar nns_usual(real scalar p)
{
    return(any(p :== (10, 12, 20, 24, 50, 52, 60, 100, 200, 360, 365, 365.25, 366, 500)))
}

// Do the errors e follow a straight line in d?  Rounding errors do not, although
// they can be larger for larger values.
real scalar nns_trend(real colvector e, real colvector d)
{
    real colvector x, y
    real scalar n, r2

    n = rows(e)
    x = d :- mean(d)
    y = e :- mean(e)
    if (n < 3 | cross(y, y) == 0) return(0)
    r2 = cross(x, y)^2 / (cross(x, x) * cross(y, y))
    if (r2 >= 1) return(1)
    return(r2 > .8 & 2 * ttail(n - 2, sqrt(r2 * (n - 2) / (1 - r2))) < 1e-4)
}

// Values with a regular distance of .0413, for example, are close to multiples of
// 13/315.  If all distances d are multiples of g/p with g > 1, is this no more than
// chance?  j is the number of values tried for p.  Decimals and the usual parts of
// a year, a day, or an hour are no chance, and neither are fewer multiples than
// values, because equal values then had different errors.
real scalar nns_other_step(real colvector d, real scalar p, real scalar w, real scalar j)
{
    real colvector k
    real scalar g

    if (p >= 1000 | nns_usual(p)) return(0)
    k = round(d * p)
    g = nns_divisor(k)
    if (g <= 1) return(0)
    k = k / g
    if (-log10(4 * w * p / (max(k) - min(k))) - log10(j) >= 3) return(0)
    return(rows(uniqrows(k)) == rows(k))
}

// The greatest common divisor of the whole numbers in k
real scalar nns_divisor(real colvector k)
{
    real colvector rest
    real scalar g

    g = max(abs(nns_few(k)))
    rest = abs(k)
    while (g > 1) {
        rest = mod(rest, g)
        if (all(rest :== 0)) return(g)
        // Euclid's algorithm with the smallest remainder
        rest = g \ select(rest, rest :> 0)
        g = min(rest)
    }
    return(g)
}

// Do the distances d between the values s come from adding or subtracting floats?
// The decimal years from 1024 to 2047, for example, are multiples of 2^-13 in a
// float, so all differences between values computed as year - start are multiples of
// that step.  The step is a power of 2, no less than half of the error w, and d is a
// multiple of it up to a small part of w.  Multiples of 1/p must be at least 2.5
// steps apart, because eighths, for example, are close to some ninths.  If the
// values were stored as float again, each can have another error of half its own last
// digit, and only values whose last digit is smaller than the step count.
real scalar nns_float_steps(real colvector s, real colvector d, real scalar p, real scalar w, real scalar isfloat)
{
    real colvector few, own, off
    real scalar k, step

    few = nns_few(d)
    own = J(rows(d), 1, 0)
    if (isfloat) {
        own = nns_last(s)
        own = (own :+ min(own)) / 2
    }
    for (k = ceil(-ln(p) / ln(2)); k >= ceil(ln(w) / ln(2)) - 1; k--) {
        step = 2^k
        off = own :+ min((.01 * step, .1 * w))
        if (any(abs(few - round(few / step) * step) :> max(off))) continue
        if (any(abs(d - round(d / step) * step) :> off)) continue
        if (step * p > .4) return(0)
        few = nns_new(d, w, p)
        return(length(few) == 0 ? 0 : nns_digits(2 * off[few] / step, 1) > 3)
    }
    return(0)
}

// The places of the values in d that are evidence for multiples of 1/p.  Unless p is 1,
// a value that differs from another one by a whole number is no new evidence, so there is
// one place for each decimal part: of values with the same one, that of the smallest,
// whose own error is smallest.  w is the largest error.
real colvector nns_new(real colvector d, real scalar w, real scalar p)
{
    real matrix part
    real colvector first

    if (p == 1) return(select((1::rows(d)), d :!= 0))
    part = sort((d - floor(d), abs(d), (1::rows(d))), (1, 2, 3))
    first = (part[., 1] - (0 \ part[., 1])[|1 \ rows(part)|]) :> 2 * w
    return(select(part[., 3], first :& (part[., 1] :< 1 - 2 * w)))
}

// Are the errors of s, whose values are close to multiples of 1/p, those of sums or
// differences of floats, such as after - before?  The last digits of such a value are
// empty: 10.2 - 9.7 has the last digit of 9.7, not that of .5.  Without a reason, a
// value has k or more empty digits with probability 2^-k.  The error of the difference
// of two floats is less than 3 times the last digit that the result has, or that a
// float of its size has if that is larger.  Values without an error show nothing.
// If all errors are within 1/1,000 of 1/p, less evidence is enough, and the largest of
// these digits limits all errors: a remainder such as 100 - a - b - c has the error of
// the largest of these numbers, but the last digit of the smallest.  In double precision,
// values computed from floats have up to 29 empty digits, and 8 on average are needed.  A
// few of many values settle most cases.
real scalar nns_float_sums(real colvector s, real scalar p, real colvector tiny, real scalar w, real scalar isfloat)
{
    real colvector v, e, few, last, own, rest, empty, most
    real scalar digits

    e = abs(s - round(s * p) / p)
    if (!any(e :> tiny)) return(0)
    v = select(s, e :> tiny)
    if (rows(v) > 100) {
        few = nns_few(1::rows(v))
        if (!nns_float_sums(v[few, 1], p, select(tiny, e :> tiny)[few, 1], w, isfloat)) return(0)
    }
    e = select(e, e :> tiny)
    last = nns_last(v)
    own = last * (isfloat ? 1 : 2^-29)
    rest = abs(v) :/ own
    empty = J(rows(v), 1, 1)
    digits = 0
    while (any(empty)) {
        rest = rest / 2
        empty = empty :& (rest :== trunc(rest))
        own = own :* (1 :+ empty)
        digits = digits + sum(empty)
    }
    if (!isfloat & digits < 8 * rows(v)) return(0)
    most = (w * p <= .001 ? 8 : 3) * rowmax((own, last))
    if (w * p <= .001) most = J(rows(v), 1, max(most))
    if (any(e :> most)) return(0)
    return(nbinomialtail(rows(v), digits, .5) < (w * p <= .001 ? .01 : 1e-5))
}

// How far apart two numbers of about this size can be and still differ only by
// rounding in double precision.  size comes from nns_size().
real scalar nns_dtol(real scalar value, real scalar size)
{
    return(8 * epsilon(max((abs(value), size))))
}

// How far a value can be from the center of the values in v and still equal it
// except for rounding.  The error of a mean depends on the average size of the
// values that enter it; for a median, these are the middle one or two.  Both the
// center and the value can also have the errors in unit, see nns_ferr().
real scalar nns_tol(real colvector v, string scalar noise, real rowvector unit,
                    real scalar size)
{
    real scalar n, m

    n = rows(v)
    if (noise == "median") {
        m = nns_mean(abs(sort(v, 1)[|floor((n + 1) / 2) \ floor(n / 2) + 1|]))
    }
    else m = nns_mean(abs(v))
    return(nns_dtol(m, size) + nns_ferr(m, unit))
}

// Values of x that differ only by rounding from a knot, or from the smallest or
// largest x, moved there; to the nearest one, if there are two
void nns_at_knots(string scalar xvar, string scalar touse,
                  string scalar knotmat_name, string scalar tol_name)
{
    real colvector x, t, tol, i, to, gap, best
    real scalar j

    x = st_data(., xvar, touse)
    t = min(x) \ st_matrix(knotmat_name) \ max(x)
    tol = st_matrix(tol_name)
    to = x
    best = J(rows(x), 1, .)
    for (j = 1; j <= rows(t); j++) {
        gap = abs(x :- t[j])
        i = selectindex((gap :<= tol[j]) :& (gap :< best))
        if (rows(i) > 0 && cols(i) > 0) {
            to[i] = J(rows(i), 1, t[j])
            best[i] = gap[i]
        }
    }
    st_store(., xvar, touse, to)
}

// Number of distinct values, counted up to 3; values that differ only by
// rounding count as one
real scalar nns_ndistinct(real colvector v, real scalar size,
                          real rowvector unit)
{
    real colvector s
    real scalar n, first

    s = v
    n = 0
    while (n < 3 & rows(s) > 0) {
        first = min(s)
        n++
        s = select(s, s :> first + nns_dtol(first, size) + nns_ferr(first, unit))
    }
    return(n)
}

// Sums of the variables of basis() for the segments that share a slope, because
// least squares cannot use the knot between them.  The rows of map for such
// knots have only zeros; see nns_tents().
string scalar nns_joined(real matrix map, string scalar stub)
{
    string scalar sums, one
    real scalar j

    sums = one = ""
    for (j = 1; j <= rows(map) - 1; j++) {
        if (j < rows(map) - 1 & all(map[j + 1, .] :== 0)) {
            one = (one == "" ? stub + strofreal(j) : one) + " + " + stub + strofreal(j + 1)
        }
        else if (one != "") {
            sums = sums + (sums == "" ? "" : ", ") + one
            one = ""
        }
    }
    return(sums)
}

// Title of an axis: the label of the variable, or its name if it has none or is
// no longer in memory.  graph cannot always parse a double or a left quote in a
// title, so an apostrophe takes the place of either.
string scalar nns_title(string scalar name)
{
    real scalar k
    string scalar s
    k = _st_varindex(name)
    s = (k < . ? st_varlabel(k) : "")
    if (s == "") s = name
    return(subinstr(subinstr(s, char(34), "'"), char(96), "'"))
}

// Format for the ends of the segments: 4 digits, or as many more as it takes
// for neighboring ends to look different and to need no exponent.  With pair,
// "lo to hi" has to fit into 22 columns, where hi is shown in its full width.
// If no general format does all this, whole numbers may, where they round an
// end by no more than 4 digits would, or up to 9 characters with decimals.
string scalar nns_limfmt_g(real colvector t, real scalar pair)
{
    string rowvector fmt
    string colvector s, lo, hi
    real rowvector width
    real scalar i, n, last, differ

    fmt = ("%8.4g", "%8.0g", "%9.0g", "%10.0g", "%14.0g", "%18.0g")
    width = (8, 8, 9, 10, 14, 18)
    n = rows(t)
    last = 1
    differ = 0
    for (i = 1; i <= 6; i++) {
        s = strtrim(strofreal(t, fmt[i]))
        lo = s[|1 \ n - 1|]
        hi = s[|2 \ n|]
        if (pair && max(strlen(lo)) + width[i] > 18) break
        last = i
        if (any(lo :== hi)) continue
        if (!any(strpos(s, "e"))) return(fmt[i])
        if (!differ) differ = i
    }
    for (i = 8; i <= 9; i++) {
        s = strtrim(strofreal(t, "%" + strofreal(i) + ".0f"))
        if (!any(strpos(s, "e")) & !any(s[|1 \ n - 1|] :== s[|2 \ n|]) &
            all(abs(t - round(t)) :<= .0005 * abs(t))) {
            return("%" + strofreal(i) + ".0f")
        }
    }
    // %9.0g keeps a place for a minus sign
    for (i = 1; i <= 7 & !differ; i++) {
        s = strtrim(strofreal(t, "%9." + strofreal(i) + "f"))
        if (max(strlen(s)) > 9 | any(strpos(s, "e"))) break
        if (!any(s[|1 \ n - 1|] :== s[|2 \ n|])) return("%9." + strofreal(i) + "f")
    }
    return(fmt[differ ? differ : last])
}

// The same, but with decimals if that format prints a limit that is not a
// whole number as one and so moves it by over 2% of a segment, as
// with calendar years: 2001.5 and not 2002.
string scalar nns_limfmt(real colvector t, real scalar pair)
{
    string scalar f, best
    string colvector s
    real colvector gap, near
    real scalar i, n

    f = nns_limfmt_g(t, pair)
    n = rows(t)
    // a decimal comma, from set dp comma, counts as a point here
    s = subinstr(strtrim(strofreal(t, f)), ",", ".")
    if (n < 3 | any(strpos(s, "e"))) return(f)
    gap = t[|2 \ n|] - t[|1 \ n - 1|]
    near = rowmin(((gap[1] \ gap), (gap \ gap[n - 1])))
    if (!any((t :!= round(t)) :& !strpos(s, ".") :&
        (abs(strtoreal(s) - t) :> .02 * near))) return(f)
    best = f
    for (i = 1; i <= 3; i++) {
        s = subinstr(strtrim(strofreal(t, "%9." + strofreal(i) + "f")), ",", ".")
        if (max(strlen(s)) > 9 | any(strpos(s, "e"))) break
        best = "%9." + strofreal(i) + "f"
        if (all(abs(strtoreal(s) - t) :<= .005 * near)) break
    }
    return(best)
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
// average weighted by w.  Values of x that differ only by rounding, as set by
// tol, count as equal.  With needmap, map holds the weights that turn ry into
// ury; it is skipped otherwise because it can be large.
void nns_consolidate(real colvector rx, real colvector ry, real colvector w,
                     real colvector tol, real colvector urx, real colvector ury,
                     real colvector uw, real colvector utol,
                     real scalar needmap, real matrix map)
{
    real colvector idx, sx, sy, sw, st
    real scalar i, first, n, count

    idx = order((rx, ry), (1, 2))
    sx = rx[idx]
    sy = ry[idx]
    sw = w[idx]
    st = tol[idx]
    n = rows(sx)

    urx = J(n, 1, .)
    ury = J(n, 1, .)
    uw  = J(n, 1, .)
    utol = J(n, 1, .)
    map = J(needmap ? n : 0, needmap ? n : 0, 0)
    count = 0
    first = 1
    for (i = 1; i <= n; i++) {
        if (i == n || sx[min((i + 1, n))] - sx[first] > max((st[first], st[min((i + 1, n))]))) {
            count = count + 1
            urx[count] = sx[first]
            utol[count] = max(st[|first \ i|])
            uw[count]  = quadsum(sw[|first \ i|])
            ury[count] = quadsum(sw[|first \ i|] :* sy[|first \ i|]) / uw[count]
            if (needmap) map[count, idx[|first \ i|]'] = (sw[|first \ i|] / uw[count])'
            first = i + 1
        }
    }

    urx = urx[|1 \ count|]
    ury = ury[|1 \ count|]
    uw  = uw[|1 \ count|]
    utol = utol[|1 \ count|]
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

// Endpoint Y estimation.  tol holds the rounding of the regression points rp_x,
// and unit and size describe the regressor, as in nns_tol().
real scalar nns_endpoint_y(real colvector x, real colvector y, real colvector rp_x,
                           real colvector tol, real scalar low, string scalar noise,
                           real rowvector unit, real rowvector size,
                           real colvector w)
{
    real scalar boundary, reg_range, mid_range, y_boundary_val, reg_tol, mid_tol, same
    real colvector boundary_mask, mid_mask, y_boundary, x_mid, y_mid, boundary_y_val
    real rowvector fit_boundary, fit_mid

    // rp_x is in ascending order
    if (low) {
        boundary = min(x)
        reg_range = rp_x[1]
        reg_tol = tol[1]
    }
    else {
        boundary = max(x)
        reg_range = rp_x[rows(rp_x)]
        reg_tol = tol[rows(rp_x)]
    }
    same = nns_dtol(boundary, size)
    mid_range = nns_mean((boundary \ reg_range))
    mid_tol = (same + nns_ferr(boundary, unit) + reg_tol) / 2

    if (low) {
        boundary_mask = (x :<= reg_range + reg_tol)
        mid_mask = (x :<= mid_range + mid_tol)
    }
    else {
        boundary_mask = (x :>= reg_range - reg_tol)
        mid_mask = (x :>= mid_range - mid_tol)
    }

    y_boundary = select(y, boundary_mask)
    y_mid = select(y, mid_mask)
    x_mid = select(x, mid_mask)

    if (max(x_mid) - min(x_mid) > same && rows(y_boundary) > 5) {
        fit_boundary = nns_fast_lm(select(x, boundary_mask), y_boundary)
        fit_mid = nns_fast_lm(x_mid, y_mid)

        w = (nns_lm_weights(x, boundary_mask, boundary) * rows(y_boundary) +
             nns_lm_weights(x, mid_mask, boundary) * rows(y_mid)) / (rows(y_boundary) + rows(y_mid))
        y_boundary_val = fit_boundary[1] + fit_boundary[2] * boundary
        y_boundary_val = (y_boundary_val * rows(y_boundary) + (fit_mid[1] + fit_mid[2] * boundary) * rows(y_mid)) / (rows(y_boundary) + rows(y_mid))
        return(y_boundary_val)
    }

    // Too little data for the local fits: use the observations at the boundary
    w = abs(x :- boundary) :<= same
    boundary_y_val = select(y, w)
    w = w / sum(w)
    return(nns_center(boundary_y_val, noise))
}

// Main NNS Regression Mata wrapper
void nns_reg_mata(string scalar depvar, string scalar indepvar, string scalar xused, string scalar touse,
                  real scalar order, real scalar minobs, string scalar noise, string scalar partition,
                  string scalar b_name, string scalar knots_name, string scalar knotmat_name,
                  string scalar fail_name, string scalar depth_name, string scalar ngroups_name,
                  string scalar wvars, string scalar map_name, real scalar exactv,
                  string scalar tol_name, string scalar grid_name,
                  string scalar unit_name)
{
    real colvector w_lo, w_hi
    real matrix map1, map2, T, C, W

    real colvector x, y, ys, id, open, children, idx, xg, yg, side, u, groups
    real scalar N, depth, depth_used, nextid, i, K, cx, cy
    real colvector x0
    real scalar float_x, size_x, size_y
    real rowvector unit_x, unit_y, grid_x, grid_y
    real colvector rp_x, rp_y, rp_n, rp_t, px, py, pn, pt
    real scalar min_x, max_x, min_y, max_y
    real colvector combined_x, combined_y, combined_t
    real colvector sorted_x, sorted_y, sorted_w, sorted_t
    real colvector knots, okpts
    string scalar knots_str
    real colvector rise, run, slope, beta
    real scalar alpha, M
    real matrix b_nns

    // Load data from Stata
    x0 = st_data(., indepvar, touse)
    x = nns_multiples(x0, grid_x = .)
    y = st_data(., depvar, touse)
    N = rows(x)

    // Degenerate support: the partition needs at least a few distinct
    // regressor values to form quadrants.  Report a friendly message.
    if (grid_x[1] > 0) st_store(., xused, touse, x)
    float_x = (nns_certain(x0, grid_x) ? 0 : nns_unit(indepvar, x0))
    unit_x = nns_apart(x, (float_x, (grid_x[1] > 0 ? 0 : nns_step(x))))
    size_x = nns_size(x)
    // the outcome enters the partition in the same way, but only there
    size_y = 0
    if (partition == "xy") {
        ys = nns_multiples(y, grid_y = .)
        unit_y = (nns_certain(y, grid_y) ? 0 : nns_unit(depvar, y))
        unit_y = nns_apart(ys, (unit_y, (grid_y[1] > 0 ? 0 : nns_step(ys))))
        size_y = nns_size(ys)
    }
    if (nns_ndistinct(x, size_x, unit_x) < 3) {
        st_local(fail_name, "the regressor has fewer than 3 distinct values in the estimation sample" +
            (nns_ndistinct(st_data(., indepvar, touse), 0, (0, 0)) < 3 ? "" :
             "; values that differ only by rounding error count as equal"))
        return
    }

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
            cx = nns_center(xg, noise)
            side = 1 :+ (xg :> cx + nns_tol(xg, noise, unit_x, size_x))
            if (partition == "xy") {
                yg = ys[idx]
                cy = nns_center(yg, noise)
                side = side + 2 :* (yg :> cy + nns_tol(yg, noise, unit_y, size_y))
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
    rp_t = J(K, 1, .)
    for (i = 1; i <= K; i++) {
        idx = selectindex(id :== groups[i])
        rp_x[i] = nns_center(x[idx], noise)
        rp_t[i] = nns_tol(x[idx], noise, unit_x, size_x)
        rp_y[i] = nns_center(y[idx], noise)
        rp_n[i] = rows(idx)
    }
    st_local(depth_name, strofreal(depth_used))
    st_local(ngroups_name, strofreal(K))

    // Merge regression points that share an x value, weighting by group size
    nns_consolidate(rp_x, rp_y, rp_n, rp_t, px=., py=., pn=., pt=., exactv, map1=.)

    // Boundary points at the smallest and largest x
    min_x = min(x)
    max_x = max(x)
    min_y = nns_endpoint_y(x, y, px, pt, 1, noise, unit_x, size_x, w_lo=.)
    max_y = nns_endpoint_y(x, y, px, pt, 0, noise, unit_x, size_x, w_hi=.)

    // Combine all points
    combined_x = (min_x \ max_x \ px)
    combined_y = (min_y \ max_y \ py)
    combined_t = (nns_dtol(min_x, size_x) + nns_ferr(min_x, unit_x) \
                  nns_dtol(max_x, size_x) + nns_ferr(max_x, unit_x) \ pt)

    // Guard: drop any candidate regression point with a missing coordinate
    // so a degenerate partition cannot propagate missing values into e(b)
    okpts = (combined_x :< .) :& (combined_y :< .)
    combined_x = select(combined_x, okpts)
    combined_y = select(combined_y, okpts)
    combined_t = select(combined_t, okpts)

    // A boundary point can fall on a regression point; average them
    nns_consolidate(combined_x, combined_y, J(rows(combined_x), 1, 1), combined_t,
                    sorted_x=., sorted_y=., sorted_w=., sorted_t=., exactv, map2=.)

    // If consolidation collapses to a single fit point, the segment
    // construction below has no run to work with; report cleanly.
    if (rows(sorted_x) < 2) {
        st_local(fail_name, "the partition produced fewer than two distinct fit points; the regressor may be nearly constant")
        return
    }
    sorted_x[1] = min_x
    sorted_x[rows(sorted_x)] = max_x
    st_matrix(tol_name, sorted_t)
    st_matrix(grid_name, grid_x)
    st_numscalar(unit_name, float_x)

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
    // boundary points: b = C * T * (centers \ low end \ high end).  T itself,
    // stored below that map, gives the values at the smallest x, the knots,
    // and the largest x.  Used only when the weights on y do not depend on y.
    if (exactv) {
        T = map2 * ((J(2, K, 0), I(2)) \ (map1, J(rows(map1), 2, 0)))
        W = J(M + 1, M + 2, 0)                       // slopes from points
        for (i = 1; i <= M + 1; i++) W[i, (i, i + 1)] = (-1, 1) / run[i]
        C = W \ J(1, M + 2, 0)
        for (i = 2; i <= M + 1; i++) C[i, .] = W[i, .] - W[i - 1, .]
        C[M + 2, .] = -sorted_x[1] * W[1, .]
        C[M + 2, 1] = C[M + 2, 1] + 1
        st_matrix(map_name, C * T \ T)
        for (i = 1; i <= K; i++) id[selectindex(id :== groups[i])] = J(rp_n[i], 1, -i)
        st_store(., tokens(wvars), touse, (-id, w_lo, w_hi))
    }
}

// Orthonormal columns Z with the same span as X, and R with Z = X * R.  The hat
// matrix is Z * Z', and R * R' is the inverse of X'X.  They come from a QR
// decomposition of X: when terms are almost collinear, X'X no longer has the
// digits that tell a leverage of 1 from one just below it.  Terms that are 0
// for every observation are left out.
void nns_qr(real matrix X, real matrix Z, real matrix R)
{
    real matrix H, R1
    real rowvector tau, p
    real colvector d
    real scalar r

    hqrdp(X, H = ., tau = ., R1 = ., p = .)
    d = abs(diagonal(R1))
    r = sum(d :> 1e-13 * d[1])
    Z = hqrdq1(H, tau)[|1, 1 \ ., r|]
    R = J(cols(X), r, 0)
    R[p[|1 \ r|], .] = solveupper(R1[|1, 1 \ r, r|], I(r))
}

// Does one cluster alone support part of the curve?  A holds the cross products
// of its rows of Z.  Then a combination of the terms is zero for all other
// observations, and I - A has an eigenvalue of zero.  An eigenvalue up to 1e-10
// counts as zero, and cholesky() finds one, because it has no result for a
// matrix that is not positive definite.  With balanced data, eigenvalues
// repeat, and cholesky() then gives the same answer in every version of Stata.
real scalar nns_alone(real matrix A)
{
    real scalar k

    k = cols(A)
    return(hasmissing(cholesky((1 - 1e-10) * I(k) - A)))
}

// Solution w of (I - A) * w = z, for the residuals of a fit without one cluster.
// If the cluster alone supports part of the curve, the solution has no part in
// the directions that only this cluster supports.  The first r columns of Q, from
// a QR decomposition with the largest columns first, span the other directions.
real colvector nns_leaveout(real matrix A, real colvector z, real scalar alone)
{
    real matrix S, H, R, Q, C
    real rowvector tau, p
    real scalar k, r

    k = cols(A)
    S = I(k) - A
    if (!alone) return(cholsolve(S, z))
    hqrdp(S, H = ., tau = ., R = ., p = .)
    Q = hqrdq(H, tau)
    for (r = min((k - 1, sum(abs(diagonal(R)) :> 1e-10))); r > 0; r--) {
        C = quadcross(Q[|1, 1 \ k, r|], S) * Q[|1, 1 \ k, r|]
        C = (C + C') / 2
        if (!hasmissing(cholesky(C - 1e-10 * I(r)))) {
            return(Q[|1, 1 \ k, r|] * cholsolve(C, quadcross(Q[|1, 1 \ k, r|], z)))
        }
    }
    return(J(k, 1, 0))
}

// Number of observations, or of clusters, without which part of the spline
// could not be estimated.  The fit passes through them, whatever their y.
real scalar nns_exactfit(string scalar touse, string scalar xvars, string scalar clvar)
{
    real matrix X, Z, R, info
    real colvector h, c, p, i
    real scalar g, count

    X = st_data(., tokens(xvars), touse)
    nns_qr((X, J(rows(X), 1, 1)), Z = ., R = .)
    h = rowsum(Z:^2)
    if (clvar == "") return(sum(h :> 1 - 1e-10))
    c = st_data(., clvar, touse)
    p = order((c, (1::rows(c))), (1, 2))
    info = panelsetup(c[p], 1)
    count = 0
    for (g = 1; g <= rows(info); g++) {
        i = p[|info[g, 1] \ info[g, 2]|]
        if (sum(h[i]) < 1 - 1e-10) continue
        count = count + nns_alone(quadcross(Z[i, .], Z[i, .]))
    }
    return(count)
}

// Residuals for vce(hc3): each residual is divided by one minus its leverage
// or, with clusters, the residuals of cluster g are multiplied by the inverse
// of I - H(g), where H(g) is the block of the hat matrix for that cluster.
// The result is the residual from a fit that leaves out the observation or the
// cluster.  Where that fit does not exist, because the observation or cluster
// alone supports part of the curve, its residual there is zero.  V_name
// receives the covariance matrix of the least-squares fit.  Returns the number
// of such observations or clusters, as nns_exactfit() does.
real scalar nns_hc3(string scalar touse, string scalar xvars, string scalar uvar,
             string scalar clvar, string scalar outvar, string scalar V_name)
{
    real matrix X, R, Z, Zg, A, M, V, info
    real colvector u, v, h, c, p, i, sg, zu
    real scalar g, k, count, alone

    X = st_data(., tokens(xvars), touse)
    u = st_data(., uvar, touse)
    nns_qr((X, J(rows(X), 1, 1)), Z = ., R = .)
    k = cols(Z)
    count = 0
    if (clvar == "") {
        h = rowsum(Z:^2)
        i = h :> 1 - 1e-10
        count = sum(i)
        v = (1 :- i) :* u :/ (1 :- h :* (1 :- i))
        M = quadcross(Z, v:^2, Z)
    }
    else {
        c = st_data(., clvar, touse)
        p = order((c, (1::rows(c))), (1, 2))
        info = panelsetup(c[p], 1)
        v = J(rows(X), 1, 0)
        M = J(k, k, 0)
        for (g = 1; g <= rows(info); g++) {
            i = p[|info[g, 1] \ info[g, 2]|]
            Zg = Z[i, .]
            A = quadcross(Zg, Zg)
            zu = quadcross(Zg, u[i])
            alone = (trace(A) < .5 ? 0 : nns_alone(A))
            count = count + alone
            v[i] = u[i] + Zg * nns_leaveout(A, zu, alone)
            sg = quadcross(Zg, v[i])
            M = M + sg * sg'
        }
    }
    st_store(., outvar, touse, v)
    V = R * M * R'
    st_matrix(V_name, (V + V') / 2)
    return(count)
}

// Covariance of the connected fit given x: map * (B' Omega B) * map', where
// the columns of B are the group averages and the two boundary points.  The
// lower half of the map gives the fitted values at the smallest x, the knots,
// and the largest x, whose covariance matrix goes to points_name.
void nns_exact_v(string scalar touse, string scalar wvars, string scalar map_name,
                 string scalar uvar, string scalar clvar, string scalar vcetype,
                 real scalar s2, real scalar df, string scalar V_name,
                 string scalar points_name)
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
            Z = sort((cg, ug), (1, 2))
            info = panelsetup(Z, 1)
            for (r = 1; r <= rows(info); r++) {
                S[Z[info[r, 1], 1], i] = quadsum(Z[|info[r, 1], 2 \ info[r, 2], 2|])
            }
        }
        Q = quadcross(S, S) * (vcetype == "hc3" ? 1 : (G / (G - 1)) * ((N - 1) / df))
    }
    r = rows(A) / 2
    V = A[|1, 1 \ r, .|] * Q * A[|1, 1 \ r, .|]'
    st_matrix(V_name, (V + V') / 2)
    V = A[|r + 1, 1 \ ., .|] * Q * A[|r + 1, 1 \ ., .|]'
    st_matrix(points_name, (V + V') / 2)
}

// Rank of a robust covariance matrix.  Its rows and columns are divided by the
// ordinary standard errors of the same quantities, whose variances are in the
// second matrix.  Where a robust variance is zero, rounding leaves a small
// number, and only a scale from outside shows that it is small.  If no variance
// is larger than the rounding error of the outcome, noise, allows, the whole
// matrix is zero, as when every cluster alone supports its part of the curve.
real scalar nns_rank(string scalar V_name, string scalar ord_name, real scalar noise)
{
    real matrix V
    real colvector d, s

    V = st_matrix(V_name)
    d = sqrt(diagonal(st_matrix(ord_name)))
    d = d + (d :== 0)
    V = V :/ (d * d')
    if (max(diagonal(V)) <= noise) return(0)
    s = svdsv(V)
    return(sum(s :> 1e-12 * max(s)))
}

// F statistic for all terms but the constant, which is last.  The estimates
// are divided by their standard errors first, so units do not matter.
real scalar nns_F(string scalar b_name, string scalar V_name)
{
    real matrix V
    real colvector b, d, i

    b = st_matrix(b_name)'
    V = st_matrix(V_name)
    d = sqrt(diagonal(V))
    i = selectindex(d[|1 \ rows(d) - 1|] :> 0)
    if (rows(i) == 0 | cols(i) == 0) return(.)
    b = b[i] :/ d[i]
    V = V[i, i] :/ (d[i] * d[i]')
    return(b' * cholsolve((V + V') / 2, b) / rows(i))
}

// e(V_points), or an empty matrix after a prefix that has replaced e(V)
real matrix nns_points_now()
{
    if (anyof(("bootstrap", "jackknife"), st_global("e(vce)"))) return(J(0, 0, .))
    return(st_matrix("e(V_points)"))
}

// Can least squares tell the slopes on the two sides of every knot apart?  t
// holds the smallest x, the knots, and the largest x, and u the distinct
// values of x in ascending order.  The fit is unique if every tent can be given
// a value of its own that lies inside it (Schoenberg and Whitney 1953).  With
// near above 0, these values must also be further than that from the ends of
// the tent and from each other, in units of the distance between the knots.
real scalar nns_unique_fit(real colvector u, real colvector t, real scalar near)
{
    real scalar i, p, k, now, last

    p = 1
    k = 1
    last = 0
    for (i = 1; i <= rows(t); i++) {
        for (; p <= rows(u); p++) {
            if (near > 0) {
                while (k < rows(t) - 1) {
                    if (u[p] < t[k + 1]) break
                    k++
                }
                now = k + (u[p] - t[k]) / (t[k + 1] - t[k])
            }
            if (i == 1) break
            if (u[p] <= t[i - 1] + near * (t[i] - t[i - 1])) continue
            if (near == 0) break
            if (now > last + near) break
        }
        if (p > rows(u)) return(0)
        if (i < rows(t)) {
            if (u[p] >= t[i + 1] - near * (t[i + 1] - t[i])) return(0)
        }
        last = now
        p++
    }
    return(1)
}

// 1 for the knots that least squares can use, 0 for the others.  A knot is
// added if the fit is still unique with it, and the knots with the widest
// ranges around them come first, so those left out lie in the narrowest
// ranges; of two equally wide, the left one comes first.  Observations at a
// knot must have its exact value.  tol holds the rounding of the points in t,
// and widths that differ only by rounding count as equal.
real colvector nns_usable_knots(real colvector x, real colvector t, real colvector tol,
                                real scalar near)
{
    real colvector u, i, use, w, wtol, first, rank
    real scalar j, M, a, b
    real rowvector size

    // the knots themselves and two values between them are enough to decide
    size = nns_size(x)
    u = J(0, 1, .)
    for (j = 1; j < rows(t); j++) {
        if (any(x :== t[j])) u = u \ t[j]
        i = selectindex((x :> t[j]) :& (x :< t[j + 1]))
        if (rows(i) > 0 & cols(i) > 0) {
            u = u \ min(x[i])
            if (max(x[i]) - min(x[i]) > nns_dtol(max(abs(x[i])), size)) u = u \ max(x[i])
        }
    }
    u = u \ t[rows(t)]

    M = rows(t) - 2
    use = J(M, 1, 0)
    w = t[|3 \ M + 2|] - t[|1 \ M|]
    wtol = 1e-6 * w + tol[|3 \ M + 2|] + tol[|1 \ M|]
    first = order((w, (1::M)), (-1, 2))
    rank = J(M, 1, 1)
    for (j = 2; j <= M; j++) {
        a = first[j - 1]
        b = first[j]
        rank[b] = rank[a] + (w[a] - w[b] > max(wtol[(a, b)]))
    }
    first = order((rank, (1::M)), (1, 2))
    for (j = 1; j <= M; j++) {
        use[first[j]] = 1
        if (!nns_unique_fit(u, select(t, 1 \ use \ 1), near)) use[first[j]] = 0
    }
    return(use)
}

// Values at x of the tents at t[2], t[3], ..., in k columns
real matrix nns_tent_values(real colvector x, real colvector t, real scalar k)
{
    real matrix T
    real colvector i
    real scalar j, K, h

    K = rows(t) - 1
    T = J(rows(x), k, 0)
    for (j = 1; j <= K; j++) {
        h = t[j + 1] - t[j]
        i = (j < K ? selectindex((x :>= t[j]) :& (x :< t[j + 1])) :
                     selectindex((x :>= t[j]) :& (x :<= t[j + 1])))
        if (rows(i) == 0 | cols(i) == 0) continue
        T[i, j] = (x[i] :- t[j]) / h
        if (j > 1) T[i, j - 1] = (t[j + 1] :- x[i]) / h
    }
    return(T)
}

// Terms for the least-squares fit
void nns_tents(string scalar xvar, string scalar touse,
               string scalar knotmat_name, string scalar tol_name,
               real scalar M, string scalar tentvars, string scalar map_name,
               string scalar points_name, string scalar count_name,
               real scalar near)
{
    // Tent-shaped terms at knots t[2], ..., t[M+2], where t holds the smallest
    // x, the M interior knots, and the largest x.  The tent at t[1] is left
    // out, because regress adds a constant.  The map turns the coefficients
    // d[1..M+1] and the constant c into the first slope, the M changes in
    // slope, and the intercept at x = 0.  If near is not missing, the knots
    // that least squares cannot use are left out of t; see nns_unique_fit()
    // for near.  Their change in slope is 0, and the terms left over at the
    // end are 0 for every observation.  The number
    // of terms in use goes to the local macro count_name, and the values of
    // the terms and the constant at all points of t to points_name.
    real colvector x, t, all, h, use, at
    real matrix map, D
    real scalar j, K

    x = st_data(., xvar, touse)
    t = min(x) \ (M > 0 ? st_matrix(knotmat_name) : J(0, 1, .)) \ max(x)
    all = t
    use = J(M, 1, 1)
    if (near < . & M > 0) {
        use = nns_usable_knots(x, t, st_matrix(tol_name), near)
        t = select(t, 1 \ use \ 1)
    }
    at = (M > 0 ? selectindex(use) : J(0, 1, .))
    K = rows(t) - 1
    st_local(count_name, strofreal(K))
    h = t[|2 \ K + 1|] - t[|1 \ K|]
    st_store(., tokens(tentvars), touse, nns_tent_values(x, t, M + 1))
    st_matrix(points_name, (nns_tent_values(all, t, M + 1), J(M + 2, 1, 1)))

    D = J(K, K, 0)
    for (j = 1; j <= K; j++) {
        D[j, j] = 1 / h[j]
        if (j > 1) D[j, j - 1] = -1 / h[j]
    }
    // columns K + 1, ..., M + 1 belong to the terms left over, the last
    // column to the constant
    map = J(M + 2, M + 2, 0)
    map[|1, 1 \ 1, K|] = D[1, .]
    for (j = 2; j <= K; j++) map[|at[j - 1] + 1, 1 \ at[j - 1] + 1, K|] = D[j, .] - D[j - 1, .]
    map[|M + 2, 1 \ M + 2, K|] = -t[1] :* D[1, .]
    map[M + 2, M + 2] = 1
    st_matrix(map_name, map)
}

// ereturn repost replaces the whole covariance matrix with zeros when a
// covariance exceeds the product of the two standard errors.  Rounding can
// cause that when a robust variance is zero or two estimates are perfectly
// correlated, as when one observation or cluster alone supports part of the
// curve.  Bring such covariances back to that product, and leave everything
// else as it is.
void nns_bound_v(string scalar V_name)
{
    real matrix V, L
    real colvector d

    V = st_matrix(V_name)
    d = diagonal(V) :* (diagonal(V) :> 0)
    L = sqrt(d) * sqrt(d)'
    V = V :* (abs(V) :<= L) + sign(V) :* L :* (abs(V) :> L)
    _diag(V, d)
    st_replacematrix(V_name, V)
}

// Square root of a variance; rounding can leave a zero variance negative
real scalar nns_root(real scalar v)
{
    return(v < 0 ? 0 : sqrt(v))
}

// Fitted value and standard error at each point in column 1 of F_name, which
// lists the smallest x, the knots, and the largest x, from the current results
void nns_fitted_now(string scalar F_name)
{
    real matrix F, V, P
    real rowvector b, a
    real scalar i, j, M

    F = st_matrix(F_name)
    b = st_matrix("e(b)")
    V = st_matrix("e(V)")
    P = nns_points_now()
    M = rows(F) - 2
    for (i = 1; i <= M + 2; i++) {
        a = J(1, M + 2, 0)
        a[1] = F[i, 1]
        for (j = 1; j <= M; j++) a[j + 1] = max((0, F[i, 1] - F[j + 1, 1]))
        a[M + 2] = 1
        F[i, 2] = a * b'
        if (rows(P) == M + 2) F[i, 3] = nns_root(P[i, i])
        else F[i, 3] = (rows(V) > 0 ? nns_root(a * V * a') : .)
    }
    st_replacematrix(F_name, F)
}

void nns_slopes_now(string scalar S_name)
{
    // Slopes and standard errors of the segments from the current results.
    // A prefix such as bootstrap may have replaced e(b) and e(V), and then the
    // standard errors come from e(V).  Segments joined by a knot that is not
    // used have one slope, that of the line between the knots in use.
    real matrix S, V, P
    real rowvector b, a
    real scalar s, i, j

    S = st_matrix(S_name)
    b = st_matrix("e(b)")
    V = st_matrix("e(V)")
    P = nns_points_now()
    for (s = 1; s <= rows(S); s++) {
        a = J(1, cols(b), 0)
        a[|1 \ s|] = J(1, s, 1)
        S[s, 3] = a * b'
        if (rows(P) == rows(S) + 1) {
            for (i = s; i > 1; i--) if (b[i] != 0 | V[i, i] != 0) break
            for (j = s + 1; j <= rows(S); j++) if (b[j] != 0 | V[j, j] != 0) break
            S[s, 4] = nns_root(P[i, i] - 2 * P[i, j] + P[j, j]) / (S[j - 1, 2] - S[i, 1])
        }
        else S[s, 4] = (rows(V) > 0 ? nns_root(a * V * a') : .)
    }
    st_replacematrix(S_name, S)
}

// Fitted values from the spline terms and a coefficient vector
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

// Build the per-segment matrix [x_lo, x_hi, slope, se, n], one row per segment.
// The slope is the sum of the first spline coefficients: the slope of the first
// segment plus the changes at the knots below.  Observations at a knot must
// have its exact value; they count toward the segment above it.
void nns_build_segments(string scalar touse, string scalar xvar, string scalar outname)
{
    real colvector x, ends
    real matrix out
    real scalar M, s

    x = st_data(., xvar, touse)
    M = cols(st_matrix("e(b)")) - 2
    ends = min(x) \ (M > 0 ? st_matrix("e(knotmat)") : J(0, 1, .)) \ max(x)

    out = J(M + 1, 5, .)
    for (s = 1; s <= M + 1; s++) {
        out[s, (1, 2)] = ends[(s, s + 1)]'
        if (s <= M) out[s, 5] = sum((x :>= ends[s]) :& (x :< ends[s + 1]))
        else out[s, 5] = sum(x :>= ends[s])
    }
    st_matrix(outname, out)
    nns_slopes_now(outname)
}

end
