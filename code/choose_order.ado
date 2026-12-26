*! version 1.0.0  25dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! choose_order: chooses order() of nnsreg by repeated cross-validation
*! Support: eric.a.booth@gmail.com

program define choose_order, rclass sortpreserve
    version 16
    syntax varlist(min=2 max=2 numeric) [if] [in] [, ///
        ORDers(numlist integer >0) FOLds(integer 5) REPeats(integer 20) ///
        SEED(string) GENerate(passthru) BASis(passthru) NOPlot SLOPEPlot *]
    marksample touse
    gettoken y x : varlist
    if "`generate'`basis'" != "" {
        display as error "generate() and basis() are not allowed here; " ///
            "add them when you fit the chosen order"
        exit 198
    }
    if "`orders'" == "" local orders 1 2 3 4 5 6 7
    numlist "`orders'", sort
    local orders "`r(numlist)'"
    local orders : list uniq orders
    if `folds' < 2 | `repeats' < 1 {
        display as error "folds() must be at least 2 and repeats() at least 1"
        exit 198
    }
    tempname T held
    _estimates hold `held', restore nullok
    quietly count if `touse'
    if r(N) >= 4 * `folds' {
        // some options, such as vce(cluster), leave out more observations
        quietly nnsreg `y' `x' if `touse', `options' noplot
        quietly replace `touse' = e(sample)
        quietly count if `touse'
    }
    local n = r(N)
    if `n' < 4 * `folds' {
        display as error "too few observations for `folds' folds"
        exit 2001
    }
    if "`seed'" != "" set seed `seed'
    local rows : word count `orders'
    matrix `T' = J(`rows', 3, 0)
    matrix colnames `T' = order segments rmse
    matrix rownames `T' = `orders'
    tempvar u fold h e
    quietly {
        generate double `u' = .
        generate int `fold' = .
        generate double `e' = .
        forvalues r = 1/`repeats' {
            draw_folds `x' `touse' `u' `fold' `folds' `n'
            local i 0
            foreach o of local orders {
                local ++i
                replace `e' = .
                forvalues k = 1/`folds' {
                    nnsreg `y' `x' if `touse' & `fold' != `k', ///
                        order(`o') `options' noplot
                    predict double `h' if `touse' & `fold' == `k'
                    replace `e' = (`y' - `h')^2 if `touse' & `fold' == `k'
                    drop `h'
                }
                summarize `e', meanonly
                assert r(N) == `n' - 2
                matrix `T'[`i', 3] = `T'[`i', 3] + r(mean) / `repeats'
            }
        }
        local best 1
        local i 0
        foreach o of local orders {
            local ++i
            nnsreg `y' `x' if `touse', order(`o') `options' noplot
            matrix `T'[`i', 1] = `o'
            matrix `T'[`i', 2] = rowsof(e(segments))
            matrix `T'[`i', 3] = sqrt(`T'[`i', 3])
            // a difference in the last digits of a double is not a difference
            if `T'[`i', 3] < `T'[`best', 3] * (1 - 1e-10) local best `i'
        }
    }
    display as text _n "`folds'-fold cross-validation, `repeats' " ///
        cond(`repeats' == 1, "set", "sets") " of folds"
    display as text "order()   segments   held-out RMSE"
    forvalues i = 1/`rows' {
        display as result %7.0f `T'[`i', 1] %11.0f `T'[`i', 2] ///
            %16.5g `T'[`i', 3] as text cond(`i' == `best', "   smallest", "")
    }
    return scalar segments = `T'[`best', 2]
    return scalar order = `T'[`best', 1]
    return matrix table = `T'
end

// Draws one set of folds.  The first and the last observation in the order of
// the regressor get fold 0, which is always in the training data.
program define draw_folds
    version 16
    args x touse u fold folds n
    replace `u' = cond(`touse', runiform(), .)
    sort `touse' `x' `u'
    replace `u' = cond(_n == _N, -2, -1) ///
        if `touse' & (_n == _N | _n == _N - `n' + 1)
    sort `touse' `u'
    replace `fold' = cond(`u' < 0, 0, 1 + mod(_n, `folds')) if `touse'
end
