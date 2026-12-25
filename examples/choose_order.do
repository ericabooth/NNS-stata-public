*! version 1.0.0  24dec2026
*! Chooses the order() of nnsreg by repeated five-fold cross-validation.
*!
*! Running this file defines the program choose_order:
*!
*!     choose_order yvar xvar [if] [in] [, orders(numlist) folds(#)
*!         repeats(#) seed(#) nnsreg_options]
*!
*! For every order, nnsreg is fitted to four fifths of the sample and predicts
*! the remaining fifth, five times, so that every observation is predicted
*! once.  The knots are placed again each time.  One observation with the
*! smallest value of the regressor and one with the largest stay in the
*! training data, so no prediction lies outside the range.  repeats() draws new
*! folds and averages the squared errors.  With one set of folds, the choice
*! can depend on the draw; use 20 or more in an analysis.  Folds are drawn by
*! observation, so the observations should be independent of one another.
*!
*! The program lists the root mean squared error of the held-out observations
*! for every order and leaves the order with the smallest one in r(order) (the
*! smaller order if two are equal).  The defaults are orders(1/7), folds(5),
*! and repeats(20).  Other options, such as method(ols), are passed on to
*! nnsreg.  Estimation results that are in memory stay there.
*!
*! Example, with the files that net get copies into the current folder:
*!
*!     do choose_order.do
*!     use texas_education, clear
*!     choose_order staar_pass spend_pupil, seed(1)
*!     nnsreg staar_pass spend_pupil, order(`r(order)')
*!
*! An order that is chosen this way depends on the outcome.  Report how it was
*! chosen, and show the result at the default order as well.
*!
*! The file also defines choose_knots, which the example scripts use to choose
*! the number of knots of a spline by the same rule and with the same folds:
*!
*!     choose_knots yvar xvar [if] [in] [, knots(numlist) cubic folds(#)
*!         repeats(#) seed(#)]
*!
*! The spline has connected straight lines with knots at evenly spaced
*! percentiles of the regressor, as in mkspline, pctile, or, with cubic, it is
*! the restricted cubic spline of mkspline, cubic.  The number of knots with
*! the smallest error is left in r(knots).  The defaults are knots(1/40), which
*! allows about as many segments as orders 1 to 7 in samples of 200 to 300
*! observations, and knots(3/7) with cubic.
capture program drop choose_order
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
    quietly count if `touse'
    if r(N) < 4 * `folds' {
        display as error "too few observations for `folds' folds"
        exit 2001
    }
    tempname T held
    _estimates hold `held', restore nullok
    // some options, such as vce(cluster), leave out more observations
    quietly nnsreg `y' `x' if `touse', `options' noplot
    quietly replace `touse' = e(sample)
    quietly count if `touse'
    local n = r(N)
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
            if `T'[`i', 3] < `T'[`best', 3] local best `i'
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

capture program drop choose_knots
program define choose_knots, rclass sortpreserve
    version 16
    syntax varlist(min=2 max=2 numeric) [if] [in] [, ///
        KNOTs(numlist integer >0) CUBic FOLds(integer 5) ///
        REPeats(integer 20) SEED(string)]
    marksample touse
    gettoken y x : varlist
    if "`knots'" == "" local knots = cond("`cubic'" == "", "1/40", "3/7")
    if "`cubic'" == "" numlist "`knots'", sort
    else numlist "`knots'", sort range(>=3 <=7)
    local knots "`r(numlist)'"
    local knots : list uniq knots
    quietly count if `touse'
    local n = r(N)
    if `folds' < 2 | `repeats' < 1 | `n' < 4 * `folds' {
        display as error "too few folds, repeats, or observations"
        exit 198
    }
    if "`seed'" != "" set seed `seed'
    local rows : word count `knots'
    tempname T
    matrix `T' = J(`rows', 2, 0)
    matrix colnames `T' = knots rmse
    matrix rownames `T' = `knots'
    tempvar u fold
    quietly {
        generate double `u' = .
        generate int `fold' = .
        forvalues r = 1/`repeats' {
            draw_folds `x' `touse' `u' `fold' `folds' `n'
            mata: spline_errors("`y'", "`x'", "`fold'", "`touse'", ///
                "`knots'", "`cubic'" != "", "`T'")
        }
    }
    local best 1
    forvalues i = 1/`rows' {
        matrix `T'[`i', 1] = real(word("`knots'", `i'))
        matrix `T'[`i', 2] = sqrt(`T'[`i', 2] / (`repeats' * (`n' - 2)))
        if `T'[`i', 2] < `T'[`best', 2] local best `i'
    }
    display as text _n "`folds'-fold cross-validation, `repeats' " ///
        cond(`repeats' == 1, "set", "sets") " of folds"
    display as text "knots   held-out RMSE"
    forvalues i = 1/`rows' {
        display as result %5.0f `T'[`i', 1] %16.5g `T'[`i', 2] ///
            as text cond(`i' == `best', "   smallest", "")
    }
    return scalar knots = `T'[`best', 1]
    return matrix table = `T'
end

// Draws one set of folds.  The first and the last observation in the order of
// the regressor get fold 0, which is always in the training data.
capture program drop draw_folds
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

version 16
capture mata: mata drop spline_errors()
capture mata: mata drop spline_knots()
capture mata: mata drop spline_terms()
mata:
// adds the squared errors of the held-out observations to column 2 of a matrix
void spline_errors(string scalar y, string scalar x, string scalar fold,
    string scalar touse, string scalar knots, real scalar cubic,
    string scalar table)
{
    real colvector Y, X, F, train, test, v, t, b
    real rowvector k
    real matrix T
    real scalar f, j

    Y = st_data(., y, touse)
    X = st_data(., x, touse)
    F = st_data(., fold, touse)
    k = strtoreal(tokens(knots))
    T = st_matrix(table)
    for (f = 1; f <= max(F); f++) {
        train = selectindex(F :!= f)
        test = selectindex(F :== f)
        v = sort(X[train], 1)
        for (j = 1; j <= cols(k); j++) {
            t = spline_knots(v, k[j], cubic)
            b = qrsolve(spline_terms(X[train], t, cubic), Y[train])
            T[j, 2] = T[j, 2] +
                quadsum((Y[test] - spline_terms(X[test], t, cubic) * b) :^ 2)
        }
    }
    st_replacematrix(table, T)
}

// knots at the percentiles that mkspline uses; v is sorted, and equal knots
// count once
real colvector spline_knots(real colvector v, real scalar k, real scalar cubic)
{
    real colvector p, i, t
    real scalar n

    if (!cubic)      p = 100 * (1::k) / (k + 1)
    else if (k == 3) p = (10 \ 50 \ 90)
    else if (k == 4) p = (5 \ 35 \ 65 \ 95)
    else if (k == 5) p = (5 \ 27.5 \ 50 \ 72.5 \ 95)
    else if (k == 6) p = (5 \ 23 \ 41 \ 59 \ 77 \ 95)
    else             p = (2.5 \ 18.33 \ 34.17 \ 50 \ 65.83 \ 81.67 \ 97.5)
    // percentiles as in centile: between two neighbors in the order of v
    n = rows(v)
    p = (n + 1) * p / 100
    i = floor(p)
    t = (i :>= 1 :& i :< n) :* (p - i)
    i = rowmin((rowmax((i, J(k, 1, 1))), J(k, 1, n - 1))) + (i :>= n)
    t = v[i] + t :* (v[rowmin((i :+ 1, J(k, 1, n)))] - v[i])
    // the outer knots of the cubic spline have 4 observations beyond them
    if (cubic) t = rowmin((rowmax((t, J(k, 1, v[5]))), J(k, 1, v[n - 4])))
    return(uniqrows(t))
}

real matrix spline_terms(real colvector x, real colvector t, real scalar cubic)
{
    real matrix Z
    real scalar k

    k = rows(t)
    Z = J(1, k, x) :- t'
    Z = Z :* (Z :> 0)
    if (cubic & k < 3) return((J(rows(x), 1, 1), x))
    if (cubic) {
        Z = Z :^ 3
        Z = (Z[|1, 1 \ ., k - 2|] - (Z[., k - 1] * (t[k] :- t[|1 \ k - 2|]') -
            Z[., k] * (t[k - 1] :- t[|1 \ k - 2|]')) / (t[k] - t[k - 1])) /
            (t[k] - t[1])^2
    }
    return((J(rows(x), 1, 1), x, Z))
}
end
