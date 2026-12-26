*! version 2.0.0  25dec2026
*! Chooses the number of knots of a spline by repeated five-fold
*! cross-validation, with the rule and the folds of the command choose_order,
*! which comes with nnsreg.
*!
*! Running this file defines the program choose_knots:
*!
*!     choose_knots yvar xvar [if] [in] [, knots(numlist) cubic folds(#)
*!         repeats(#) seed(#)]
*!
*! The spline has connected straight lines with knots at evenly spaced
*! percentiles of the regressor, as in mkspline, pctile, or, with cubic, it is
*! the restricted cubic spline of mkspline, cubic.  The number of knots with
*! the smallest error is left in r(knots).  The defaults are knots(1/40), which
*! allows about as many segments as orders 1 to 7 in samples of 200 to 300
*! observations, and knots(3/7) with cubic; folds(5); and repeats(20).  With the
*! same seed(), folds(), and repeats(), the folds are those of choose_order.
*! Forty knots need at least 52 observations.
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
    // a linear spline with k knots has k + 2 terms, a cubic one k
    local terms = real(word("`knots'", -1)) + 2 * ("`cubic'" == "")
    if `terms' > `n' - ceil((`n' - 2) / `folds') {
        display as error "too few observations for so many knots; " ///
            "specify smaller numbers in knots()"
        exit 2001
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
        // a difference in the last digits of a double is not a difference
        if `T'[`i', 2] < `T'[`best', 2] * (1 - 1e-10) local best `i'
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
// choose_order.ado has the same program.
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
