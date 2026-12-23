*! version 2.0.0  23dec2026
*! Writes Stata output in the LaTeX form that the Stata Journal uses
*! (.log.tex), with the command sjlog of the sjlatex package.
*!
*! Run it from the top folder of the repository, which writes the excerpts to
*! examples/output/, or from a folder that contains the command and the example
*! datasets, which writes them there.  In both cases the commands in the
*! excerpts work as typed when the datasets are in the current folder.
clear all
set more off
set linesize 79

capture confirm file "code/nnsreg.ado"
if _rc == 0 {
    // repository: work in a folder that holds copies of the needed files
    capture mkdir "examples/output"
    capture mkdir "examples/output/sjlogs"
    foreach f in nnsreg.ado nnsreg_p.ado nnsreg_estat.ado nnsreg.sthlp {
        copy "code/`f'" "examples/output/sjlogs/`f'", replace
    }
    foreach f in texas_education texas_water clustered_peak_dip {
        copy "examples/`f'.dta" "examples/output/sjlogs/`f'.dta", replace
    }
    local top "`c(pwd)'"
    cd "examples/output/sjlogs"
}
adopath ++ "`c(pwd)'"
which nnsreg

// 1. Default fit, with the slope of every segment
sjlog using nnsreg_ex_slopes, replace
use texas_education, clear
nnsreg staar_pass spend_pupil, slopes noplot
sjlog close, replace

// 2. The same knots with least squares, and both sets of coefficients
sjlog using nnsreg_ex_edu, replace
estimates store edu_connect
quietly nnsreg staar_pass spend_pupil, method(ols) noplot
estimates store edu_ols
estimates table edu_connect edu_ols, b(%9.3f) se(%9.3f) stats(r2 rmse N)
sjlog close, replace

// 3. Fitted values at the ends of the segments
sjlog using nnsreg_ex_fitted, replace
nnsreg, fitted
sjlog close, replace

// 4. The segments in a regression with other regressors
sjlog using nnsreg_ex_basis, replace
use texas_water, clear
quietly nnsreg water_loss pipe_age, basis(age_) noplot
regress water_loss age_*, vce(robust)
lincom age_9 - age_1
sjlog close, replace

if "`top'" != "" {
    foreach f in slopes edu fitted basis {
        copy "nnsreg_ex_`f'.log.tex" "`top'/examples/output/nnsreg_ex_`f'.log.tex", replace
    }
    // remove the copies
    local files : dir "." files "*"
    foreach f of local files {
        erase "`f'"
    }
    cd "`top'"
    rmdir "examples/output/sjlogs"
}

di "Excerpts written."
