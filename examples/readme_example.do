*! version 1.0.0  23dec2026
*! The example in README.md: diastolic blood pressure by age (webuse nhanes2).
*! Run it from the top folder of the repository; it needs an internet
*! connection.  The graph goes to examples/output/.
clear all
set more off
capture set scheme stcolor
adopath ++ "`c(pwd)'/code"
capture mkdir "examples/output"

webuse nhanes2, clear
nnsreg bpdiast age, vce(robust) slopes basis(age_) noplot
nnsreg, fitted
nnsreg, slopeplot graph_opts(title("") subtitle("") xsize(6.5) ysize(4) ///
    ytitle("Change in diastolic pressure per year of age (mm Hg)", size(small)) ///
    xtitle("Age in years", size(small)))
graph export "examples/output/readme_slopes.png", replace width(1400)

svy: regress bpdiast age_* i.sex bmi i.race
lincom age_2 - age_1
