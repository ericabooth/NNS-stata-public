*! version 1.1.0  22dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! nnsreg_estat: estat after nnsreg
*! Support: eric.a.booth@gmail.com
* Versions
* 1.1.0  22dec2026  estat bootstrap, after the bootstrap prefix.

program define nnsreg_estat
    version 16.0
    if "`e(cmd)'" != "nnsreg" {
        error 301
    }
    gettoken sub : 0, parse(", ")
    if "`e(prefix)'" == "bootstrap" & strlen("`sub'") >= 4 & strpos("bootstrap", "`sub'") == 1 {
        estat_default `0'
        exit
    }
    di as error "estat is not supported after nnsreg"
    exit 321
end
