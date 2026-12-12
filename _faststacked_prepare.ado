*! _faststacked_prepare 0.1.0 -- exact cell QR and cross-products for RCS scalar inference
program define _faststacked_prepare, rclass sortpreserve
    version 16
    syntax varlist(numeric min=1) [aw], TIME(varname numeric) CLuster(varname numeric) CACHE(name)
    capture mata: _fst_prepared_version()
    if _rc {
        quietly findfile faststacked_prepared.mata
        quietly run "`r(fn)'"
    }
    tempvar w
    quietly generate double `w'=1
    if "`weight'"!="" quietly replace `w' `exp'
    assert `w'>0 & !missing(`w')
    mata: _fst_prepare("`varlist'","`time'","`cluster'","`w'","`cache'")
    return scalar source_N=_N
end
