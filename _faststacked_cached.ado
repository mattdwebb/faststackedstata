*! _faststacked_cached 0.1.0 -- assignment-specific scalar inference from prepared primitives
program define _faststacked_cached, rclass
    version 16
    syntax [if] [in], CACHE(name) CLuster(varname numeric) GVAR(varname numeric) ///
        WINDOW(numlist integer min=2 max=2) [NATIVE CONTROLGroup(string)]
    capture mata: _fst_prepared_version()
    if _rc {
        quietly findfile faststacked_prepared.mata
        quietly run "`r(fn)'"
    }
    marksample use
    local low : word 1 of `window'
    local high : word 2 of `window'
    if `low'>-1 | `high'<0 exit 198
    if "`controlgroup'"=="" local controlgroup both
    if !inlist("`controlgroup'","both","never_treated","not_yet_treated") exit 198
    tempname ans
    mata: _fst_cached("`cache'","`cluster'","`gvar'","`use'",`low',`high',"`controlgroup'",("`native'"!=""),"`ans'")
    return scalar estimate=`ans'[1,1]
    return scalar native_se=`ans'[1,2]
    return scalar native_df=.
    if "`native'"!="" return scalar native_df=`ans'[1,4]-1
    return scalar N=`ans'[1,3]
    return scalar N_clust=`ans'[1,4]
    if (colsof(`cache')-4)/3==2 return local target_label "trimmed aggregate ATT: equal mean over post event times"
    else return local target_label "regression-adjusted Q-weighted post-event contrast"
    return local native_method "Stacked original-cluster CR1"
end
