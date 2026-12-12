version 16
clear all
set more off
set type double
adopath ++ "."
set obs 1600
generate long state=ceil(_n/80)
generate int time=mod(floor((_n-1)/10),8)+1
generate long id=(state-1)*10+mod(_n-1,10)+1
generate double g=cond(state<=2,4,cond(state<=4,6,0))
generate double x1=sin(id*.31+time*.7)
generate double x2=cos(id*.13-time*.4)
generate double y=state*.1+time*.2+.8*x1-.4*x2+sin(state*time*.2)+cos(id*time*.17)
generate double w=.5+mod(_n,17)/10
generate double adoption=cond(g==0,.,g)
foreach adjusted in 0 1 {
    foreach weighted in 0 1 {
        local cv
        local co
        local wt
        local wo
        if `adjusted' {
            local cv x1 x2
            local co covariates(x1 x2)
        }
        if `weighted' {
            local wt [aw=w]
            local wo weightvar(w)
        }
        _faststacked_prepare y `cv' `wt', time(time) cluster(state) cache(P)
        forvalues omit=0/20 {
            preserve
            quietly keep if state!=`omit'
            quietly faststacked y, time(time) cluster(state) gvar(adoption) unit(state) window(-1 2) datamode(rcs) inference(native) `co' `wo'
            scalar B=r(estimate)
            scalar S=r(native_se)
            restore
            quietly _faststacked_cached if state!=`omit', cache(P) cluster(state) gvar(g) window(-1 2) native
            assert reldif(r(estimate),scalar(B))<1e-10
            assert reldif(r(native_se),scalar(S))<1e-10
            quietly _faststacked_cached if state!=`omit', cache(P) cluster(state) gvar(g) window(-1 2)
            assert reldif(r(estimate),scalar(B))<1e-10
            assert missing(r(native_se))
        }
    }
}
replace y=y+1e9
_faststacked_prepare y x1 x2, time(time) cluster(state) cache(P)
capture _faststacked_cached, cache(P) cluster(state) gvar(g) window(-1 2)
assert _rc==409
capture _faststacked_cached, cache(P) cluster(state) gvar(g) window(-1 2) native
assert _rc==409
display "PREPARED_STACKED_REGRESSION_PASS"
