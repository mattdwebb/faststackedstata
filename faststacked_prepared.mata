version 16

mata:
real scalar _fst_prepared_version() {
    return(1)
}
void _fst_prepare(string scalar vars,string scalar tn,string scalar cn,string scalar wn,string scalar out)
{
    real matrix dat,P,Z,H,R,Ru,ZZ,ranges
    real colvector t,c,w,ord,ix,key
    real rowvector tau
    real scalar q,j,at,n
    dat=st_data(.,tokens(vars)); t=st_data(.,tn); c=st_data(.,cn); w=st_data(.,wn)
    if(hasmissing(dat) | hasmissing(t) | hasmissing(c) | any(t:!=floor(t))) _error(459)
    q=cols(dat)+1; ord=order((c,t,(1::rows(c))),(1,2,3)); key=J(rows(ord),1,1)
    for(j=2;j<=rows(ord);j++) key[j]=key[j-1]+(c[ord[j]]!=c[ord[j-1]] | t[ord[j]]!=t[ord[j-1]])
    ranges=panelsetup(key,1)
    P=J(rows(ranges)*q,4+3*q,0)
    for(j=1;j<=rows(ranges);j++) {
        ix=ord[|ranges[j,1]\ranges[j,2]|]; n=rows(ix)
        if(q>2) Z=J(n,1,1),dat[ix,2..cols(dat)],dat[ix,1]
        else Z=J(n,1,1),dat[ix,1]
        ZZ=quadcross(Z,w[ix],Z)
        H=Z; _hqrd(H,tau,Ru)
        H=Z:*sqrt(w[ix]); _hqrd(H,tau,R)
        if(rows(R)<q) R=R\J(q-rows(R),q,0)
        if(rows(Ru)<q) Ru=Ru\J(q-rows(Ru),q,0)
        at=(j-1)*q+1
        P[|at,1\at+q-1,cols(P)|]=(J(q,1,c[ix[1]]),J(q,1,t[ix[1]]),J(q,1,n),J(q,1,sum(w[ix])),R,Ru,ZZ)
    }
    st_matrix(out,P)
}

void _fst_cached(string scalar pn,string scalar cn,string scalar an,string scalar un,
    real scalar lo,real scalar hi,string scalar control,real scalar native,string scalar out)
{
    real matrix P,cells,records,candidate,tse,cse,Map,Q,Qu,X,Xu,Y,B,V,S,Ag,bg,M
    real colvector groups,gr,a,use,ix,active,cohort,cohorts,eligible,ta,ca,et,ec,sv,b,score,v
    real scalar q,K,E,d,k,i,j,h,l,s,c,z,n,N,G,factor,est,se,at,tt,ct,minT,maxT
    P=st_matrix(pn); q=(cols(P)-4)/3; K=q-2; E=hi-lo+1; d=1+2*(E-1); k=d+K+1
    cells=P[(1::(rows(P)/q)):*q:-q:+1,1..4]
    gr=st_data(.,cn); a=st_data(.,an); use=st_data(.,un)
    groups=uniqrows(sort(select(gr,use),1)); active=J(rows(cells),1,0); cohort=J(rows(cells),1,.)
    for(i=1;i<=rows(groups);i++) {
        ix=selectindex(use:&(gr:==groups[i]))
        if(rows(ix)!=sum(select(cells[,3],cells[,1]:==groups[i])) | min(a[ix])!=max(a[ix])) _error(198)
        ix=selectindex(cells[,1]:==groups[i]); active[ix]=J(rows(ix),1,1)
        cohort[ix]=J(rows(ix),1,mean(select(a,use:&(gr:==groups[i]))))
    }
    cohorts=uniqrows(sort(select(cohort,active:&(cohort:>0):&(cohort:<.)),1))
    minT=min(select(cells[,2],active)); maxT=max(select(cells[,2],active))
    records=J(0,4,.); eligible=J(0,1,.)
    for(i=1;i<=rows(cohorts);i++) {
        if(cohorts[i]+lo<minT | cohorts[i]+hi>maxT) continue
        candidate=J(0,4,.)
        for(h=1;h<=E;h++) {
            ix=selectindex(active:&(cells[,2]:==cohorts[i]+lo+h-1))
            for(j=1;j<=rows(ix);j++) {
                c=ix[j]; z=cohort[c]==cohorts[i]
                s=(cohort[c]==0 | cohort[c]>=.) | cohort[c]>cohorts[i]+hi
                if(control=="never_treated") s=(cohort[c]==0 | cohort[c]>=.)
                if(control=="not_yet_treated") s=cohort[c]>cohorts[i]+hi & cohort[c]<.
                if(z | s) candidate=candidate\(c,rows(eligible)+1,h,z)
            }
        }
        s=1
        for(h=1;h<=E;h++) for(z=0;z<=1;z++) if(!sum((candidate[,3]:==h):&(candidate[,4]:==z))) s=0
        if(s) {
            records=records\candidate; eligible=eligible\cohorts[i]
        }
    }
    if(!rows(records)) _error(498)
    ta=ca=J(rows(eligible),1,0); tse=cse=J(rows(eligible),E,0); N=0
    for(j=1;j<=rows(records);j++) {
        c=records[j,1]; i=records[j,2]; h=records[j,3]; z=records[j,4]; N=N+cells[c,3]
        if(z) {
            ta[i]=ta[i]+cells[c,4]; tse[i,h]=tse[i,h]+cells[c,4]
        }
        else {
            ca[i]=ca[i]+cells[c,4]; cse[i,h]=cse[i,h]+cells[c,4]
        }
    }
    tt=sum(ta); ct=sum(ca); et=colsum(tse)'; ec=colsum(cse)'
    X=Xu=J(0,k,.); Y=J(0,1,.)
    groups=uniqrows(sort(cells[records[,1],1],1)); G=rows(groups)
    Ag=J(G*k,k,0); bg=J(G,k,0)
    for(j=1;j<=rows(records);j++) {
        c=records[j,1]; i=records[j,2]; h=records[j,3]; z=records[j,4]
        factor=z ? (ta[i]/tt)/(tse[i,h]/et[h]) : (ta[i]/tt)/(cse[i,h]/ec[h])
        Map=J(q,k+1,0); Map[1,1]=z; Map[1,k]=1; Map[q,k+1]=1
        l=1
        for(s=lo;s<=hi;s++) if(s!=-1) {
            l=l+1; Map[1,l]=(lo+h-1)==s
            l=l+1; Map[1,l]=((lo+h-1)==s)*z
        }
        for(s=1;s<=K;s++) Map[1+s,d+s]=1
        at=(c-1)*q+1
        Q=P[|at,5\at+q-1,4+q|]*Map
        Qu=P[|at,5+q\at+q-1,4+2*q|]*Map
        X=X\(Q[,1..k]*sqrt(factor)); Y=Y\(Q[,k+1]*sqrt(factor)); Xu=Xu\Qu[,1..k]
        if(native) {
            ix=selectindex(groups:==cells[c,1]); s=ix[1]
            M=Map'*P[|at,5+2*q\at+q-1,4+3*q|]*Map*factor
            Ag[|(s-1)*k+1,1\s*k,k|]=Ag[|(s-1)*k+1,1\s*k,k|]+M[1..k,1..k]
            bg[s,.]=bg[s,.]+M[1..k,k+1]'
        }
    }
    // Ill-conditioned boundary cases use the transparent observation-level path.
    sv=svdsv(Xu)
    if(rows(sv)<k | min(sv)<=1e-8*max(sv)) _error(409)
    b=qrsolve(X,Y)
    if(norm(X*b)>1e6*norm(Y-X*b)) _error(409)
    v=J(k,1,0); l=1
    for(s=lo;s<=hi;s++) if(s!=-1) {
        l=l+2
        if(s>=0) v[l]=1/(hi+1)
    }
    est=v'*b; se=.
    if(native) {
        if(G<2 | N<=k) _error(498)
        B=invsym(quadcross(X,X)); S=J(G,k,0)
        for(s=1;s<=G;s++) S[s,.]=bg[s,.]-(Ag[|(s-1)*k+1,1\s*k,k|]*b)'
        V=B*quadcross(S,S)*B*(G/(G-1)*(N-1)/(N-k))
        se=sqrt(v'*V*v)
    }
    st_matrix(out,(est,se,N,G))
}
end
