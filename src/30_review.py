import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
# Additional analyses requested during internal (co-author) review
import os, sys, json
s16=open(os.path.join(SRC_DIR,'16_v2.py')).read()
exec(s16[:s16.index('pops1={')])
exec(s16[s16.index('# ================= DECISION POINT 2'):s16.index("R['dp2']={}")])
s18=open(os.path.join(SRC_DIR,'18_firth.py')).read()
exec(s18[s18.index('from scipy.optimize import minimize'):s18.index('F={')])
NB=int(sys.argv[1]) if len(sys.argv)>1 else 500
WHAT=sys.argv[2] if len(sys.argv)>2 else 'all'
rng=np.random.default_rng(20261104)
from scipy.optimize import minimize
from scipy.stats import chi2
O={}
def P(*a): print(*a,flush=True)

# ---------- helpers
def firth_cox_obj(X,t,e,w):
    mu=X.mean(0); sd=X.std(0); sd[sd==0]=1; Z=(X-mu)/sd
    o=np.argsort(-t,kind='stable'); Z,t,e,w=Z[o],t[o],e[o],w[o]; w=w/w.mean(); we=w*e; L=_tieidx(t)
    def f(b):
        eta=Z@b; r=w*np.exp(eta); cr=np.cumsum(r)[L]; crx=np.cumsum(r[:,None]*Z,0)[L]
        crxx=np.cumsum(r[:,None,None]*Z[:,:,None]*Z[:,None,:],0)[L]; m=crx/cr[:,None]
        ll=np.sum(we*(eta-np.log(cr))); I=np.sum(we[:,None,None]*(crxx/cr[:,None,None]-m[:,:,None]*m[:,None,:]),0)
        sg,ld=np.linalg.slogdet(I); return -(ll+0.5*ld) if sg>0 else 1e10
    return f,sd
def firth_profile_ci(X,t,e,w,j=0):
    # profile penalized-likelihood CI (Heinze & Schemper) with normalised survey weights
    f,sd=firth_cox_obj(X,t,e,w); k=X.shape[1]
    fit=minimize(f,np.zeros(k),method='BFGS'); bh=fit.x; fmax=fit.fun
    def prof(bj):
        idx=[i for i in range(k) if i!=j]
        g=lambda z: f(np.insert(z,j,bj)); r=minimize(g,bh[idx],method='BFGS'); return 2*(r.fun-fmax)-chi2.ppf(0.95,1)
    from scipy.optimize import brentq
    lo=bh[j]-0.5;
    while prof(lo)<0 and lo>bh[j]-20: lo-=0.5
    hi=bh[j]+0.5
    while prof(hi)<0 and hi<bh[j]+20: hi+=0.5
    L=brentq(prof,lo,bh[j]); U=brentq(prof,bh[j],hi)
    return np.exp(np.array([bh[j],L,U])/sd[j])
def firth_logit_all(X,y,w):
    mu=X.mean(0); sd=X.std(0); sd[sd==0]=1; Z=np.column_stack([np.ones(len(y)),(X-mu)/sd]); w=w/w.mean()
    def f(b):
        eta=Z@b; p=np.clip(1/(1+np.exp(-eta)),1e-12,1-1e-12)
        ll=np.sum(w*(y*np.log(p)+(1-y)*np.log(1-p))); I=(Z*(w*p*(1-p))[:,None]).T@Z; sg,ld=np.linalg.slogdet(I)
        return -(ll+0.5*ld) if sg>0 else 1e10
    return minimize(f,np.zeros(Z.shape[1]),method='BFGS').x[1]/sd[0]
def wC(t,e,score,w):
    # weighted Harrell C for cause-specific events (others censored)
    o=np.argsort(t); t,e,score,w=t[o],e[o],score[o],w[o]
    num=0.0; den=0.0
    for i in np.where(e==1)[0]:
        m=t>t[i]; ww=w[i]*w[m]; s=score[m]
        num+=np.sum(ww*((score[i]>s)+0.5*(score[i]==s))); den+=np.sum(ww)
    return num/den
def zeros_rep(D,var='fib4_pos',ten=True):
    # count bootstrap replicates (Rao-Wu) with zero CVD deaths among FIB-4 positive
    col='cvd10n' if ten else 'cvd_death'
    return D
def rcs(x,knots):
    k=knots; K=len(k); out=[x]
    def p3(v): return np.maximum(v,0)**3
    for j in range(K-2):
        out.append(p3(x-k[j])-p3(x-k[K-2])*(k[K-1]-k[j])/(k[K-1]-k[K-2])+p3(x-k[K-1])*(k[K-2]-k[j])/(k[K-1]-k[K-2]))
    return np.column_stack(out)/ (k[-1]-k[0])**0
def rcs2(x,q=(0.1,0.5,0.9)):
    k=np.quantile(x,q); B=rcs(x,k); return B[:,0],B[:,1]

# ---------- composition of the guideline-indicated statin cohort
g=dc[dc.ckm_fib4]
O['composition']={'n':len(g),'dm':int(g.dm.sum()),'dm_pct_w':round(100*np.average(g.dm,weights=g.w),1),
  'cmrf2_only':int((~g.dm&(g.n_cmrf>=2)).sum()),'age_ge40_dm':int((g.dm&(g.age>=40)).sum()),'dm_lt40_or_gt75':int((g.dm&~g.age.between(40,75)).sum())}
P('composition',O['composition'])

# ================= AIM 1
pops1={'guideline':dc[dc.ckm_fib4],'all':dc}
DEC={'initiation':(3,5,5),'intensification':(5,10,10)}
if WHAT in('all','aim1'):
    O['req_hr']={}; O['zero_reps']={}; O['profile']={}
    for pn,D in pops1.items():
        for dec,(lo,hi,T) in DEC.items():
            band=D[(D.prev_ascvd>=lo)&(D.prev_ascvd<hi)]; pos=band[band.fib4_pos==1]; neg=band[band.fib4_pos==0]
            ppos=np.average(pos.prev_ascvd,weights=pos.w)/100; pneg=np.average(neg.prev_ascvd,weights=neg.w)/100
            req=np.log(1-T/100)/np.log(1-ppos)
            # profile CI for Firth HR
            try: pr=firth_profile_ci(band[['fib4_pos','lp']].values.astype(float),band.t.values,(band.ev==1).values.astype(float),band.w.values)
            except Exception as ex: pr=[np.nan]*3
            O['req_hr'][f'{pn}_{dec}']={'mean_pred_pos':round(100*ppos,2),'mean_pred_neg':round(100*pneg,2),'threshold':T,'required_hr':round(req,2),'firth_profile':[round(x,2) for x in pr]}
            # zero-event bootstrap replicates
            df=band.reset_index(drop=True); st=df.SDMVSTRA.values; ps=df.SDMVPSU.values; groups=[]
            for s_ in np.unique(st):
                ms=st==s_; up=np.unique(ps[ms]); groups.append([np.where(ms&(ps==p))[0] for p in up])
            z10=0; zall=0
            for _ in range(1000):
                idx=np.concatenate([G[j] for G in groups for j in rng.choice(len(G),max(len(G)-1,1),replace=True)])
                s_=df.iloc[idx]; z10+=int(s_[(s_.fib4_pos==1)].cvd10n.sum()==0); zall+=int(s_[(s_.fib4_pos==1)].cvd_death.sum()==0)
            O['zero_reps'][f'{pn}_{dec}']={'zero_10y_per1000':z10,'zero_full_per1000':zall}
            P('req',pn,dec,O['req_hr'][f'{pn}_{dec}'],O['zero_reps'][f'{pn}_{dec}'])
    # ---- incremental value across whole PREVENT range: delta C and NRI at 3/5/10%
    O['incr']={}
    for pn,D in pops1.items():
        D=D.copy(); D['l2fib4']=np.log2(D.fib4)
        def f(g,var):
            t=g.t10.values; e=(g.ev10==1).values.astype(float); w=g.w.values
            b0=cox(g[['lp']].values.astype(float),t,e,w); b1=cox(g[[var,'lp']].values.astype(float),t,e,w)
            s0=g.lp.values*b0[0]; s1=g[var].values*b1[0]+g.lp.values*b1[1]
            c0=wC(t,e,s0,w); c1=wC(t,e,s1,w)
            # reclassification on the PREVENT-ASCVD scale: multiply cumulative hazard by the model-based hazard ratio
            p=g.prev_ascvd.values/100; pn_=1-(1-p)**np.exp(s1-s0)
            cut=lambda x: np.digitize(100*x,[3,5,10])
            old=cut(p); new=cut(pn_); up=new>old; dn=new<old
            ev=(g.cvd10n.values==1); ne=~ev
            nri_e=(np.sum(w*ev*up)-np.sum(w*ev*dn))/np.sum(w*ev); nri_n=(np.sum(w*ne*dn)-np.sum(w*ne*up))/np.sum(w*ne)
            return np.array([np.exp(b1[0]),c0,c1,c1-c0,100*nri_e,100*nri_n,100*(nri_e+nri_n),100*np.average(up|dn,weights=w)])
        for var in ['l2fib4','fib4_pos']:
            e_,l_,h_=boot(D,lambda g: f(g,var)); r=fmt(e_,l_,h_,dg=3)
            O['incr'][f'{pn}_{var}']={'n':len(D),'events10':int(D.cvd10n.sum()),'HR':r[0],'C_base':r[1],'C_new':r[2],'dC':r[3],'NRI_event':fmt(e_,l_,h_,dg=1)[4],'NRI_nonevent':fmt(e_,l_,h_,dg=1)[5],'NRI':fmt(e_,l_,h_,dg=1)[6],'reclassified_pct':fmt(e_,l_,h_,dg=1)[7]}
            P('incr',pn,var,O['incr'][f'{pn}_{var}'])
    # ---- population sensitivity for Aim 1 (Firth HR, 10-y CIF)
    O['aim1_sens']={}
    dp1x=dp1.copy(); dp1x['predm']=dp1x.LBXGH.between(5.7,6.4)&~dp1x.dm
    dcx=dc.copy(); dcx['predm']=dcx.LBXGH.between(5.7,6.4)&~dcx.dm
    sets={'age_ge35':dc[dc.ckm_fib4&(dc.age>=35)],'add_prediabetes':dcx[dcx.ckm_fib4|dcx.predm],
          'broader_no_decision_exclusions':dp1[dp1.ckm_fib4],'age_adjusted':dc[dc.ckm_fib4]}
    for sn,D in sets.items():
        for dec,(lo,hi,T) in DEC.items():
            band=D[(D.prev_ascvd>=lo)&(D.prev_ascvd<hi)]; ref=D[(D.prev_ascvd>=hi)&(D.prev_ascvd<(10 if dec=='initiation' else 101))]
            cols=['fib4_pos','lp','age'] if sn=='age_adjusted' else ['fib4_pos','lp']
            e_,l_,h_=boot(band,lambda g: firth_cox(g[cols].values.astype(float),g.t.values,(g.ev==1).values.astype(float),g.w.values)[0])
            allg=pd.concat([band.assign(grp=np.where(band.fib4_pos==1,'pos','neg')),ref.assign(grp='ref')])
            e2,l2,h2=boot(allg,lambda g: np.array([cif(g[g.grp==k],10) for k in ['neg','pos','ref']]))
            O['aim1_sens'][f'{sn}_{dec}']={'n_neg_pos_ref':[int((band.fib4_pos==0).sum()),int((band.fib4_pos==1).sum()),len(ref)],
              'deaths_pos_full_10y':[int(band[band.fib4_pos==1].cvd_death.sum()),int(band[band.fib4_pos==1].cvd10n.sum())],'hr_firth':fmt(e_,l_,h_,ex=True,dg=2)[0],'cif10':fmt(e2,l2,h2)}
            P('aim1sens',sn,dec,O['aim1_sens'][f'{sn}_{dec}'])

# ================= AIM 2
if WHAT in('all','aim2','aim2b'):
    def addcov2(s):
        s=addcov(s); a1,a2=rcs2(s.age.values); s['a1'],s['a2']=a1,a2
        b1,b2=rcs2(s.BMXBMI.values); s['b1'],s['b2']=b1,b2; e1,e2=rcs2(s.egfr.values); s['e1'],s['e2']=e1,e2; return s
    for D in pops2.values(): pass
    dp2['bnp_age']=np.where(dp2.age>=75,(dp2.SSBNP>=450),(dp2.SSBNP>=125)).astype(float)
    dp2['any_age']=np.where(dp2.tnt_hi.notna(),((dp2.bnp_age==1)|(dp2.tnt_hi==1)).astype(float),np.nan)
    pops2={'guideline':dp2[dp2.ckm_fib4],'all':dp2}
    O['aim2_adj']={}
    for pn,D in (pops2.items() if WHAT!='aim2b' else []):
        for y in ['bnp_hi','tnt_hi','any_hi','bnp_age','any_age']:
            s=addcov2(D[D[y].notna()&(D.prev_hf<5)&D.BMXBMI.notna()&D.egfr.notna()])
            res={'n':len(s),'events_pos':int(s[s.fib4_pos==1][y].sum())}
            for lab,cols in [('base',['fib4_pos','age','age2','fem','hlp']),('plus_bmi_egfr',['fib4_pos','age','age2','fem','hlp','b1','b2','e1','e2']),('spline_age_bmi_egfr_noHF',['fib4_pos','a1','a2','fem','b1','b2','e1','e2'])]:
                e_,l_,h_=boot(s,lambda g,cols=cols: firth_logit_all(g[cols].values.astype(float),g[y].values.astype(float),g.w_bnp.values),w='w_bnp')
                res[lab]=fmt(e_,l_,h_,ex=True,dg=2)[0]
            O['aim2_adj'][f'{pn}_{y}']=res; P('aim2adj',pn,y,res)
    # exclusions and age restriction
    O['aim2_sens']={}
    for pn,D in pops2.items():
        for sn,m in {'excl_ntprobnp_ge400':D.SSBNP<400,'age_ge35':D.age>=35}.items():
            for y in ['bnp_hi','tnt_hi','any_hi']:
                s=addcov(D[m&D[y].notna()&(D.prev_hf<5)])
                e_,l_,h_=boot(s,lambda g: firth_logit_all(g[['fib4_pos','age','age2','fem','hlp']].values.astype(float),g[y].values.astype(float),g.w_bnp.values),w='w_bnp')
                O['aim2_sens'][f'{pn}_{sn}_{y}']={'n':len(s),'events_pos':int(s[s.fib4_pos==1][y].sum()),'or':fmt(e_,l_,h_,ex=True,dg=2)[0]}
                P('aim2sens',pn,sn,y,O['aim2_sens'][f'{pn}_{sn}_{y}'])
    # yield in the added group, tests per case, age-based comparator at equal burden (threshold re-derived in each replicate)
    O['aim2_yield']={}
    for pn,D in pops2.items():
        for y in ['bnp_hi','tnt_hi','any_hi']:
            Dy=D[D[y].notna()]
            def f(g):
                W=g.w_bnp.values; yv=g[y].values; T=W.sum(); Y=(W*yv).sum()
                m1=(g.prev_hf>=5).values; add=(~m1)&(g.fib4_pos==1).values; t2=W[m1|add].sum()/T
                o=np.argsort(-g.prev_hf.values); cw=np.cumsum(W[o])/T; k=np.searchsorted(cw,t2); thr=g.prev_hf.values[o][k]
                addt=(g.prev_hf.values>=thr)&~m1
                # age comparator: below gate, oldest first, same added burden
                below=np.where(~m1)[0]; oa=below[np.argsort(-g.age.values[below],kind='stable')]; ca=np.cumsum(W[oa])/T; ka=np.searchsorted(ca,t2-W[m1].sum()/T); adda=np.zeros(len(g),bool); adda[oa[:ka+1]]=True
                yf=(W*yv)[add].sum()/W[add].sum(); yt=(W*yv)[addt].sum()/W[addt].sum(); ya=(W*yv)[adda].sum()/W[adda].sum()
                detf=(W*yv)[m1|add].sum()/Y; deta=(W*yv)[m1|adda].sum()/Y
                return np.array([100*yf,100*yt,100*ya,1/yf,1/yt,1/ya,100*detf,100*deta,100*(detf-deta)])
            e_,l_,h_=boot(Dy,f,w='w_bnp'); r=fmt(e_,l_,h_,dg=1)
            O['aim2_yield'][f'{pn}_{y}']={'yield_added_fib4':r[0],'yield_added_threshold':r[1],'yield_added_age':r[2],'tests_per_case_fib4':r[3],'tests_per_case_threshold':r[4],'tests_per_case_age':r[5],'detection_fib4':r[6],'detection_age':r[7],'diff_fib4_minus_age':r[8]}
            P('yield',pn,y,O['aim2_yield'][f'{pn}_{y}'])
json.dump(O,open(f'review_v11_{WHAT}.json','w'),indent=1,default=float,ensure_ascii=False)
print('DONE')
