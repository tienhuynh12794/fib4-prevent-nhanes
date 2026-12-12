import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
from scipy.optimize import minimize
import statsmodels.api as sm
rng=np.random.default_rng(2026); NB=300
d=pd.read_pickle('derived.pkl')
base=(d.age.between(30,79)&(d.w>0)&d.RIDEXPRG.ne(1)&~d.cvd_hx&d.elig.eq(1)&d.prev_ascvd.notna()&d.fib4.notna())
d['ev']=np.select([d.cvd_death,d.noncvd_death],[1,2],0); d['t']=d.fu_yr.clip(lower=1/24)
d['t10']=d.t.clip(upper=10); d['ev10']=np.where(d.t<=10,d.ev,0); d['cvd10n']=(d.ev10==1)  # 10-year horizon for statin-decision models
d['notlow']=d.fib4_cat.isin(['indet','high']).astype(float)
d['lp']=np.log(d.prev_ascvd/(100-d.prev_ascvd)); d['l2fib4']=np.log2(d.fib4); d['l2apri']=np.log2(d.apri)
d['apri_hi']=(d.apri>=0.5).astype(float)
dp1=d[base&~d.statin].copy(); dp2=d[base&d.SSBNP.notna()&(d.w_bnp>0)&~d.hf_hx].copy(); dp2['y']=(dp2.SSBNP>=125).astype(float)
# --- tools
def cif(g,at,w='w'):
    t=g.t.values; e=g.ev.values; ww=g[w].values; o=np.argsort(t); t,e,ww=t[o],e[o],ww[o]
    S=1.0; F=0.0; R=ww[::-1].cumsum()[::-1]
    ut=np.unique(t[t<=at])
    idx=np.searchsorted(t,ut,'left')
    for u,i in zip(ut,idx):
        m=t==u; d1=ww[m&(e==1)].sum(); d2=ww[m&(e==2)].sum(); n=R[i]
        F+=S*d1/n; S*=1-(d1+d2)/n
    return 100*F
def _tieidx(t):
    # t sorted descending; index of the last subject sharing each time (Breslow risk set = all with time >= t_i)
    return np.searchsorted(-t,-t,side='right')-1
def cox(X,t,e,w):
    mu=X.mean(0); sd=X.std(0); sd[sd==0]=1; Z=(X-mu)/sd
    o=np.argsort(-t,kind='stable'); Z,t,e,w=Z[o],t[o],e[o],w[o]; w=w/w.mean(); b=np.zeros(Z.shape[1]); L=_tieidx(t)
    for _ in range(50):
        r=w*np.exp(Z@b); cr=np.cumsum(r)[L]; crx=np.cumsum(r[:,None]*Z,0)[L]; crxx=np.cumsum(r[:,None,None]*Z[:,:,None]*Z[:,None,:],0)[L]
        m=crx/cr[:,None]; we=w*e
        g=np.sum(we[:,None]*(Z-m),0); H=np.sum(we[:,None,None]*(crxx/cr[:,None,None]-m[:,:,None]*m[:,None,:]),0)
        step=np.linalg.solve(H,g); b=b+step
        if np.max(np.abs(step))<1e-8: break
    return b/sd
LAST=None
def boot(df,fn,w='w'):
    # Rao-Wu rescaling bootstrap: n_h-1 PSUs drawn with replacement within each stratum, weights x n_h/(n_h-1)
    global LAST
    est=fn(df); reps=[]
    df=df.reset_index(drop=True); st=df.SDMVSTRA.values; ps=df.SDMVPSU.values
    groups=[]
    for s_ in np.unique(st):
        ms=st==s_; up=np.unique(ps[ms]); groups.append([np.where(ms&(ps==p))[0] for p in up])
    wv=df[w].values
    for _ in range(NB):
        idx=[]; mul=[]
        for G in groups:
            n=len(G); k=n-1 if n>1 else 1; f=n/max(n-1,1)
            for j in rng.choice(n,k,replace=True): idx.append(G[j]); mul.append(np.full(len(G[j]),f))
        idx=np.concatenate(idx); sub_=df.iloc[idx].copy(); sub_[w]=wv[idx]*np.concatenate(mul)
        try: reps.append(fn(sub_))
        except Exception: reps.append(np.full(np.shape(est),np.nan))
    reps=np.array(reps,dtype=float); LAST=reps; lo,hi=np.nanpercentile(reps,[2.5,97.5],axis=0); return est,lo,hi
def pboot(r,null=0.0):
    # two-sided percentile-bootstrap P value, consistent with the percentile CI
    r=np.asarray(r,float); r=r[np.isfinite(r)]; p=2*min(np.mean(r<=null),np.mean(r>=null)); return float(min(1.0,p))
def fmt(est,lo,hi,ex=False,dg=1):
    f=(lambda x:np.exp(x)) if ex else (lambda x:x)
    return [f"{f(a):.{dg}f} ({f(b):.{dg}f}–{f(c):.{dg}f})" for a,b,c in zip(np.atleast_1d(est),np.atleast_1d(lo),np.atleast_1d(hi))]
out=[]
def P(*a): s=' '.join(str(x) for x in a); print(s); out.append(s)
# ===== DP1
for lo_,hi_ in [(5,10),(3,10)]:
    P(f"\n### DP1 – Intermediate band {lo_}–<{hi_}% (statin-naive, no CVD)")
    band=dp1[(dp1.prev_ascvd>=lo_)&(dp1.prev_ascvd<hi_)]; hi10=dp1[dp1.prev_ascvd>=10]
    allg=pd.concat([band.assign(grp=np.where(band.notlow==1,'B_notlow','A_low')),hi10.assign(grp='C_ge10')])
    for at in [10,15]:
        fn=lambda g,at=at: np.array([cif(g[g.grp==k],at) for k in ['A_low','B_notlow','C_ge10']]+[cif(g[g.grp=='B_notlow'],at)-cif(g[g.grp=='A_low'],at), cif(g[g.grp=='C_ge10'],at)-cif(g[g.grp=='B_notlow'],at)])
        e,l,h=boot(allg,fn); r=fmt(e,l,h,dg=2)
        P(f"{at}-y CVD-death CIF %: FIB-4 low {r[0]} | FIB-4 not-low {r[1]} | PREVENT>=10% {r[2]} || diff notlow-low {r[3]} | diff >=10% minus notlow {r[4]}")
    P(" n:",allg.grp.value_counts().to_dict()," CVD deaths:",allg.groupby('grp').cvd_death.sum().to_dict())
    for lab,cols in [('FIB-4 not-low, adj PREVENT lp',['notlow','lp']),('FIB-4 not-low, adj PREVENT lp + age',['notlow','lp','age']),('APRI>=0.5, adj PREVENT lp',['apri_hi','lp'])]:
        fn=lambda g,cols=cols: cox(g[cols].values.astype(float),g.t.values,(g.ev==1).values.astype(float),g.w.values)[0]
        e,l,h=boot(band,fn); P(f" Cause-specific HR {lab}: {fmt(e,l,h,ex=True,dg=2)[0]}")
P("\n### DP1 – Whole statin-naive cohort: incremental association beyond PREVENT")
for lab,cols in [('per doubling FIB-4 | PREVENT lp',['l2fib4','lp']),('per doubling FIB-4 | PREVENT lp + age',['l2fib4','lp','age']),('per doubling APRI | PREVENT lp',['l2apri','lp'])]:
    fn=lambda g,cols=cols: cox(g[cols].values.astype(float),g.t.values,(g.ev==1).values.astype(float),g.w.values)[0]
    e,l,h=boot(dp1,fn); P(f" HR {lab}: {fmt(e,l,h,ex=True,dg=2)[0]}")
# NRI at 10% threshold, 10-y horizon
def nri(g):
    known=(g.cvd10)|(g.t>=10)|((g.ev==2)&(g.t<10))
    g=g[known]; ev=g.cvd10.values; w=g.w.values
    old=g.prev_ascvd>=10; new=old|((g.prev_ascvd>=5)&(g.notlow==1)); up=(new&~old).values
    return np.array([100*np.sum(w*ev*up)/np.sum(w*ev), -100*np.sum(w*(~ev)*up)/np.sum(w*~ev), 100*np.sum(w*up)/np.sum(w)])
e,l,h=boot(dp1,nri); r=fmt(e,l,h,dg=1)
P(f" Upgrade rule (5–<10% & FIB-4 not-low -> treat): event NRI {r[0]} | non-event NRI {r[1]} | % population upgraded {r[2]}")
# ===== DP2
P("\n### DP2 – NT-proBNP gate (no CVD/HF, NT-proBNP measured; weight = surplus-sera weight)")
P(" n=",len(dp2)," elevated n=",int(dp2.y.sum()))
def gates(g):
    W=g.w_bnp.values; y=g.y.values; res=[]
    for m in [g.prev_hf>=5, g.notlow==1, (g.prev_hf>=5)|(g.notlow==1)]:
        m=m.values; res+= [100*W[m].sum()/W.sum(), 100*(W*y)[m].sum()/W[m].sum(), 100*(W*y)[m].sum()/(W*y).sum()]
    return np.array(res)
e,l,h=boot(dp2,gates,w='w_bnp'); r=fmt(e,l,h)
for i,k in enumerate(['PREVENT-HF>=5%','FIB-4 not-low','PREVENT-HF>=5% OR FIB-4 not-low']):
    P(f" {k}: tested {r[3*i]} | yield {r[3*i+1]} | sensitivity {r[3*i+2]}")
sub=dp2[dp2.prev_hf<5].copy()
for lab,cols in [('crude',['notlow']),('adj age+sex',['notlow','age','age2','female']),('adj age+sex+PREVENT-HF lp',['notlow','age','age2','female','hlp']),('APRI>=0.5 adj age+sex',['apri_hi','age','age2','female'])]:
    sub['age2']=sub.age**2; sub['female']=sub.female.astype(float); sub['hlp']=np.log(sub.prev_hf/(100-sub.prev_hf))
    fn=lambda g,cols=cols: sm.GLM(g.y,sm.add_constant(g[cols].astype(float)),family=sm.families.Binomial(),freq_weights=g.w_bnp/g.w_bnp.mean()).fit().params.iloc[1]
    e,l,h=boot(sub,fn,w='w_bnp'); P(f" Below PREVENT-HF gate: OR elevated NT-proBNP, {lab}: {fmt(e,l,h,ex=True,dg=2)[0]}")
open('Step2_main_results.txt','w').write('\n'.join(out))
