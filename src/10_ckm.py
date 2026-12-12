import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import pandas as pd, numpy as np, warnings, sys, os; warnings.filterwarnings('ignore')
src=open(os.path.join(SRC_DIR,'04_main.py')).read(); exec(src[:src.index('out=[]')])
NB=int(sys.argv[1]) if len(sys.argv)>1 else 1000
DATA=DATA_DIR
# diastolic BP
dbp=[]
for d_,f in [('NHANES 1999-2000/','BPX'),('NHANES 2001-2002/','BPX_B'),('NHANES 2003-2004/','BPX_C')]:
    b=pd.read_sas(f'{DATA}/{d_}{f}.xpt',format='xport',encoding='latin1'); b['SEQN']=b.SEQN.astype(int)
    b['dbp']=b[['BPXDI1','BPXDI2','BPXDI3','BPXDI4']].replace(0,np.nan).mean(axis=1); dbp.append(b[['SEQN','dbp']])
dbp=pd.concat(dbp)
# alcohol and viral hepatitis (needed for the MASLD definition)
def _rd(p): x=pd.read_sas(p,format='xport',encoding='latin1'); x['SEQN']=x.SEQN.astype(int); return x
_alq=[]
for d_,f in [('NHANES 1999-2000/','ALQ'),('NHANES 2001-2002/','ALQ_B'),('NHANES 2003-2004/','ALQ_C')]:
    a=_rd(f'{DATA}/{d_}{f}.xpt'); q=a.ALQ120Q.where(a.ALQ120Q<366); u=a.ALQ120U.map({1:52,2:12,3:1}); n=a.ALQ130.where(a.ALQ130<100)
    a['gday']=(q*u*n/365*14).where(q.notna()&u.notna()&n.notna()); a.loc[q==0,'gday']=0; _alq.append(a[['SEQN','gday']])
_alq=pd.concat(_alq)
_hep=pd.concat([_rd(f'{DATA}/{d_}{f}.xpt')[['SEQN','LBDHBG','LBDHCV']] for d_,f in [('NHANES 1999-2000/','LAB02'),('NHANES 2001-2002/','L02_B'),('NHANES 2003-2004/','L02_C')]])
hi65=lambda a,lo,hi: np.where(a>=65,hi,lo)
def prep(D):
    D=D.merge(dbp,on='SEQN',how='left').merge(_alq,on='SEQN',how='left').merge(_hep,on='SEQN',how='left')
    D['obese']=D.BMXBMI>=30
    D['htn']=(D.sbp>=130)|(D.dbp>=80)|D.bpmed
    male=~D.female
    D['dyslip']=((D.LBXTC-D.hdl)>=160)|(male&(D.hdl<40))|(D.female&(D.hdl<50))|D.statin
    D['n_cmrf']=D[['obese','htn','dyslip']].sum(axis=1)
    D['ckm_fib4']=D.dm|(D.n_cmrf>=2)
    D['hsi']=8*D.LBXSATSI/D.LBXSASSI+D.BMXBMI+2*D.dm+2*D.female
    # MASLD (2023 multisociety definition): steatosis (HSI >36) + >=1 cardiometabolic criterion, no heavy alcohol, no viral hepatitis
    wc_hi=np.where(D.female,D.BMXWAIST>=80,D.BMXWAIST>=94)
    D['cmrf_any']=(D.BMXBMI>=25)|wc_hi|D.dm|(D.LBXGLU>=100)|(D.LBXGH>=5.7)|(D.sbp>=130)|(D.dbp>=85)|D.bpmed|(male&(D.hdl<40))|(D.female&(D.hdl<50))|D.statin
    D['heavy_alc']=np.where(D.female,D.gday>20,D.gday>30)&D.gday.notna()
    D['viral']=(D.LBDHBG==1)|(D.LBDHCV==1)
    D['masld']=(D.hsi>36)&D.cmrf_any&~D.heavy_alc&~D.viral
    D['fib4_pos']=(D.fib4>=hi65(D.age,1.3,2.0)).astype(float)
    D['fib4_267']=(D.fib4>=2.67).astype(float)
    return D
dp1=prep(dp1); dp2=prep(dp2)
out=[]
def P(*a): s=' '.join(map(str,a)); print(s,flush=True); out.append(s)
P(f"NB={NB}")
for nm,D in [('DP1',dp1),('DP2',dp2)]:
    P(f"{nm}: n={len(D)}; CKM FIB-4-indicated n={int(D.ckm_fib4.sum())} ({100*np.average(D.ckm_fib4,weights=D.w if nm=='DP1' else D.w_bnp):.1f}% wt); HSI-MASLD n={int(D.masld.sum())}; diabetes {int(D.dm.sum())}; >=2 CMRF {int((D.n_cmrf>=2).sum())}")
def dp1_block(D,var,label):
    band=D[(D.prev_ascvd>=5)&(D.prev_ascvd<10)]; hi10=D[D.prev_ascvd>=10]
    allg=pd.concat([band.assign(grp=np.where(band[var]==1,'pos','neg')),hi10.assign(grp='hi')])
    ns={k:int((allg.grp==k).sum()) for k in ['neg','pos','hi']}; ev={k:int(allg[allg.grp==k].cvd_death.sum()) for k in ['neg','pos','hi']}
    pct=100*np.average(band[var],weights=band.w)
    e,l,h=boot(allg,lambda g: np.array([cif(g[g.grp==k],10) for k in ['neg','pos','hi']])); c=fmt(e,l,h)
    if band[var].sum()>=10 and band[band[var]==1].cvd_death.sum()>=3:
        e,l,h=boot(band,lambda g: cox(g[[var,'lp']].values.astype(float),g.t.values,(g.ev==1).values.astype(float),g.w.values)[0]); hr=fmt(e,l,h,ex=True,dg=2)[0]
    else: hr='NE (too few events)'
    def nri(g):
        known=(g.cvd10)|(g.t>=10)|((g.ev==2)&(g.t<10)); g=g[known]; evv=g.cvd10.values; w=g.w.values
        old=g.prev_ascvd>=10; up=((g.prev_ascvd>=5)&(g.prev_ascvd<10)&(g[var]==1)).values
        a=100*np.sum(w*evv*up)/np.sum(w*evv); b=-100*np.sum(w*(~evv)*up)/np.sum(w*~evv); return np.array([a,b,a+b])
    e,l,h=boot(D,nri); r=fmt(e,l,h)
    P(f"  [{label}] band n neg/pos/>=10%: {ns['neg']}/{ns['pos']}/{ns['hi']}, CVD deaths {ev['neg']}/{ev['pos']}/{ev['hi']}, % positive in band {pct:.1f}")
    P(f"  [{label}] 10-y CVD death %: negative {c[0]} | positive {c[1]} | PREVENT>=10% {c[2]}")
    P(f"  [{label}] HR positive vs negative (adj PREVENT): {hr} | NRI event {r[0]}, non-event {r[1]}, net {r[2]}")
def dp2_block(D,var,label):
    def gates(g):
        W=g.w_bnp.values; y=g.y.values; m1=(g.prev_hf>=5).values; m2=m1|(g[var]==1).values
        return np.array([100*W[m1].sum()/W.sum(),100*(W*y)[m1].sum()/(W*y).sum(),100*W[m2].sum()/W.sum(),100*(W*y)[m2].sum()/(W*y).sum(),W[m1].sum()/(W*y)[m1].sum(),W[m2].sum()/(W*y)[m2].sum()])
    e,l,h=boot(D,gates,w='w_bnp'); c=fmt(e,l,h)
    s=D[D.prev_hf<5].copy(); s['age2']=s.age**2; s['fem']=s.female.astype(float); s['hlp']=np.log(s.prev_hf/(100-s.prev_hf))
    pe=(100*np.average(s.y[s[var]==1],weights=s.w_bnp[s[var]==1]), 100*np.average(s.y[s[var]==0],weights=s.w_bnp[s[var]==0]))
    res=[]
    for cols in [['age','age2','fem'],['age','age2','fem','hlp']]:
        e2,l2,h2=boot(s,lambda g,cols=cols: sm.GLM(g.y,sm.add_constant(g[[var]+cols].astype(float)),family=sm.families.Binomial(),freq_weights=g.w_bnp/g.w_bnp.mean()).fit().params[var],w='w_bnp')
        res.append(fmt(e2,l2,h2,ex=True,dg=2)[0])
    P(f"  [{label}] n={len(D)}, elevated n={int(D.y.sum())}, elevated wt% {100*np.average(D.y,weights=D.w_bnp):.1f}")
    P(f"  [{label}] PREVENT-HF>=5%: tested {c[0]}, detected {c[1]}, tests/elevated {c[4]} | +{var}: tested {c[2]}, detected {c[3]}, tests/elevated {c[5]}")
    P(f"  [{label}] below gate: elevated % positive {pe[0]:.1f} vs negative {pe[1]:.1f}; n positive {int(s[var].sum())}; OR adj age+sex {res[0]}; +PREVENT-HF {res[1]}")
for popname,m1,m2 in [('ALL',slice(None),slice(None)),('CKM FIB-4-indicated (DM or >=2 CMRF)','ckm','ckm'),('HSI-MASLD','masld','masld')]:
    A=dp1 if popname=='ALL' else dp1[dp1[m1+('_fib4' if m1=='ckm' else '')]]
    B=dp2 if popname=='ALL' else dp2[dp2[m2+('_fib4' if m2=='ckm' else '')]]
    for var,lab in [('fib4_pos','FIB-4 >=1.3/2.0'),('fib4_267','FIB-4 >=2.67')]:
        if popname=='ALL' and var=='fib4_pos': continue
        P(f"\n### {popname} | {lab}")
        dp1_block(A,var,'DP1 '+lab); dp2_block(B,var,'DP2 '+lab)
open('Step5_CKM_FIB4_267.txt','w').write('\n'.join(out))
