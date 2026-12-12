import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
# Re-analysis v2: guideline-anchored populations, statin initiation/intensification, biomarkers, splines, interactions, sensitivity, phenotypes
import pandas as pd, numpy as np, os, warnings, json, sys; warnings.filterwarnings('ignore')
src=open(os.path.join(SRC_DIR,'04_main.py')).read(); exec(src[:src.index('out=[]')])
s10=open(os.path.join(SRC_DIR,'10_ckm.py')).read(); exec(s10[s10.index('DATA='):s10.index('dp1=prep(dp1)')])
NB=int(sys.argv[1]) if len(sys.argv)>1 else 1000
rng=np.random.default_rng(20261010)
def rd(p): x=pd.read_sas(p,format='xport',encoding='latin1'); x['SEQN']=x.SEQN.astype(int); return x
# alcohol
alq=[]
for d_,f in [('NHANES 1999-2000/','ALQ'),('NHANES 2001-2002/','ALQ_B'),('NHANES 2003-2004/','ALQ_C')]:
    a=rd(f'{DATA}/{d_}{f}.xpt'); q=a.ALQ120Q.where(a.ALQ120Q<366); u=a.ALQ120U.map({1:52,2:12,3:1}); n=a.ALQ130.where(a.ALQ130<100)
    a['gday']=(q*u*n/365*14).where(q.notna()&u.notna()&n.notna()); a.loc[q==0,'gday']=0; alq.append(a[['SEQN','gday']])
alq=pd.concat(alq)
# hepatitis
hep=[]
for d_,f in [('NHANES 1999-2000/','LAB02'),('NHANES 2001-2002/','L02_B'),('NHANES 2003-2004/','L02_C')]:
    p=f'{DATA}/{d_}{f}.xpt'
    if os.path.exists(p): h=rd(p); hep.append(h[['SEQN','LBDHBG','LBDHCV']])
hep=pd.concat(hep) if hep else pd.DataFrame(columns=['SEQN','LBDHBG','LBDHCV'])
HEP_COMPLETE=len([1 for d_,f in [('NHANES 2001-2002/','L02_B'),('NHANES 2003-2004/','L02_C')] if os.path.exists(f'{DATA}/{d_}{f}.xpt')])==2
# troponin
tp=f'{DATA}/NHANES 1999-2000/SSTROP_A.xpt'; TROP=os.path.exists(tp)
trop=rd(tp)[['SEQN','SSTNT']] if TROP else pd.DataFrame(columns=['SEQN','SSTNT'])
def prepv(D):
    D=prep(D).merge(trop,on='SEQN',how='left')
    D['nonhdl']=D.LBXTC-D.hdl
    D['tnt_hi']=np.where(D.SSTNT.notna(),(D.SSTNT>=np.where(D.female,14,22)).astype(float),np.nan)
    D['nfs_pos']=(D.nfs>=hi65(D.age,-1.455,0.12)).astype(float)
    D['l2fib4']=np.log2(D.fib4)
    return D
dp1=prepv(dp1); dp2=prepv(dp2)
dp2['bnp_hi']=(dp2.SSBNP>=125).astype(float)
if TROP: dp2['any_hi']=np.where(dp2.tnt_hi.notna(),((dp2.bnp_hi==1)|(dp2.tnt_hi==1)).astype(float),np.nan)
R={'TROP':TROP,'HEP_COMPLETE':HEP_COMPLETE}
def P(*a): print(*a,flush=True)
# ================= DECISION POINT 1
# risk-based decision cohort: exclude conditions with PREVENT-independent statin indication or outside LDL 70-189 analogue
dm4075=dp1.dm&dp1.age.between(40,75)
excl={'diabetes_40_75':dm4075,'egfr_lt60':dp1.egfr<60,'nonhdl_ge220':dp1.nonhdl>=220,'nonhdl_lt100':dp1.nonhdl<100}
R['dp1_excl']={k:int(v.sum()) for k,v in excl.items()}
keep=~(dm4075|(dp1.egfr<60)|(dp1.nonhdl>=220)|(dp1.nonhdl<100))
dc=dp1[keep].copy(); R['dp1_decision_n']=len(dc); R['dp1_decision_ckm']=int(dc.ckm_fib4.sum())
P('DP1 decision cohort',len(dc),R['dp1_excl'])
def dp1_block(D,lo,hi,reflo,refhi,var='fib4_pos'):
    band=D[(D.prev_ascvd>=lo)&(D.prev_ascvd<hi)]; ref=D[(D.prev_ascvd>=reflo)&(D.prev_ascvd<refhi)]
    allg=pd.concat([band.assign(grp=np.where(band[var]==1,'pos','neg')),ref.assign(grp='ref')])
    e,l,h=boot(allg,lambda g: np.array([cif(g[g.grp==k],10) for k in ['neg','pos','ref']]+[cif(g[g.grp=='pos'],10)-cif(g[g.grp=='neg'],10)]))
    out={'n':[int((band[var]==0).sum()),int((band[var]==1).sum()),len(ref)],'deaths':[int(band[band[var]==0].cvd_death.sum()),int(band[band[var]==1].cvd_death.sum()),int(ref.cvd_death.sum())],'deaths10':[int(band[band[var]==0].cvd10n.sum()),int(band[band[var]==1].cvd10n.sum()),int(ref.cvd10n.sum())],
         'cif':fmt(e,l,h),'pct_pos':round(100*np.average(band[var],weights=band.w),1)}
    if band[band[var]==1].cvd_death.sum()>=5:
        e2,l2,h2=boot(band,lambda g: cox(g[[var,'lp']].values.astype(float),g.t.values,(g.ev==1).values.astype(float),g.w.values)[0]); out['hr']=fmt(e2,l2,h2,ex=True,dg=2)[0]
    else: out['hr']='NE'
    return out
pops1={'hsi':dc[dc.masld]}
R['dp1']={}
for pn,D in pops1.items():
    for dec,(lo,hi,rlo,rhi) in {'initiation':(3,5,5,10),'intensification':(5,10,10,101)}.items():
        R['dp1'][f'{pn}_{dec}']=dp1_block(D,lo,hi,rlo,rhi); P('DP1',pn,dec,R['dp1'][f'{pn}_{dec}'])
# ================= DECISION POINT 2
outs=['bnp_hi']+(['tnt_hi','any_hi'] if TROP else [])
pops2={'hsi':dp2[dp2.masld]}
def glm(g,y,cols,w='w_bnp'):
    g=g[g[y].notna()]
    return sm.GLM(g[y],sm.add_constant(g[cols].astype(float)),family=sm.families.Binomial(),freq_weights=g[w]/g[w].mean()).fit().params
def addcov(s):
    s=s.copy(); s['age2']=s.age**2; s['fem']=s.female.astype(float); s['hlp']=np.log(s.prev_hf/(100-s.prev_hf)); return s
R['dp2']={}
for pn,D in pops2.items():
    for y in outs:
        Dy=D[D[y].notna()]; W=Dy.w_bnp.values; yy=Dy[y].values
        s=addcov(Dy[Dy.prev_hf<5])
        prev=(100*np.average(s[y][s.fib4_pos==1],weights=s.w_bnp[s.fib4_pos==1]),100*np.average(s[y][s.fib4_pos==0],weights=s.w_bnp[s.fib4_pos==0]))
        res={'n':len(Dy),'n_y':int(yy.sum()),'wt_y':round(100*np.average(yy,weights=W),1),'below_n_pos':int(s.fib4_pos.sum()),'below_y_pos':int(s[s.fib4_pos==1][y].sum()),'prev_pos_neg':[round(prev[0],1),round(prev[1],1)]}
        for lab,cols in [('or_agesex',['fib4_pos','age','age2','fem']),('or_hf',['fib4_pos','age','age2','fem','hlp'])]:
            e,l,h=boot(s,lambda g,cols=cols: glm(g,y,cols)['fib4_pos'],w='w_bnp'); res[lab]=fmt(e,l,h,ex=True,dg=2)[0]
        # gate and equal-burden comparison with bootstrap CI for the detection difference
        def eff(g):
            W=g.w_bnp.values; yv=g[y].values; T=W.sum(); Y=(W*yv).sum()
            m1=(g.prev_hf>=5).values; m2=m1|(g.fib4_pos==1).values
            t2=W[m2].sum()/T
            # threshold that tests the same proportion: sort by prev_hf descending
            o=np.argsort(-g.prev_hf.values); cw=np.cumsum(W[o])/T; k=np.searchsorted(cw,t2); sel=o[:k+1]
            det_thr=(W*yv)[sel].sum()/Y
            return np.array([100*W[m1].sum()/T,100*(W*yv)[m1].sum()/Y,100*t2,100*(W*yv)[m2].sum()/Y,100*det_thr,100*((W*yv)[m2].sum()/Y-det_thr),g.prev_hf.values[o][k]])
        e,l,h=boot(Dy,eff,w='w_bnp'); res['eff']=fmt(e,l,h); R['dp2'][f'{pn}_{y}']=res; P('DP2',pn,y,res)
json.dump(R,open('masld_v2.json','w'),default=float,ensure_ascii=False)
print('DONE')
