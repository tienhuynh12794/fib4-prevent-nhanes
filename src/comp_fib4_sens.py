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
outs=['bnp_hi']+(['tnt_hi','any_hi'] if TROP else [])
pops2={'guideline':dp2[dp2.ckm_fib4],'all':dp2,'hsi':dp2[dp2.masld]}
def glm(g,y,cols,w='w_bnp'):
    g=g[g[y].notna()]
    return sm.GLM(g[y],sm.add_constant(g[cols].astype(float)),family=sm.families.Binomial(),freq_weights=g[w]/g[w].mean()).fit().params
def addcov(s):
    s=s.copy(); s['age2']=s.age**2; s['fem']=s.female.astype(float); s['hlp']=np.log(s.prev_hf/(100-s.prev_hf)); return s


import json
R3={}
for pn in ['guideline','all']:
    for y in ['bnp_hi','tnt_hi']:
        D=pops2[pn]; s=addcov(D[D[y].notna()&(D.prev_hf<5)].copy())
        s=s[s.BMXBMI.notna()]
        for c,v in [('lAST',np.log(s.LBXSASSI)),('lALT',np.log(s.LBXSATSI)),('lPLT',np.log(s.LBXPLTSI)),('lAAR',np.log(s.LBXSASSI/s.LBXSATSI))]:
            s['z'+c]=(v-np.average(v,weights=s.w_bnp))/np.sqrt(np.cov(v,aweights=s.w_bnp))
        cov=['age','age2','fem','hlp','BMXBMI']
        res={}
        e,l,h=boot(s,lambda g: glm(g,y,['zlAST','zlALT','zlPLT']+cov)[['zlAST','zlALT','zlPLT']].values,w='w_bnp')
        res['components_plusBMI']=dict(zip(['AST','ALT','PLT'],fmt(e,l,h,ex=True,dg=2)))
        e,l,h=boot(s,lambda g: glm(g,y,['zlAAR','zlPLT','age','age2','fem','hlp'])[['zlAAR','zlPLT']].values,w='w_bnp')
        res['AAR_PLT']=dict(zip(['AST/ALT','PLT'],fmt(e,l,h,ex=True,dg=2)))
        R3[f'{pn}_{y}']=res; P(pn,y,res)
json.dump(R3,open('components_sens.json','w'),indent=1)
