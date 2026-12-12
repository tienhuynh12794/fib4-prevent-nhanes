import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
src=open(os.path.join(SRC_DIR,'04_main.py')).read(); exec(src[:src.index('out=[]')])
from sklearn.experimental import enable_iterative_imputer
from sklearn.impute import IterativeImputer
from pyprevent import batch_calculate_10_yr_ascvd_risk as A10, batch_calculate_10_yr_heart_failure_risk as H10
NB=1000; M=10
B0=d[d.age.between(30,79)&(d.w>0)&d.RIDEXPRG.ne(1)&~d.cvd_hx&d.elig.eq(1)].copy()
print('MI base n=',len(B0),' complete-case n=',int((B0.prev_ascvd.notna()&B0.fib4.notna()).sum()))
num=['LBXTC','hdl','sbp','BMXBMI','scr','LBXSASSI','LBXSATSI','LBXPLTSI','LBXSAL']
B0['lt']=np.log(B0.t); B0['fem']=B0.female.astype(float); B0['smk']=B0.smoke.astype(float).where(B0.SMQ020.notna())
aux=['age','fem','RIDRETH1','lt','ev','dm','bpmed','statin']
for c in ['dm','bpmed','statin']: B0[c]=B0[c].astype(float)
hi65=lambda a,lo,hi: np.where(a>=65,hi,lo)
res={k:[] for k in ['FIB-4 HR (DP1)','NFS HR (DP1)','FIB-4 OR (DP2)','NFS OR (DP2)']}
for m in range(M):
    X=B0[num+['smk']+aux].copy(); X[num]=np.log(X[num])
    imp=IterativeImputer(sample_posterior=True,random_state=m,max_iter=15).fit_transform(X)
    I=B0.copy(); I[num]=np.exp(imp[:,:len(num)]); I['smoke']=imp[:,len(num)]>0.5
    k=np.where(I.female,0.7,0.9); a=np.where(I.female,-0.241,-0.302); r=I.scr/k
    I['egfr']=142*np.minimum(r,1)**a*np.maximum(r,1)**-1.2*0.9938**I.age*np.where(I.female,1.012,1)
    p=pd.DataFrame({'sex':np.where(I.female,'female','male'),'age':I.age,'total_cholesterol':I.LBXTC.clip(130,320),'hdl_cholesterol':I.hdl.clip(20,100),
       'systolic_bp':I.sbp.clip(90,180),'has_diabetes':I.dm.astype(bool),'current_smoker':I.smoke,'bmi':I.BMXBMI.clip(18.5,39.9),'egfr':I.egfr.clip(15,140),
       'on_htn_meds':I.bpmed.astype(bool),'on_cholesterol_meds':I.statin.astype(bool)})
    I['prev_ascvd']=A10(p); I['prev_hf']=H10(p); I['lp']=np.log(I.prev_ascvd/(100-I.prev_ascvd))
    I['fib4']=I.age*I.LBXSASSI/(I.LBXPLTSI*np.sqrt(I.LBXSATSI)); aar=I.LBXSASSI/I.LBXSATSI
    I['nfs']=-1.675+0.037*I.age+0.094*I.BMXBMI+1.13*(I.dm.astype(bool)|(I.LBXGLU>=110))+0.99*aar-0.013*I.LBXPLTSI-0.66*I.LBXSAL
    I['fib4_pos']=(I.fib4>=hi65(I.age,1.3,2.0)).astype(float); I['nfs_pos']=(I.nfs>=hi65(I.age,-1.455,0.12)).astype(float)
    band=I[(I.statin==0)&(I.prev_ascvd>=5)&(I.prev_ascvd<10)]
    s2=I[I.SSBNP.notna()&(I.w_bnp>0)&~I.hf_hx&(I.prev_hf<5)].copy(); s2['y']=(s2.SSBNP>=125).astype(float); s2['age2']=s2.age**2
    for sc in ['fib4','nfs']:
        e,l,h=boot(band,lambda g: cox(g[[sc+'_pos','lp']].values,g.t.values,(g.ev==1).values.astype(float),g.w.values)[0])
        res[('FIB-4' if sc=='fib4' else 'NFS')+' HR (DP1)'].append((e,((h-l)/3.92)**2))
        e,l,h=boot(s2,lambda g: sm.GLM(g.y,sm.add_constant(g[[sc+'_pos','age','age2','fem']]),family=sm.families.Binomial(),freq_weights=g.w_bnp/g.w_bnp.mean()).fit().params.iloc[1],w='w_bnp')
        res[('FIB-4' if sc=='fib4' else 'NFS')+' OR (DP2)'].append((e,((h-l)/3.92)**2))
    print('imputation',m+1,'done',flush=True)
rows=[]
for k,v in res.items():
    q=np.array([a for a,_ in v]); u=np.array([b for _,b in v]); qb=q.mean(); T=u.mean()+(1+1/M)*q.var(ddof=1); se=np.sqrt(T)
    rows.append({'Estimate':k,'Multiple imputation (m=10), pooled (95% CI)':f"{np.exp(qb):.2f} ({np.exp(qb-1.96*se):.2f}–{np.exp(qb+1.96*se):.2f})"})
T=pd.DataFrame(rows); print(T.to_string(index=False)); T.to_csv('MI_results.csv',index=False)
