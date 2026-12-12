import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
src=open(os.path.join(SRC_DIR,'04_main.py')).read(); exec(src[:src.index('out=[]')])   # loads data, cif, cox, boot, fmt
NB=1000
hi65=lambda a,lo,hi: np.where(a>=65,hi,lo)
S={'FIB-4':('fib4',lambda g: g.fib4>=hi65(g.age,1.3,2.0)),
   'NFS':('nfs',lambda g: g.nfs>=hi65(g.age,-1.455,0.12)),
   'BARD':('bard',lambda g: g.bard>=2),
   'AST/ALT (AAR)':('aar',lambda g: g.aar>=1.0),
   'Forns':('forns',lambda g: g.forns>=4.2),
   'APRI':('apri',lambda g: g.apri>=0.5)}
rows=[]
for nm,(v,rule) in S.items():
    a=dp1[dp1[v].notna()].copy(); a['pos']=rule(a).astype(float); a['z']=(a[v]-a[v].mean())/a[v].std()
    band=a[(a.prev_ascvd>=5)&(a.prev_ascvd<10)]; hi10=a[a.prev_ascvd>=10]
    e,l,h=boot(band,lambda g: cox(g[['pos','lp']].values,g.t.values,(g.ev==1).values.astype(float),g.w.values)[0],w='w'); hr_band=fmt(e,l,h,ex=True,dg=2)[0]
    gg=pd.concat([band.assign(grp=np.where(band.pos==1,'pos','neg')),hi10.assign(grp='hi')])
    e,l,h=boot(gg,lambda g: np.array([cif(g[g.grp=='pos'],10),cif(g[g.grp=='neg'],10),cif(g[g.grp=='hi'],10)])); c=fmt(e,l,h,dg=1)
    e,l,h=boot(a,lambda g: cox(g[['z','lp']].values,g.t.values,(g.ev==1).values.astype(float),g.w.values)[0],w='w'); hr_all=fmt(e,l,h,ex=True,dg=2)[0]
    b=dp2[dp2[v].notna()].copy(); b['pos']=rule(b).astype(float); sub=b[b.prev_hf<5].copy(); sub['age2']=sub.age**2; sub['fem']=sub.female.astype(float)
    e,l,h=boot(sub,lambda g: sm.GLM(g.y,sm.add_constant(g[['pos','age','age2','fem']]),family=sm.families.Binomial(),freq_weights=g.w_bnp/g.w_bnp.mean()).fit().params['pos'],w='w_bnp'); orr=fmt(e,l,h,ex=True,dg=2)[0]
    W=b.w_bnp; y=b.y; m1=b.prev_hf>=5; m2=m1|(b.pos==1)
    rows.append({'Score':nm,'% positive in 5–<10% band':round(100*np.average(band.pos,weights=band.w),1),
      'DP1 HR positive vs negative (5–<10%, adj PREVENT)':hr_band,'DP1 10-y CVD death %: positive | negative | PREVENT>=10%':f"{c[0]} | {c[1]} | {c[2]}",
      'DP1 HR per SD, whole cohort (adj PREVENT)':hr_all,
      'DP2 OR elevated NT-proBNP below gate (adj age, sex)':orr,
      'DP2 sensitivity: PREVENT-HF alone -> +score':f"{100*(W*y)[m1].sum()/(W*y).sum():.1f} -> {100*(W*y)[m2].sum()/(W*y).sum():.1f}",
      'DP2 % tested: alone -> +score':f"{100*W[m1].sum()/W.sum():.1f} -> {100*W[m2].sum()/W.sum():.1f}"})
    print(nm,'done',flush=True)
T=pd.DataFrame(rows); T.to_csv('Step3_six_score_comparison.csv',index=False)
pd.set_option('display.width',250); print(T.T.to_string())
