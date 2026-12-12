import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
src=open(os.path.join(SRC_DIR,'04_main.py')).read(); exec(src[:src.index('out=[]')])
NB=1000; hi65=lambda a,lo,hi: np.where(a>=65,hi,lo)
for D in (dp1,dp2): D['fib4_pos']=(D.fib4>=hi65(D.age,1.3,2.0)).astype(float)
out=[]
def P(*a): s=' '.join(map(str,a)); print(s); out.append(s)
# ---- SCORE2 (Eur Heart J 2021), 40-69 y
def score2(g,region):
    F=g.female.values; ag=(g.age-60)/5; sbp=(g.sbp-120)/20; tc=g.LBXTC*0.02586-6; hd=(g.hdl*0.02586-1.3)/0.5; sm=g.smoke.astype(float); dm=g.dm.astype(float)
    cm=dict(age=.3742,sm=.6012,sbp=.2777,dm=.6457,tc=.1458,hdl=-.2698,asm=-.0755,asbp=-.0255,atc=-.0281,ahdl=.0426,adm=-.0983,S0=.9605)
    cf=dict(age=.4648,sm=.7744,sbp=.3131,dm=.8096,tc=.1002,hdl=-.2606,asm=-.1088,asbp=-.0277,atc=-.0226,ahdl=.0613,adm=-.1272,S0=.9776)
    def lp(c): return c['age']*ag+c['sm']*sm+c['sbp']*sbp+c['dm']*dm+c['tc']*tc+c['hdl']*hd+c['asm']*ag*sm+c['asbp']*ag*sbp+c['atc']*ag*tc+c['ahdl']*ag*hd+c['adm']*ag*dm
    r=np.where(F,1-cf['S0']**np.exp(lp(cf)),1-cm['S0']**np.exp(lp(cm)))
    sc={'low':((-0.5699,0.7476),(-0.7380,0.7019)),'moderate':((-0.1565,0.8009),(-0.3143,0.7701))}[region]
    s1=np.where(F,sc[1][0],sc[0][0]); s2=np.where(F,sc[1][1],sc[0][1])
    return 100*(1-np.exp(-np.exp(s1+s2*np.log(-np.log(1-r)))))
for region in ['low','moderate']:
    g=dp1[dp1.age.between(40,69)].copy(); g['s2']=score2(g,region)
    lo=np.where(g.age<50,2.5,5.0); hi=np.where(g.age<50,7.5,10.0)
    g['cat']=np.select([g.s2<lo,g.s2>=hi],['low-moderate','very high'],'high')
    P(f"\n### SCORE2 ({region}-risk region calibration), statin-naive 40–69 y, n={len(g)}; categories:",g.cat.value_counts().to_dict())
    hb=g[g.cat=='high']; vh=g[g.cat=='very high']
    allg=pd.concat([hb.assign(grp=np.where(hb.fib4_pos==1,'pos','neg')),vh.assign(grp='vh')])
    e,l,h=boot(allg,lambda x: np.array([cif(x[x.grp==k],10) for k in ['neg','pos','vh']])); c=fmt(e,l,h)
    P(f" 10-y CVD death %: SCORE2 high & FIB-4 neg {c[0]} | high & FIB-4 pos {c[1]} | very high {c[2]}  (n {[(allg.grp==k).sum() for k in ['neg','pos','vh']]}, deaths {[int(allg[allg.grp==k].cvd_death.sum()) for k in ['neg','pos','vh']]})")
    g['lp2']=np.log(g.s2/(100-g.s2))
    e,l,h=boot(hb,lambda x: cox(x[['fib4_pos']].values.astype(float) if False else np.column_stack([x.fib4_pos.values,np.log(x.s2_/(100-x.s2_)) if 's2_' in x else np.zeros(len(x))]),x.t.values,(x.ev==1).values.astype(float),x.w.values)[0]) if False else (None,None,None)
    hb=hb.assign(lp2=np.log(hb.s2/(100-hb.s2)))
    e,l,h=boot(hb,lambda x: cox(x[['fib4_pos','lp2']].values.astype(float),x.t.values,(x.ev==1).values.astype(float),x.w.values)[0])
    P(" HR FIB-4 pos vs neg within SCORE2 high band, adj SCORE2:",fmt(e,l,h,ex=True,dg=2)[0])
# ---- PREVENT-HF threshold sensitivity
P("\n### PREVENT-HF gate threshold sensitivity (NT-proBNP cohort)")
b=dp2.copy()
for thr in [3,5,7.5,10]:
    def f(g,thr=thr):
        W=g.w_bnp.values; y=g.y.values; m1=(g.prev_hf>=thr).values; m2=m1|(g.fib4_pos==1).values
        return np.array([100*W[m1].sum()/W.sum(),100*(W*y)[m1].sum()/(W*y).sum(),100*W[m2].sum()/W.sum(),100*(W*y)[m2].sum()/(W*y).sum()])
    e,l,h=boot(b,f,w='w_bnp'); c=fmt(e,l,h)
    s=b[b.prev_hf<thr].copy(); s['age2']=s.age**2; s['fem']=s.female.astype(float)
    e2,l2,h2=boot(s,lambda g: sm.GLM(g.y,sm.add_constant(g[['fib4_pos','age','age2','fem']]),family=sm.families.Binomial(),freq_weights=g.w_bnp/g.w_bnp.mean()).fit().params['fib4_pos'],w='w_bnp')
    P(f" PREVENT-HF ≥{thr}%: tested {c[0]}, detected {c[1]} | +FIB-4: tested {c[2]}, detected {c[3]} | OR below gate {fmt(e2,l2,h2,ex=True,dg=2)[0]}")
# ---- heart-disease death (UCOD 1) among those below the gate
P("\n### Heart-disease death (UCOD diseases of heart) below the PREVENT-HF 5% gate")
s=dp2[dp2.prev_hf<5].copy(); s['ev']=np.select([s.mortstat.eq(1)&s.ucod.eq(1),s.mortstat.eq(1)],[1,2],0)
s['grp']=np.select([(s.fib4_pos==1)&(s.y==1),(s.fib4_pos==0)&(s.y==1),(s.fib4_pos==1)&(s.y==0)],['FIB-4+ & NT-proBNP high (found by FIB-4)','FIB-4- & NT-proBNP high (missed)','FIB-4+ & NT-proBNP normal'],'FIB-4- & NT-proBNP normal')
ks=['FIB-4- & NT-proBNP normal','FIB-4+ & NT-proBNP normal','FIB-4- & NT-proBNP high (missed)','FIB-4+ & NT-proBNP high (found by FIB-4)']
e,l,h=boot(s,lambda x: np.array([cif(x[x.grp==k],15,w='w_bnp') for k in ks]),w='w_bnp'); c=fmt(e,l,h)
for k,cc in zip(ks,c): P(f" {k}: n={int((s.grp==k).sum())}, heart deaths={int(((s.grp==k)&(s.ev==1)).sum())}, 15-y CIF {cc}")
s['found']=(s.grp==ks[3]).astype(float); s['missed']=(s.grp==ks[2]).astype(float); s['fpos_norm']=(s.grp==ks[1]).astype(float); s['fem']=s.female.astype(float)
e,l,h=boot(s,lambda x: cox(x[['found','missed','fpos_norm','age','fem']].values.astype(float),x.t.values,(x.ev==1).values.astype(float),x.w_bnp.values)[:3],w='w_bnp')
r=fmt(e,l,h,ex=True,dg=2); P(f" HR vs FIB-4-/normal (adj age, sex): found by FIB-4 {r[0]} | missed {r[1]} | FIB-4+ normal NT-proBNP {r[2]}")
open('Step4_SCORE2_HF_threshold_CVD_death.txt','w').write('\n'.join(out))
