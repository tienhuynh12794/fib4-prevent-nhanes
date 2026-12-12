import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
# Graded prevalence of elevated biomarkers across FIB-4 categories below the PREVENT-HF gate
import os,sys,json
s16=open(os.path.join(SRC_DIR,'16_v2.py')).read()
exec(s16[:s16.index('pops1={')])
exec(s16[s16.index('# ================= DECISION POINT 2'):s16.index("R['dp2']={}")])
NB=int(sys.argv[1]) if len(sys.argv)>1 else 1000
cats=[('<1.3',0,1.3),('1.3–<2.67',1.3,2.67),('≥2.67',2.67,1e9)]
OUT={}
for pn in ['guideline','all']:
    for y in outs:
        D=pops2[pn]; D=D[D[y].notna()&(D.prev_hf<5)].copy()
        D['cat']=np.select([D.fib4<1.3,D.fib4<2.67],[0,1],2)
        def f(g): return np.array([100*np.average(g[y][g.cat==k],weights=g.w_bnp[g.cat==k]) if (g.cat==k).sum()>0 else np.nan for k in range(3)])
        e,l,h=boot(D,f,w='w_bnp')
        # trend: weighted logistic on category score adjusted for nothing (crude) and age/sex/PREVENT-HF
        s=addcov(D); s['cs']=s.cat.astype(float)
        e2,l2,h2=boot(s,lambda g: glm(g,y,['cs','age','age2','fem','hlp'])['cs'],w='w_bnp')
        pt=pboot(LAST)
        OUT[f'{pn}_{y}']={'n':[int((D.cat==k).sum()) for k in range(3)],'events':[int(D[D.cat==k][y].sum()) for k in range(3)],'prev':[float(x) for x in e],'lo':[float(x) for x in l],'hi':[float(x) for x in h],'or_per_cat':fmt(e2,l2,h2,ex=True,dg=2)[0],'p_trend':float(pt)}
        P(pn,y,OUT[f'{pn}_{y}'])
json.dump(OUT,open('gradient.json','w'),ensure_ascii=False,indent=1)
