import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
# Rebuild v2 results from the completed log, then fit phenotype models with Firth-penalized Cox (sparse CVD cells)
import os, sys, json, re
s16=open(os.path.join(SRC_DIR,'16_v2.py')).read()
exec(s16[:s16.index('pops1={')])
exec(s16[s16.index('# ================= DECISION POINT 2'):s16.index("R['dp2']={}")])
s18=open(os.path.join(SRC_DIR,'18_firth.py')).read()
exec(s18[s18.index('def firth_cox'):s18.index('def firth_logit')])
NB=int(sys.argv[1]) if len(sys.argv)>1 else 1000
import numpy as np
def firth_cox_all(X,t,e,w):
    mu=X.mean(0); sd=X.std(0); sd[sd==0]=1
    return firth_cox(X,t,e,w)  # returns all coefficients on original scale
ns={'np':np}
R2={'dp1':{},'dp2':{},'spline':{},'auc':{},'inter':{},'sens':{},'pheno':{}}
for line in open('v2.log'):
    line=line.rstrip('\n'); tok=line.split(' ')
    if line.startswith('DP1 decision cohort'):
        R2['dp1_decision_n']=int(tok[3]); R2['dp1_excl']=eval(line[line.index('{'):],ns); continue
    if tok[0]=='DP1': R2['dp1'][f'{tok[1]}_{tok[2]}']=eval(line.split(' ',3)[3],ns)
    elif tok[0]=='DP2': R2['dp2'][f'{tok[1]}_{tok[2]}']=eval(line.split(' ',3)[3],ns)
    elif tok[0] in('spline','auc'): R2[tok[0]][f'{tok[1]}_{tok[2]}']=eval(line.split(' ',3)[3],ns)
    elif tok[0] in('inter','sens'):
        v=line.split(' ',4)[4]; R2[tok[0]][f'{tok[1]}_{tok[2]}_{tok[3]}']=v if v=='NE' else eval(v,ns)
    elif tok[0]=='pheno': R2['pheno'][tok[1]]=eval(line.split(' ',2)[2],ns)
R2['tni']=json.load(open('tni_results.json')); R2['firth']=json.load(open('firth_results.json'))
for pn in ['all','guideline']:
    yb='any_hi'
    D=addcov(pops2[pn]); D=D[D[yb].notna()&(D.prev_hf<5)].copy()
    D['grp']=(D.fib4_pos.astype(int)).astype(str)+(D[yb].astype(int)).astype(str)
    for k in ['01','10','11']: D['g'+k]=(D.grp==k).astype(float)
    D['ev_all']=(D.mortstat==1).astype(float)
    res=R2['pheno'].get(pn,{}) or {'n':{k:int((D.grp==k).sum()) for k in ['00','10','01','11']},'cvd':{k:int(D[D.grp==k].cvd_death.sum()) for k in ['00','10','01','11']},'allc':{k:int(D[D.grp==k].ev_all.sum()) for k in ['00','10','01','11']},'biomarker':yb}
    X=['g10','g01','g11','age','fem']
    if 'hr_allcause' not in res:
        e,l,h=boot(D,lambda g: cox(g[X].values.astype(float),g.t.values,g.ev_all.values,g.w_bnp.values)[:3],w='w_bnp'); res['hr_allcause']=fmt(e,l,h,ex=True,dg=2)
    e,l,h=boot(D,lambda g: firth_cox(g[X].values.astype(float),g.t.values,(g.ev==1).values.astype(float),g.w_bnp.values)[:3],w='w_bnp'); res['hr_cvd_firth']=fmt(e,l,h,ex=True,dg=2)
    R2['pheno'][pn]=res; P('pheno',pn,res)
json.dump(R2,open('v2_results.json','w'),default=float,ensure_ascii=False,indent=1)
print('DONE')
