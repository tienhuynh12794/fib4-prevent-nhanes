import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
# Firth-penalized OR for elevated hs-cTnI below the PREVENT-HF gate (sparse events)
import os,sys,json
s=open(os.path.join(SRC_DIR,'17_tni.py')).read(); exec(s[:s.index('out={}')])
f=open(os.path.join(SRC_DIR,'18_firth.py')).read(); exec(f[f.index('from scipy.optimize'):f.index("F={'dp1'")])
NB=int(sys.argv[1]) if len(sys.argv)>1 else 1000
cols=['fib4_pos','age','age2','fem','hlp']; out={}
for pn,D in {'guideline':dp2[dp2.ckm_fib4],'all':dp2}.items():
    D=D[D.tni_hi.notna()].copy(); D['age2']=D.age**2; D['fem']=D.female.astype(float); D['hlp']=np.log(D.prev_hf/(100-D.prev_hf))
    s_=D[D.prev_hf<5]
    e,l,h=boot(s_,lambda g: firth_logit(g[cols].values.astype(float),g.tni_hi.values.astype(float),g.w_bnp.values),w='w_bnp')
    out[pn]={'n_below':len(s_),'pos_y':int(s_[s_.fib4_pos==1].tni_hi.sum()),'neg_y':int(s_[s_.fib4_pos==0].tni_hi.sum()),'or_firth':fmt(e,l,h,ex=True,dg=2)[0]}
    print(pn,out[pn],flush=True)
json.dump(out,open('tni_firth.json','w'))
