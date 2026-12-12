import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import os,sys,json
s=open(os.path.join(SRC_DIR,'16_v2.py')).read(); exec(s[:s.index("R={'TROP'")])
NB=int(sys.argv[1]) if len(sys.argv)>1 else 1000
t=rd(f'{DATA}/NHANES 1999-2000/SSTROP_A.xpt')[['SEQN','SSTNIA']]
dp2=dp2.merge(t,on='SEQN',how='left')
dp2['tni_hi']=np.where(dp2.SSTNIA.notna(),(dp2.SSTNIA>=np.where(dp2.female,10,12)).astype(float),np.nan)
out={}
for pn,D in {'guideline':dp2[dp2.ckm_fib4],'all':dp2}.items():
    D=D[D.tni_hi.notna()].copy(); D['age2']=D.age**2; D['fem']=D.female.astype(float); D['hlp']=np.log(D.prev_hf/(100-D.prev_hf))
    s_=D[D.prev_hf<5]
    prev=[round(100*np.average(s_.tni_hi[s_.fib4_pos==v],weights=s_.w_bnp[s_.fib4_pos==v]),1) for v in (1,0)]
    e,l,h=boot(s_,lambda g: sm.GLM(g.tni_hi,sm.add_constant(g[['fib4_pos','age','age2','fem','hlp']].astype(float)),family=sm.families.Binomial(),freq_weights=g.w_bnp/g.w_bnp.mean()).fit().params['fib4_pos'],w='w_bnp')
    out[pn]={'n':len(D),'n_y':int(D.tni_hi.sum()),'below_pos_y':int(s_[s_.fib4_pos==1].tni_hi.sum()),'prev_pos_neg':prev,'or_hf':fmt(e,l,h,ex=True,dg=2)[0]}
    print(pn,out[pn],flush=True)
json.dump(out,open('tni_results.json','w'))
