import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
# Firth-penalized sensitivity analyses for sparse cells: weighted Cox (DP1) and weighted logistic (DP2)
import os, sys, json
s16=open(os.path.join(SRC_DIR,'16_v2.py')).read()
exec(s16[:s16.index('pops1={')])
exec(s16[s16.index('# ================= DECISION POINT 2'):s16.index("R['dp2']={}")])
from scipy.optimize import minimize
NB=int(sys.argv[1]) if len(sys.argv)>1 else 1000

def firth_cox(X,t,e,w):
    mu=X.mean(0); sd=X.std(0); sd[sd==0]=1; Z=(X-mu)/sd
    o=np.argsort(-t,kind='stable'); Z,t,e,w=Z[o],t[o],e[o],w[o]; w=w/w.mean(); we=w*e; L=_tieidx(t)
    def f(b):
        eta=Z@b; r=w*np.exp(eta); cr=np.cumsum(r)[L]; crx=np.cumsum(r[:,None]*Z,0)[L]
        crxx=np.cumsum(r[:,None,None]*Z[:,:,None]*Z[:,None,:],0)[L]; m=crx/cr[:,None]
        ll=np.sum(we*(eta-np.log(cr)))
        I=np.sum(we[:,None,None]*(crxx/cr[:,None,None]-m[:,:,None]*m[:,None,:]),0)
        sg,ld=np.linalg.slogdet(I)
        return -(ll+0.5*ld) if sg>0 else 1e10
    b=minimize(f,np.zeros(Z.shape[1]),method='BFGS').x
    return b/sd

def firth_logit(X,y,w):
    mu=X.mean(0); sd=X.std(0); sd[sd==0]=1; Z=np.column_stack([np.ones(len(y)),(X-mu)/sd]); w=w/w.mean()
    def f(b):
        eta=Z@b; p=1/(1+np.exp(-eta)); p=np.clip(p,1e-12,1-1e-12)
        ll=np.sum(w*(y*np.log(p)+(1-y)*np.log(1-p)))
        I=(Z*(w*p*(1-p))[:,None]).T@Z; sg,ld=np.linalg.slogdet(I)
        return -(ll+0.5*ld) if sg>0 else 1e10
    b=minimize(f,np.zeros(Z.shape[1]),method='BFGS').x
    return b[1]/sd[0]

F={'dp1':{},'dp2':{}}
pops1={'guideline':dc[dc.ckm_fib4],'all':dc,'hsi':dc[dc.masld]}
for pn,D in pops1.items():
    for dec,(lo,hi) in {'initiation':(3,5),'intensification':(5,10)}.items():
        band=D[(D.prev_ascvd>=lo)&(D.prev_ascvd<hi)]
        fn=lambda g: firth_cox(g[['fib4_pos','lp']].values.astype(float),g.t.values,(g.ev==1).values.astype(float),g.w.values)[0]
        e,l,h=boot(band,fn)
        F['dp1'][f'{pn}_{dec}']={'deaths_pos':int(band[band.fib4_pos==1].cvd_death.sum()),'deaths_neg':int(band[band.fib4_pos==0].cvd_death.sum()),'deaths10_pos':int(band[band.fib4_pos==1].cvd10n.sum()),'hr_firth':fmt(e,l,h,ex=True,dg=2)[0]}
        P('Firth DP1',pn,dec,F['dp1'][f'{pn}_{dec}'])
cols=['fib4_pos','age','age2','fem','hlp']
for pn,D in pops2.items():
    for y in outs:
        s=addcov(D[D[y].notna()&(D.prev_hf<5)])
        fn=lambda g,y=y: firth_logit(g[cols].values.astype(float),g[y].values.astype(float),g.w_bnp.values)
        e,l,h=boot(s,fn,w='w_bnp')
        F['dp2'][f'{pn}_{y}']={'n':len(s),'events_pos':int(s[s.fib4_pos==1][y].sum()),'events_neg':int(s[s.fib4_pos==0][y].sum()),'or_firth':fmt(e,l,h,ex=True,dg=2)[0]}
        P('Firth DP2',pn,y,F['dp2'][f'{pn}_{y}'])
json.dump(F,open('firth_results.json','w'),indent=1,default=str)
P('done')
