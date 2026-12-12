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
pops1={'guideline':dc[dc.ckm_fib4],'all':dc,'hsi':dc[dc.masld]}
R['dp1']={}
for pn,D in pops1.items():
    for dec,(lo,hi,rlo,rhi) in {'initiation':(3,5,5,10),'intensification':(5,10,10,101)}.items():
        R['dp1'][f'{pn}_{dec}']=dp1_block(D,lo,hi,rlo,rhi); P('DP1',pn,dec,R['dp1'][f'{pn}_{dec}'])
# ================= DECISION POINT 2
outs=['bnp_hi']+(['tnt_hi','any_hi'] if TROP else [])
pops2={'guideline':dp2[dp2.ckm_fib4],'all':dp2,'hsi':dp2[dp2.masld]}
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
# ---- continuous FIB-4 (restricted cubic spline on log FIB-4), below gate, primary and all, NT-proBNP
def rcs(x,knots):
    k=knots; K=len(k); out=[x]
    def p3(v): return np.maximum(v,0)**3
    for j in range(K-2):
        out.append(p3(x-k[j])-p3(x-k[K-2])*(k[K-1]-k[j])/(k[K-1]-k[K-2])+p3(x-k[K-1])*(k[K-2]-k[j])/(k[K-1]-k[K-2]))
    return np.column_stack(out)/ (k[-1]-k[0])**0
R['spline']={}
for pn in ['guideline','all']:
    for y in outs:
        D=addcov(pops2[pn]); D=D[D[y].notna()&(D.prev_hf<5)].copy(); x=np.log(D.fib4.values)
        kn=np.quantile(x,[0.1,0.5,0.9]); B=rcs(x,kn); D['s1']=B[:,0]; D['s2']=B[:,1]
        ag=rcs(D.age.values,np.quantile(D.age.values,[0.1,0.5,0.9])); D['a1']=ag[:,0]; D['a2']=ag[:,1]
        grid=np.log(np.array([0.5,0.75,1.0,1.3,1.6,2.0,2.67,3.25])); Bg=rcs(grid,kn); ref=rcs(np.log(np.array([1.0])),kn)
        def f(g):
            p=glm(g,y,['s1','s2','a1','a2','fem','hlp']); b=np.array([p['s1'],p['s2']])
            return np.concatenate([(Bg-ref)@b,b])
        e,l,h=boot(D,f,w='w_bnp')
        # bootstrap Wald tests
        reps=LAST[:,-2:]; reps=reps[np.isfinite(reps).all(1)]; V=np.cov(reps.T); b=e[-2:]
        from scipy.stats import chi2
        p_overall=1-chi2.cdf(b@np.linalg.solve(V,b),2); p_nl=1-chi2.cdf(b[1]**2/V[1,1],1)
        R['spline'][f'{pn}_{y}']={'fib4':[0.5,0.75,1.0,1.3,1.6,2.0,2.67,3.25],'or':np.exp(e[:-2]).tolist(),'lo':np.exp(l[:-2]).tolist(),'hi':np.exp(h[:-2]).tolist(),'p_overall':float(p_overall),'p_nonlinear':float(p_nl)}
        P('spline',pn,y,R['spline'][f'{pn}_{y}'])
# ---- model comparison (whole cohort with biomarker): AUC of PREVENT-HF, + flexible age and sex, + FIB-4
def wauc(y,p,w):
    o=np.argsort(p); y=y[o]; w=w[o]; p=p[o]
    pos=w*y; neg=w*(1-y); cn=np.cumsum(neg)-neg
    # ties ignored (continuous)
    return np.sum(pos*cn)/ (pos.sum()*neg.sum())
R['auc']={}
for pn in ['guideline','all']:
    for y in outs:
        D=addcov(pops2[pn]); D=D[D[y].notna()].copy()
        ag=rcs(D.age.values,np.quantile(D.age.values,[0.1,0.5,0.9])); D['a1']=ag[:,0]; D['a2']=ag[:,1]
        def f(g):
            res=[]
            for cols in [['hlp'],['hlp','a1','a2','fem'],['hlp','a1','a2','fem','l2fib4']]:
                p=glm(g,y,cols); X=sm.add_constant(g[cols].astype(float)); lp=X.values@p.values
                res.append(wauc(g[y].values,lp,g.w_bnp.values))
            return np.array(res+[res[2]-res[1]])
        e,l,h=boot(D,f,w='w_bnp'); R['auc'][f'{pn}_{y}']=fmt(e,l,h,dg=3); P('auc',pn,y,R['auc'][f'{pn}_{y}'])
# ---- interactions (below gate, all adults for power and guideline), NT-proBNP primary
subs={'age_ge65':lambda g: g.age>=65,'obese':lambda g: g.BMXBMI>=30,'diabetes':lambda g: g.dm,'female':lambda g: g.female,'egfr_lt60':lambda g: g.egfr<60}
R['inter']={}
for pn in ['all','guideline']:
    for y in outs:
        D=addcov(pops2[pn]); D=D[D[y].notna()&(D.prev_hf<5)].copy()
        for sn,fn in subs.items():
            D['z']=fn(D).astype(float); D['fz']=D.fib4_pos*D.z
            def f(g):
                p=glm(g,y,['fib4_pos','z','fz','age','age2','fem','hlp'] if sn!='female' else ['fib4_pos','z','fz','age','age2','hlp'])
                return np.array([p['fib4_pos'],p['fib4_pos']+p['fz'],p['fz']])
            ev1=int(D[(D.z==1)&(D.fib4_pos==1)][y].sum()); ev0=int(D[(D.z==0)&(D.fib4_pos==1)][y].sum())
            if min(ev1,ev0)<5:
                R['inter'][f'{pn}_{y}_{sn}']={'n0':int((D.z==0).sum()),'n1':int((D.z==1).sum()),'or0':'NE','or1':'NE','p_int':None,'note':f'events among FIB-4 positive: {ev0}/{ev1}'}; P('inter',pn,y,sn,'NE'); continue
            e,l,h=boot(D,f,w='w_bnp'); r=fmt(e,l,h,ex=True,dg=2)
            # p interaction from bootstrap SE
            from scipy.stats import norm
            pint=pboot(LAST[:,2])
            R['inter'][f'{pn}_{y}_{sn}']={'n0':int(((D.z==0)).sum()),'n1':int((D.z==1).sum()),'or0':r[0],'or1':r[1],'p_int':round(float(pint),3)}
            P('inter',pn,y,sn,R['inter'][f'{pn}_{y}_{sn}'])
# ---- sensitivity exclusions (below gate OR adj age sex PREVENT-HF), primary and all
sens={'heavy_alcohol':lambda g: ~g.heavy_alc,'viral_hepatitis':lambda g: ~g.viral.fillna(False),'aminotransferase_gt120':lambda g: ~((g.LBXSASSI>120)|(g.LBXSATSI>120)),
      'platelets_lt150':lambda g: ~(g.LBXPLTSI<150),'egfr_lt60':lambda g: ~(g.egfr<60),'all_combined':lambda g: ~g.heavy_alc & ~g.viral.fillna(False) & ~((g.LBXSASSI>120)|(g.LBXSATSI>120)) & ~(g.LBXPLTSI<150) & ~(g.egfr<60)}
R['sens']={}
for pn in ['guideline','all']:
    for y in outs:
        D=addcov(pops2[pn]); D=D[D[y].notna()&(D.prev_hf<5)].copy()
        for sn,fn in sens.items():
            g0=D[fn(D)]
            e,l,h=boot(g0,lambda g: glm(g,y,['fib4_pos','age','age2','fem','hlp'])['fib4_pos'],w='w_bnp')
            R['sens'][f'{pn}_{y}_{sn}']={'n':len(g0),'excluded':len(D)-len(g0),'or':fmt(e,l,h,ex=True,dg=2)[0]}; P('sens',pn,y,sn,R['sens'][f'{pn}_{y}_{sn}'])
from scipy.optimize import minimize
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

# ---- exploratory phenotypes below gate: FIB-4 x biomarker, all-cause and CVD death
R['pheno']={}
for pn in ['all','guideline']:
    yb='any_hi' if TROP else 'bnp_hi'
    D=addcov(pops2[pn]); D=D[D[yb].notna()&(D.prev_hf<5)].copy()
    D['grp']=(D.fib4_pos.astype(int)).astype(str)+(D[yb].astype(int)).astype(str)
    for k in ['01','10','11']: D['g'+k]=(D.grp==k).astype(float)
    D['ev_all']=(D.mortstat==1).astype(float)
    res={'n':{k:int((D.grp==k).sum()) for k in ['00','10','01','11']},'cvd':{k:int(D[D.grp==k].cvd_death.sum()) for k in ['00','10','01','11']},'allc':{k:int(D[D.grp==k].ev_all.sum()) for k in ['00','10','01','11']}}
    e,l,h=boot(D,lambda g: cox(g[['g10','g01','g11','age','fem']].values.astype(float),g.t.values,g.ev_all.values,g.w_bnp.values)[:3],w='w_bnp'); res['hr_allcause']=fmt(e,l,h,ex=True,dg=2)
    e,l,h=boot(D,lambda g: firth_cox(g[['g10','g01','g11','age','fem']].values.astype(float),g.t.values,(g.ev==1).values.astype(float),g.w_bnp.values)[:3],w='w_bnp'); res['hr_cvd_firth']=fmt(e,l,h,ex=True,dg=2)
    res['biomarker']=yb; R['pheno'][pn]=res; P('pheno',pn,res)
json.dump(R,open('v2_results.json','w'),default=float,ensure_ascii=False)
print('DONE')
