import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import pandas as pd, numpy as np, os, warnings, json, sys; warnings.filterwarnings('ignore')
src=open(os.path.join(SRC_DIR,'04_main.py')).read(); exec(src[:src.index('out=[]')])
s10=open(os.path.join(SRC_DIR,'10_ckm.py')).read(); exec(s10[s10.index('DATA='):s10.index('dp1=prep(dp1)')])
NB=int(sys.argv[1]) if len(sys.argv)>1 else 1000
# demographics: education, PIR
dm_=[]
for d_,f in [('NHANES 1999-2000/','DEMO'),('NHANES 2001-2002/','DEMO_B'),('NHANES 2003-2004/','DEMO_C')]:
    x=pd.read_sas(f'{DATA}/{d_}{f}.xpt',format='xport',encoding='latin1'); x['SEQN']=x.SEQN.astype(int); dm_.append(x[['SEQN','DMDEDUC2','INDFMPIR']])
dm_=pd.concat(dm_)
def prep2(D):
    D=prep(D).merge(dm_,on='SEQN',how='left')
    D['nfs_pos']=(D.nfs>=hi65(D.age,-1.455,0.12)).astype(float)
    D['nonhdl']=D.LBXTC-D.hdl
    D['edu_lt_hs']=np.where(D.DMDEDUC2.isin([1,2,3,4,5]),D.DMDEDUC2.isin([1,2]).astype(float),np.nan)
    D['pir_low']=np.where(D.INDFMPIR.notna(),(D.INDFMPIR<1.3).astype(float),np.nan)
    D['alb30']=np.where(D.uacr.notna(),(D.uacr>=30).astype(float),np.nan)
    D['egfr60']=(D.egfr<60).astype(float)
    D['fib4_c']=pd.cut(D.fib4,[0,1.3,2.67,1e9],right=False,labels=['<1.3','1.3–2.67','≥2.67'])
    return D
dp1=prep2(dp1); dp2=prep2(dp2)
OUT={}
# ---------- flow counts
d=pd.read_pickle('derived.pkl')
steps=[('Participants in NHANES 1999–2004',pd.Series(True,index=d.index)),
 ('Aged 30–79 years and examined',d.age.between(30,79)&(d.w>0)),('Not pregnant',d.RIDEXPRG.ne(1)),('No self-reported CVD',~d.cvd_hx),
 ('Eligible for mortality linkage',d.elig.eq(1)),('PREVENT inputs complete',d.prev_ascvd.notna()),('FIB-4 computable',d.fib4.notna())]
m=pd.Series(True,index=d.index); fl=[]
for nm,c in steps:
    before=int(m.sum()); m=m&c; fl.append([nm,before,before-int(m.sum()),int(m.sum())])
base=m
OUT['flow']=fl
OUT['dp1']=int((base&~d.statin).sum()); OUT['statin_excl']=int((base&d.statin).sum())
b2=base&d.SSBNP.notna()&(d.w_bnp>0); OUT['bnp_measured']=int(b2.sum()); OUT['bnp_missing']=int((base&~(d.SSBNP.notna()&(d.w_bnp>0))).sum())
OUT['hf_excl']=int((b2&d.hf_hx).sum()); OUT['dp2']=len(dp2)
OUT['dp1_bands']={k:int(v) for k,v in pd.cut(dp1.prev_ascvd,[0,3,5,10,101],right=False,labels=['<3','3-<5','5-<10','>=10']).value_counts().sort_index().items()}
OUT['dp2_below_gate']=int((dp2.prev_hf<5).sum()); OUT['dp2_above']=int((dp2.prev_hf>=5).sum())
OUT['sub']={'dp1_ckm':int(dp1.ckm_fib4.sum()),'dp1_masld':int(dp1.masld.sum()),'dp2_ckm':int(dp2.ckm_fib4.sum()),'dp2_masld':int(dp2.masld.sum())}
OUT['dp1_deaths']=[int(dp1.cvd_death.sum()),int(dp1.noncvd_death.sum())]
# ---------- Table 1
def wmean(x,w): m=np.isfinite(x); return np.average(x[m],weights=w[m])
def wsd(x,w): m=np.isfinite(x); mu=np.average(x[m],weights=w[m]); return np.sqrt(np.average((x[m]-mu)**2,weights=w[m]))
def wq(x,w,q):
    m=np.isfinite(x); x=x[m]; w=w[m]; o=np.argsort(x); x=x[o]; w=w[o]; c=np.cumsum(w)/w.sum(); return np.interp(q,c,x)
def wpct(b,w): b=pd.Series(b).astype(float).values; m=np.isfinite(b); return 100*np.average(b[m],weights=w[m])
cont_mean=[('Age, years','age'),('Body mass index, kg/m²','BMXBMI'),('Waist circumference, cm','BMXWAIST'),('Systolic blood pressure, mmHg','sbp'),('Diastolic blood pressure, mmHg','dbp'),
 ('Total cholesterol, mg/dL','LBXTC'),('HDL cholesterol, mg/dL','hdl'),('Non-HDL cholesterol, mg/dL','nonhdl'),('HbA1c, %','LBXGH'),('eGFR, mL/min/1.73 m²','egfr'),('Albumin, g/dL','LBXSAL')]
cont_med=[('AST, U/L','LBXSASSI'),('ALT, U/L','LBXSATSI'),('GGT, U/L','LBXSGTSI'),('Platelets, ×10⁹/L','LBXPLTSI'),('FIB-4','fib4'),('NAFLD fibrosis score','nfs'),('Urine albumin-to-creatinine ratio, mg/g','uacr'),
 ('PREVENT-ASCVD 10-year risk, %','prev_ascvd'),('PREVENT-HF 10-year risk, %','prev_hf'),('NT-proBNP, pg/mL','SSBNP')]
binv=[('Women','female'),('Mexican American','r1'),('Other Hispanic','r2'),('Non-Hispanic White','r3'),('Non-Hispanic Black','r4'),('Other race or ethnicity','r5'),
 ('Less than high school education','edu_lt_hs'),('Family income-to-poverty ratio <1.3','pir_low'),('Current smoking','smoke'),('Diabetes','dm'),('Obesity (BMI ≥30 kg/m²)','obese'),
 ('Hypertension','htn'),('Antihypertensive treatment','bpmed'),('Statin treatment','statin'),('eGFR <60 mL/min/1.73 m²','egfr60'),('Albuminuria (UACR ≥30 mg/g)','alb30'),
 ('Guideline indication for FIB-4','ckm_fib4'),('Steatotic liver disease (HSI)','masld'),('NFS above low-risk cut-off','nfs_pos'),('NT-proBNP ≥125 pg/mL','y')]
def t1(D,wcol):
    for k in range(1,6): D[f'r{k}']=D.RIDRETH1==k
    groups=[('Overall',D),('FIB-4 negative',D[D.fib4_pos==0]),('FIB-4 positive',D[D.fib4_pos==1])]
    rows=[['n (unweighted)']+[str(len(g)) for _,g in groups]+['']]
    def smd_c(v):
        a=D[D.fib4_pos==1]; b=D[D.fib4_pos==0]
        return (wmean(a[v].values,a[wcol].values)-wmean(b[v].values,b[wcol].values))/np.sqrt((wsd(a[v].values,a[wcol].values)**2+wsd(b[v].values,b[wcol].values)**2)/2)
    def smd_b(v):
        a=D[D.fib4_pos==1]; b=D[D.fib4_pos==0]; p1=wpct(a[v],a[wcol].values)/100; p0=wpct(b[v],b[wcol].values)/100
        return (p1-p0)/np.sqrt((p1*(1-p1)+p0*(1-p0))/2)
    sec=[]
    for lab,v in cont_mean:
        if v not in D or D[v].notna().sum()==0: continue
        rows.append([lab+', mean (SD)']+[f"{wmean(g[v].values.astype(float),g[wcol].values):.1f} ({wsd(g[v].values.astype(float),g[wcol].values):.1f})" for _,g in groups]+[f"{smd_c(v):.2f}"])
    for lab,v in cont_med:
        if v not in D or D[v].notna().sum()==0: continue
        dg=2 if v in('fib4','nfs') else (1 if v in('prev_ascvd','prev_hf') else 0)
        rows.append([lab+', median (IQR)']+[f"{wq(g[v].values.astype(float),g[wcol].values,.5):.{dg}f} ({wq(g[v].values.astype(float),g[wcol].values,.25):.{dg}f}–{wq(g[v].values.astype(float),g[wcol].values,.75):.{dg}f})" for _,g in groups]+[f"{smd_c(v):.2f}"])
    for lab,v in binv:
        if v not in D: continue
        rows.append([lab+', %']+[f"{wpct(g[v],g[wcol].values):.1f}" for _,g in groups]+[f"{smd_b(v):.2f}"])
    return rows
dp2['y']=(dp2.SSBNP>=125).astype(float)
OUT['t1_dp1']=t1(dp1,'w'); OUT['t1_dp2']=t1(dp2,'w_bnp')
# follow-up rows for DP1
for nm,g in [('Overall',dp1),('neg',dp1[dp1.fib4_pos==0]),('pos',dp1[dp1.fib4_pos==1])]:
    OUT.setdefault('fu',[]).append([f"{g.fu_yr.median():.1f}",int(g.cvd_death.sum()),int(g.noncvd_death.sum())])
json.dump(OUT,open('tables_part1.json','w'),ensure_ascii=False)
print(json.dumps({k:v for k,v in OUT.items() if not k.startswith('t1')},ensure_ascii=False))
# ---------- Table 2 (subgroups, NFS)
T2={}
for pop,D in [('ckm',dp1[dp1.ckm_fib4]),('masld',dp1[dp1.masld]),('all',dp1)]:
    for var in ['fib4_pos','nfs_pos']:
        if pop=='all' and var in ('fib4_pos','nfs_pos'): continue
        band=D[(D.prev_ascvd>=5)&(D.prev_ascvd<10)]; hi10=D[D.prev_ascvd>=10]
        allg=pd.concat([band.assign(grp=np.where(band[var]==1,'pos','neg')),hi10.assign(grp='hi')])
        e,l,h=boot(allg,lambda g: np.array([cif(g[g.grp==k],t) for t in (10,15) for k in ['neg','pos','hi']])); c=fmt(e,l,h)
        hrs=[]
        for cols in [[var,'lp'],[var,'lp','age']]:
            e2,l2,h2=boot(band,lambda g,cols=cols: cox(g[cols].values.astype(float),g.t.values,(g.ev==1).values.astype(float),g.w.values)[0]); hrs.append(fmt(e2,l2,h2,ex=True,dg=2)[0])
        def nri(g):
            known=(g.cvd10)|(g.t>=10)|((g.ev==2)&(g.t<10)); g=g[known]; evv=g.cvd10.values; w=g.w.values
            up=((g.prev_ascvd>=5)&(g.prev_ascvd<10)&(g[var]==1)).values
            a=100*np.sum(w*evv*up)/np.sum(w*evv); b=-100*np.sum(w*(~evv)*up)/np.sum(w*~evv); return np.array([a,b,a+b,100*np.sum(w*up)/np.sum(w)])
        e3,l3,h3=boot(D,nri); r=fmt(e3,l3,h3)
        T2[f'{pop}_{var}']={'n':[int((band[var]==0).sum()),int((band[var]==1).sum()),len(hi10)],'deaths':[int(band[band[var]==0].cvd_death.sum()),int(band[band[var]==1].cvd_death.sum()),int(hi10.cvd_death.sum())],
          'wt':[round(100*np.average(band[var]==0,weights=band.w),1),round(100*np.average(band[var]==1,weights=band.w),1)],'cif':c,'hr':hrs,'nri':r}
        print(pop,var,T2[f'{pop}_{var}'],flush=True)
json.dump(T2,open('tables_part2.json','w'),ensure_ascii=False)
