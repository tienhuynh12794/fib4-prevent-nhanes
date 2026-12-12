import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
# Table 1 (v4): biomarker cohort, guideline-indicated adults by FIB-4 status, with all adults; plus statin decision cohort counts
import os, json
s15=open(os.path.join(SRC_DIR,'15_tables.py')).read()
exec(s15[:s15.index("dp2['y']=")])
tr=pd.read_sas(f'{DATA}/NHANES 1999-2000/SSTROP_A.xpt',format='xport',encoding='latin1'); tr['SEQN']=tr.SEQN.astype(int)
D=dp2.merge(tr[['SEQN','SSTNT','SSTNIA']],on='SEQN',how='left')
D['bnp_hi']=(D.SSBNP>=125).astype(float)
D['tnt_hi']=np.where(D.SSTNT.notna(),(D.SSTNT>=np.where(D.female,14,22)).astype(float),np.nan)
D['tni_hi']=np.where(D.SSTNIA.notna(),(D.SSTNIA>=np.where(D.female,10,12)).astype(float),np.nan)
D['any_hi']=np.where(D.tnt_hi.notna(),((D.bnp_hi==1)|(D.tnt_hi==1)).astype(float),np.nan)
D['below_gate']=(D.prev_hf<5).astype(float)
for k in range(1,6): D[f'r{k}']=D.RIDRETH1==k
W='w_bnp'
cm=[('Age, years','age'),('Body mass index, kg/m²','BMXBMI'),('Waist circumference, cm','BMXWAIST'),('Systolic blood pressure, mmHg','sbp'),
    ('Total cholesterol, mg/dL','LBXTC'),('HDL cholesterol, mg/dL','hdl'),('Non-HDL cholesterol, mg/dL','nonhdl'),('HbA1c, %','LBXGH'),('eGFR, mL/min/1.73 m²','egfr')]
cmed=[('AST, U/L','LBXSASSI'),('ALT, U/L','LBXSATSI'),('Platelets, ×10⁹/L','LBXPLTSI'),('FIB-4','fib4'),('PREVENT-ASCVD 10-year risk, %','prev_ascvd'),('PREVENT-HF 10-year risk, %','prev_hf'),
      ('NT-proBNP, pg/mL','SSBNP'),('hs-cTnT, ng/L','SSTNT'),('hs-cTnI, ng/L','SSTNIA')]
cb=[('Women','female'),('Non-Hispanic White','r3'),('Non-Hispanic Black','r4'),('Mexican American','r1'),('Other race or ethnicity','r25'),
    ('Less than high school education','edu_lt_hs'),('Current smoking','smoke'),('Diabetes','dm'),('Obesity (BMI ≥30 kg/m²)','obese'),('Hypertension','htn'),
    ('Antihypertensive treatment','bpmed'),('Statin treatment','statin'),('eGFR <60 mL/min/1.73 m²','egfr60'),('Albuminuria (UACR ≥30 mg/g)','alb30'),
    ('Steatotic liver disease (HSI)','masld'),('PREVENT-HF below 5%','below_gate'),('Elevated NT-proBNP','bnp_hi'),('Elevated hs-cTnT','tnt_hi'),('Either biomarker elevated','any_hi'),('Elevated hs-cTnI','tni_hi')]
D['r25']=D.r2|D.r5
G=D[D.ckm_fib4]
groups=[G,G[G.fib4_pos==0],G[G.fib4_pos==1],D]
a,b=G[G.fib4_pos==1],G[G.fib4_pos==0]
def smdc(v):
    return (wmean(a[v].values.astype(float),a[W].values)-wmean(b[v].values.astype(float),b[W].values))/np.sqrt((wsd(a[v].values.astype(float),a[W].values)**2+wsd(b[v].values.astype(float),b[W].values)**2)/2)
def smdb(v):
    p1=wpct(a[v],a[W].values)/100; p0=wpct(b[v],b[W].values)/100; return (p1-p0)/np.sqrt((p1*(1-p1)+p0*(1-p0))/2)
rows=[['n (unweighted)']+[f"{len(g):,}".replace(',',' ') for g in groups[:3]]+['']+[f"{len(D):,}".replace(',',' ')]]
rows.append(['Weighted proportion of adults, %']+[f"{100*G[W].sum()/D[W].sum():.1f}",f"{100*b[W].sum()/D[W].sum():.1f}",f"{100*a[W].sum()/D[W].sum():.1f}",'','100'])
for lab,v in cm:
    rows.append([lab+', mean (SD)']+[f"{wmean(g[v].values.astype(float),g[W].values):.1f} ({wsd(g[v].values.astype(float),g[W].values):.1f})" for g in groups[:3]]+[f"{smdc(v):.2f}"]+[f"{wmean(D[v].values.astype(float),D[W].values):.1f} ({wsd(D[v].values.astype(float),D[W].values):.1f})"])
for lab,v in cmed:
    dg=2 if v=='fib4' else (1 if v in('prev_ascvd','prev_hf','SSTNT','SSTNIA') else 0)
    f=lambda g: f"{wq(g[v].values.astype(float),g[W].values,.5):.{dg}f} ({wq(g[v].values.astype(float),g[W].values,.25):.{dg}f}–{wq(g[v].values.astype(float),g[W].values,.75):.{dg}f})"
    x=np.log(G[v].clip(lower=0.01)); a['_l']=np.log(a[v].clip(lower=0.01)); b['_l']=np.log(b[v].clip(lower=0.01))
    sm_=(wmean(a._l.values,a[W].values)-wmean(b._l.values,b[W].values))/np.sqrt((wsd(a._l.values,a[W].values)**2+wsd(b._l.values,b[W].values)**2)/2)
    rows.append([lab+', median (IQR)']+[f(g) for g in groups[:3]]+[f"{sm_:.2f}"]+[f(D)])
for lab,v in cb:
    rows.append([lab+', %']+[f"{wpct(g[v],g[W].values):.1f}" for g in groups[:3]]+[f"{smdb(v):.2f}"]+[f"{wpct(D[v],D[W].values):.1f}"])
# statin decision cohort
s16=open(os.path.join(SRC_DIR,'16_v2.py')).read()
OUT2={'t1':rows}
json.dump(OUT2,open('table1_v4.json','w'),ensure_ascii=False,indent=1)
for r in rows: print(' | '.join(r))
