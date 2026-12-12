import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import pandas as pd, numpy as np
from pyprevent import batch_calculate_10_yr_ascvd_risk as A10, batch_calculate_10_yr_heart_failure_risk as H10
d=pd.read_pickle('raw.pkl')
d['age']=d.RIDAGEYR; d['female']=d.RIAGENDR==2
k=np.where(d.female,0.7,0.9); a=np.where(d.female,-0.241,-0.302); r=d.scr/k
d['egfr']=142*np.minimum(r,1)**a*np.maximum(r,1)**-1.2*0.9938**d.age*np.where(d.female,1.012,1)
d['cvd_hx']=(d[['MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F']]==1).any(axis=1)
d['hf_hx']=d.MCQ160B==1
d['statin']=(d.st==True)|(d.BPQ100D==1)
d['bpmed']=d.BPQ050A==1
d['dm']=(d.DIQ010==1)|(d.LBXGH>=6.5)|(d.DIQ050==1)|(d.DIQ070==1)
d['smoke']=d.SMQ040.isin([1,2])
d['fib4']=d.age*d.LBXSASSI/(d.LBXPLTSI*np.sqrt(d.LBXSATSI))
d['aar']=d.LBXSASSI/d.LBXSATSI
d['ifg_dm']=d.dm|(d.LBXGLU>=110)
d['nfs']=-1.675+0.037*d.age+0.094*d.BMXBMI+1.13*d.ifg_dm+0.99*d.aar-0.013*d.LBXPLTSI-0.66*d.LBXSAL
d['bard']=(d.BMXBMI>=28).astype(int)+2*(d.aar>=0.8).astype(int)+d.dm.astype(int)
d.loc[d.BMXBMI.isna()|d.aar.isna(),'bard']=np.nan
d['forns']=7.811-3.131*np.log(d.LBXPLTSI)+0.781*np.log(d.LBXSGTSI)+3.467*np.log(d.age)-0.014*d.LBXTC
d['apri']=(d.LBXSASSI/40)/d.LBXPLTSI*100
hi=np.where(d.age>=65,2.0,1.3)
d['fib4_cat']=np.select([d.fib4<hi, d.fib4>=2.67],['low','high'],'indet')
d.loc[d.fib4.isna(),'fib4_cat']=np.nan
# PREVENT inputs (clipped to validated ranges)
p=pd.DataFrame({'sex':np.where(d.female,'female','male'),'age':d.age,
 'total_cholesterol':d.LBXTC.clip(130,320),'hdl_cholesterol':d.hdl.clip(20,100),'systolic_bp':d.sbp.clip(90,180),
 'has_diabetes':d.dm,'current_smoker':d.smoke,'bmi':d.BMXBMI.clip(18.5,39.9),'egfr':d.egfr.clip(15,140),
 'on_htn_meds':d.bpmed,'on_cholesterol_meds':d.statin})
need=['total_cholesterol','hdl_cholesterol','systolic_bp','bmi','egfr']
ok=(d.age.between(30,79))&p[need].notna().all(axis=1)
d['prev_ascvd']=np.nan; d['prev_hf']=np.nan
d.loc[ok,'prev_ascvd']=A10(p[ok]); d.loc[ok,'prev_hf']=H10(p[ok])
# own implementation check (ASCVD)
def mine(s):
    F=s.sex=='female'
    ag=(s.age-55)/10; nh=(s.total_cholesterol-s.hdl_cholesterol)*0.02586-3.5; h=(s.hdl_cholesterol*0.02586-1.3)/0.3
    sl=(np.minimum(s.systolic_bp,110)-110)/20; sh=(np.maximum(s.systolic_bp,110)-130)/20
    el=(np.minimum(s.egfr,60)-60)/-15; eh=(np.maximum(s.egfr,60)-90)/-15
    dm=s.has_diabetes.astype(float); sm=s.current_smoker.astype(float); bp=s.on_htn_meds.astype(float); st=s.on_cholesterol_meds.astype(float)
    cf={True:[-3.819975,0.719883,0.1176967,-0.151185,-0.0835358,0.3592852,0.8348585,0.4831078,0.4864619,0.0397779,0.2265309,-0.0592374,-0.0395762,0.0844423,-0.0567839,0.0325692,-0.1035985,-0.2417542,-0.0791142,-0.1671492],
        False:[-3.500655,0.7099847,0.1658663,-0.1144285,-0.2837212,0.3239977,0.7189597,0.3956973,0.3690075,0.0203619,0.2036522,-0.0865581,-0.0322916,0.114563,-0.0300005,0.0232747,-0.0927024,-0.2018525,-0.0970527,-0.1217081]}
    X=np.column_stack([np.ones(len(s)),ag,nh,h,sl,sh,dm,sm,el,eh,bp,st,bp*sh,st*nh,ag*nh,ag*h,ag*sh,ag*dm,ag*sm,ag*el])
    C=np.where(F.values[:,None],np.array(cf[True]),np.array(cf[False]))
    lo=(X*C).sum(1); return 100/(1+np.exp(-lo))
m=mine(p[ok]); diff=np.abs(m-d.loc[ok,'prev_ascvd'].values)
print('own vs pyprevent ASCVD: max abs diff', np.nanmax(diff).round(4), 'median', np.nanmedian(diff).round(5))
# outcome
d['fu_yr']=d.permth_exm/12
d['cvd_death']=(d.mortstat==1)&d.ucod.isin([1,5])
d['noncvd_death']=(d.mortstat==1)&~d.ucod.isin([1,5])
d['cvd10']=d.cvd_death&(d.fu_yr<=10)
d['w_bnp']=np.where(d.cycle=='C',d.WTSSCB2Y/3,d.WTSSCB4Y*2/3)
d.to_pickle('derived.pkl')
