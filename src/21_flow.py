import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import os,json
s16=open(os.path.join(SRC_DIR,'16_v2.py')).read()
exec(s16[:s16.index('pops1={')])
d=dp1; out={'statin_naive':len(d)}
m=pd.Series(True,index=d.index); seq=[]
for nm,c in [('Diabetes, age 40–75 years',dm4075),('eGFR <60 mL/min/1.73 m²',d.egfr<60),('Non-HDL cholesterol ≥220 mg/dL',d.nonhdl>=220),('Non-HDL cholesterol <100 mg/dL',d.nonhdl<100)]:
    k=int((m&c).sum()); m=m&~c; seq.append([nm,k])
out['seq']=seq; out['decision']=int(m.sum())
for pn,D in {'guideline':dc[dc.ckm_fib4],'all':dc,'hsi':dc[dc.masld]}.items():
    out[pn]={'n':len(D),'3-<5':int(D.prev_ascvd.between(3,5,inclusive='left').sum()),'5-<10':int(D.prev_ascvd.between(5,10,inclusive='left').sum()),'>=10':int((D.prev_ascvd>=10).sum())}
out['dp2']=len(dp2); out['dp2_tnt']=int(dp2.SSTNT.notna().sum()); out['dp2_guideline']=int(dp2.ckm_fib4.sum()); out['dp2_guideline_tnt']=int((dp2.ckm_fib4&dp2.SSTNT.notna()).sum())
out['dp2_hsi']=int(dp2.masld.sum()); out['dp2_guideline_below']=int((dp2.ckm_fib4&(dp2.prev_hf<5)).sum()); out['dp2_all_below']=int((dp2.prev_hf<5).sum())
out['dc_cvd_deaths']=int(dc.cvd_death.sum()); out['dc_fu_median']=float(dc.fu_yr.median())
json.dump(out,open('flow_v4.json','w'),ensure_ascii=False,indent=1); print(json.dumps(out,ensure_ascii=False))
