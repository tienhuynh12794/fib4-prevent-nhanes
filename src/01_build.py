import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
import pandas as pd, numpy as np
B=DATA_DIR+os.sep   # NHANES files, see README
def rd(p): 
    d=pd.read_sas(B+p,format='xport',encoding='latin1'); d['SEQN']=d['SEQN'].astype(int); return d
cyc={'A':("NHANES 1999-2000/",dict(DEMO='DEMO',BMX='BMX',BPX='BPX',BPQ='BPQ',DIQ='DIQ',MCQ='MCQ',SMQ='SMQ',RX='RXQ_RX',BIO='LAB18',CBC='LAB25',LIP='LAB13',GH='LAB10',ACR='LAB16',GLU='LAB10AM'),"NHANES_1999_2000"),
     'B':("NHANES 2001-2002/",dict(DEMO='DEMO_B',BMX='BMX_B',BPX='BPX_B',BPQ='BPQ_B',DIQ='DIQ_B',MCQ='MCQ_B',SMQ='SMQ_B',RX='RXQ_RX_B',BIO='L40_B',CBC='L25_B',LIP='L13_B',GH='L10_B',ACR='L16_B',GLU='L10AM_B'),"NHANES_2001_2002"),
     'C':("NHANES 2003-2004/",dict(DEMO='DEMO_C',BMX='BMX_C',BPX='BPX_C',BPQ='BPQ_C',DIQ='DIQ_C',MCQ='MCQ_C',SMQ='SMQ_C',RX='RXQ_RX_C',BIO='L40_C',CBC='L25_C',LIP='L13_C',GH='L10_C',ACR='L16_C',GLU='L10AM_C'),"NHANES_2003_2004")}
STAT=['ATORVASTATIN','SIMVASTATIN','PRAVASTATIN','LOVASTATIN','FLUVASTATIN','ROSUVASTATIN','CERIVASTATIN','PITAVASTATIN']
out=[]
for c,(d,f,m) in cyc.items():
    x=rd(d+f['DEMO']+'.xpt')[['SEQN','RIAGENDR','RIDAGEYR','RIDRETH1','RIDEXPRG','WTMEC2YR','WTMEC4YR','SDMVPSU','SDMVSTRA']] if c!='C' else rd(d+f['DEMO']+'.xpt')[['SEQN','RIAGENDR','RIDAGEYR','RIDRETH1','RIDEXPRG','WTMEC2YR','SDMVPSU','SDMVSTRA']]
    x['cycle']=c
    x['w']= x['WTMEC4YR']*2/3 if c!='C' else x['WTMEC2YR']/3
    bmx=rd(d+f['BMX']+'.xpt')[['SEQN','BMXBMI','BMXWAIST']]
    bpx=rd(d+f['BPX']+'.xpt'); bpx['sbp']=bpx[['BPXSY1','BPXSY2','BPXSY3','BPXSY4']].replace(0,np.nan).mean(axis=1); bpx=bpx[['SEQN','sbp']]
    bpq=rd(d+f['BPQ']+'.xpt')[['SEQN','BPQ050A','BPQ100D']]
    diq=rd(d+f['DIQ']+'.xpt')[['SEQN','DIQ010','DIQ050','DIQ070']]
    mcq=rd(d+f['MCQ']+'.xpt')[['SEQN','MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F','MCQ160L']] if 'MCQ160L' in rd(d+f['MCQ']+'.xpt').columns and c!='A' else rd(d+f['MCQ']+'.xpt')[['SEQN','MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F']]
    smq=rd(d+f['SMQ']+'.xpt')[['SEQN','SMQ020','SMQ040']]
    rx=rd(d+f['RX']+'.xpt'); nm='RXDDRUG' if 'RXDDRUG' in rx.columns else 'RXD240B'
    rx['st']=rx[nm].astype(str).str.upper().apply(lambda s:any(k in s for k in STAT))
    st=rx.groupby('SEQN')['st'].max().reset_index()
    bio=rd(d+f['BIO']+'.xpt'); crn='LBDSCR' if 'LBDSCR' in bio.columns else 'LBXSCR'
    bio=bio[['SEQN','LBXSASSI','LBXSATSI','LBXSAL','LBXSGTSI',crn]].rename(columns={crn:'scr'})
    if c=='A': bio['scr']=1.013*bio['scr']+0.147
    cbc=rd(d+f['CBC']+'.xpt')[['SEQN','LBXPLTSI']]
    lip=rd(d+f['LIP']+'.xpt'); hd='LBXHDD' if 'LBXHDD' in lip.columns else 'LBDHDL'; lip=lip[['SEQN','LBXTC',hd]].rename(columns={hd:'hdl'})
    gh=rd(d+f['GH']+'.xpt')
    glu=rd(d+f['GLU']+'.xpt')[['SEQN','LBXGLU']]
    acr=rd(d+f['ACR']+'.xpt'); acr['uacr']=acr['URXUMA']/acr['URXUCR']*100; acr=acr[['SEQN','uacr']]
    mort=pd.read_fwf(B+d+m+'_MORT_2019_PUBLIC.dat',widths=[6,8,1,1,3,1,1,21,3,3],header=None,
        names=['SEQN','d1','elig','mortstat','ucod','dm_f','htn_f','d2','permth_int','permth_exm'],na_values='.')
    mort=mort[['SEQN','elig','mortstat','ucod','permth_exm']]
    for t in [glu,bmx,bpx,bpq,diq,mcq,smq,st,bio,cbc,lip,gh,acr,mort]: x=x.merge(t,on='SEQN',how='left')
    out.append(x)
df=pd.concat(out,ignore_index=True)
bnp=rd("NHANES 1999-2000/SSBNP_A.xpt"); df=df.merge(bnp,on='SEQN',how='left')
df.to_pickle('raw.pkl'); print(df.shape); print(df.cycle.value_counts())
