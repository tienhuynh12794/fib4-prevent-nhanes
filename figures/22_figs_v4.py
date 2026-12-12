import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src'))
from config import SRC_DIR, DATA_DIR, OUT_DIR   # paths are set in src/config.py
# Figures 2-4 for v4 (run inside the results folder: needs v2_results.json, firth_results.json, tni_results.json)
import json, re, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
import matplotlib.transforms as mt
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8.5,'axes.linewidth':0.7,'xtick.major.width':0.7,'ytick.major.width':0.7,
 'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
NEG='#374E55'; POS='#B24745'; REF='#80796B'; GOLD='#DF8F44'; TEAL='#00A1D5'
R=json.load(open('v2_results.json')); F=json.load(open('firth_results.json'))
def pr(s):
    m=re.match(r'\s*(-?[\d.]+) \((-?[\d.]+)–(-?[\d.]+)\)',s); return tuple(float(x) for x in m.groups())
def save(fig,name):
    fig.savefig(f'{name}.png',dpi=600,bbox_inches='tight'); fig.savefig(f'{name}.pdf',bbox_inches='tight')
    fig.savefig(f'{name}.tiff',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'})
    fig.savefig(f'prev_{name}.png',dpi=130,bbox_inches='tight')
def plabel(ax,s,x=-0.02,y=1.04): ax.text(x,y,s,transform=ax.transAxes,fontsize=11,fontweight='bold',va='bottom',ha='right')
def forest(ax,rows,xlim,xticks,xlabel,ref=1.0,cols=('n / events','Estimate (95% CI)'),c1=0.70,c2=0.84,log=True,dg=2):
    T=mt.blended_transform_factory(ax.figure.transFigure,ax.transData)
    n=len(rows); y=np.arange(n)[::-1]
    if log: ax.set_xscale('log')
    ax.set_xlim(*xlim); ax.set_ylim(-0.7,n-0.3); ax.axvline(ref,color='#555555',lw=0.7,ls='--',zorder=0)
    for yi,r in zip(y,rows):
        lab,est,lo,hi,nt,hdr=r[:6]; col=r[6] if len(r)>6 else NEG
        ax.text(-0.02,yi,lab,transform=ax.get_yaxis_transform(),ha='right',va='center',fontweight='bold' if hdr else 'normal',fontsize=8.2)
        if hdr or est is None: continue
        ax.plot([max(lo,xlim[0]),min(hi,xlim[1])],[yi,yi],color=col,lw=1.1)
        if hi>xlim[1]: ax.annotate('',xy=(xlim[1],yi),xytext=(xlim[1]*0.8 if log else xlim[1]-0.5,yi),arrowprops=dict(arrowstyle='->',color=col,lw=1.1))
        ax.plot(est,yi,'s',color=col,ms=5)
        ax.text(c1,yi,nt,transform=T,ha='left',va='center',fontsize=8)
        ax.text(c2,yi,f'{est:.{dg}f} ({lo:.{dg}f} to {hi:.{dg}f})'.replace('-','−'),transform=T,ha='left',va='center',fontsize=8)
    ax.text(c1,n-0.3,cols[0],transform=T,ha='left',va='bottom',fontweight='bold',fontsize=8)
    ax.text(c2,n-0.3,cols[1],transform=T,ha='left',va='bottom',fontweight='bold',fontsize=8)
    ax.set_yticks([]); ax.spines['left'].set_visible(False)
    ax.xaxis.set_major_locator(FixedLocator(xticks)); ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,p: f'{v:g}')); ax.set_xlabel(xlabel)
POPS=[('guideline','Guideline-indicated'),('all','All adults'),('hsi','Steatotic liver disease')]
# ================= FIGURE 2: statin decisions
fig=plt.figure(figsize=(7.2,3.6))
ax=fig.add_axes([0.10,0.20,0.86,0.74])
dec=[('initiation','Initiation decision','3–<5%','5–<10%'),('intensification','Intensification decision','5–<10%','≥10%')]
xs=[]; xl=[]
for i,(k,title,lo,hi) in enumerate(dec):
    d=R['dp1'][f'guideline_{k}']; c=[pr(s) for s in d['cif']]
    base=i*4.2
    for j,(lab,col,(e,l,h),nn,dd) in enumerate([(f'{lo}\nFIB-4 negative',NEG,c[0],d['n'][0],d['deaths'][0]),(f'{lo}\nFIB-4 positive',POS,c[1],d['n'][1],d['deaths'][1]),(f'{hi}\nall',REF,c[2],d['n'][2],d['deaths'][2])]):
        x=base+j*1.2; xs.append(x); xl.append(lab)
        ax.bar(x,e,width=0.8,color=col,alpha=0.22 if j<2 else 0.18,edgecolor=col,lw=0.8)
        ax.errorbar(x,e,yerr=[[e-l],[h-e]],fmt='none',ecolor=col,elinewidth=1.1,capsize=3)
        ax.text(x,h+0.5,f'{e:.1f}%',ha='center',va='bottom',fontsize=8,color=col,fontweight='bold')
        ax.text(x,-0.6,lab,ha='center',va='top',fontsize=7.8,clip_on=False)
        ax.text(x,-3.6,f'{dd}/{nn}',ha='center',va='top',fontsize=7,color='#555555',clip_on=False)
    ax.text(base+1.2,19.2,title,ha='center',fontweight='bold',fontsize=9)
ax.set_xticks([]); ax.set_ylim(0,20); ax.set_xlim(-0.8,7.6)
ax.set_ylabel('10-year cardiovascular death, %')
ax.text(-0.9,-3.6,'Deaths/n',ha='right',va='top',fontsize=7,color='#555555',clip_on=False)
save(fig,'Figure2_statin_decisions')
fig=plt.figure(figsize=(7.2,3.9)); ax2=fig.add_axes([0.40,0.12,0.25,0.78]); rows=[]
for k,title,lo,hi in dec:
    rows.append((f'{title} ({lo} vs {hi})',None,None,None,'',True))
    for pk,pl in POPS:
        f=F['dp1'][f'{pk}_{k}']; e,l,h=pr(f['hr_firth']); d=R['dp1'][f'{pk}_{k}']
        rows.append(('   '+pl,e,l,h,f"{d['n'][1]} / {f['deaths_pos']}",False,POS if pk=='guideline' else NEG))
forest(ax2,rows,(0.1,30),[0.1,0.3,1,3,10,30],'Hazard ratio, FIB-4 positive vs negative',cols=('Positive,\nn / deaths','Hazard ratio (95% CI)'),c1=0.69,c2=0.80)
save(fig,'FigureS2_statin_hazard_ratios')
# ================= FIGURE S3: prevalence below the gate
outs=[('bnp_hi','NT-proBNP\n≥125 pg/mL'),('tnt_hi','hs-cTnT\nabove threshold'),('any_hi','Either\nbiomarker')]
fig=plt.figure(figsize=(3.6,3.4)); ax=fig.add_axes([0.16,0.14,0.8,0.76])
for i,(y,lab) in enumerate(outs):
    p=R['dp2'][f'guideline_{y}']['prev_pos_neg']
    ax.bar(i-0.19,p[1],0.36,color=NEG,alpha=0.85,label='FIB-4 negative' if i==0 else None)
    ax.bar(i+0.19,p[0],0.36,color=POS,alpha=0.85,label='FIB-4 positive' if i==0 else None)
    ax.text(i-0.19,p[1]+0.4,f'{p[1]:.1f}',ha='center',fontsize=7.5); ax.text(i+0.19,p[0]+0.4,f'{p[0]:.1f}',ha='center',fontsize=7.5)
ax.set_xticks(range(3)); ax.set_xticklabels([o[1] for o in outs],fontsize=7.8); ax.set_ylabel('Prevalence below the gate, %')
ax.set_ylim(0,28); ax.legend(frameon=False,fontsize=7.8,loc='upper left'); ax.set_title('Guideline-indicated, PREVENT-HF <5%',fontsize=8.5,loc='left')
save(fig,'FigureS3_prevalence_below_gate')
# ================= FIGURE 3: A forest across populations, B continuous FIB-4
fig=plt.figure(figsize=(7.2,7.8))
ax3=fig.add_axes([0.40,0.47,0.25,0.48]); rows=[]
for y,lab in [('bnp_hi','Elevated NT-proBNP'),('tnt_hi','Elevated hs-cTnT'),('any_hi','Either biomarker elevated')]:
    rows.append((lab,None,None,None,'',True))
    for pk,pl in POPS:
        d=R['dp2'][f'{pk}_{y}']; e,l,h=pr(d['or_hf'])
        rows.append(('   '+pl,e,l,h,f"{d['below_n_pos']} / {d['below_y_pos']}",False,POS if pk=='guideline' else NEG))
forest(ax3,rows,(0.3,30),[0.3,1,3,10,30],'Odds ratio, FIB-4 positive vs negative',cols=('Positive,\nn / elevated','Odds ratio (95% CI)'),c1=0.69,c2=0.80)
plabel(ax3,'A',x=-1.25)
ax=fig.add_axes([0.12,0.06,0.48,0.30])
for y,col,lab in [('bnp_hi',NEG,'Elevated NT-proBNP'),('tnt_hi',POS,'Elevated hs-cTnT')]:
    s=R['spline'][f'guideline_{y}']; x=np.array(s['fib4'])
    pv='<0.001' if s['p_overall']<0.001 else f"{s['p_overall']:.3f}"
    ax.plot(x,s['or'],color=col,lw=1.6,label=f"{lab}\nP overall {pv}, P non-linear {s['p_nonlinear']:.2f}")
    ax.fill_between(x,s['lo'],s['hi'],color=col,alpha=0.13,lw=0)
ax.set_yscale('log'); ax.axhline(1,color='#555555',lw=0.7,ls='--'); ax.axvline(1.3,color='#999999',lw=0.6,ls=':')
ax.text(1.33,0.33,'1.3',fontsize=7,color='#666666')
ax.set_xlim(0.5,3.25); ax.set_ylim(0.3,50); ax.yaxis.set_major_locator(FixedLocator([0.5,1,2,5,10,20,50])); ax.yaxis.set_minor_locator(NullLocator())
ax.yaxis.set_major_formatter(FuncFormatter(lambda v,p: f'{v:g}')); ax.set_xlabel('FIB-4'); ax.set_ylabel('Odds ratio (reference FIB-4 = 1.0)')
ax.legend(frameon=False,fontsize=7.5,loc='upper left',bbox_to_anchor=(1.03,1.0)); ax.set_title('Guideline-indicated adults below the gate',fontsize=8.5,loc='left')
plabel(ax,'B',x=-0.13)
save(fig,'Figure3_biomarker_association')
# ================= FIGURE 4: A equal burden (primary), B difference across populations
fig=plt.figure(figsize=(7.2,7.6))
ax=fig.add_axes([0.09,0.58,0.87,0.36])
labs=['PREVENT-HF ≥5%','PREVENT-HF ≥5%\nor FIB-4 positive','Lower PREVENT-HF\nthreshold alone']; cols=[REF,POS,NEG]
for i,(y,lab) in enumerate(outs):
    e=[pr(s) for s in R['dp2'][f'guideline_{y}']['eff']]
    vals=[e[1],e[3],e[4]]
    for j,(v,c) in enumerate(zip(vals,cols)):
        x=i*3.6+j*1.0
        ax.bar(x,v[0],0.8,color=c,alpha=0.85,label=labs[j] if i==0 else None)
        ax.errorbar(x,v[0],yerr=[[v[0]-v[1]],[v[2]-v[0]]],fmt='none',ecolor='#333333',elinewidth=0.9,capsize=2.5)
        ax.text(x,v[2]+1.2,f'{v[0]:.1f}',ha='center',fontsize=7.5)
    ax.text(i*3.6+1.0,104,lab.replace('\n',' '),ha='center',fontweight='bold',fontsize=8.3)
    ax.text(i*3.6+1.0,-9,f"Tested {e[0][0]:.1f}% with the gate, {e[2][0]:.1f}% with\nFIB-4 added or a threshold of {e[6][0]:.1f}%",ha='center',va='top',fontsize=7,color='#555555')
ax.set_xticks([]); ax.set_ylim(0,110); ax.set_xlim(-0.7,9.9); ax.set_ylabel('Elevated values detected, %')
ax.legend(frameon=False,fontsize=7.8,loc='upper center',bbox_to_anchor=(0.5,-0.13),ncol=3); ax.spines['bottom'].set_visible(False)
ax.set_title('Guideline-indicated adults',fontsize=8.5,loc='left',pad=14)
plabel(ax,'A',x=-0.05)
ax4=fig.add_axes([0.40,0.05,0.25,0.36]); rows=[]
for y,lab in [('bnp_hi','Elevated NT-proBNP'),('tnt_hi','Elevated hs-cTnT'),('any_hi','Either biomarker elevated')]:
    rows.append((lab,None,None,None,'',True))
    for pk,pl in POPS:
        e=[pr(s) for s in R['dp2'][f'{pk}_{y}']['eff']]
        rows.append(('   '+pl,e[5][0],e[5][1],e[5][2],f"{e[2][0]:.1f}%",False,POS if pk=='guideline' else NEG))
forest(ax4,rows,(-12,12),[-10,-5,0,5,10],'Difference in detection, percentage points',ref=0,cols=('Tested','Difference (95% CI)'),c1=0.69,c2=0.79,log=False,dg=1)
ax4.text(0.47,-0.19,'← Favours lower threshold',transform=ax4.transAxes,fontsize=6.8,color='#666666',ha='right')
ax4.text(0.53,-0.19,'Favours FIB-4 →',transform=ax4.transAxes,fontsize=6.8,color='#666666',ha='left')
plabel(ax4,'B',x=-1.25)
save(fig,'Figure4_equal_burden')
print('figs ok')
