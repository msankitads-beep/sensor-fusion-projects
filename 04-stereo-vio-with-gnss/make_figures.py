#!/usr/bin/env python3

import os, sys, csv, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else '~/vio_results')
SUM = os.path.join(R, 'summary.csv')
OUT = os.path.join(R, 'figures'); os.makedirs(OUT, exist_ok=True)
C={'gt':'#222222','base':'#257de0','iae':'#f47230','fix':'#00b894','gnss':'#f2a600','gray':'#9c9c9c'}
plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','DejaVu Serif'],'font.size':9,
  'axes.linewidth':0.6,'axes.edgecolor':'#555','axes.labelcolor':'#222','xtick.color':'#444','ytick.color':'#444',
  'axes.grid':True,'grid.color':'#e3e3e3','grid.linewidth':0.5,'legend.frameon':False,'legend.fontsize':8,
  'lines.linewidth':1.2,'savefig.dpi':300,'savefig.bbox':'tight','savefig.pad_inches':0.03,'axes.spines.top':False,'axes.spines.right':False})
W=3.45
def tum(p):
    a=np.loadtxt(p); return a[:,0],a[:,1:4]
def assoc(te,pe,tg,pg,dt=0.01):
    i=np.searchsorted(tg,te); i=np.clip(i,1,len(tg)-1)
    j=np.where(np.abs(tg[i-1]-te)<np.abs(tg[i]-te),i-1,i)
    m=np.abs(tg[j]-te)<dt
    return te[m],pe[m],pg[j[m]]
def umeyama(src,dst):
    ms,md=src.mean(0),dst.mean(0); S=(dst-md).T@(src-ms)/len(src)
    U,_,Vt=np.linalg.svd(S); D=np.eye(3)
    if np.linalg.det(U)*np.linalg.det(Vt)<0: D[2,2]=-1
    Rm=U@D@Vt; return Rm, md-Rm@ms
def ape(run):
    te,pe=tum(f'{R}/{run}/est.tum'); tg,pg=tum(f'{R}/{run}/gt.tum')
    t,e,g=assoc(te,pe,tg,pg); Rm,tt=umeyama(e,g); ea=(Rm@e.T).T+tt
    err=np.linalg.norm(ea-g,axis=1); return t,ea,g,err
def rmse(x): return float(np.sqrt(np.mean(x**2)))


def smooth(x,n=40):   # 2 s moving average at 20 Hz, only to make the curves easier to read
    k=np.ones(n)/n; return np.convolve(x,k,mode='same')

# ---- Fig 6: MH_01 trajectory (top view)
t,eb,g,errb=ape('baseline/MH_01_easy/run1'); _,eg,_,errg=ape('imp2_gnss005/MH_01_easy/run1')
fig,ax=plt.subplots(figsize=(W,2.8))
ax.plot(g[:,0],g[:,1],color=C['gt'],lw=1.6,label='Ground truth')
ax.plot(eb[:,0],eb[:,1],color=C['base'],lw=1.0,label=f'Baseline ({rmse(errb):.3f} m)')
ax.plot(eg[:,0],eg[:,1],color=C['gnss'],lw=1.0,label=f'With GNSS ({rmse(errg):.3f} m)')
ax.set_xlabel('x (m)'); ax.set_ylabel('y (m)'); ax.set_aspect('equal','datalim'); ax.legend(loc='lower left')
fig.tight_layout(); fig.savefig(f'{OUT}/fig_traj_mh01.png'); plt.close(fig)

# ---- Fig 8: error over time on MH_01, (a) GNSS noise level, (b) 30 s outage
fig,axs=plt.subplots(2,1,figsize=(W,3.8),sharex=True)
t0=None
def curve(ax,run,lab,col):
    global t0
    t,_,_,e=ape(run); t0=t[0] if t0 is None else t0
    ax.plot(t-t0,smooth(e),color=col,lw=1.2,label=f'{lab} ({rmse(e):.3f} m)')
curve(axs[0],'baseline/MH_01_easy/run1','Baseline',C['base'])
curve(axs[0],'imp2_gnss005/MH_01_easy/run1','GNSS 0.05 m',C['gnss'])
curve(axs[0],'imp2_gnss1/MH_01_easy/run1','GNSS 1.0 m',C['iae'])
curve(axs[1],'baseline/MH_01_easy/run1','Baseline',C['base'])
curve(axs[1],'imp2_outage/MH_01_easy/run1','GNSS 0.3 m with outage',C['fix'])
axs[1].axvspan(40,70,color='#000000',alpha=0.08,lw=0); 
for ax,l in zip(axs,['(a) GNSS noise level','(b) 30 s GNSS outage (shaded)']):
    ax.set_ylim(0,0.75); ax.set_ylabel('error (m)'); ax.set_title(l,fontsize=9,loc='left'); ax.legend(loc='upper right',ncol=1,fontsize=7,handlelength=1.5)
axs[1].set_xlabel('time (s)')
fig.tight_layout(); fig.savefig(f'{OUT}/fig_gnss_time_mh01.png'); plt.close(fig)

rows=list(csv.DictReader(open(SUM)))
seqs=['MH_01_easy','MH_02_easy','MH_03_medium','MH_04_difficult','MH_05_difficult','V1_01_easy','V1_02_medium','V1_03_difficult','V2_01_easy','V2_02_medium','V2_03_difficult']
# ---- Fig 9: GNSS gate lockout (V1_03 and V2_01)
fig,axs=plt.subplots(1,2,figsize=(W,2.0),sharey=True)
for ax,(sq,lab) in zip(axs,[('V1_03_difficult','(a) V1_03'),('V2_01_easy','(b) V2_01')]):
    a=list(csv.DictReader(open(f'{R}/imp2_gnss005/{sq}/run1/gnss_log.csv')))
    t=np.array([float(z['time']) for z in a]); t-=t[0]
    rn=np.linalg.norm(np.array([[float(z['rx']),float(z['ry']),float(z['rz'])] for z in a]),axis=1)
    acc=np.array([int(z['accepted']) for z in a])==1
    ax.semilogy(t[acc],rn[acc],'o',ms=2.5,color=C['fix'],label='accepted')
    ax.semilogy(t[~acc],rn[~acc],'x',ms=3,color='#c0392b',label='rejected')
    ax.set_title(lab,fontsize=9,loc='left'); ax.set_xlabel('time (s)')
    ax.set_yticks([0.1,10,1000]); ax.set_yticklabels(['0.1','10','1000'])
axs[0].set_ylabel('GNSS residual (m)'); axs[0].legend(loc='upper left',fontsize=7.5)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_gnss_lockout.png'); plt.close(fig)

# ---- Robust IAE: size of the camera residuals (pixels) vs the noise the filter assumes
# residual RMS ~ sqrt(NIS ratio) * sigma_b * fx   (H P H^T is negligible next to R)
FX=458.654; SB=0.025
seqs_r=[s for s in seqs if glob.glob(f'{R}/imp1_iae2_025/{s}/run*/iae_log.csv')]
px=[]
for s in seqs_r:
    v=[]
    for f in glob.glob(f'{R}/imp1_iae2_025/{s}/run*/iae_log.csv'):
        v+=[float(r['nis_ratio']) for r in csv.DictReader(open(f))]
    px.append(np.sqrt(np.median(v))*SB*FX)
fig,ax=plt.subplots(figsize=(W,2.3)); x=np.arange(len(seqs_r))
ax.bar(x,px,0.6,color=C['iae'],edgecolor='white',linewidth=0.5,label='measured residual (median)')
for xi,v in zip(x,px): ax.text(xi,v+0.3,f'{v:.1f}',ha='center',va='bottom',fontsize=7)
ax.axhline(SB*FX,color='#c0392b',lw=1.2)
ax.text(len(seqs_r)-0.5,SB*FX+0.4,f'noise the filter assumes: {SB*FX:.1f} px',ha='right',va='bottom',fontsize=7.5,color='#8e2a20')
ax.set_ylim(0,14); ax.set_ylabel('residual size (px)')
ax.set_xticks(x); ax.set_xticklabels([s.split('_')[0]+'_'+s.split('_')[1] for s in seqs_r],rotation=45,ha='right'); ax.grid(axis='x',visible=False)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_residual_px.png'); plt.close(fig)
print('residual px', [round(v,2) for v in px])

# ---- Bar charts: APE translation RMSE (mean of the 0.5x runs; diverged runs, RMSE > 10 m, are left out)
def mean_rmse(tag,seq):
    v=[float(r['ape_trans_rmse_m']) for r in rows if r['tag']==tag and r['sequence']==seq
       and r.get('rate','0.5')=='0.5' and r['run']!='v4']
    v=[x for x in v if x<10]
    return float(np.mean(v)) if v else None
def bars(ax,groups,series,cap):
    n=len(series); w=0.8/n; x=np.arange(len(groups)); cut=[]
    for i,(tag,lab,col) in enumerate(series):
        for j,g in enumerate(groups):
            m=mean_rmse(tag,g)
            xx=x[j]-0.4+w*(i+0.5)
            if m is None:
                ax.text(xx,0.005,'–',ha='center',va='bottom',fontsize=7,color='#777'); continue
            ax.bar(xx,min(m,cap),w*0.9,color=col,edgecolor='white',linewidth=0.5,label=lab if j==0 or i>0 and False else None)
            if m>cap: cut.append((j,lab,m))
    ax.set_xticks(x); ax.set_ylim(0,cap); ax.grid(axis='x',visible=False)
    if cut:
        j=cut[0][0]
        ax.text(x[j]-0.5,cap*0.93,'bars cut:\n'+'\n'.join(f'{l} {m:.2f} m' for _,l,m in cut),ha='right',va='top',fontsize=6.5,color='#333')
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=c,label=l) for _,l,c in series],loc='lower left',bbox_to_anchor=(0,1.08),ncol=len(series),fontsize=7.5,handlelength=1.2,columnspacing=1.0)

# all sequences: baseline, robust IAE, GNSS 0.05 m
fig,ax=plt.subplots(figsize=(W,2.6))
bars(ax,seqs,[('baseline','Baseline',C['base']),('imp1_iae2_025','Robust IAE',C['iae']),('imp2_gnss005','GNSS 0.05 m',C['fix'])],cap=0.6)
ax.set_xticklabels([s.split('_')[0]+'_'+s.split('_')[1] for s in seqs],rotation=45,ha='right')
ax.set_ylabel('APE RMSE (m)')
fig.tight_layout(); fig.savefig(f'{OUT}/fig_bars_all.png'); plt.close(fig)

# MH_01: GNSS noise test
fig,ax=plt.subplots(figsize=(W,2.0))
cfg=[('baseline','Baseline\n(VIO only)',C['base']),('imp2_gnss005','GNSS\n0.05 m',C['fix']),('imp2_gnss03','GNSS\n0.3 m',C['fix']),('imp2_gnss1','GNSS\n1.0 m',C['fix'])]
vals=[mean_rmse(t,'MH_01_easy') for t,_,_ in cfg]
xb=np.arange(len(cfg))
ax.bar(xb,vals,0.6,color=[c for _,_,c in cfg],edgecolor='white',linewidth=0.5)
for xi,v in zip(xb,vals): ax.text(xi,v+0.005,f'{v:.3f}',ha='center',va='bottom',fontsize=7.5)
ax.axhline(vals[0],color=C['base'],ls='--',lw=0.8)
ax.set_xticks(xb); ax.set_xticklabels([l for _,l,_ in cfg]); ax.set_ylabel('APE RMSE (m)'); ax.set_ylim(0,max(vals)*1.2); ax.grid(axis='x',visible=False)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_bars_gnss_mh01.png'); plt.close(fig)
print('figures written to', OUT)
