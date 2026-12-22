"""Reproduce the two revision plots from measured profile and geometry tables."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
import os
os.environ['SOURCE_DATE_EPOCH']='1797897600'
base=Path(__file__).parent
dest=base/'src'
if not dest.exists():dest=base
def data(tag):return pd.read_csv(base/'figdata'/(tag+'.csv'))
plt.rcParams.update({'font.size':8.6,'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.6,'xtick.major.width':.6,'ytick.major.width':.6,'pdf.fonttype':42,'axes.labelsize':9,'legend.fontsize':8.2,'axes.titlesize':9.2})
green='#00655e';rust='#bb4816';ink='#17283d';grey='#617287';blue='#196ca1'
def setup(ax):
 ax.tick_params(length=3,pad=3,labelsize=8);ax.set_axisbelow(True);ax.grid(visible=True,axis='y',color='#dee5e8',lw=.5)
def spectral():
 fig,axs=plt.subplots(1,2,figsize=(7.1,2.95),gridspec_kw={'width_ratios':[1.06,1.30]})
 fig.subplots_adjust(left=.085,right=.989,bottom=.18,top=.855,wspace=.31)
 for a in axs:setup(a)
 ax,b=axs;ax.set_title('(a) File 516535',loc='left',fontweight='bold',pad=8)
 p=data('lines').sort_values('freq')
 f=(p.freq.to_numpy()-1420405751.77)/1000.;signal=p.residual.to_numpy();stop=np.flatnonzero(np.diff(f)>3.5)+1
 assert len(f)==191 and len(stop)==1
 for name,y,col,ls in [('GBT',signal,ink,'-'),('North',p.N.to_numpy(),green,'--'),('South',p.S.to_numpy(),rust,':')]:
  if name!='GBT':y=y*(y@signal)/(y@y)
  for j,part in enumerate(np.split(np.arange(len(f)),stop)):
   ax.plot(f[part],y[part],ls=ls,color=col,lw=1.35 if name=='GBT'else 1.65,label=name if j==0 else None)
 ax.axvspan(2,16.4,color='#dfe6e9',zorder=-1);ax.set_xlabel('Frequency from rest (kHz)');ax.set_ylabel('Relative power after baseline fit');ax.set_xlim(-295,295);ax.set_ylim(-.35,1.12)
 ax.legend(loc='upper left',frameon=False,handlelength=1.7,handletextpad=.45,borderaxespad=.25)
 b.set_title('(b) Fixed northern and southern directions',loc='left',fontweight='bold',pad=8)
 t=data('primary101');t['score']=t.r_N-t.r_S
 b.axhline(0,color=ink,lw=.8);b.axhline(.1,color=grey,lw=.6,ls='--');b.axhline(-.1,color=grey,lw=.6,ls='--')
 for cat,label,marker,color in [('historic N','Earlier N','o',green),('historic S','Earlier S','s',grey),('new S','New S','^',rust)]:
  u=t[(t['sample']+' '+t.predicted)==cat]
  assert len(u)>0
  b.scatter([int(v.split('_')[-1])for v in u.session],u.score,s=18,marker=marker,color=color,alpha=.84,linewidth=.3,edgecolors='white',label=label,zorder=3)
 b.set_xlim(164,201);b.set_xticks([166,175,185,195,199]);b.set_xlabel('Session number within AGBT16A_999');b.set_ylabel('Correlation difference, $r_N-r_S$')
 lo,hi=b.get_ylim();b.set_ylim(lo,hi+.20*(hi-lo))
 b.legend(loc='upper center',frameon=False,ncol=3,handletextpad=.06,columnspacing=.55,borderaxespad=.15,fontsize=7.5)
 fig.savefig(dest/'fields.pdf');plt.close(fig)
def motion():
 fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.8),gridspec_kw={'width_ratios':[1,1.05]})
 fig.subplots_adjust(left=.14,bottom=.20,top=.84,right=.98,wspace=.35)
 a.set_title('(a) Four catalog shortfalls',loc='left',fontweight='bold',pad=9)
 b.set_title('(b) Endpoint tolerance',loc='left',fontweight='bold',pad=9)
 s=data('screen');s=s[s.CAT_deficit_s>0].sort_values('CAT_deficit_s')
 g=data('sensitivity_grid');assert len(s)==4
 a.axvline(0,color=ink,lw=.8);setup(b);b.axhline(0,color=ink,lw=.8);b.axvline(5,color=grey,lw=.8,ls='--')
 for i,v in enumerate(s.itertuples()):
  a.plot([v.file_deficit_s,v.CAT_deficit_s],[i,i],color='#b4c3ce',lw=1.7)
  a.scatter(v.file_deficit_s,i,color=green,s=25,label='File'if i==0 else None,marker='o',zorder=4)
  a.scatter(v.CAT_deficit_s,i,color=rust,s=25,label='Catalog'if i==0 else None,marker='D',zorder=4)
  f=g[(g['mode']=='C')&(g.medium_1==v.first_medium)&(g.clock==6)&(g.sky==10)].sort_values('slack')
  b.plot(f.slack,f.excess_s,label=str(v.first_medium),ls=[':','--','-.','-'][i],marker=['D','^','s','o'][i],markersize=3,color=[grey,blue,green,rust][i],lw=1.2)
 a.set_yticks(range(4),[f'{v.first_medium} to {v.second_medium}'for v in s.itertuples()]);a.tick_params(axis='y',length=0,labelsize=7.4)
 a.set_xlim(-90,48);a.set_ylim(-.42,3.98);a.set_xticks([-80,-40,0,40]);a.set_xlabel('Required minus available time (s)')
 a.legend(ncol=2,frameon=False,loc='upper left',borderaxespad=.02,handletextpad=.1,columnspacing=.95)
 b.set_xlim(-.5,20.5);b.set_ylim(-38,69);b.set_xticks([0,5,10,15,20]);b.set_ylabel('Catalog shortfall (s)');b.set_xlabel('Integrations allowed per endpoint')
 b.legend(ncol=2,frameon=False,loc='upper right',borderaxespad=.08,columnspacing=.9,handletextpad=.32,fontsize=7.3)
 fig.savefig(dest/'feasibility.pdf');plt.close(fig)
if __name__=='__main__':motion();spectral()
