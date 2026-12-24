from pathlib import Path
import json,sys
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
import numpy as np,pandas as pd
base=Path(__file__).resolve().parent
out=base/'figures';out.mkdir(exist_ok=True)
data=base/'figdata'
def read(p):return json.loads(p.read_text('utf8'))
gap=read(base/'gap.json')
P,T,O,G,L,R='#660874','#007D79','#C27713','#8692A1','#E4D7E9','#BD4243'
mpl.rcParams.update({'font.family':'Arial','font.size':9,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'xtick.major.size':3,'ytick.major.size':3})
W=482
def start(h):
 global f,a,H
 H=h;f=plt.figure(figsize=(W/72,H/72));a=f.add_axes([0,0,1,1],xlim=(0,W),ylim=(H,0));a.axis('off')
def ax(x,y,w,h):return f.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def t(x,y,v,s=9,b=False,ha='center',**kw):return a.text(x,y,v,fontsize=s,weight='bold' if b else 'normal',ha=ha,va='center',**kw)
def letter(x,y,v):t(x,y,v.upper(),12,True,'left')
def bar(x,y,w,h,c):a.add_patch(Rectangle((x,y-h/2),w,h,fc=c,ec='none'))
def line(x,y,X,Y,c=L,lw=.7,ls='-'):a.plot([x,X],[y,Y],c=c,lw=lw,ls=ls,zorder=0)
def dot(x,y,c=P,m='o',s=38):a.scatter(x,y,c=c,marker=m,s=s,lw=0,zorder=3)
def save(i):
 for ext in ('png','svg','pdf'):f.savefig(out/f'Figure{i}.{ext}',dpi=600)
 plt.close(f)
def three():
 start(554);letter(3,10,'a');letter(289,10,'b')
 d=pd.read_csv(data/'table1_datasets.csv')
 for x,c,k in [(78,'#D6DAE1','Input'),(155,P,'After QC')]:bar(x,11,13,8,c);t(x+18,11,k,9,False,'left')
 for i,n in enumerate(['6K cortex','WTX breast','D4 colon','Lung5','LN-6K']):
  y=29+i*14;t(60,y,n,9,False,'right')
  for key,c in [('input_cells','#D6DAE1'),('kept_cells',P)]:bar(66,y,d[key][i]*.00106,9,c)
 for x in [0,50,100,150,200]:t(66+x*1.06,108,x)
 t(168,123,'Cells (thousands)',9.5)
 for i,(n,v) in enumerate([('6K cortex',87.2),('LN-6K',78.2)]):
  y=39+i*36;t(344,y,n,9,False,'right');bar(349,y,v,17,[P,O][i]);t(451,y,f'{v:.1f}',9,True,'left')
 line(434,20,434,93,'black',1,'--')
 for x in [0,50,100]:t(349+x,108,x)
 t(391,123,'Label agreement (%)',9.5)
 letter(3,143,'c')
 cells=pd.read_csv(data/'fig3_wtx_spatial_markers.csv')
 colors=dict(zip(['Epithelial','Myeloid','T_NK','Fibroblast','Plasma','Endothelial','SmoothMuscle_Pericyte','Unresolved'],[P,O,'#CA4154',T,'#4783C5','#D78AAB','#789735','#BCC3C9']))
 assert set(cells.celltype)<=set(colors)
 for j,(x,k,title) in enumerate([(12,None,'FOV 132'),(131,None,'FOV 133'),(250,'rna_panck','PanCK RNA'),(369,'prot_panck','PanCK protein')]):
  x-=j*3;t(x+54,143,title,9.5,True)
  sub=cells[cells.fov==(133 if j==1 else 132)]
  m=ax(x,153,108,108);m.set_aspect('equal');m.axis('off')
  span=max(np.ptp(sub.x_um),np.ptp(sub.y_um))+6
  for c,fn in [(sub.x_um,m.set_xlim),(sub.y_um,m.set_ylim)]:
   u=(c.min()+c.max())/2;fn(u-span/2,u+span/2)
  if k:
   hi=sub[k].quantile(.98);cmap=LinearSegmentedColormap.from_list(k,['#F6F5F7',[P,T][j-2]])
   m.scatter(sub.x_um,sub.y_um,c=sub[k],s=3,lw=0,cmap=cmap,vmin=0,vmax=hi,rasterized=True)
   cb=ax(x+22,268,63,6);cb.imshow([np.linspace(0,1,60)],aspect='auto',cmap=cmap);cb.axis('off')
   t(x+16,271,0,8.5);t(x+89,271,f'{hi:.1f}' if j==2 else f'{hi:.0f}',8.5,ha='left')
  else:
   m.scatter(sub.x_um,sub.y_um,c=sub.celltype.map(colors),s=3,lw=0,rasterized=True)
   line(x+9,271,x+9+10800/span,271,'black',2);t(x+69,271,'100 µm',8.5)
 for i,(n,c) in enumerate(colors.items()):
  x=26+(i%4)*112;y=289+i//4*13;dot(x,y,c);t(x+8,y,n.replace('SmoothMuscle_Pericyte','SMC/pericyte').replace('T_NK','T/NK'),8.8,False,'left')
 letter(3,322,'d');letter(254,322,'e')
 pairs=pd.read_csv(data/'fig3_wtx_rna_protein_pairs.csv').sort_values('rho')
 m=ax(72,319,158,201);y=np.arange(len(pairs));m.hlines(y,0,pairs.rho,color=L,lw=1.4);m.scatter(pairs.rho,y,c=np.where(pairs.rho<.15,O,P),s=25,lw=0,zorder=4)
 m.set(ylim=(-.6,21.6),xlim=(0,.65),yticks=y,yticklabels=pairs.protein.str.replace('Channel-',''),xlabel='Spearman ρ');m.tick_params(axis='y',labelsize=8.3,length=0)
 sub=cells.dropna(subset=['rna_cd3','prot_cd3'])
 assert len(sub)==5522
 ins=ax(156,393,79,85)
 ins.scatter(sub.rna_cd3,sub.prot_cd3,s=2,c=T,alpha=.25,lw=0,rasterized=True)
 ins.set(xlim=(-.06,2.42),ylim=(0,2300),xticks=[0,1,2],yticks=[0,1000,2000])
 ins.tick_params(labelsize=8,pad=1)
 ins.set_xlabel('CD3 RNA',fontsize=8.6,labelpad=1)
 ins.set_ylabel('CD3 protein',fontsize=8.6,labelpad=1)
 ins.set_title('FOVs 132 + 133',fontsize=8.6,weight='bold',pad=4)
 ins.text(.96,.95,'ρ = %.3f'%sub.rna_cd3.corr(sub.prot_cd3,method='spearman'),ha='right',va='top',transform=ins.transAxes,fontsize=8.3,bbox=dict(fc='white',ec='none',alpha=.93,pad=1))
 rep=gap['blind_replication'];assert rep['composition_match']
 t(327,329,'Cell type',9,True,'right')
 for x,n in [(366,'Reference'),(440,'Blinded')]:t(x,329,n,9,True)
 for i,k in enumerate(rep['reference']['composition']):
  y=351+i*25;t(333,y,k,8.8,False,'right')
  for x,run in [(366,'reference'),(440,'blind')]:
   v=rep[run]['composition'][k];bar(x-29,y,58*v/2696,17,L if run=='reference' else '#BFE4DE');t(x,y,f'{v:,}')
 line(260,515,473,515);t(332,531,'Total',9,True,'right')
 for x,run in [(366,'reference'),(440,'blind')]:t(x,531,f"{sum(rep[run]['composition'].values()):,}",9,True)
 save(3)


three()
