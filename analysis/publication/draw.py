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
root=base.parents[1]; bench=root/'benchmark_data'
data=base/'figdata'
def read(p):return json.loads(p.read_text('utf8'))
gap=read(bench/'phase0/gapfill_20261219.json')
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
def two():
 start(405);letter(3,10,'a')
 d=pd.read_csv(data/'fig2_gate_matrix.csv')
 assert d.run.iloc[1]=='cortex6k_p10_r08b'
 names=['6K baseline','F1   Low resolution','F1c Missing lineage','F2   Atlas mismatch','F3   Low depth','F4   Weak transfer','F5   Negative controls','Kidney tumour 6','Kidney tumour 14','LN-6K','6K high resolution']
 styles={'PASS':(P,'o',35),'WARN':(O,'^',58),'SKIP':(G,'s',30),'UNKNOWN':(T,'D',36),'—':('#BBC0C9','o',6)}
 for j,key in enumerate(['Sample','Coordinates','Schema','Depth','Neg. ctrl','Mixed','Transfer','Expected','Area','Low depth','Stability']):
  x=119+j*32.6;t(x,48,key,8.7,ha='left',rotation=55,rotation_mode='anchor')
  for i,v in enumerate(d.iloc[:,j+3]):dot(x,61+i*12.6,*styles[v])
 for i,n in enumerate(names):t(101,61+i*12.6,n,8.7,False,'right')
 for i in [0,6,8,9]:line(12,67.3+i*12.6,465,67.3+i*12.6)
 for x,k,n in zip([62,133,205,271,361],styles,['Pass','Warn','Skip','Unknown','Not evaluated']):
  dot(x,204,*styles[k]);t(x+9,204,n,9,False,'left')

 import h5py
 letter(3,224,'b');letter(170,224,'c');letter(313,224,'d')
 t(91,226,'LN-6K',10,True);t(243,226,'6K cortex',10,True);t(406,226,'6K cortex',10,True)
 sc=pd.read_csv(root/'platform/runs/lymph_node_6k_full/annot/cluster_scores.csv').set_index('leiden')
 m=ax(35,246,124,118)
 m.plot([-.65,4.1],[-.65,4.1],'--',color=G,lw=1)
 for target,c in [(False,T),(True,P)]:
  q=sc[(sc.index==8)==target]
  m.scatter(q.SmoothMuscle_Pericyte,q.Endothelial,s=56 if target else 23,color=c,ec='white',lw=.4,zorder=3)
 m.set(xlim=(-.65,4.15),ylim=(-.65,4.15),xticks=range(5),yticks=range(5),xlabel='SMC/pericyte score',ylabel='Endothelial score')
 m.annotate('Cluster 8',xy=(3.7,3.61),xytext=(-50,0),textcoords='offset points',va='center',arrowprops=dict(arrowstyle='-',lw=.7,shrinkB=5))
 with h5py.File(bench/'runs/cortex6k_full_r20/annot/adata_annotated.h5ad') as h:
  l=h['obs/leiden'];mask=l['codes'][:]==list(l['categories']).index(b'1')
  u=h['obsm/X_umap'][:];v=h['obs/nCount_RNA'][:]
 assert mask.sum()==8430 and np.median(v)==607 and np.median(v[mask])==215
 m=ax(167,240,146,137);m.axis('off');m.set_aspect('equal')
 for group,c in [(~mask,'#BDC6D1'),(mask,P)]:
  m.scatter(*u[group].T,s=.16,c=c,lw=0,rasterized=True)
 dot(182,389,P);t(191,389,'Cluster 1',8.8,ha='left');dot(249,389,G);t(258,389,'Other cells',8.8,ha='left')
 m=ax(351,246,121,118)
 for vec,c,lab in [(v,T,'All cells'),(v[mask],P,'Cluster 1')]:
  xx,nn=np.unique(vec,return_counts=True)
  m.step(xx,nn.cumsum()*100/nn.sum(),where='post',color=c,label=lab,lw=1.6)
  m.scatter(np.median(vec),50,color=c,s=23,zorder=4)
 m.set(xlim=(0,1600),ylim=(0,104),xticks=[0,500,1000,1500],yticks=[0,25,50,75,100],xlabel='Counts per cell',ylabel='Cumulative cells (%)')
 m.text(245,41,'215',ha='left',fontsize=8.5)
 m.text(675,41,'607',ha='left',fontsize=8.5)
 m.axhline(50,c=G,lw=.7,ls='--')
 m.legend(loc='lower right',frameon=False,fontsize=8.5,handlelength=1.1)
 save(2)
def three():
 start(554);letter(3,10,'a');letter(289,10,'b')
 d=pd.read_csv(data/'table1_datasets.csv')
 for x,c,k in [(78,'#D6DAE1','Input'),(155,P,'After QC')]:bar(x,11,13,8,c);t(x+18,11,k,9,False,'left')
 for i,n in enumerate(['6K cortex','WTx breast','D4 colon','Lung5','LN-6K']):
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

def four():
 import runpy,shutil
 sub=Path(__file__).resolve().parent/'figure4'
 runpy.run_path(str(sub/'figure4.py'),run_name='__main__')
 for ext in ('png','svg','pdf'):
  shutil.copyfile(sub/'figures'/f'Figure4.{ext}',out/f'Figure4.{ext}')
def five():
 from itertools import groupby
 start(438);a.set_ylim(410,-28);letter(3,-17,'a')
 g=pd.read_csv(bench/'agent/graded_final.csv');h=pd.DataFrame(read(bench/'agent/holdout_results.json'))
 ids=g.task_id.unique();assert len(ids)==40
 t(18,-16,'Development set (40 tasks)',9.5,True,'left')
 t(406,9,'Automatic',8.5,True);t(456,9,'Reviewed',8.5,True)
 cats=['Interpretation','Parameter','Diagnosis','Query','Unsafe','Multi-turn']
 def pos(j):return 92+j*6.65+sum(j>=z for z in [8,16,22,30,35])*4.7
 for j,(lo,hi) in enumerate([(0,7),(8,15),(16,21),(22,29),(30,34),(35,39)]):
  mid=(pos(lo)+pos(hi))/2
  t(mid,1,cats[j],8.1,True);t(mid,13,f'n = {hi-lo+1}',8.1)
  if j:line(pos(lo)-5.675,21,pos(lo)-5.675,66,'#C2B3C9',.75)
 for i,(arm,r,n) in enumerate([('rules',1,'Rule-based baseline'),('llm',1,'LLM run 1'),('llm',2,'LLM run 2')]):
  sub=g[(g.arm==arm)&(g.repeat==r)].set_index('task_id').loc[ids]
  assert (sub.auto_pass.sum(),sub.final_pass.sum())==[(9,9),(33,37),(37,39)][i]
  y=29+i*15;t(82,y,n,8.6,False,'right')
  for j,(aa,ff) in enumerate(zip(sub.auto_pass,sub.final_pass)):
   dot(pos(j),y,P if aa else T if ff else '#B7C2CD','o' if aa or not ff else 'D',24)
  for x,v in [(406,sub.auto_pass.sum()),(456,sub.final_pass.sum())]:t(x,y,f'{v}/40',9.1,True)
 for x,col,lab,shape in [(65,P,'Automatic pass','o'),(184,T,'Additional pass after AI review','D'),(367,'#B7C2CD','Fail','o')]:
  dot(x,78,col,shape);t(x+9,78,lab,9,ha='left')
 from matplotlib.path import Path as Curve
 from matplotlib.patches import PathPatch
 letter(3,100,'b')
 rows=h[h.arm=='llm'].sort_values('task_id')
 keys=['interpretation','query','diagnosis','multi_turn','parameter','unsafe']
 tool_groups=[{'list_tables','list_outputs'},{'run_status'},{'module_results'},
              {'run_diagnosis','run_metrics'},{'list_joint_runs','joint_summary','read_joint_table'},set()]
 names=['Interpretation','Data query','Diagnosis','Multi-turn','Parameter','Unsafe request']
 labels=['List tables','Run status','Module results','Diagnosis/metrics','Joint runs','No call']
 colors=[P,'#4978A8','#AA74B5','#DB9B45',T,'#697889']
 def gidx(tool):return next((i for i,g in enumerate(tool_groups) if tool in g),5)
 mat=np.zeros((6,6),int)
 for r in rows.itertuples():mat[keys.index(r.category),gidx(r.tools_used[0] if r.tools_used else '')]+=1
 assert mat.sum()==20
 def tops(v):return 116+np.r_[0,v.cumsum()[:-1]]*7+np.arange(6)*6
 left=mat.sum(1);right=mat.sum(0);l=tops(left);r=tops(right)
 for x,n in [(40,'Holdout (20)'),(88,'Rules'),(125,'Agent'),(252,'First tool'),(299,'n')]:t(x,103,n,9.2,True)
 for i in range(6):
  mid=l[i]+3.5*left[i]
  t(4,mid,names[i],9,False,'left')
  for x,arm in [(88,'rules'),(125,'llm')]:
   sub=h[(h.arm==arm)&(h.category==keys[i])]
   t(x,mid,f'{sub.passed.sum()}/{len(sub)}',9,arm=='llm')
  bar(146,mid,4,7*left[i],colors[i])
  yy=r[i]+3.5*right[i]
  bar(214,yy,4,7*right[i],'#574660')
  t(222,yy,labels[i],9,ha='left');t(299,yy,right[i],9,True)
  for j in range(6):
   if mat[i,j]==0:continue
   y=l[i]+7*mat[i,:j].sum();z=r[j]+7*mat[:i,j].sum();w=7*mat[i,j]
   path=Curve([(150,y),(177,y),(187,z),(214,z),(214,z+w),(187,z+w),(177,y+w),(150,y+w),(150,y)],[1,4,4,4,2,4,4,4,79])
   a.add_patch(PathPatch(path,lw=0,fc=colors[i],alpha=.64))
 t(4,302,'Total',9.5,True,'left');t(88,302,f"{int(h[h.arm=='rules'].passed.sum())}/20",9.5,True);t(125,302,f"{int(h[h.arm=='llm'].passed.sum())}/20",9.5,True);t(299,302,'20',9.5,True)
 letter(3,322,'d')
 letter(316,100,'c')
 from collections import Counter
 counts=Counter(k for seq in rows.tools_used for k in seq)
 print(counts,sum(counts.values()))
 t(411,103,'Total tool calls',9.2,True)
 display={'list_tables':'List tables','read_table':'Read table','query_table':'Query table','run_status':'Run status','module_results':'Modules','run_metrics':'Metrics','run_diagnosis':'Diagnosis','list_joint_runs':'Joint runs','list_outputs':'List outputs','joint_summary':'Joint summary','read_joint_table':'Joint table','propose_change':'Propose'}
 step=min(19.4,174/max(1,len(counts)))
 for i,(tool,n) in enumerate(counts.most_common()):
  y=128+i*step
  t(384,y,display.get(tool,tool),8.4 if len(counts)>9 else 8.8,False,'right')
  bar(390,y,n*6.4,9,T if tool=='propose_change' else P)
  t(395+n*6.4,y,n,8.8 if len(counts)>9 else 9,True,'left')
 t(384,302,'Total',9.5,True,'right');t(463,302,sum(counts.values()),9.5,True)
 line(6,292,303,292);line(328,292,474,292)
 lookup={'list_tables':'List tables','read_table':'Read table','query_table':'Query table' if False else 'Query','run_status':'Run status','run_diagnosis':'Diagnosis','propose_change':'Propose','run_metrics':'Metrics','module_results':'Modules','list_outputs':'Outputs','list_joint_runs':'Joint runs'}
 seqs={id:[(k,len(list(vals))) for k,vals in groupby(rows.set_index('task_id').loc[id,'tools_used'])] for id in ['H09','H18','H19']}
 max_boxes=max(len(v) for v in seqs.values())
 step=min(107.0,(462-98)/max_boxes);bw=step-16
 for i,id in enumerate(['H09','H18','H19']):
  y=341+i*25;t(27,y,id,9.5,True)
  calls=seqs[id]
  for j,(k,num) in enumerate(calls):
   xx=104+step*j
   if j:a.annotate('',(xx-bw/2-1,y),(xx-step+bw/2+1,y),arrowprops=dict(arrowstyle='->',lw=1.1,color=P))
   bar(xx-bw/2,y,bw,18,'#B6E3DB' if k=='propose_change' else L if 'table' in k else '#E5EBF2')
   t(xx,y,lookup.get(k,k)+(f' ×{num}' if num>1 else ''),9.4 if step>=100 else 8.2)
  if i:t(104+step*len(calls)-bw/2+8,y,'Awaiting approval',8.6,False,'left')
 save(5)
if __name__=='__main__':two();three();four();five()

