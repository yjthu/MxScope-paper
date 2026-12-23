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
root=base.parents[2]; bench=root/'benchmark_data'
data=base/'figdata'
def read(p):return json.loads(p.read_text('utf8'))
gap=read(data/'stability.json')
P,T,O,G,L,R='#660874','#007D79','#C27713','#8692A1','#E4D7E9','#BD4243'
mpl.rcParams.update({'font.family':'Arial','font.size':9,'svg.fonttype':'none','svg.hashsalt':'mxscope2','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'xtick.major.size':3,'ytick.major.size':3})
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
def four():
 start(670);letter(3,10,'a');letter(287,10,'b')
 sv=gap['stability_v2']['datasets']
 for x,n in [(64,'Rank flip'),(113,'Presence'),(167,'Degraded'),(228,'Range (pp)'),(350,'Baseline'),(397,'Subsampled'),(447,'Two-axis')]:t(x,15,n,8.7,True)
 for i,k in enumerate(['6K','WTx','D4','Lung5','LN-6K']):
  y=38+i*20;line(6,y+10,266,y+10);line(286,y+10,476,y+10)
  t(35,y,k,9,True,'right');t(321,y,k,9,True,'right')
  events=[e['type'] for e in sv[k]['events']] if i<4 else ['annotation_degraded']
  for x,n in zip([64,113,167],['rank_flip','presence_flip','annotation_degraded']):
   dot(x,y,P if n in events else '#D7DCE0','o',65 if n in events else 12)
  v=sv[k]['band_max'] if i<4 else 22.82
  bar(194,y,v*1.98,9,P);t(265,y,f'{v:.2f}',9,False,'right')
  for x,state in zip([350,397,447],['RCC','CCC','CNC','CCC','--C'][i]):
   if state=='-':t(x,y,'—')
   else:dot(x,y,dict(R=T,C=O,N=R)[state],dict(R='o',C='^',N='s')[state],70)
 for x,c,m,n in [(289,T,'o','Reportable'),(352,O,'^','Caveats'),(405,R,'s','Not reportable')]:
  dot(x,142,c,m,52);t(x+8,142,n,8.6,False,'left')
 dot(56,142,P);t(65,142,'Event',9,ha='left');dot(132,142,'#D7DCE0','o',14);t(141,142,'No event',9,ha='left')

 qc=read(data/'qc_axis_raw_6k.json')
 def proportions(run):
  return pd.read_csv(run).query('min_counts==100').pivot(index='resolution',columns='lineage',values='pct').sort_index()
 cortex=proportions(data/'cortex_grid.csv')
 ln=proportions(data/'ln_grid.csv')
 letter(3,166,'c');letter(237,166,'d')
 t(116,166,'6K cortex',10,True);t(360,166,'LN-6K',10,True)
 for x,k,c,mk in [(45,'Myeloid',P,'o'),(125,'Endothelial',T,'D')]:
  dot(x,183,c,mk,42);t(x+9,183,k,9,ha='left')
 m=ax(44,198,175,80)
 for i,(res,q) in enumerate(cortex.iterrows()):
  y=2-i
  lo,hi=sorted([q.Myeloid,q.Endothelial])
  m.hlines(y,lo,hi,color='#AB9CB8',lw=2)
  for v,c,mk in [(q.Myeloid,P,'o'),(q.Endothelial,T,'D')]:
   m.scatter(v,y,s=45,color=c,marker=mk,zorder=3)
   m.annotate(f'{v:.2f}',(v,y),xytext=(-7 if v==lo else 7,0),textcoords='offset points',va='center',ha='right' if v==lo else 'left',fontsize=8.6)
 m.set(xlim=(4.85,8.25),ylim=(-.55,2.55),yticks=[0,1,2],yticklabels=['2.0','1.5','1.0'],xticks=[5,6,7,8],ylabel='Resolution',xlabel='Cells (%)')
 m.tick_params(axis='y',length=0);m.spines['left'].set_visible(False)
 m.set_axisbelow(True);m.grid(axis='x',lw=.55,color='#DFE1E6')
 for x,k,c in [(261,'B cells',P),(324,'Other labels','#C4CED9'),(404,'Unresolved',T)]:
  bar(x,183,10,8,c);t(x+14,183,k,8.8,ha='left')
 m=ax(281,198,142,80)
 assert np.allclose(ln.sum(axis=1),100)
 for i,(res,q) in enumerate(ln.iterrows()):
  y=2-i
  m.barh(y,q.B,height=.60,color=P)
  m.barh(y,100-q.B-q.Unresolved,left=q.B,height=.60,color='#C4CED9')
  m.barh(y,q.Unresolved,left=100-q.Unresolved,height=.60,color=T)
  t(451,198+(i+.55)*80/3.1,f'{q.Unresolved:.2f}%',9,True)
 m.set(xlim=(0,100),ylim=(-.55,2.55),yticks=[0,1,2],yticklabels=['2.0','1.5','1.0'],xticks=[0,25,50,75,100],ylabel='Resolution',xlabel='Cells (%)')
 m.tick_params(axis='y',length=0);m.spines['left'].set_visible(False)
 # E-H: select cells at fixed labels, without reclustering.
 df=pd.read_csv(data/'cortex_cells.csv.gz')
 assert len(df)==qc['cells']['100'] and not df.duplicated(['fov','cell_ID']).any()
 df['vendor']=df.RefinedClusts_Final.replace({'^astro.*':'Astrocyte','^micro.*':'Microglia','^(Inh|L).*':'Neuron','^OPC$':'OPC','^endothelial$':'Endothelial','^oligodendrocyte$':'Oligodendrocyte','^unknown$':'Unknown'},regex=True)
 pal={'Microglia':'#D67A0C','Endothelial':T,'OPC':'#8677BE','Astrocyte':'#C74C72','Oligodendrocyte':P,'Neuron':'#4791CD','Unknown':'#A4ADBB'}
 assert set(df.vendor)==set(pal)
 df['lost']=df.total_counts.lt(130)
 assert df.total_counts.min()==100 and df.lost.sum()==5092 and (~df.lost).sum()==qc['cells']['130']
 check=df.groupby('vendor').lost.agg(['size','sum']).rename(columns={'size':'baseline','sum':'excluded'})
 check=check.loc[list(pal)].copy()
 check['retained']=check.baseline-check.excluded
 check['loss_pct']=100*check.excluded/check.baseline
 check.to_csv(base/'H_vendor_rates.csv')
 fixed=pd.crosstab(df.label,df.lost).rename(columns={False:'retained',True:'excluded'})
 fixed['baseline']=fixed.retained+fixed.excluded
 fixed['fixed_pct_100']=100*fixed.baseline/len(df)
 fixed['fixed_pct_130']=100*fixed.retained/fixed.retained.sum()
 fixed['rerun_pct_130']=[qc['pct']['130'][k] for k in fixed.index]
 fixed.to_csv(base/'fixed_vs_rerun.csv')
 assert fixed.loc['Unresolved','excluded']==0 and fixed.loc['Unresolved','baseline']==1077
 x,y=df.x_um.to_numpy(),df.y_um.to_numpy()
 edges=[np.arange(np.floor(v.min()/400)*400,v.max()+400,400) for v in [x,y]]
 n=np.histogram2d(x,y,bins=edges)[0]
 k=np.histogram2d(x[df.lost],y[df.lost],bins=edges)[0]
 assert n.sum()==len(df) and k.sum()==df.lost.sum()
 rate=np.divide(100*k,n,out=np.full_like(n,np.nan),where=n>=50)
 ix,iy=np.indices(n.shape)
 pd.DataFrame(dict(left_um=400*ix.ravel(),bottom_um=edges[1][0]+400*iy.ravel(),baseline=n.ravel().astype(int),excluded=k.ravel().astype(int),display_pct=rate.ravel())).to_csv(base/'G_spatial_bins.csv',index=False)
 print('Displayed bins, cells, excluded, max rate',np.isfinite(rate).sum(),n[n>=50].sum(),k[n>=50].sum(),np.nanmax(rate))
 # Reconstruct all three masks from the public metadata, independently of cell labels.
 raw=pd.read_csv(data/'vendor_qc.csv.gz')
 flags=[k for k in raw if k.startswith('qcFlags')]
 assert len(raw)==188686 and raw.qcCellsFlagged.eq(False).all() and raw[flags].eq('Pass').all().all()
 assert raw.fov.nunique()==392 and raw.nFeature_RNA.min()>=20
 raw['vendor']=raw.RefinedClusts_Final.replace({'^astro.*':'Astrocyte','^micro.*':'Microglia','^(Inh|L).*':'Neuron','^OPC$':'OPC','^endothelial$':'Endothelial','^oligodendrocyte$':'Oligodendrocyte','^unknown$':'Unknown'},regex=True)
 assert set(raw.vendor)==set(pal)
 panel=raw.groupby('vendor').size().loc[list(pal)].to_frame('vendor_n')
 panel.loc['All','vendor_n']=len(raw)
 panel['vendor_flagged']=0
 ok=(raw.nFeature_RNA>=20)&((raw.nCount_negprobes+raw.nCount_falsecode)*20<=raw.nCount_RNA)
 ids=['fov','cell_ID']
 for mc in [50,100,130]:
  keep=ok & (raw.nCount_RNA>=mc)
  assert int(keep.sum())==qc['cells'][str(mc)]
  if mc>=100:
   assert pd.MultiIndex.from_frame(raw.loc[keep,ids]).sort_values().equals(pd.MultiIndex.from_frame(df.loc[df.total_counts>=mc,ids]).sort_values())
  panel[f'excluded_{mc}']=(~keep).groupby(raw.vendor).sum()
  panel.loc['All',f'excluded_{mc}']=(~keep).sum()
  panel[f'pct_{mc}']=panel[f'excluded_{mc}']*100/panel.vendor_n
 panel.to_csv(base/'H_thresholds.csv',float_format='%.6f')
 assert (panel.iloc[:-1].excluded_130-panel.iloc[:-1].excluded_100==check.excluded).all()
 # Fixed annotation concordance restricted to vendor-assigned cells.
 df['coarse']=df.vendor.replace({'Microglia':'Myeloid'})
 v=df[df.vendor!='Unknown'].copy()
 v['matches']=v.coarse.eq(v.label)
 v['stratum']=np.where(v.lost,'100-129','130+')
 tally=v.groupby('stratum').matches.agg(['size','sum','mean'])
 assert tally['size'].sum()==173434 and tally['sum'].sum()==151202
 tally.to_csv(base/'label_agreement.csv')
 raw[['qcCellsFlagged',*flags]].apply(lambda col: col.value_counts().to_json()).to_csv(base/'vendor_flags.csv')
 for j,(lettername,name) in enumerate(zip('EFG',['Vendor labels','Filtering (100 → 130)','Local loss (%)'])):
  letter(3+161*j,321,lettername);t(82+161*j,321,name,9.5,True)
 cm=LinearSegmentedColormap.from_list('loss',['#F4EDF7','#D7B3DE','#A363AE',P,'#340040'])
 idx=np.random.default_rng(43).permutation(len(df))
 for j in range(3):
  m=ax(4+j*161,333,152,124)
  if j==0:
   m.scatter(x[idx],y[idx],c=df.vendor.map(pal).to_numpy()[idx],s=.41,lw=0,rasterized=True)
  elif j==1:
   for sub,col,sz in [(~df.lost,'#C0CAD5',.31),(df.lost,P,.81)]:
    m.scatter(x[sub],y[sub],c=col,s=sz,lw=0,rasterized=True)
  else:
   m.pcolormesh(*edges,rate.T,cmap=cm,vmin=0,vmax=8,rasterized=True)
  m.set(xlim=(0,edges[0][-1]),ylim=(edges[1][0],edges[1][-1]))
  m.set_aspect('equal');m.axis('off')
  m.plot([200,2200],[130,130],color='black',lw=1.5)
  m.text(1200,450,'2 mm',ha='center',fontsize=7.6,bbox=dict(fc='white',ec='none',pad=.4))
 # Shared colours identify vendor labels in E and H.
 for j,(lab,col) in enumerate(pal.items()):
  xx=[13,94,13,49,13,108,94][j];yy=467+[0,0,1,1,2,1,2][j]*11.2
  dot(xx,yy,col,s=22);t(xx+5,yy,lab,7.85,ha='left')
 for j,(lab,col) in enumerate([('Retained (173,439)','#B6C2CE'),('Excluded (5,092)',P)]):
  dot(195,471+j*14,col,s=28);t(202,471+j*14,lab,8.5,ha='left')
 m=ax(345,466,114,7)
 m.imshow([np.linspace(0,1,240)],aspect='auto',cmap=cm);m.axis('off')
 for j,v in enumerate(['0','2','4','6','≥8']):t(345+114*j/4,483,v,8.4)
 letter(3,506,'H');letter(242,506,'I')
 t(120,506,'Excluded by vendor label (%)',9.6,True)
 t(364,506,'Reanalysis · cell fractions (%)',9.6,True)
 t(82,521,'Min. counts',8.4,True,'right');t(82,534,'Excluded',8.4,True,'right')
 for j,mc in enumerate([50,100,130]):
  xx=110+j*50
  t(xx,521,str(mc),8.6,True)
  t(xx,534,f"{int(panel.loc['All',f'excluded_{mc}']):,}",8.5)
 for i,(lab,row) in enumerate(panel.iterrows()):
  yy=549+14*i
  if lab!='All':dot(7,yy,pal[lab],s=18)
  t(83,yy,lab if lab!='All' else 'All cells',8.1,lab=='All','right')
  for j,mc in enumerate([50,100,130]):
   v=row[f'pct_{mc}'];xx=110+j*50
   bar(xx-22,yy,44,11,'#F4F1F7')
   bar(xx-22,yy,v*44/42,11,'#C6A2D3')
   t(xx,yy,f'{v:.2f}',8.55,lab=='All')
 line(4,626,232,626,'#DACBE1',.65)
 line(4,640,232,640,'#DACBE1',.65)
 t(322,521,'Min. counts',8.4,True,'right');t(322,534,'Cells',8.4,True,'right')
 for j,key in enumerate(['50','100','130']):
  xx=351+j*51;t(xx,521,key,8.6,True);t(xx,534,f"{qc['cells'][key]:,}",8.5)
 cmap=LinearSegmentedColormap.from_list('delta',['#5BC0B3','#FAF8FA','#B87FC2'])
 order=sorted([k for k in qc['pct']['100'] if any(q[k]>0 for q in qc['pct'].values())],key=lambda k:-qc['pct']['100'][k])
 for i,lab in enumerate(order):
  yy=546+10*i
  t(322,yy,{'SmoothMuscle_Pericyte':'SMC/pericyte','T_NK':'T/NK'}.get(lab,lab),8.1,lab=='Unresolved',ha='right')
  for j,key in enumerate(['50','100','130']):
   z=qc['pct'][key][lab];xx=351+j*51
   bar(xx-25,yy,50,9.6,cmap(.5+(z-qc['pct']['100'][lab])/7))
   t(xx,yy,f'{z:.2f}',8.05,lab=='Unresolved')
 m=ax(350,656,76,6);m.imshow([np.linspace(0,1,100)],aspect='auto',cmap=cmap);m.axis('off')
 t(344,659,'−3.5',8.2,ha='right');t(433,659,'+3.5 pp',8.2,ha='left')
 save(4)
if __name__=='__main__':four()




