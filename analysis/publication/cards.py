from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from primitives import *
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
out=base/'figures';out.mkdir(exist_ok=True)
mpl.rcParams.update({'font.size':8,'axes.labelsize':8,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'legend.fontsize':7.4,'axes.labelpad':1.5,'xtick.major.pad':1.6,'ytick.major.pad':1.6})
W=542
sources=[]
def txt(x,y,s,size=9,b=False,ha='left'):
 f.text(x/W,1-y/H,s,fontsize=size,weight='bold' if b else 'normal',ha=ha,va='center',color='black')
def box(x,y,w,h,c,ec='none'):
 f.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,transform=f.transFigure,fc=c,ec=ec,lw=.55,zorder=-3))
def page(n,layout,height,tag):
 global f,H,slots,panels,num
 H=height;num=n;slots=[];panels=[]
 f=plt.figure(figsize=(W/72,H/72))
 gap=8;rh=(H-30-(len(layout)-1)*gap)/len(layout)

 for r,k in enumerate(layout):
  cw=(W-12-(k-1)*gap)/k
  for j in range(k):slots.append((6+j*(cw+gap),22+r*(rh+gap),cw,rh))
def card(i,name,stat,image=False):
 import primitives
 primitives.current=(num,chr(97+i))
 x,y,w,h=slots[i];box(x,y,w,h,'white','#E6DFE9');box(x+.4,y+.4,w-.8,20,'#F7F4F9');box(x+.4,y+.4,2.5,20,P)
 txt(x+8,y+10,chr(65+i),10.5,True);txt(x+22,y+10,name,9.4,True)
 txt(x+w/2,y+h-10,stat,8.1,False,'center')
 rect=(x+6,y+26,w-12,h-46)
 xx,yy,ww,hh=rect
 m=f.add_axes([xx/W,1-(yy+hh)/H,ww/W,hh/H])
 panels.append((m,rect,image,i));return m
def src(i,folder,pat,window):
 p=get(folder,pat);sources.append([num,chr(97+i),'Platform figure · viewport',str(p.relative_to(root)),str(window)])
 im=plt.imread(p);hh,ww=im.shape[:2];u,v,X,Y=window
 m=panels[-1][0];m.imshow(im,interpolation='antialiased');m.set_xlim(u*ww,X*ww);m.set_ylim(Y*hh,v*hh);m.axis('off')
def heat(m,d,lim,labels=False,ang=45):
 lo,hi=lim;z=d.values.astype(float)
 im=m.imshow(z,cmap=div if lo<0 else seq,vmin=lo,vmax=hi,aspect='auto')
 m.set_xticks(range(len(d.columns)),[short(k) for k in d.columns],rotation=ang,ha='right' if ang else 'center',rotation_mode='anchor')
 m.set_yticks(range(len(d)),[short(k) for k in d.index]);m.tick_params(length=0,pad=3);m.spines[:].set_visible(False)
 if labels:
  for (i,j),v in np.ndenumerate(z):
   if np.isfinite(v):m.text(j,i,f'{v:.0f}',ha='center',va='center',fontsize=7.2,color='white' if v>.65*hi else 'black')
 else:
  cb=m.inset_axes([1.04,0,.044,1]);f.colorbar(im,cax=cb);cb.tick_params(labelsize=7,length=2)
def finish():
 for k in range(3):
  f.canvas.draw();renderer=f.canvas.get_renderer()
  for m,(xx,yy,ww,hh),image,i in panels:
   if image:continue
   bb=m.get_tightbbox(renderer).transformed(f.transFigure.inverted());p=m.get_position()
   l=max(0,(p.x0-bb.x0)*W);b=max(0,(p.y0-bb.y0)*H);r=max(0,(bb.x1-p.x1)*W);t=max(0,(bb.y1-p.y1)*H)
   m.set_position([(xx+l)/W,1-(yy+hh-b)/H,(ww-l-r)/W,(hh-b-t)/H])
 for ext in ['pdf','svg','png']:f.savefig(out/f'FigureS{num}.{ext}',bbox_inches=mpl.transforms.Bbox.from_bounds(0,0,W/72,(H-16)/72),dpi=400 if ext!='png' else 600)
 plt.close(f)
def s1():
 page(1,[2,2,2,2],730,'Human lymph node    /    6K RNA')
 m=card(0,'Field-level QC','184,994 input cells across 40 fields')
 d=csv(ln,'qc/fov_qc.csv');points(m,d.med_counts,d.n_cells,np.where(d.low_frac>.01,O,P),25);m.set(xlabel='Median counts per cell',ylabel='Cells per field')
 m=card(1,'Leiden clustering','184,850 retained cells  ·  23 clusters',True);src(1,ln,'p1/umap_overview.png',(0,.06,.404,1))
 m=card(2,'Marker scores','Cluster 8  ·  top two scores differ by 0.092')
 z=csv(ln,'annot/cluster_scores.csv').set_index('leiden');cols=['B','T_NK','Myeloid','Plasma','Fibroblast','Endothelial','SmoothMuscle_Pericyte']
 heat(m,z.loc[[0,1,3,5,8,10,13,17,20],cols].T,(-4,4),ang=0);m.set_xlabel('Cluster')
 m=card(3,'Reference transfer','7 of 23 clusters meet the reliability criterion')
 d=csv(ln,'transfer/labeltransfer_by_cluster.csv');points(m,d.leiden,d.share,np.where(d.reliable,T,G),29);m.set(xlabel='Cluster',ylabel='Transfer share',ylim=(0,.85))
 m=card(4,'Label adjudication','11,438 cells remain unresolved')
 z=csv(ln,'adjudicate/adjudication.csv')
 for k,g in z.groupby('tier'):m.scatter(g.marker_margin,g.transfer_share,c=P if k=='high' else O,s=16+g.n/260,label=k,edgecolors='white',lw=.5)
 m.set(xlabel='Marker margin',ylabel='Transfer share',ylim=(0,.8));m.legend(ncol=2,loc='lower right',handlelength=1)
 m=card(5,'Final composition','B cells account for 56.1% of retained cells')
 z=csv(ln,'adjudicate/final_composition.csv')
 bars(m,z.final,z.pct,'Cells (%)',[P if k!='Unresolved' else G for k in z.final])
 m=card(6,'Tissue distribution','Final cell labels in global coordinates',True);src(6,ln,'spatial/spatial_map.png',(.133,.069,.747,.90))
 m.set_position([.055, .038, .22, .168])
 for j,(n,c) in enumerate(zip(['B cells','T/NK','Myeloid','Fibroblast','Plasma','Endothelial','Unresolved'],['#B52A25','#B96D02','#CF6D22','#1A5AA8','#858585','#056045','#9D90A9'])):
  box(168,612+13*j,7,7,c);txt(180,615+13*j,n,8.3)
 m=card(7,'Spatial neighbourhoods','Edge enrichment  ·  log2(observed / expected)')
 z=csv(ln,'spatial/spatial_enrichment.csv').pivot(index='lineage_a',columns='lineage_b',values='log2_ratio');z=z.combine_first(z.T)
 z=z.rename(index={'SmoothMuscle_Pericyte':'SMC'},columns={'SmoothMuscle_Pericyte':'SMC'})
 heat(m,z,(-2.5,2.5))
 finish()
def s2():
 page(2,[3,3,3,3,2],762,'RNA extensions    /    14 modules')
 m=card(0,'Field stitching','80 fields  ·  two tissue blocks')
 d=rna('fov_positions_nn');points(m,d.x_mm,d.y_mm,P,9);m.set(xlabel='X (mm)',ylabel='Y (mm)')
 m=card(1,'Depth screening','FOV 14  ·  21.95% low-depth cells')
 d=rna('fov_depth');points(m,d.counts_med,d.low_frac,np.where(d.fov==14,O,T),10);m.set(xlabel='Median counts',ylabel='Low depth (%)')
 m=card(2,'Field inspection','FOV 14  ·  3,636 cells',True);src(2,mod,'fov_detail/*/fov_zoom_14.png',(.177,.11,.893,.88))
 m=card(3,'Segmentation','Original mask  ·  FOV 1',True);src(3,mod,'seg_view/*/seg_zoom.png',(.012,.119,.64,.957))
 m=card(4,'Re-segmentation','Watershed  ·  318 cells',True);src(4,mod,'segment_mosaiik/*/seg_overlay.png',(.014,.14,.441,.964))
 m=card(5,'Spatial QC','Marker co-expression')
 d=rna('qm_mecr_pairs').head(5);bars(m,[a[:3]+' / '+b[:3] for a,b in zip(d.a,d.b)],d.pct_both,'Cells (%)',T)
 m=card(6,'Label calibration','4 clusters resolved at margin 0.25')
 d=rna('calib_margin');m.step(d.min_margin,d.pct_cells_resolved,where='post',c=P);m.set(xlabel='Minimum margin',ylabel='Resolved (%)',ylim=(-3,105))
 m=card(7,'Gene expression','Cells expressing each gene (%)')
 z=rna('gene_by_lineage').pivot(index='lineage',columns='gene',values='pct_expressed')
 heat(m,z.rename(index={'Epithelial':'Epi','Myeloid':'Mye','Fibroblast':'Fib'}),(0,100),True,55)
 m=card(8,'Spatial genes','CRYAB  ·  Moran’s I = 0.235',True);src(8,mod,'spatial_gene/*/svg_maps.png',(.007,.10,.302,.48))
 m=card(9,'Spatial niches','8,334 cells  ·  five niches')
 d=rna('niche_composition').set_index('niche')[['Epithelial','Fibroblast','Myeloid']];d.columns=['Epi','Fib','Mye'];heat(m,d,(0,100),True,0);m.set_ylabel('Niche')
 m=card(10,'Ligand–receptor','34 pairs with q < 0.05')
 d=rna('lr_pairs');z=d.groupby(['sender','receiver']).size().unstack().fillna(0)
 z.columns=[v[:3] for v in z.columns];z.index=[v[:3] for v in z.index];heat(m,z,(0,z.values.max()),True,0);m.set(xlabel='Receiver',ylabel='Sender')
 m=card(11,'Within-run DE','28 upregulated  ·  3 downregulated')
 d=rna('de_groups');m.barh(['Mye','Epi','T/NK','Prolif.'],d.n_sig_up,color=P);m.barh(range(4),-d.n_sig_down,color=T);m.axvline(0,c='black',lw=.6);m.set_xticks([-2,0,5,10]);m.set_xlabel('Down     Genes     Up')
 m=card(12,'D4 pseudobulk DE','Endothelial cells  ·  5 KO and 4 HET mice')
 d=csv(bench,'runs/d4_mc3_P1/modules/de_between/*/de_between.csv').query('condition=="KO" and group=="Endothelial"')
 points(m,d.logFC,-np.log10(d.pval),T,8);m.set(xlabel='Log fold change (KO vs HET)',ylabel='−log10(P)')
 m=card(13,'Gene-set enrichment','2 of 93 sets met coverage criteria')
 d=rna('ora_results').query('status=="tested"');genes=sorted(set(', '.join(d.hits).split(', ')))
 z=pd.DataFrame({q.set:[int(k in q.hits.split(', ')) for k in genes] for q in d.itertuples()},index=genes).T
 heat(m,z,(0,1),True,40)
 finish()


def s3():
 page(3,[3]*4,715,'SAHA Section 4    /    Protein analysis')
 m=card(0,'Protein QC','66,785 cells across 190 fields');z=ab('protein_fov');points(m,z.n_cells,z.median_total,P,9);m.set(xlabel='Cells per field',ylabel='Median intensity')
 m=card(1,'Antibody detection','32 strong  ·  8 marginal  ·  22 undetected');z=ab('protein_markers')
 points(m,z.snr,z.frac_detected*100,z.tier.map({'strong':P,'marginal':O,'undetected':G}),18);m.set(xscale='log',xlabel='Signal-to-noise ratio',ylabel='Detected (%)')
 m=card(2,'Segmentation QC','190 field medians');z=ab('seg_fov');points(m,z.area_median,z.mem_dna_median,T,10);m.set(xlabel='Area (pixels)',ylabel='Membrane / DNA')
 m=card(3,'Antibody stability','EpCAM peak at FOV 36');z=ab('ab_fov_z');points(m,z.iloc[:,0],z.EpCAM,np.where(z.iloc[:,0]==36,O,P),13);m.set(xlabel='Field of view',ylabel='EpCAM z score')
 m=card(4,'Protein clustering','30,008 cells  ·  22 clusters',True);z=ab('protein_cells','2cb978c65095');names=z.label.value_counts();lut=dict(zip(names.index,[G]+pal));emb(m,z.umap1,z.umap2,z.label.map(lut),1.1)
 m=card(5,'Protein labels','9,429 unresolved cells')
 bars(m,[short(k) for k in names.index],names.values,'Cells',list(lut.values()))
 m=card(6,'Field typing','90 fields grouped by type')
 z=ab('fov_types').sort_values(['type','Immune'])[['Immune','Stromal','Epithelial','Endothelial','Other']].T
 im=m.imshow(z,cmap=seq,aspect='auto',vmin=0,vmax=1,interpolation='nearest');m.set_yticks(range(5),z.index);m.set_xticks([]);m.set_xlabel('Compartment fraction');f.colorbar(im,cax=m.inset_axes([1.04,0,.04,1]))
 m=card(7,'Spatial niches','FOV 148  ·  1,458 cells',True);d=ab('niche_cells').query('fov==148');emb(m,d.x_local,d.y_local,[pal[k] for k in d.niche],4)
 m=card(8,'Co-occurrence','388 antibody pairs');z=ab('cooc_pairs');points(m,z.n_co_pos_exact,z.lift,T,6);m.set(xscale='log',yscale='log',xlabel='Double-positive cells',ylabel='Lift');m.axhline(1,c=G,ls='--',lw=.7)
 m=card(9,'Resolution comparison','Circle 1.0  ·  diamond 1.5');z=ab('compare_counts');y=np.arange(len(z));m.hlines(y,z.iloc[:,1],z.iloc[:,2],color=G,lw=1.5)
 for j,c,mk in [(1,P,'o'),(2,T,'D')]:m.scatter(z.iloc[:,j],y,s=14,c=c,marker=mk)
 m.set_yticks(y,z.label.map(short));m.invert_yaxis();m.set_xlabel('Cells')
 m=card(10,'Lineage enrichment','Selected antibodies  ·  log2 enrichment')
 z=ab('lineage_ab_matrix').set_index('lineage');keys=list(dict.fromkeys(z.idxmax(axis=1).tolist()+z.max().nlargest(8).index.tolist()))[:6];heat(m,z[keys],(-4,4),ang=60)
 m=card(11,'State scoring','Five signatures by protein label')
 z=ab('state_by_lineage').set_index('label');z.columns=['M2','M1','Exh. T','Prolif.','Cyt. T'];heat(m,z,(-2.2,2.2),ang=60)
 finish()
def s4():
 page(4,[2,2,1],628,'Breast WTx    /    Paired RNA and protein')
 j=js(joint/'joint_summary.json')
 m=card(0,'Same-cell pairing','11,153 matched cells across 10 fields')
 for i,n in enumerate([j['n_cells_protein'],j['n_cells_rna']]):
  m.barh(i,n,color=G,height=.54);m.barh(i,j['n_matched'],color=P,height=.54);m.text(5500,i,f"{j['n_matched']:,} / {n:,}",color='white',ha='center',va='center',weight='bold')
 m.set(yticks=[0,1],yticklabels=['Protein','RNA'],xlabel='Cells',xticks=[0,4000,8000,12000])
 m=card(1,'Detection by modality','SMA / TAGLN  ·  88.0 percentage points apart')
 d=csv(joint,'detection.csv');d=d.loc[d.delta_pp.abs().nlargest(7).index];y=np.arange(len(d));m.hlines(y,d.rna_detect_pct,d.protein_pos_pct,color=G,lw=1.5)
 for k,c,n in [('rna_detect_pct',P,'RNA'),('protein_pos_pct',T,'Protein')]:m.scatter(d[k],y,s=21,color=c,label=n)
 m.set_yticks(y,d.antibody+' / '+d.gene);m.set_xlabel('Positive cells (%)');m.legend(loc='lower right',ncol=2,handlelength=.8,columnspacing=.5);m.set_ylim(8.1,-.6)
 m=card(2,'RNA–protein correlations','23 pairs  ·  median single-cell ρ = 0.147');d=csv(joint,'pairs.csv')
 for k,c in zip(['strong','moderate','weak','none'],[P,T,O,G]):
  g=d.query('verdict==@k');m.scatter(g.r_cell,g.r_pseudobulk,s=24,c=c,label=f'{k} ({len(g)})')
 m.legend(loc='lower right');m.set(xlabel='Single-cell Spearman ρ',ylabel='Pseudobulk Spearman ρ')
 m=card(3,'Label composition','Epithelial  ·  RNA 21.65% vs protein 7.00%')
 z=csv(joint,'composition.csv');z=z.assign(mx=z[['pct_protein','pct_rna']].max(axis=1)).nlargest(9,'mx');y=np.arange(len(z))
 for dy,c,n,k in [(-.18,P,'RNA','pct_rna'),(.18,T,'Protein','pct_protein')]:m.barh(y+dy,z[k],height=.34,color=c,label=n)
 m.set_yticks(y,z.label.map(short));m.invert_yaxis();m.legend(loc='lower right');m.set_xlabel('Cells (%)')
 m=card(4,'Matched cells by RNA and protein label','Adjusted Rand index 0.072    ·    Normalized mutual information 0.117')
 z=csv(joint,'confusion.csv').set_index('rna');assert z.values.sum()==j['n_matched'];heat(m,z,(0,z.values.max()),True,0);m.set_ylabel('RNA label')
 finish()
def s5():
 page(5,[2,1,2],618,'Controlled perturbations    /    Cortex and kidney')
 frames=[]
 for i,k in enumerate(['cortex6k_p10_r15i','cortex6k_p10_r08b']):
  m=card(i,['Cortex baseline','F1 · Reduced resolution'][i],['Resolution 1.5  ·  15 clusters','Resolution 0.8  ·  7 clusters'][i],True)
  with h5py.File(get(bench,'runs/'+k+'/annot/adata_annotated.h5ad')) as h:
   u=h['obsm/X_umap'][:];c=h['obs/leiden/codes'][:];lab=h['obs/leiden/categories'][:].astype(int)[c];assert len(set(c))==[15,7][i]
   frames.append(pd.DataFrame(dict(fov=h['obs/fov'][:],cell=h['obs/cell_ID'][:],label=lab)))
   emb(m,*u.T,plt.cm.tab20(lab),2.5)
 d=frames[0].merge(frames[1],on=['fov','cell'],validate='1:1');assert len(d)==5757
 z=pd.crosstab(d.label_y,d.label_x)
 m=card(2,'Cluster membership across resolutions','5,757 cells matched by field and cell ID  ·  each entry is a cell count')
 heat(m,z,(0,z.values.max()),True,0);m.set(xlabel='Baseline cluster (1.5)',ylabel='F1 cluster (0.8)')
 d=pd.DataFrame(js(bench/'phase0/f5_negative_control_injection.json')['results'])
 m=card(3,'F5 · Negative-control challenge','Clean baseline, five regional and five global tests')
 x=np.arange(11);m.scatter(x,d.ratio_max,color=[G]+[P]*5+[T]*5,s=24,label='Peak ratio');m.plot(x,d.threshold,'k_',ms=9,label='Threshold')
 m.set_xticks(x,['C']+[k+str(i) for k in ['R','G'] for i in range(1,6)]);m.set(ylabel='Control / gene counts',xlabel='Kidney test');m.legend()
 m=card(4,'Regional injections','Three of ten fields flagged in each regional test')
 z=pd.DataFrame(0,index=[f'R{i}' for i in range(1,6)],columns=range(1,11))
 for i,r in d.iloc[1:6].iterrows():z.loc[f'R{i}',r.injected_fovs]=r.factor
 heat(m,z,(0,80),False,0);m.set_xlabel('Field ID  ·  injection multiplier')
 finish()


def s6():
 from scipy.stats import binomtest
 from collections import Counter
 records=[];tests=[];runs=[];audit=[]
 for code,folder,prefix,taskfile in [('ZH','agent','holdout','tasks_holdout'),('EN-T','agent_en','holdout_en','tasks_holdout_en'),('EN-I','agent_independent_en','independent_en','tasks_independent_en')]:
  b=bench/folder;meta=js(b/(prefix+'_summary.json'))['meta'];fn=b/(taskfile+'.json')
  digest=hashlib.sha256(fn.read_bytes()).hexdigest();assert digest.startswith(meta['tasks_sha256']) and (code!='ZH' or digest in (bench/'agent_en/PREREG_EN.md').read_text('utf8'));audit.append((code,digest))
  v=js(b/(prefix+'_results.json'));df=pd.DataFrame(v)
  a=df[df.arm=='llm'].set_index('task_id').sort_index();r=df[df.arm=='rules'].set_index('task_id').sort_index()
  assert len(a)==len(r)==20 and a.index.equals(r.index)
  runs.append((a,r));delta=a.passed.astype(int)-r.passed.astype(int)
  tests.append([code,int(a.passed.sum()),int(r.passed.sum()),int((delta>0).sum()),int((delta<0).sum()),binomtest(int((delta>0).sum()),int((delta!=0).sum())).pvalue])
  print(code,len(sum(a.tools_used,[])),len(sum(a.patches,[])),a.elapsed_sec.median(),a[~a.passed].index.tolist(),tests[-1])
  for rec in v:records.append([code,rec['task_id'],rec['category'],rec['arm'],int(rec['passed']),len(rec['tools_used']),' > '.join(rec['tools_used']),len(rec['patches']),rec['elapsed_sec'],str(rec['reasons']) if not rec['passed'] else ''])
 pd.DataFrame(records,columns=['set','task','category','arm','passed','n_calls','call_sequence','proposals','seconds','scoring_misses']).to_csv(base/'Holdout_traces.csv',index=False,encoding='utf-8-sig')
 pd.DataFrame(tests,columns=['set','agent','rules','agent_only','rules_only','exact_p']).to_csv(base/'Tests.csv',index=False)
 pd.DataFrame(audit,columns=['set','verified_sha256']).to_csv(base/'Hashes.csv',index=False)
 page(6,[1],668,'Conversational agent    /    Frozen evaluations')
 def block(x,y,w,h,k,title):
  box(x,y,w,h,'white','#E6DFE9');box(x+.4,y+.4,w-.8,20,'#F7F4F9');box(x+.4,y+.4,2.5,20,P);txt(x+8,y+10,k.upper(),10.5,True);txt(x+22,y+10,title,9.4,True)
 block(6,22,530,110,'a','Task outcomes')
 for x,n in zip([15,191,253,320,396,489],['Evaluation','Agent','Rules','Calls','Proposals','Median time']):txt(x,55,n,8.4,True,'left' if x==15 else 'center')
 for i,(a,r) in enumerate(runs):
  y=73+i*21;txt(15,y,['Chinese original','English translation','Independent English'][i],9,i==2)
  for j,(x,v) in enumerate(zip([191,253,320,396,489],[f'{a.passed.sum()}/20',f'{r.passed.sum()}/20',len(sum(a.tools_used,[])),len(sum(a.patches,[])),f'{a.elapsed_sec.median():.2f} s'])):
   if j<2:box(x-27,y-8,54*(a if not j else r).passed.mean(),16,'#E4D3ED' if not j else '#D3DCE3')
   txt(x,y,v,9,j<2,'center')
 block(6,140,345,375,'b','Paired prompts    /    H01–H20')
 block(359,140,177,375,'c','New prompts    /    IE01–IE20')
 keys=['Status','Tables','Protein','Joint','Propose']
 shades=['#5577A8',P,T,O,'#B43B60']
 def kind(k):
  if k=='propose_change':return 4
  if 'protein' in k:return 2
  if 'joint' in k:return 3
  if 'table' in k:return 1
  return 0
 for i,(a,r) in enumerate(runs):
  left=[12,192,365][i];txt(left+78,173,['Chinese','English translation','Independent English'][i],8.9,True,'center')
  for x,n in [(13,'ID'),(39,'R'),(55,'A'),(109,'Calls in order')]:txt(left+x,190,n,8,True,'center')
  for j,(id,row) in enumerate(a.iterrows()):
   y=206+j*15.5
   if j in [4,8,12,15,18]:box(left,y-7.9,150,.55,'#E6DFE9')
   txt(left+13,y,id,8,False,'center')
   for x,ok in [(39,r.loc[id,'passed']),(55,row.passed)]:
    txt(left+x,y,'+' if ok else '−',11,True,'center')
    if not ok and x==55:box(left+x-6,y-6,12,12,'#FBD5D9')
   for num,tool in enumerate(row.tools_used):
    x=left+70+8.3*num;box(x,y-3.45,6.9,6.9,shades[kind(tool)])
   if not row.tools_used:txt(left+70,y,'No call',7.8)
  assert max(map(len,a.tools_used))<=10
 txt(11,528,'R  Rules     A  Agent     +  Pass     −  Fail',8.2,True)
 for x,c,label in zip([185,264,322,395,449],shades,['Run data','Tables','Protein','Joint','Proposal']):
  box(x,524,8,8,c);txt(x+11,528,label,8.2)
 block(6,543,530,116,'d','Agent responses that missed the frozen rubric')
 for j,(k,lab,v) in enumerate([('H09','English translation','Cluster IDs appeared in table rows, outside the expected text pattern.'),('H18','English translation','The change remained pending. The agent replied in Chinese.'),('IE02','Independent English','“No — this gap is not proof” did not match the accepted wording.')]):
  y=581+j*29;txt(16,y,k,9,True);txt(57,y,lab,8.5);txt(163,y,v,8.4)
 finish()
if __name__=='__main__':
 for fn in [s1,s2,s3,s4,s5,s6]:fn()



