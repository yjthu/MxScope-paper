from pathlib import Path
from decimal import Decimal,ROUND_HALF_UP
def round_half(x):return Decimal(str(x)).quantize(Decimal('0.001'),rounding=ROUND_HALF_UP)
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Circle,Polygon,Rectangle
from matplotlib.colors import LinearSegmentedColormap
import numpy as np,pandas as pd
import json
b=Path(__file__).resolve().parent
def read(p):return pd.read_csv(b/'data'/p)
c=read('fig3_wtx_spatial_markers.csv').query('fov==132')
q=read('fig3_wtx_rna_protein_pairs.csv').sort_values('rho',ascending=False)
d=read('Table2_datasets.csv').iloc[1]
l=read('Ledger.csv').set_index('key')
assert len(q)==22 and (q.rho<.15).sum()==13 and not c.cell_ID.duplicated().any()
assert d.verdict=='WITH_CAVEATS' and d.named_warn=='AREA_CONSISTENCY' and d.input_cells==152451
assert len(read('table_s1_gates.csv'))==14
assert float(l.loc['stab.wtx.band_max','value'])==0.56
area=float(l.loc['wtx.area_share','value'])
P,T,O,K='#660874','#007D79','#D57520','#141019'
mpl.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'MxScope'})
f=plt.figure(figsize=(50/25.4,60/25.4))
a=f.add_axes([0,0,1,1],xlim=(0,500),ylim=(600,0));a.axis('off')
u=50/25.4*72/500
def txt(x,y,s,z=20,bold=False,h='left',col=K):
 a.text(x,y,s,size=z*u,weight='bold' if bold else 'normal',ha=h,va='center',color=col,zorder=8)
def box(x,y,w,h,r,fc,ec='none',lw=1):
 a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={r}',fc=fc,ec=ec,lw=lw*u))
def ln(p,col=P,w=2,ls='-'):
 return a.plot(*zip(*p),c=col,lw=w*u,ls=ls,solid_capstyle='round',zorder=3)[0]
def dot(x,y,r,col):
 a.add_patch(Circle((x,y),r,fc=col,ec='none',zorder=4))
def tri(pts,col):a.add_patch(Polygon(pts,fc=col,ec='none',zorder=5))
K='#100E13'
# Source coordinates preserved, +y up. Zoom shows the same central window twice.
x0=(c.x_um.min()+c.x_um.max())/2
y0=(c.y_um.min()+c.y_um.max())/2
x,y=c.x_um-x0,y0-c.y_um
z=(x.abs()<=115)&(y.abs()<=115)
print(len(c),z.sum())
txt(12,28,'MxScope',38,True)
txt(193,17,'Automated, AI-assisted platform for',18.6,False,'left')
txt(193,43,'CosMx spatial transcriptomics',19.3,True,'left')
ln([(15,63),(485,63)],P,3)
txt(139,85,'Breast WTx   /   FOV 132',17,False,'center')
pal=np.select([c.celltype.eq('Epithelial'),c.celltype.isin(['Myeloid','Plasma','T_NK'])],[P,'#DB8B38'],'#A3ADBD')
a.scatter(140+x*.48,227+y*.48,c=pal,s=(4.9*u)**2,lw=0)
for w,color in [(6,'white'),(2,K)]:
 a.add_patch(Rectangle((84.8,171.8),110.4,110.4,ec=color,fc='none',lw=w*u,zorder=5))
for off in [-1,1]:
 ln([(195.2,227+off*55.2),(273,227+off*55.2),(292,227+off*74)],'white',5)
 ln([(195.2,227+off*55.2),(273,227+off*55.2),(292,227+off*74)],K,1.55)
for j,(k,col,first,last) in enumerate([('rna_panck',P,'Keratin','RNA'),('prot_panck',T,'PanCK','protein')]):
 cy=153+j*148
 cm=LinearSegmentedColormap.from_list(k,['#E4E6EA',col])
 a.scatter(355+x[z]*.53,cy+y[z]*.53,c=c[k][z],s=(5.8*u)**2,cmap=cm,lw=0,vmin=0,vmax=c[k].quantile(.98))
 txt(455,cy-16,first,18.5,True,'center');txt(455,cy+6,last,18.5,True,'center')
 a.imshow(np.linspace(0,1,80)[None,:],extent=(428,482,cy+30,cy+22),cmap=cm,aspect='auto')
for xx,col,lab in [(23,P,'Epithelial'),(142,'#DB8B38','Immune'),(250,'#A3ADBD','Other')]:
 dot(xx,377,6.5,col);txt(xx+12,377,lab,19)
ln([(328,377),(352,377)],K,3)
txt(363,377,'50 μm (left)',18)
ln([(14,398),(486,398)],'#DACDE0',1.5)
txt(250,419,f'{d.input_cells:,} paired cells   /   {len(q)} marker pairs',21,True,'center')
dot(31,460,13,T)
ln([(24,460),(29,465),(38,454)],'white',3).set_zorder(7)
txt(54,460,'Stability passed',20,True)
tri([(31,481),(16,508),(46,508)],O);txt(31,499,'!',18,True,'center','white')
txt(54,497,'Area warning',20,True)
txt(54,522,f'{area:.1f}% of fields',19)
ln([(213,488),(246,488)],P,3)
tri([(241,480),(254,488),(241,496)],P)
box(264,439,224,102,10,'#F3EDF6')
a.add_patch(Polygon([(277,456),(312,456),(328,472),(328,523),(277,523)],fc='white',ec=P,lw=2*u))
tri([(311,455),(311,473),(329,473)],P)
for y,x in [(469,302),(477,316)]:ln([(286,y),(x,y)],P,2)
dot(293,493,9,T)
ln([(288,493),(292,497),(298,489)],'white',2).set_zorder(7)
ln([(307,493),(318,493)],'#9A8AA2',2)
ln([(286,511),(307,511)],P,2)
tri([(324,495),(309,522),(339,522)],O);txt(324,513,'!',17,True,'center','white')
txt(410,462,'Auto-generated',19,True,'center')
txt(410,487,'report',24,True,'center')
txt(410,518,'With caveats',19,False,'center')
ln([(15,553),(485,553)],'#DDD5E4',1.7)
box(20,565,44,27,8,P);ln([(42,565),(42,560)],P,2);dot(42,560,3,P)
for xx in [34,50]:dot(xx,578,3,'white')
txt(74,578,'AI proposal',21,True)
ln([(200,578),(242,578)],P,2.5);tri([(237,572),(248,578),(237,584)],P)
txt(263,578,'User confirmation',21,True)
for ext in ['pdf','svg','png','tif']:
 f.savefig(b/('Graphical_TOC.'+ext),dpi=300 if ext=='png' else 600,facecolor='white',**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tif' else {}))


