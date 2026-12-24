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
from PIL import Image
from matplotlib.patches import PathPatch
from matplotlib.path import Path as Curve
import pymupdf as fitz
P='#660874';K='#15121A';T='#007E79';O='#C76312';G='#DBCEE1'
u=1
f=plt.figure(figsize=(800/72,320/72))
a=f.add_axes([0,0,1,1],xlim=(0,800),ylim=(320,0));a.axis('off')
def txt(x,y,s,z=13,bold=False,h='left',col=K):
 a.text(x,y,s,size=z,weight='bold' if bold else 'normal',ha=h,va='center',color=col,zorder=10)
def box(x,y,w,h,r,fc,ec='none',lw=1):
 a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={r}',fc=fc,ec=ec,lw=lw,zorder=1))
def ln(p,col=P,w=1.6,zo=4):
 a.plot(*zip(*p),c=col,lw=w,solid_capstyle='round',solid_joinstyle='round',zorder=zo)
def dot(x,y,r,col):
 a.add_patch(Circle((x,y),r,fc=col,ec='none',zorder=5))
def tri(pts,col):a.add_patch(Polygon(pts,fc=col,ec='none',zorder=5))
def arrow(x,y,w):
 ln([(x,y),(x+w-5,y)],P,2);tri([(x+w-8,y-4.5),(x+w,y),(x+w-8,y+4.5)],P)
def check(x,y):
 dot(x,y,8,T);ln([(x-4,y),(x-1,y+3),(x+4,y-3)],'white',1.8,7)
def warn(x,y):
 tri([(x,y-9),(x-9,y+7),(x+9,y+7)],O);txt(x,y+1,'!',12,True,'center','white')
def robot(x,y):
 ln([(x,y-7),(x,y-13)],P,1.7);dot(x,y-14,2.4,P)
 box(x-15,y-8,30,19,6,P);dot(x-5,y+1,2,'white');dot(x+5,y+1,2,'white')
 for j in [-1,1]:ln([(x+j*17,y-1),(x+j*17,y+4)],P,2)
def header(x,t):
 txt(x,55,t,15,True,'center')
txt(17,20,'MxScope',16,True);ln([(101,10),(101,29)],G,1.6)
txt(116,20,'An AI-assisted platform for automated analysis of CosMx spatial transcriptomics',16,True)
ln([(17,37),(783,37)],P,2)
header(120,'Spatial cell types');arrow(211,55,32)
header(388,'Paired RNA and protein');arrow(522,55,32)
header(673,'Automated report')
x=c.x_um-(c.x_um.min()+c.x_um.max())/2
y=(c.y_um.min()+c.y_um.max())/2-c.y_um
z=(x.abs()<=115)&(y.abs()<=115)
pal=np.select([c.celltype.eq('Epithelial'),c.celltype.isin(['Myeloid','Plasma','T_NK'])],[P,'#DA8931'],'#ABB3C2')
sc=148/max(x.max()*2,y.max()*2)
a.scatter(115+x*sc,145+y*sc,c=pal,s=3.25**2,lw=0,zorder=2)
r=115*sc
for w,color in [(4,'white'),(1.4,K)]:
 a.add_patch(Rectangle((115-r,145-r),2*r,2*r,ec=color,fc='none',lw=w,zorder=5))
for sign in [-1,1]:
 pts=[(115+r,145+sign*r),(207,145+sign*r),(238,145+sign*63)]
 ln(pts,'white',4);ln(pts,K,1.15)
ln([(39,231),(39+50*sc,231)],K,2.4)
txt(63,231,'50 μm',12);txt(190,231,'FOV 132',12,False,'right')
for xx,col,lab in [(16,P,'Epithelial'),(94,'#DA8931','Immune'),(167,'#ABB3C2','Other')]:
 dot(xx,254,4.3,col);txt(xx+8,254,lab,12)
for cx,k,col,lab in [(308,'rna_panck',P,'PanCK RNA score'),(465,'prot_panck',T,'PanCK protein')]:
 cm=LinearSegmentedColormap.from_list(k,['#E1E4EB',col])
 a.scatter(cx+x[z]*.55,145+y[z]*.55,c=c[k][z],s=5.85**2,cmap=cm,lw=0,vmin=0,vmax=c[k].quantile(.98))
 txt(cx,224,lab,13,True,'center')
 a.imshow(np.linspace(0,1,160)[None,:],extent=(cx-46,cx+46,239,234),cmap=cm,aspect='auto')
txt(386,255,f'Spearman ρ = {round_half(q.rho.iloc[0])} across {d.input_cells:,} cells',13,True,'center')
# Folded report, with observed WTx results
a.add_patch(Polygon([(566,75),(758,75),(781,98),(781,263),(566,263)],closed=True,fc='#FAF7FB',ec=P,lw=1.4))
tri([(758,74.4),(758,98),(781.6,98)],P)
txt(580,95,'14 quality gates',14,True)
ln([(580,109),(765,109)],G,1)
check(589,128);txt(606,128,'Stability passed',13,True)
warn(589,157);txt(606,157,'Area warning',13,True)
txt(606,177,f'{area:.1f}% of fields flagged',12)
ln([(580,195),(765,195)],G,1)
txt(580,214,'Analysis verdict',12)
txt(580,240,'Report with caveats',16,True)
box(13,274,774,38,8,'#F2EBF5')
robot(45,293);txt(75,293,'AI proposes a change',14,True)
arrow(243,293,39)
# User
dot(317,287,5,P)
a.add_patch(PathPatch(Curve([(307,302),(307,290),(327,290),(327,302),(307,302)],[1,4,4,4,2]),fc=P,ec='none'))
txt(338,293,'User confirms',14,True)
arrow(467,293,39)
theta=np.linspace(-.7,4.5,70)
ln(list(zip(544+9*np.cos(theta),293+9*np.sin(theta))),P,2.1)
tri([(549,283),(555,291),(545,289)],P)
txt(566,293,'MxScope reruns the analysis',14,True)
stem=b/'graphical_abstract'
f.savefig(stem.with_suffix('.pdf'),dpi=600,metadata={'CreationDate':None})
f.savefig(stem.with_suffix('.svg'),dpi=600,metadata={'Date':None})
doc=fitz.open(stem.with_suffix('.pdf'))
page=doc[0]
assert len(doc)==1 and page.rect.width/page.rect.height==2.5
for block in page.get_text('dict')['blocks']:
 for line in block.get('lines',[]):
  for span in line['spans']:
   assert 11.99<=span['size']<=16.01 and page.rect.contains(fitz.Rect(span['bbox'])),span
for dpi,ext in [(600,'tif'),(144,'png')]:
 pix=page.get_pixmap(dpi=dpi)
 im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
 im.save(stem.with_suffix('.'+ext),dpi=(dpi,dpi),compression='tiff_lzw')
page.get_pixmap(matrix=fitz.Matrix(1.22,1.22)).save(b/'check.png')
