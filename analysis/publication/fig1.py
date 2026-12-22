"""MxScope Fig. 1. Drawn in points. Panel B uses measured cell positions and schematic icons."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Polygon, FancyBboxPatch, Ellipse
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
cells = pd.read_csv(root / "figdata/fig3_wtx_spatial_markers.csv").query("fov == 133")
plt.rcParams.update({"font.family":"Arial","pdf.fonttype":42,"svg.fonttype":"none","svg.hashsalt":"mxscope2"})
purple,deep,ink,muted = "#660874","#431354","#221D30","#544D64"
lilac, pale, light, teal, amber = "#A58ABF","#E4D6EB","#F6F1F8","#007D79","#AB590F"
W,H = 490,406
fig=plt.figure(figsize=(170/25.4,170/25.4*H/W))
a=fig.add_axes([0,0,1,1],xlim=(0,W),ylim=(H,0))
a.axis("off")
def label(x,y,s,size=7.6,c=ink,b=False,align="center"):
    a.text(x,y,s,fontsize=size,ha=align,va="center",weight="bold" if b else "normal",color="black",linespacing=1.16,zorder=9)
def path(points,c=purple,lw=1,ls="-",z=2):
    a.plot(*zip(*points),color=c,lw=lw,ls=ls,zorder=z,solid_capstyle="round",solid_joinstyle="round")
def arrow(points,c=purple,lw=1.15,ls="-"):
    path(points,c,lw,ls)
    x,y=points[-1]
    dx,dy=np.subtract(points[-1],points[-2])
    u,v=np.array([dx,dy])/np.hypot(dx,dy)*4.4
    a.add_patch(Polygon([(x,y),(x-u-v*.52,y-v+u*.52),(x-u+v*.52,y-v-u*.52)],fc=c,lw=0,zorder=4))
def rect(x,y,w,h,fc="white",ec="none",r=0,lw=.8):
    a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f"round,pad=0,rounding_size={r}",fc=fc,ec=ec,lw=lw,zorder=1))
def dot(x,y,r,fc,ec="none",lw=.7,z=3):
    a.add_patch(Circle((x,y),r,fc=fc,ec=ec,lw=lw,zorder=z))
def head(y,k,s):
    label(5,y,k.upper(),12,purple,True,"left")

def caption(x,y,s):
    label(x,y,s,8,ink,True)
def page(x,y,w,h):
    rect(x,y,w,h,"white",purple,1)
    path([(x+4,y+5),(x+w-5,y+5)],purple,1.7)
    for i in range(3):
        path([(x+4,y+10+4*i),(x+w-5-i*2,y+10+4*i)],lilac,.9)
def cloud(x,y,mixed):
    rng=np.random.default_rng(22)
    for j,(dx,dy) in enumerate([(-12,2),(2,-5),(12,4)]):
        for i,(u,v) in enumerate(rng.normal(size=(23,2))):
            dot(x+dx+u*3.7,y+dy+v*2.65,1.02,[teal,purple][i%2] if mixed else [purple,teal,lilac][j])
def cell(x,y,r,color):
    angles=np.arange(6)*np.pi/3
    pts=[(x+r*np.cos(t),y+r*np.sin(t)) for t in angles]
    a.add_patch(Polygon(pts,fc=color,ec="white",lw=.65,zorder=2))
    dot(x,y,r*.32,deep)
head(12,"a","From CosMx exports to annotated cells")
# Sample sections and segmentation
for i in range(3):
    x,y=11+i*5,53-i*6
    rect(x,y,35,26,"white",lilac,1)
for i in range(4):
    for j in range(2):
        cell(28+i*7,48+j*8+i%2*4,4.9,[pale,lilac,"#BDDCD9"][(i+j)%3])
caption(34,94,"CosMx RNA")
label(34,106,"Counts + positions",7,muted)
arrow([(61,60),(76,60)])
for i,h in enumerate([3,7,12,22,26,23,16,9,6,3]):
    rect(81+3.7*i,74-h,2.9,h,amber if i<3 else purple)
path([(92,43),(92,76)],amber,.9,"--")
path([(79,75),(120,75)],muted,.75)
caption(100,94,"Cell QC")
label(100,106,"Depth + controls",7,muted)
for y in [36,96]:
    arrow([(124,60),(136,60),(136,y),(153,y)])
    path([(227,y),(239,y),(239,60)])
cloud(190,34,True)
cloud(190,94,False)
caption(190,51,"Sample integration")
label(190,62,"Joint clustering",7.1,muted)
caption(190,112,"Single-sample clustering")
arrow([(239,60),(259,60)])
for row,title in enumerate(["Markers","Reference atlas"]):
    y=35+row*50
    if row==0:
        for i in range(6):
            for j in range(3):
                dot(273+i*6,y-7+j*6,[1.05,1.65,2.6][(i//2-j)%3],purple if i//2==j else lilac)
    else:
        for i in range(3):
            rect(273+i*3,y-10+i*3,24,14,"white",purple,1)
        for i in range(3):
            dot(284+i*7,y+3,2.2,[purple,teal,amber][i])
    label(289,y+18,title,7.6,ink,True)
    arrow([(259,60),(259,y),(267,y)])
    path([(311,y),(323,y),(323,60)])
arrow([(323,60),(340,60)])
for i,c in enumerate([purple,teal,lilac]):
    dot(347,48+i*12,3,c)
    dot(358,48+i*12,3,[purple,teal,amber][i])
    label(371,48+i*12,["=","=","?"][i],9,deep,True)
caption(357,94,"Adjudication")
arrow([(380,60),(399,60)])
for i in range(5):
    for j in range(4):
        cell(406+i*10,40+j*11.5+i%2*5.75,6.7,[lilac,"#8F5BA0","#73BCB3"][int(i+j>2)+int(i+j>4)])
caption(428,94,"Cell labels")
label(428,106,"Including unresolved",7,muted)
path([(428,114),(428,132),(73,132)])
for x in [73,204,322]:
    arrow([(x,132),(x,151)])
dot(322,132,2,purple)
head(140,"b","Analysis modules and reporting")
for x in [145,262,382]:
    path([(x,159),(x,266)],pale,.7)
caption(73,161,"Same-cell pairing")
# True positions, fixed central 116 micrometre field.
xx=cells.x_um-(cells.x_um.min()+cells.x_um.max())/2
yy=(cells.y_um.min()+cells.y_um.max())/2-cells.y_um
mask=(xx.abs()<58)&(yy.abs()<58)
coords=np.array([xx[mask],yy[mask]]).T
palette=np.select([cells.celltype.eq('Epithelial'),cells.celltype.isin(['Myeloid','T_NK','Plasma'])],[purple,'#DB8B38'],'#A3ADBD')[mask]
a.scatter(38+xx[mask]*.49,202+yy[mask]*.49,c=palette,s=10,lw=0)
sel=np.argmin(np.linalg.norm(coords,axis=1))
cx,cy=coords[sel]*.49+[38,202]
dot(cx,cy,5,'none','white',2.9,4);dot(cx,cy,5,'none',ink,1,5)
for dy in [-1,1]:
    seg=[(cx+5,cy+dy*2),(74,202+dy*11),(85,202+dy*11)]
    path(seg,'white',2.6,z=4);path(seg,ink,.7,z=5)
dot(104,202,21,light,lilac,1)
path([(91+i,195+2*np.sin(i*.52)) for i in range(27)],purple,1.5,z=5)
for x in (95,104,113):
    path([(x,216),(x,210),(x-3,207)],teal,1.4,z=5);path([(x,210),(x+3,207)],teal,1.4,z=5)
label(73,244,"RNA + targeted protein",7.5,ink,True)
label(73,257,"Field ID + cell ID",7.3)
caption(204,161,"Spatial context")
# The same coordinates, illustrating a local network.
points=coords*.49+[204,202]
for i,xy in enumerate(points):
    for j in np.argsort(np.linalg.norm(points-xy,axis=1))[1:4]:
        if np.linalg.norm(points[j]-xy)<12:path([xy,points[j]],lilac,.65)
a.scatter(*points.T,c=palette,s=10,lw=0,zorder=3)
dot(*points[sel],15,'none',teal,1.25,5)
label(204,244,"Neighborhoods · niches",7.4,ink,True)
label(204,257,"Spatial gene expression",7.2)
caption(322,161,"Stability and audit")
for y in [182,201,220]:
    path([(277,y),(315,y)],pale,.6)
for x in [277,296,315]:
    path([(x,182),(x,220)],pale,.6)
    for y in [182,201,220]:
        dot(x,y,2.4,teal if x==296 else purple if y==201 else pale)
dot(296,201,4.6,"white",purple,1.1,5)
dot(296,201,2,purple,z=6)
arrow([(296,220),(296,174)],teal,.8)
arrow([(277,201),(322,201)],purple,.8)
for i,c in enumerate([teal,amber,teal]):
    y=183+i*17
    dot(340,y,5,"#FBEFD9" if i==1 else c)
    if i==1: label(340,y,"!",7,"white",True)
    else: path([(337.7,y),(339.5,y+2),(342.4,y-2)],"white",1,z=5)
    path([(350,y),(366,y)],muted,1)
label(322,244,"Resolution × QC threshold",7.2)
label(322,257,"14 reportability checks",7.2)
arrow([(373,202),(400,202)])
caption(434,161,"Automatic report")
rect(411,176,45,55,light)
rect(407,172,45,55,"white",purple,2,1)
path([(440,172),(440,184),(452,184)],purple,1)
for y,x in [(179,433),(185,429)]:path([(413,y),(x,y)],purple,1.5)
for i,col in enumerate([teal,amber,"#AD393F"]):
    y=195+12*i
    if i==0:
        dot(417,y,4.6,col);path([(415,y),(417,y+2),(420,y-2)],'white',1,z=5)
    elif i==1:
        a.add_patch(Polygon([(417,y-5),(412,y+4),(422,y+4)],fc=col,lw=0,zorder=4))
        path([(417,y-1.5),(417,y+.4)],'white',1,z=5);dot(417,y+2,.5,'white',z=5)
    else:rect(413,y-4,8,8,col,r=1);path([(415,y),(419,y)],'white',1.3,z=5)
    path([(426,y),(444-i*2,y)],muted,1.1)
label(434,244,"Verdict + evidence",7.5,ink,True)
label(434,257,"Bilingual HTML",7.3)
arrow([(322,267),(322,285),(226,285),(226,304)],teal,.95)
head(290,"c","Conversational analysis")
# Read-only tool route and user-approved write route
for y,query in [(321,"How stable is LN-6K?"),(378,"Set margin to 0.4 and rerun.")]:
    rect(6,y-14,121,28,light,"none",6)
    a.add_patch(Polygon([(17,y+13),(17,y+19),(26,y+13)],fc=light,ec="none"))
    label(66,y,query,7.7,deep)
    path([(128,y),(136,y),(136,350)])
path([(136,350),(141,350)])
path([(156,321),(156,335)],teal)
path([(156,361),(156,378)])
rect(143,340,26,20,light,purple,6,1.35)
path([(156,340),(156,335)],purple,1.3)
dot(156,335,2.2,teal)
for x in [151,161]:
    dot(x,348,1.95,purple)
for x in [141,171]:
    path([(x,348),(x,352)],purple,2)
path([(153,354),(156,355),(159,354)],purple,1.3)
label(156,304,"Agent",7.5,purple,True)
arrow([(156,321),(176,321)],teal)
arrow([(156,378),(176,378)])
label(226,314,"19 read-only tools",8,teal,True)
label(226,328,"Inspect checks and tables",7.1,muted)
arrow([(276,321),(302,321)],teal)
rect(307,306,153,31,"#E9F5F3","none",5)
label(383,315,"SENSITIVE  ·  band_max 22.82",7.9,teal,True)
label(383,328,"Unresolved cells increased from 6.2% to 25.1%",6.6,ink)
label(226,371,"1 proposal tool",8,purple,True)
label(226,385,"propose_change × 2",7.1,muted)
arrow([(277,378),(298,378)])
dot(313,378,9,purple)
path([(309,378),(312,381),(317,374)],"white",1.6,z=5)
label(313,398,"If confirmed",7.2,deep,True)
arrow([(328,378),(363,378)])
page(371,362,23,27)
a.add_patch(Rectangle((377,367),23,27,fc="white",ec=purple,zorder=6))
for i in range(4):
    path([(381,372+5*i),(395-i,372+5*i)],purple if not i else lilac,1,z=7)
label(434,374,"New revision",7.9,purple,True)
label(434,387,"Rerun analysis",7.1,muted)
arrow([(460,378),(480,378),(480,10),(289,10),(289,21)],purple,.95,"--")
root=root/"figures"
root.mkdir(exist_ok=True)
for ext in ("pdf","svg","png"):
    fig.savefig(root/f"Figure1.{ext}",dpi=600)



