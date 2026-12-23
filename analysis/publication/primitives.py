from pathlib import Path
import json,sys,hashlib
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.backends.backend_pdf import PdfPages
import pandas as pd,numpy as np,h5py
base=Path(__file__).resolve().parent
root=base.parents[1]; plat=root/'platform';bench=root/'benchmark_data'
ln=plat/'runs/lymph_node_6k_full';mod=plat/'runs/audit_rna/modules';prot=plat/'runs_protein/protein_demo';joint=plat/'runs_joint/2a71cf941c52'
out=base/'figures';out.mkdir(exist_ok=True)
P,T,O,G,R='#660874','#007D79','#CD8324','#A5B2BF','#BC4153'
pal=[P,T,O,'#5083BD',R,'#79A348','#B986B6','#55B7B6','#65718A','#E3B253']
div=LinearSegmentedColormap.from_list('pt',[T,'#FAFAFB',P])
seq=LinearSegmentedColormap.from_list('pu',['#F6F2FA','#D9BCDE',P])
mpl.rcParams.update({'font.family':'Arial','font.size':8.7,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'legend.fontsize':8,'xtick.labelsize':8,'ytick.labelsize':8,'xtick.major.size':2,'ytick.major.size':2,'axes.labelpad':3})
log=[];current=(0,"")
def get(folder,pat):
 paths=list(folder.glob(pat));assert len(paths)==1,paths
 p=paths[0];log.append((*current,str(p.relative_to(root))));return p
def csv(folder,pat):return pd.read_csv(get(folder,pat))
def rna(n):return csv(mod,'*/*/'+n+'.csv')
def ab(n,job='*'):return csv(prot,job+'/*/'+n+'.csv')
def js(p):return json.loads(p.read_text('utf8'))
def short(k):return str(k).replace('SmoothMuscle_Pericyte','SMC/pericyte').replace('T_NK','T/NK').replace('Oligodendrocyte','Oligodendro.').replace('Proliferating','Prolif.')
def bars(m,l,v,x,colors=P):
 m.barh(range(len(l)),v,color=colors,height=.65)
 m.set_yticks(range(len(l)),[short(k) for k in l]);m.invert_yaxis();m.set_xlabel(x);m.tick_params(axis='y',length=0);m.spines['left'].set_visible(False)
def points(m,x,y,c=P,s=9):m.scatter(x,y,c=c,s=s,lw=0,alpha=.8,rasterized=len(x)>600)
def emb(m,x,y,c,s):
 points(m,x,y,c,s);m.set_aspect('equal',adjustable='datalim');m.axis('off')

