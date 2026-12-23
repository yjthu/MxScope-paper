from pathlib import Path
import sys,runpy,hashlib,csv,os
base=Path(__file__).resolve().parent
os.chdir(base)
root=base.parents[1]
paths=set()
def record(event,args):
 if event!='open' or not isinstance(args[0],str) or args[1] and 'w' in args[1]:return
 p=Path(args[0]).absolute()
 if (p.suffix.lower() in {'.csv','.json','.h5ad','.png','.tsv','.npz','.h5','.parquet'} or (p.suffix.lower()=='.gz' and Path(p.stem).suffix.lower() in {'.csv','.json','.tsv'})) and p.is_relative_to(root) and not p.is_relative_to(base/'figures') and not p.is_relative_to(base/'figure4'/'figures') and '.venv' not in p.parts:paths.add((script,p))
sys.addaudithook(record)
for script in ['fig1','draw','render']:
 runpy.run_path(script+'.py',run_name='__main__')
# Graphical Abstract (TOC) generator: outputs stay in TOC/
script='toc'
runpy.run_path('TOC/render.py',run_name='__main__')
for row in list(csv.DictReader(open('Panel_sources.csv',encoding='utf-8-sig'))):
 for rel in row['relative_to_project'].split(' + '):paths.add(('render',root/rel))
for run in ['cortex6k_full_r20','cortex6k_full']:paths.add(('draw',root/'benchmark_data/runs'/run/'annot/adata_annotated.h5ad'))
with open('Inputs.csv','w',newline='',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow(['script','project_relative_path','bytes','sha256'])
 for s,p in sorted(paths):
  if p.is_file():
   with p.open('rb') as h:w.writerow([s,p.relative_to(root),p.stat().st_size,hashlib.file_digest(h,'sha256').hexdigest()])
