from pathlib import Path
import pandas as pd,numpy as np,h5py,json,hashlib
base=Path(__file__).resolve().parent
root=base.parents[2]
bench=root/'benchmark_data'
out=base/'figdata'
out.mkdir(exist_ok=True)
files=[bench/'data/frontal_cortex_6k/extracted/S3_metadata_file.csv.gz',bench/'runs/cortex6k_full/annot/adata_annotated.h5ad',bench/'phase0/gapfill_20261219.json',bench/'phase0/qc_axis_raw_6k.json',bench/'runs/cortex6k_full/stability/stability_long.csv',root/'platform/runs/lymph_node_6k_full/stability/stability_long.csv']
m=pd.read_csv(files[0],usecols=['fov','cell_ID','nCount_RNA','RefinedClusts_Final'])
with h5py.File(files[1]) as h:
 o=h['obs']
 t=pd.DataFrame({k:o[k][:] for k in ['fov','cell_ID','total_counts','x_um','y_um']})
 t['label']=o['celltype/categories'].asstr()[:][o['celltype/codes'][:]]
assert len(m)==188686 and len(t)==178531
raw=pd.read_csv(files[0],usecols=lambda x:x in ['fov','cell_ID','nCount_RNA','nCount_negprobes','nCount_falsecode','nFeature_RNA','RefinedClusts_Final'] or x.startswith('qc'))
assert not raw.duplicated(['fov','cell_ID']).any()
raw.to_csv(out/'vendor_qc.csv.gz',index=False,compression={'method':'gzip','mtime':0})
df=t.merge(m,how='left',on=['fov','cell_ID'],validate='1:1')
assert (df.nCount_RNA==df.total_counts).all() and df.RefinedClusts_Final.notna().all()
df['total_counts']=df.total_counts.astype(int)
assert df.total_counts.min()==100
df.drop(columns='nCount_RNA').to_csv(out/'cortex_cells.csv.gz',index=False,compression={'method':'gzip','mtime':0})
gap=json.loads(files[2].read_text(encoding='utf8'))
(out/'stability.json').write_text(json.dumps({'stability_v2':{'datasets':{k:{'events':v['events'],'band_max':v['band_max']} for k,v in gap['stability_v2']['datasets'].items()}}}),encoding='utf8')
(out/'qc_axis_raw_6k.json').write_bytes(files[3].read_bytes())
for key,p in zip(['cortex','ln'],files[4:]):
 (out/(key+'_grid.csv')).write_bytes(p.read_bytes())
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
pd.DataFrame([[p.relative_to(root).as_posix(),p.stat().st_size,sha(p)] for p in files],columns=['project_relative_path','bytes','sha256']).to_csv(base/'source_manifest.csv',index=False)
