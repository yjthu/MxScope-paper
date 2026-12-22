from cards import *
for fn in [s1,s2,s3,s4,s5,s6]:fn()
srcs={(n,k):path for n,k,path in log}
for i,k in [('f','e')]:srcs[3,i]=srcs[3,k]
srcs[4,'a']='platform/runs_joint/2a71cf941c52/joint_summary.json'
srcs[5,'c']=srcs[5,'a']+' + '+srcs[5,'b']
for a in 'de':srcs[5,a]='benchmark_data/bench/phase0/f5_negative_control_injection.json'
for a in 'abcd':srcs[6,a]='benchmark_data/bench/agent/holdout_results.json + benchmark_data/bench/agent_en/holdout_en_results.json + benchmark_data/bench/agent_independent_en/independent_en_results.json'
for n,k,_,v,win in sources:srcs[n,k]=v
rows=[]
for n,k in sorted(srcs):
 path=srcs[n,k];win=next((q[-1] for q in sources if q[0]==n and q[1]==k),'')
 rows.append([f'S{n}{k.upper()}','Platform output' if win else 'Data replot',path,win])
pd.DataFrame(rows,columns=['panel','source_type','relative_to_project','viewport_left_top_right_bottom']).to_csv(base/'Panel_sources.csv',index=False,encoding='utf-8-sig')
print(len(rows))
