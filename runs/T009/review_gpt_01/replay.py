import csv,json,os,sys,shutil,subprocess,math,hashlib
from pathlib import Path
r=Path(__file__).resolve().parent
base=r.parent
ids=['p1_exp5_g5','p1_exp5_g6','p1_exp5_g7','c_g3','c_g4']
def folder(i): return 'a010' if i.startswith('c') else 'a002'
def rows(i,key,root=base):
    with (root/folder(i)/'data/runs'/(i+'_'+key+'.csv')).open(newline='') as f:return list(csv.DictReader(f))
if len(sys.argv)>1:
    d=r/sys.argv[1];os.chdir(d);os.environ['T008_ATTEMPT_ROOT']=str(d);sys.path.insert(0,str(d/'src'))
    if d.name=='a010':import engine3_fric as eng
    else:import engine3_c as eng
    p=json.loads((r/'a002/params/p1_params.json').read_text());case=p['case'];case['T']=.000078125
    for i in ids:
        if folder(i)!=d.name:continue
        n=int(i[-1]);g=next(g for g in p['grids'] if g['grid']==n);lim={k:g[k] for k in ('lim_omega','lim_lambda','lim_rel_motion')}
        if i.startswith('c'):lim['lim_friction']=json.loads((d/'params/part5_params.json').read_text())['C']['lim_friction']
        result=eng.run_trajectory_c(i,n,g['k_max'],lim,case,{k:p[k] for k in ('physics','solver','common_solver')},label='T009 independent prefix replay')
        a=rows(i,'trajectory',r);b=rows(i,'trajectory');print(i,result['status'],len(a),a==b[:len(a)])
        assert result['status']=='COMPLETED' and len(a)>1 and a==b[:len(a)]
    sys.exit()
for name in ['a002','a010']:
    src=base/name
    for line in (src/'SHA256SUMS.txt').read_text().splitlines():
        h,f=line.split(maxsplit=1);assert hashlib.sha256((src/f.lstrip('*')).read_bytes()).hexdigest()==h
    for f in ['src','params']:shutil.copytree(src/f,r/name/f)
    (r/name/'data/runs').mkdir(parents=True)
for name in ['a002','a010']:subprocess.run([sys.executable,'-B',__file__,name],check=True)
def states(i):return {round(float(t['t']),14):t for t in rows(i,'nominal_states')}
for i,j in [(0,1),(0,2),(1,2),(3,2),(4,2),(3,4)]:
    a,b=map(states,[ids[i],ids[j]]);ts=sorted(a.keys()&b.keys());assert len(ts)==min(len(a),len(b))
    for field in 'xvwz':
        cols=[k for k in a[0] if k.startswith(field) and k[1].isdigit()];sq=[sum((float(a[t][k])-float(b[t][k]))**2 for k in cols)/len(cols) for t in ts]
        area=[(t-s)*(v+w)/2 for s,t,v,w in zip(ts,ts[1:],sq,sq[1:])];early=sum(t<=.0003125 for t in ts)
        print(ids[i],ids[j],field,len(ts),'full early weighted share',math.sqrt(sum(sq)/len(ts)),math.sqrt(sum(sq[:early])/early),math.sqrt(sum(area)/ts[-1]),sum(area[:early-1])/sum(area) if sum(area) else None)
x,y=[rows(i,'substeps') for i in ids[-2:]]
for cutoff in [.000078125,.0003125,.005]:
    a,b=[[tuple(round(float(t[k]),14) for k in ('t_start','t_end')) for t in seq if float(t['t_end'])<=cutoff+1e-14] for seq in [x,y]]
    print('through',cutoff,len(a),len(b),'common',len(set(a)&set(b)),'same',a==b)
