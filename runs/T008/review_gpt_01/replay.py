from pathlib import Path
import hashlib, csv, json, os, shutil, subprocess, sys, math
r=Path(__file__).resolve().parent
base=r.parent
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
for i in range(1,10):
    src=base/f'a{i:03}'
    manifest=src/'SHA256SUMS.txt'
    lines=manifest.read_text(encoding='utf-8-sig').splitlines()
    for line in lines:
        h,n=line.split(maxsplit=1)
        assert sha(src/n.lstrip('*'))==h,n
    print(src.name,len(lines),sha(manifest))
    if i in (5,8):
        dst=r/src.name
        for n in ['src','params','code_snapshot']:
            if (src/n).exists():shutil.copytree(src/n,dst/n)
        (dst/'data/runs').mkdir(parents=True)
        shutil.copy2(src/'data/code_hashes.json',dst/'data')
        for f in src.glob('*.md'):shutil.copy2(f,dst)
a=r/'a005'; b=r/'a008';raw=base/'a005/data/runs'
os.environ['T008_ATTEMPT_ROOT']=str(a)
sys.path.insert(0,str(a/'src'))
import run_layer2 as runner
runner.verify_frozen_integrity(a)
p=json.loads((a/'params/experiment_params.json').read_text())
name='exp5_friction_spin'
for g in p['grids']:
    i=g['grid']; rid=f'{name}_g{i}'
    s=runner.eng.run_trajectory_c(rid,i,g['k_max'],{k:g[k] for k in ['lim_omega','lim_lambda','lim_rel_motion']},p['cases'][name],{k:p[k] for k in ['physics','solver','common_solver']},label=p['label'])
    print(rid,s['status'],s['n_substeps'])
subprocess.run([sys.executable,'-B','src/diag_exp5_grid4.py'],cwd=b,check=True)
for d in [a/'data/runs',b/'data/diag_root/data/runs']:
    for pattern in ['*_trajectory.csv','*_substeps.csv','*_nominal_states.csv']:
        files=list(d.glob(pattern));assert len(files)==(3 if d.parent==a/'data' else 1)
        for f in files:assert sha(f)==sha(base/f.relative_to(r)),f
print('12 raw replay tables identical')
def read(f):
    with f.open(newline='') as h:return list(csv.DictReader(h))
gates=json.loads((a/'params/gates_layer2.json').read_text())['convergence']
for case in read(base/'a008/data/convergence.csv'):
    cid=case['case_id'];folder=a/'data/runs' if cid==name else raw
    grids=[read(folder/f'{cid}_g{i}_nominal_states.csv') for i in range(1,4)]
    if cid==name:grids.append(read(b/'data/diag_root/data/runs/diag_exp5_g4_nominal_states.csv'))
    failed=[]
    for key,limit in gates['finest_tol'].items():
        cols=[k for k in grids[0][0] if k.startswith(key) and k[1].isdigit()]
        diffs=[]
        for j in range(len(grids)-1):
            sq=[]
            for idx,t in enumerate(grids[0]):
                u,v=[grids[k][idx*2**k] for k in [j,j+1]]
                assert abs(float(u['t'])-float(v['t']))<1e-10
                sq.extend((float(u[k])-float(v[k]))**2 for k in cols)
            diffs.append(math.sqrt(math.fsum(sq)/len(sq)))
        if cid==name:print(key,diffs,'first nonzero-time sample share of D34 squared gap',sum(sq[len(cols):2*len(cols)])/sum(sq))
        x,y=diffs[:2];assert abs(y-float(case['D23_'+key]))<1e-12
        if y>limit or (y>=x and x>gates['floors'][key]):failed.append(key)
    print(cid,failed)
files=list(raw.glob('*_substeps.csv'));assert len(files)==38
for f in sorted(files):
    rows=read(f);gap=float(rows[-1]['E_post'])-float(rows[0]['E_pre'])+math.fsum(float(t[k]) for t in rows for k in ['D_resp','D_contact_n','D_contact_t'])-math.fsum(float(t['W_drive']) for t in rows)
    print(f.stem,'energy gap',gap)
    if f.name.startswith('exp6'):
        powers=[[float(t['W_drive_'+str(i)]) for i in range(3)] for t in rows]
        print('aggregate negative, individual negatives',sum(min(sum(w),0) for w in powers),sum(min(v,0) for w in powers for v in w))
