from pathlib import Path
import csv, math, json, hashlib, collections
root=Path(__file__).resolve().parent
src=root.parent
runs=root/'a004/data/runs'
def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
def same(p):return p.read_bytes()==(src/p.relative_to(root)).read_bytes()
files=sorted(runs.glob('*_trajectory.csv'))
assert len(files)==36
out=[]
for p in files:
    name=p.name.removesuffix('_trajectory.csv')
    steps=runs/(name+'_substeps.csv')
    assert same(p) and same(steps),name
    nodes=read(p); rows=read(steps); assert len(nodes)==len(rows)+1
    q=[float(t['q']) for t in nodes]
    down=sum(a>=1>b for a,b in zip(q,q[1:]));up=sum(a<1<=b for a,b in zip(q,q[1:]))
    assert len(read(runs/(name+'_node_crossings.csv')))==down+up
    def energy(t): return math.fsum(float(t[j]) for j in ['ke_tr','ke_sp','W','U_pair'])
    work=math.fsum(float(t['W_drive']) for t in rows)
    diss=math.fsum(float(t[j]) for t in rows for j in ['D_resp','D_contact_n','D_contact_t'])
    err=energy(nodes[-1])-energy(nodes[0])-work+diss
    assert abs(err)<1e-10 and all(float(t['P_proj'])==0 for t in rows)
    failures=json.loads((runs/(name+'_newton_failures.json')).read_text())
    depth=max(int(t['nf_depth']) for t in rows)
    out.append(dict(run=name,end=float(nodes[-1]['t']),down=down,up=up,failures=len(failures),accepted_depth=depth,energy_error=err,max_komega=max(float(t['k_omega']) for t in rows)))
    if 'drive_near' in name:print(out[-1])
print('identical trajectories and accepted steps',len(out),'max absolute energy error',max(abs(t['energy_error']) for t in out))
for a in ['a001','a002','a005']:
    ff=[p for p in (root/a/'data').glob('*') if p.is_file() and (src/p.relative_to(root)).exists() and p.name!='code_hashes.json']; print(a,'matched',sum(map(same,ff)),len(ff),'different',[p.name for p in ff if not same(p)])
# Independent integration: direct integrating-factor solution, composite midpoint rule.
v=4*math.pi*.025**3/3; freq=2*math.pi/.8
for n in [20000,80000]:
    m1=m2=0
    for j in range(n):
        t=.8*(j+.5)/n;s=math.sin(freq*t);c=math.cos(freq*t);u=.2*s;power=[]
        for eta,chi,z0 in [(2,.8,.05),(2.5,.6,-.03)]:
            a=2/eta;e=math.exp(-a*t);z=z0*e+.2*chi/eta*(a*s-freq*(c-e))/(a*a+freq*freq)
            power.append(v*chi*u*(chi*u-2*z)/eta)
        m1+=min(sum(power),0);m2+=sum(min(x,0) for x in power)
    print('negative work',n,m1*.8/n,m2*.8/n)
with (root/'independent_metrics.json').open('x') as f:json.dump(out,f,indent=2)
