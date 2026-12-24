from pathlib import Path
import csv,hashlib,os,sys,json,shutil,math,itertools
r=Path(__file__).resolve().parent
base=r.parent
for src in [base/'a011',base/'a014']:
    lines=(src/'SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines()
    for line in lines:
        h,n=line.split(maxsplit=1)
        rel=n.lstrip('*').removeprefix('runs/T010/a014/')
        assert hashlib.sha256((src/rel).read_bytes()).hexdigest()==h,n
    print(src.name,len(lines),'verified')
for f in ['src','params']:shutil.copytree(src/f,r/f)
(r/'data/runs').mkdir(parents=True)
os.chdir(r);os.environ['T008_ATTEMPT_ROOT']=str(r);sys.path.insert(0,str(r/'src'))
import engineN as eng
p=json.loads((r/'params/params4p.json').read_text());g4=json.loads((r/'params/params_ext.json').read_text())['grid4']
pr={k:p[k] for k in ['physics','solver','common_solver']}
def rid(c,g):return ('l2x_' if g==4 else 'l2_')+c+'_g'+str(g)
def rows(c,g,key='nominal_states',fresh=False):
    d=r if fresh else base/('a014' if g==4 else 'a011')
    with (d/'data/runs'/(rid(c,g)+'_'+key+'.csv')).open(newline='') as f:return list(csv.DictReader(f))
controls=['Q4_'+s for s in ['S0','S1','D0','D1']]
for c in controls+['Q2','Q5']:
    case=p['cases'][c].copy();n=1 if c in controls else 4
    if n==4:case['T']=.0003125
    g=g4 if n==4 else p['grids'][0]
    s=eng.run_trajectory_c(rid(c,n),n,g['k_max'],{k:g[k] for k in ('lim_omega','lim_lambda','lim_rel_motion')},case,pr,label='Independent T010 replay')
    a=rows(c,n,'trajectory',True);b=rows(c,n,'trajectory');print(c,n,s['status'],len(a),a==b[:len(a)],s['t_reached']);assert a==b[:len(a)] and s['status']=='COMPLETED' and (n==4 or len(a)==len(b))
for c in ['Q2','Q5']:
    x=rows(c,3);y=rows(c,4)[::2];assert len(x)==len(y)
    for end in [.0003125,.005]:
        v=[(float(u[k])-float(w[k]))**2 for u,w in zip(x,y) if float(u['t'])<=end+1e-15 for k in u if k.startswith('w')];print(c,end,math.sqrt(sum(v)/len(v)))
def geom(t):
    x=[[float(t[f'x{i}_{j}']) for j in range(3)] for i in range(4)]
    e=[math.dist(u,v)*1e6 for u,v in itertools.combinations(x,2)]
    return sum(e)/6,e[0]-e[-1],max(e)-min(e)
for g in range(1,5):
    a,b,c,d=[geom(rows(case,g)[-1]) for case in controls]
    print('grid',g,'um mean signed spread range',a,b,c,d,'S mean drive',b[0]-a[0],'D mean drive',d[0]-c[0],'D signed drive',d[1]-c[1],'interaction',d[1]-c[1]-b[1]+a[1])
