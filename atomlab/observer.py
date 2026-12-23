"""No fitting operation has a path to the whole-body optimizer."""
import json
from pathlib import Path
from hashlib import sha256
import numpy as np
from .io import Body,Panel,disjoint,ledger,check_new,save,need
from .boundary import proposals,core_fringe,groups_ok,random_cut,replace
from .laws import baselines,modular,bits,mask_bits,loss,smooth,pred,length
from .inference import interval,aggregate,comparison

def identity(path):
    # File identity for reproducibility only.
    return sha256(Path(path).read_bytes()).hexdigest()

def alternatives(groups,x):
    # Same role order. Replace one peripheral site per occurrence with a nearby exterior site.
    g=np.array(groups,int); n=len(x);used=set(g.ravel())
    out=[]
    for group in range(len(g)):
        idx=g[group]
        order=np.argsort(-np.linalg.norm(x[idx]-x[idx].mean(axis=0),axis=1))
        pool=np.array(sorted(set(range(n))-used),int)
        if len(pool):
            role=order[0]; target=x[idx[role]]
            new=int(pool[np.argmin(np.linalg.norm(x[pool]-target,axis=1))])
            a=g.copy();a[group,role]=new;out.append(a.tolist())
    # Also shift the cut between nearest occurrences, even when all sites are assigned.
    if len(g)>1:
        for j in range(min(8,len(g)-1)):
            u,v=g[j],g[j+1]
            d=np.linalg.norm(x[u,None]-x[v],axis=2)
            i,k=np.unravel_index(d.argmin(),d.shape)
            a=g.copy();a[j,i],a[j+1,k]=g[j+1,k],g[j,i]
            out.append(a.tolist())
    return out

def score(train,select,body,a):
    base=baselines(train,select,body,a)
    table=[{"model":k,"groups":[],"bits":length(select,y,a,k)} for k,y in base.items()]
    proposed,work=proposals(body,train,a)
    for g in proposed:
        for k,y in modular(train,select,g,a,base["smooth"]).items():
            table.append(dict(model=k,groups=g,bits=length(select,y,a,k,g)))
    table.sort(key=lambda item:item["bits"])
    from .scales import spectrum
    winner=table[0]
    rank=next(z["model"] for z in table if z["model"].startswith("rank"))
    advantage=None
    if winner["model"] in ("coupled","additive"):
        untied=next(z for z in table if z["model"]=="untied" and z["groups"]==winner["groups"])
        advantage=untied["bits"]-winner["bits"]
    other=[]; stability=[]
    if winner["groups"]:
        g=winner["groups"]
        k=winner["model"]
        # Conditional boundary uncertainty includes nearby cut perturbations.
        for q in alternatives(g,body.x):
            yp=modular(train,select,q,a,base["smooth"])[k]
            other.append(dict(model=k,groups=q,bits=length(select,yp,a,k,q)))
        other.sort(key=lambda r:r["bits"])
        competitive=[r["groups"] for r in table+other
            if r["model"]==k and r["bits"]<=winner["bits"]+a["competitive_bits"]]
        stability=core_fringe(g,competitive)
    return {"rank":rank,"saving_vs_untied":advantage,
            "spectrum":spectrum(table,body.x,a["geometry_scale"]/2,work),
            "selected":winner,"runner":table[1],"best_shift":other[0] if other else None,
            "inclusion":stability,"proposal_count":len(proposed),"assignment_work":work,
            "scores":table,"local_alternatives":other}

def select(p,args):
    a=p["analysis"]; body=Body.read(args.body,a)
    tr=Panel.read(args.fit,len(body.x));va=Panel.read(args.selection,len(body.x))
    disjoint(tr,va)
    need(len(tr.ids)==len(va.ids)==512,"two 512-row development panels required")
    result=score(tr,va,body,a)
    result.update(fit=ledger(tr),select=ledger(va),body_file=identity(args.body),
        fit_file=identity(args.fit),selection_file=identity(args.selection),config_file=identity(args.config))
    save(args.out,result)

def frozen(args,p):
    r=json.loads(Path(args.lock).read_text())
    for k,file in [("body_file",args.body),("fit_file",args.fit),("config_file",args.config)]:
        need(r[k]==identity(file),"input differs from the selection record")
    body=Body.read(args.body,p["analysis"])
    tr=Panel.read(args.fit,len(body.x))
    return r,body,tr

def coupling_status(gain,p,additive_error):
    a=interval(gain,2,p,.03)
    a["additive_accuracy"]=interval(-additive_error,1,p,-.10)
    adequate=a["upper"]<=0 and a["additive_accuracy"]["lower"]>0
    a["comparison"]="coupled" if a["lower"]>0 else ("additive_sufficient" if adequate else "unresolved")
    return a

def confirm(p,args):
    r,b,tr=frozen(args,p)
    te=Panel.read(args.confirmation,len(b.x));check_new(te,r)
    a=p["analysis"]; win=r["selected"]
    need(len(te.ids)==p["panels"]["confirmation"],"confirmation size")
    if win["model"] not in ("coupled","additive"):
        null=next(t["model"] for t in r["scores"] if not t["groups"])
        err=np.concatenate([loss(batch,baselines(tr,batch,b,a,[r["rank"]])[null]) for batch in chunks(te)])
        save(args.out,{"result":"no_shared_nominee","selection":win["model"],"null":null,
                       "whole_accuracy":interval(-err,1,p,-.10),
                       "gain_vs_zero":float(np.abs(te.y).mean()-err.mean()),"scope":"observer only"})
        return
    g=win["groups"];S=np.asarray(g).ravel()
    rows={}
    def collect(key,z):rows.setdefault(key,[]).append(z)
    if r["best_shift"]:
        shifted=np.asarray(r["best_shift"]["groups"])
        active=np.asarray(g)!=shifted
        ids=np.unique(np.r_[np.asarray(g)[active],shifted[active]])
    for batch in chunks(te):
        base=baselines(tr,batch,b,a,[r["rank"]])
        models=modular(tr,batch,g,a,base["smooth"])
        yh=models[win["model"]]
        def err(y,sites=S):
            return np.minimum(1,abs(y[:,sites]-batch.y[:,sites])).mean(1)
        chosen=err(yh)
        collect("chosen",chosen);collect("all",loss(batch,yh))
        for name,v in {**base,"untied":models["untied"]}.items():
            collect(name,err(v)-chosen)
        if r["best_shift"]:
            alt=modular(tr,batch,shifted,a,base["smooth"])[win["model"]]
            collect("shift",err(alt,ids)-err(yh,ids))
        collect("iso",err(models["additive"]))
        collect("ext",err(models["additive"])-err(models["coupled"]))
    v={k:np.concatenate(z) for k,z in rows.items()}
    coupling=coupling_status(v.pop("ext"),p,v.pop("iso"))
    entire=float(v.pop("all").mean())
    effects={"accuracy":interval(-v.pop("chosen"),1,p,-.10)}
    for name,series in v.items():
        # Signed gain is comparator error minus shared error.
        target=a["min_gain"] if name in ("zero","shift") else -a["noninferiority"]
        effects[name]=comparison(series,p,target)
    stable=[sum(q.get(str(i),0)>=a["stable"] for i in region)/len(region) for region,q in zip(g,r["inclusion"])]
    ok=r["saving_vs_untied"]>a["code_gain"]
    state=aggregate(effects) if "shift" in effects and min(stable)>=a["stable"] else "boundary_unresolved"
    save(args.out,dict(scope="H1 predictive components only",lock=identity(args.lock),whole_error=entire,
         coverage=len(S)/len(b.x),code_saving=r["saving_vs_untied"],compression=ok,
         selected=win["model"],stable_fractions=stable,controls=effects,coupling=coupling,
         predictive=state if ok else "insufficient_compression"))

def chunks(panel,size=128):
    for i in range(0,len(panel.ids),size):
        s=slice(i,i+size)
        yield Panel(panel.ids[s],panel.context[s],panel.pose[s],panel.f[s],panel.y[s])

def substitute(p,args):
    r,b,tr=frozen(args,p)
    need(r["selected"]["model"] in ("additive","coupled"),"no shared nominee")
    out=replace(b,r["selected"]["groups"],p["physics"]["h"])
    with open(args.out,"xb") as h:
        np.savez(h,xyz=out.x,properties=out.c)

def transfer(p,args):
    """Transport a fixed role law to a changed number of registered occurrences."""
    r,b,tr=frozen(args,p)
    a=p["analysis"];winner=r["selected"]
    need(winner["model"] in ("additive","coupled"),"no shared nominee")
    spec=json.loads(Path(args.layout).read_text())
    need(spec["lock"]==identity(args.lock),"wrong layout lock")
    g=winner["groups"];q=spec["new_groups"]
    need(len(q)!=len(g) and len(q)>=2,"supply a new count")
    n=sum(map(len,q));groups_ok(q,n)
    te=Panel.read(args.confirmation,n);check_new(te,r)
    original=Panel.read(args.original,len(b.x))
    check_new(original,r)
    disjoint(original,te)
    need(len(original.ids)==len(te.ids)==16384,"two disjoint 16384-row confirmation panels required")
    need(np.array_equal(np.asarray(q).ravel(),np.arange(n)),"noncanonical role order")
    target=Path(args.layout).parent/"body.npz"
    need(identity(target)==spec["body"],"recomposition record mismatch")
    b2=Body.read(target,a)
    need(n==len(b2.x) and len(q[0])==len(g[0]),"layout role mismatch")
    scales=a["distance_scales"]
    rows=[]
    for batch in chunks(te):
        result=modular(tr,batch,g,a,np.zeros_like(batch.y),query_groups=q)
        flat=pred(smooth(tr,b,scales),tr.y.ravel(),smooth(batch,b2,scales),a["ridge"]).reshape(batch.y.shape)
        rows.append(np.column_stack([loss(batch,y) for y in
             (result[winner["model"]],flat,result["additive"],result["coupled"])]))
    e,flat_err,iso,ext=np.vstack(rows).T
    gain=iso-ext
    save(args.out,{"scope":"new-count probe only; context and layout must be committed before outcomes",
        "layout":identity(args.layout),"accuracy":interval(-e,1,p,-.10),
        "smooth_gain":comparison(flat_err-e,p,a["min_gain"]),
        "exterior_improvement":coupling_status(gain,p,iso),"sites":n,"instances":len(q),"lock":identity(args.lock)})

def nulls(p,args):
    """Negative control of the entire selection step; recompute each candidate list."""
    from .io import Panel
    a=p["analysis"];b=Body.read(args.body,a)
    tr=Panel.read(args.fit,len(b.x));va=Panel.read(args.selection,len(b.x))
    disjoint(tr,va)
    need(len(tr.ids)==len(va.ids)==512,"two 512-row development panels required")
    def margin(record):
        rows=record["scores"]
        null=min(v["bits"] for v in rows if v["model"] not in ("additive","coupled"))
        share=min((v["bits"] for v in rows if v["model"] in ("additive","coupled")),default=null)
        return null-share
    real=margin(score(tr,va,b,a));rng=np.random.default_rng(args.seed)
    gains=[]
    for i in range(a["null_controls"]):
        # Break the drive-response assignment independently within each panel.
        def shift(panel):
            idx=np.roll(np.arange(len(panel.y)),int(rng.integers(1,len(panel.y))))
            return Panel(panel.ids,panel.context,panel.pose,panel.f,panel.y[idx])
        gains.append(margin(score(shift(tr),shift(va),b,a)))
    save(args.out,dict(observed=real,decoy_gains=gains,
        exceedance=(1+sum(g>=real for g in gains))/(1+len(gains)),
        seed=args.seed,scope="descriptive calibration, not an exchangeability claim"))

def layout(p,args):
    """Prepare an exact-template recomposition from supplied poses; no prescribed connectors."""
    from .boundary import common_template
    from .io import arrays
    from scipy.spatial import cKDTree
    r,b,tr=frozen(args,p)
    need(r["selected"]["model"] in ("additive","coupled"),"no shared nominee")
    groups=r["selected"]["groups"]
    R,t=arrays(args.poses,("rotation","translation"))
    n=len(R)
    need(args.tier in p["tiers"] and n>=2 and n!=len(groups) and R.shape==(n,3,3) and t.shape==(n,3),"new pose count")
    need(np.allclose(R@R.transpose(0,2,1),np.eye(3),atol=1e-8,rtol=0) and np.all(np.linalg.det(R)>0),"proper rotations")
    X,C=common_template(b,groups)
    xyz=np.vstack([X@r0.T+t0 for r0,t0 in zip(R,t)])
    h=p["physics"]["h"]
    need(len(xyz)<=p["analysis"]["max_points"],"recomposition exceeds reference ceiling")
    need(not cKDTree(xyz).query_pairs(2*h-1e-10),"overlap: infeasible composition")
    mass=4*np.pi/3*h**3*p["physics"]["rho"]*len(xyz)
    mat=np.tile(C,(n,1));vol=4*np.pi*h**3/3
    need(mass<=1.15*args.tier and vol*mat[:,0]@mat[:,0]<=.065*args.tier and vol*mat[:,1]@mat[:,1]<=.035*args.tier,"tier resource violation")
    out=Path(args.out)
    out.mkdir(exist_ok=False)
    np.savez(out/"body.npz",xyz=xyz,properties=mat)
    q=np.arange(len(xyz)).reshape(n,-1).tolist()
    save(out/"layout.json",dict(lock=identity(args.lock),new_groups=q,tier=args.tier,body=identity(out/"body.npz"),poses=identity(args.poses)))

def sham(p,args):
    """Permute the material tuples at fixed sites. Preserve geometry and resource totals."""
    record,body,_=frozen(args,p)
    win=record["selected"]
    need(win["model"] in ("additive","coupled"),"no shared nominee")
    g=np.asarray(win["groups"])
    new=replace(body,g,p["physics"]["h"])
    c=new.c.copy()
    # Hold the multiset of property vectors fixed in every occurrence.
    rng=np.random.default_rng(args.seed)
    for idx in g:
        ordering=rng.permutation(len(idx))
        c[idx]=new.c[idx[ordering]]
    need(np.max(np.abs(new.c-c))>1e-10,"sham is indistinguishable; mark assay unavailable")
    with open(args.out,"xb") as h:
        np.savez(h,xyz=new.x,properties=c)
