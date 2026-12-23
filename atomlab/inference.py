"""Source-block bounds for independent, equally weighted records, conditional on locks."""
import numpy as np
from math import log,sqrt
from .io import need,arrays,save

def interval(values,width,p,offset=0.):
    v=np.asarray(values,float)
    need(v.ndim==1 and len(v)>0 and np.isfinite(v).all() and 0<width<=4,"invalid series")
    eps=width*sqrt(log(2*p["family"]/p["alpha"])/(2*len(v)))
    mid=float(v.mean())-offset
    return dict(n=len(v),mean=float(v.mean()),threshold=offset,margin=mid,lower=mid-eps,upper=mid+eps,
                decision="support" if mid>eps else ("contradict" if mid+eps<=0 else "unresolved"))

def aggregate(controls):
    statuses={c["decision"] for c in controls.values()}
    if "contradict" in statuses:return "contradict"
    if statuses=={"support"}:return "support"
    return "unresolved"

def panel(path,versions,cells,m):
    ids,s,*ys=arrays(path,["source","stratum",*versions])
    n=cells*m
    need(ids.shape==s.shape==(n,) and ids.dtype.kind in "iu" and s.dtype.kind in "iu","integer indices required")
    need(len(np.unique(ids))==n and np.array_equal(np.sort(s),np.repeat(np.arange(cells),m)),"incomplete or duplicate source")
    for y in ys:
        need(y.shape==(n,2,2) and np.isin(y,[0,1]).all(),"four complete binary verdicts required, route faults separately")
    return ids,s,{k:v.min(axis=(1,2)).astype(float) for k,v in zip(versions,ys)}

def missions(path,p,mode="full"):
    arms={"full":"EPHCUF","base":"EPH","original":"EPHC","intact":"E"}[mode]
    ids,s,y=panel(path,arms,16,4096)
    rates={};paired={};worst={}
    for v in arms:
        if v in 'UF':continue
        rr=[interval(y[v][s==i],1,p,.70) for i in range(16)]
        rates[v]=rr
        worst[v]=[min(x[k] for x in rr)+.70 for k in ("lower","upper")]
    out=dict(rates=rates,worst_bounds=worst,paired=paired,mode=mode,scope="mission components only")
    if 'P' in y:
        for name,left,right,t in [('P_over_E','P','E',.05),('P_noninferior_H','P','H',-.075)]:
            paired[name]=[interval((y[left]-y[right])[s==i],2,p,t) for i in range(16)]
        out['difference_of_minima_PE']=[worst['P'][0]-worst['E'][1],worst['P'][1]-worst['E'][0]]
        out['P_noninferior_to_competent_H']=aggregate(dict(enumerate(rates['H']+paired['P_noninferior_H'])))
    if 'U' in y:out['adaptation']=interval(y['U']-y['F'],2,p,.05)
    return out

def replacement(p,args):
    ids,s,y=panel(args.results,"WRB",8,512)
    main,_,_=panel(args.missions,args.mode,16,4096)
    need(not np.intersect1d(ids,main).size,"tier-eight sources reused")
    d={"replacement":interval(y["R"]-y["W"],2,p,-.075),"sham":interval(y["R"]-y["B"],2,p,.05)}
    save(args.out,dict(scope="N=8 only, evaluator must certify an informative sham",limits=d,
        physical=aggregate(d),cells=[{k:float(v[s==i].mean()) for k,v in y.items()} for i in range(8)]))

def origin(p,args):
    # Paired, complete blocks only. -1 denotes an unavailable cell, 0 includes failed searches.
    seed,arm=arrays(args.results,["seed","outcome"])
    n=len(seed)
    need(seed.shape==(n,) and n>0 and seed.dtype.kind in 'iu' and len(set(seed.tolist()))==n,"unique independent seeds")
    need(arm.shape==(n,2,2,2) and np.isin(arm,[-1,0,1]).all(),"arm x breadth x bandwidth")
    x=arm.astype(float)
    lo=np.maximum(x,0);hi=np.where(x<0,1,x)
    def contrast(a):
        return a[:,1,1]-a[:,0,1]-a[:,1,0]+a[:,0,0]
    d=dict(scope="descriptive pilot by independent seed, no mission intervals",
           count=n,observed_lower=lo.mean(0).tolist(),observed_upper=hi.mean(0).tolist(),
           selection_lower=(lo[:,0]-hi[:,1]).mean(0).tolist(),selection_upper=(hi[:,0]-lo[:,1]).mean(0).tolist())
    if (x>=0).all():d["interaction"]=[float(contrast(x[:,i]).mean()) for i in range(2)]
    save(args.out,d)

def comparison(values,p,threshold):
    """Reuse one paired confidence interval for three distinct statements."""
    d=interval(values,2,p,threshold)
    lo,hi=d['lower']+threshold,d['upper']+threshold
    d.update(raw_lower=lo,raw_upper=hi,noninferior=lo>-.05,
             equivalent=lo>-.05 and hi<.05,superior=lo>.05)
    return d
