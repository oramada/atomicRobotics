"""Read existing artifacts without launching any simulation or fitting a model."""
import numpy as np
from scipy.spatial import cKDTree
from .io import Body, Panel, need, disjoint, arrays, save
from .observer import frozen, identity
from .inference import interval

def review(p,args):
    # For the independent evaluator, never the selection process.
    r,body,train=frozen(args,p)
    need(r["selection_file"]==identity(args.selection),"selection file differs")
    n=len(body.x)
    va,te=[Panel.read(path,n) for path in (args.selection,args.confirmation)]
    disjoint(train,va,te)
    sizes=[len(q.ids) for q in (train,va,te)]
    need(sizes==[512,512,16384],"expected 512 fit, 512 selection and 16384 confirmation sources")
    h=p["physics"]["h"]
    vol=4*np.pi*h**3/3
    need(n>=8 and not cKDTree(body.x).query_pairs(2*h-1e-10),"initial count or packing")
    mass=p["physics"]["rho"]*vol*n
    b,chi=body.c[:,:2].T
    need(mass<=1.15*8 and vol*(b@b)<=.065*8 and vol*(chi@chi)<=.035*8,"discovery budget")
    summary=dict(scope="file contract only",lock=identity(args.lock),sites=n,panel_sizes=sizes,
                 candidate=r["selected"]["model"],production_ready=False)
    save(args.out,summary)

def triples(p,args):
    ids,y=arrays(args.results,("source","response"))
    need(ids.shape==(4096,) and ids.dtype.kind in "iu" and len(np.unique(ids))==4096,
         "4096 independent layout sources required")
    need(y.shape==(4096,8,4) and np.max(np.abs(y))<=1,"normalized source / subset / observable")
    signs=np.array([-1,1,1,-1,1,-1,-1,1])
    delta=np.einsum("nsc,s->nc",y,signs)
    err=np.minimum(1.,np.abs(delta).max(axis=1))
    margin=interval(-err,1,p,-.05)
    activity=float(np.max(np.abs(y[:,[1,2,4]]-y[:,0:1]),axis=(1,2)).mean())
    save(args.out,dict(activity=activity,active=activity>.05,
             pair_supported=activity>.05 and margin["lower"]>0,scope="triple truncation only; requires independent evidence of activity",
             pair_accuracy=margin,mean_absolute_residual=np.abs(delta).mean(axis=0).tolist(),
             max_response_range=float(np.ptp(y,axis=1).max())))
