"""Candidate cuts are proposed only on frozen bodies. No part count is required."""
import itertools
import numpy as np
from scipy.spatial.distance import cdist
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.optimize import linear_sum_assignment
from .io import need

def center(x):return x-x.mean(axis=0)

def register(ref,other):
    """Map corresponding rows of ref into other's frame with a proper rotation."""
    left,_,right=np.linalg.svd(center(ref).T@center(other))
    R=left@right
    if np.linalg.det(R)<0:
        left[:,-1]*=-1
        R=left@right
    return center(ref)@R+other.mean(axis=0)

def match(body,ref,other,cfg):
    """Assignment from rotation-invariant signatures, then proper Kabsch alignment."""
    a,b=body.x[ref],body.x[other]
    scale=max(np.linalg.norm(center(a),axis=1).max(),1e-12)
    if np.linalg.matrix_rank(center(a))<2:return None
    if len(a)>cfg["leaf"]:
        from .scales import hierarchical
        c=body.c/[1,1,3.75,1.5]
        rms,perm=hierarchical(a,b,c[ref],c[list(other)],cfg["material_weight"],cfg["leaf"])
        return np.asarray(other)[perm].tolist() if rms<=cfg["match_rms"] else None
    feat=lambda x:np.sort(cdist(x,x),axis=1)/scale
    shape=cdist(feat(a),feat(b))/np.sqrt(len(a))
    mats=cdist(body.c[ref]/[1,1,3.75,1.5],body.c[other]/[1,1,3.75,1.5])
    _,j=linear_sum_assignment(shape+cfg["material_weight"]*mats)
    for _ in range(3):
        aligned=register(a,b[j])
        _,j=linear_sum_assignment(cdist(aligned,b)/scale+cfg["material_weight"]*mats)
    rms=np.sqrt(np.mean(np.sum((register(a,b[j])-b[j])**2,axis=1)))/scale
    return np.asarray(other)[j].tolist() if rms<=cfg["match_rms"] else None

def proposals(body,panel,a):
    n=len(body.x)
    y=panel.y-panel.y.mean(axis=1,keepdims=True)
    y-=y.mean(axis=0)
    y/=np.maximum(1e-12,np.linalg.norm(y,axis=0))
    d=cdist(body.x,body.x)
    h=a["geometry_scale"]
    dm=cdist(body.c/[1,1,3.75,1.5],body.c/[1,1,3.75,1.5])
    spatial=np.exp(-d/(3*h))
    matrices=[spatial,spatial*np.exp(-dm),np.abs(y.T@y)*np.exp(-d/(8*h))]
    regions=set()
    for A in matrices:
        for t in a["levels"]:
            k,labels=connected_components(csr_matrix(A>t),directed=False)
            for j in range(k):
                ids=tuple(np.flatnonzero(labels==j).tolist())
                if a["min_sites"]<=len(ids)<=n//2:regions.add(ids)
    # Non-partition proposals can lie within connected components.
    # Farthest-point anchors avoid prescribing a grid of sites.
    anchors=[int(np.argmax(np.linalg.norm(center(body.x),axis=1)))]
    mind=d[anchors[0]].copy()
    for _ in range(min(n,48)-1):
        j=int(mind.argmax());anchors.append(j);mind=np.minimum(mind,d[j])
    for j in anchors:
        order=np.argsort(d[j])
        for size in sorted({n//2,*[2**j for j in range(2,n.bit_length())]}):
            if a["min_sites"]<=size<=n//2:regions.add(tuple(sorted(order[:size].tolist())))
    buckets={}
    for r in sorted(regions):buckets.setdefault(len(r),[]).append(r)
    candidates=[]; work={}
    for band in range(2,(n//2).bit_length()):
        sizes=sorted(z for z in buckets if z.bit_length()-1==band)
        rec=work[str(band)]=dict(bin=band,attempts=0,accepted=0,cap=False)
        seen=set()
        for turn in range(max([len(buckets[z]) for z in sizes]+[0])):
            for size in sizes:
                parts=buckets[size]
                if turn>=len(parts):continue
                ref=list(parts[turn]);sets=[ref];covered=set(ref)
                for item in parts:
                    if covered.intersection(item):continue
                    if rec["attempts"]>=a["per_scale_attempts"]:break
                    rec["attempts"]+=1
                    hit=match(body,ref,list(item),a)
                    if hit is not None:sets.append(hit);covered.update(hit)
                key=tuple(sorted(tuple(sorted(s)) for s in sets))
                if len(sets)>1 and key not in seen:
                    seen.add(key);candidates.append(sets);rec["accepted"]+=1
                if rec["accepted"]>=a["scale_quota"] or rec["attempts"]>=a["per_scale_attempts"]:
                    rec["cap"]=True;break
            if rec["cap"]:break
    return candidates,work

def groups_ok(groups,n):
    z=np.asarray(groups)
    need(z.ndim==2 and z.dtype.kind in "iu" and min(z.shape)>0,"rectangular matched occurrences required")
    need(len(np.unique(z))==z.size and z.min()>=0 and z.max()<n,"overlapping or invalid groups")
    return z.astype(int)

def core_fringe(best,competitive):
    """Inclusion stability using best IoU match to each anchor. No posterior claim."""
    result=[]
    for r in best:
        R=set(r); count={}
        for alt in competitive:
            ranked=sorted((set(q) for q in alt),key=lambda q:(-len(q&R)/len(q|R),sorted(q)))
            if not ranked or not R.intersection(ranked[0]):continue
            for i in ranked[0]:count[i]=count.get(i,0)+1
        result.append({str(i):c/len(competitive) for i,c in sorted(count.items())})
    return result

def common_template(body,groups):
    g=groups_ok(groups,len(body.x))
    mean=body.x[g[0]].copy()
    for _ in range(5):
        mean=np.mean([register(body.x[r],mean) for r in g],axis=0)
    return center(mean),body.c[g].mean(axis=0)

def replace(body,groups,h):
    from .io import Body
    g=groups_ok(groups,len(body.x))
    X,C=common_template(body,g)
    x,c=body.x.copy(),body.c.copy()
    for r in g:
        x[r]=register(X,x[r])
        c[r]=C
    dist=cdist(x,x);np.fill_diagonal(dist,np.inf)
    need(np.min(dist)>=2*h-1e-10,"infeasible substitution: report as failure; no pose repair")
    return Body(x,c)

def random_cut(groups,n,seed):
    rng=np.random.default_rng(seed)
    return rng.permutation(n)[np.asarray(groups)].tolist()
