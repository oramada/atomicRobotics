"""Physical scale search. Balanced proposal budgets with recursive assignment for large regions."""
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from .io import need

def hierarchical(a,b,ca,cb,weight,leaf):
    # Local frames from principal directions. Enumerate all relative sign choices.
    from .boundary import center,register
    a=center(a);b=center(b)
    def frame(x):
        _,_,vt=np.linalg.svd(x,full_matrices=False)
        return x@vt.T
    A=frame(a);B=frame(b)
    scale=max(np.linalg.norm(a,axis=1).max(),1e-12)
    best=None
    for bits in range(8):
        Z=B*np.array([1 if bits>>j&1 else -1 for j in range(3)])
        perm=np.empty(len(a),int)
        def rec(i,j):
            if len(i)<=leaf:
                cost=cdist(A[i],Z[j])/scale+weight*cdist(ca[i],cb[j])
                perm[i]=j[linear_sum_assignment(cost)[1]]
                return
            h=len(i)//2
            dim=np.argmax(np.ptp(A[i],axis=0))
            ii=i[np.argsort(A[i,dim],kind='stable')];jj=j[np.argsort(Z[j,dim],kind='stable')]
            rec(ii[:h],jj[:h]);rec(ii[h:],jj[h:])
        rec(np.arange(len(a)),np.arange(len(a)))
        rms=np.sqrt(np.mean(np.sum((register(a,b[perm])-b[perm])**2,axis=1)))/scale
        if best is None or rms<best[0]:best=(rms,perm.copy())
    return best

def spectrum(rows,x,h,work):
    from scipy.spatial.distance import pdist
    base=min(z["bits"] for z in rows if not z["groups"])
    out=[]
    for j,record in work.items():
        options=[q for q in rows if q["model"] in ("coupled","additive") and
                 int(np.floor(np.log2(len(q["groups"][0]))))==int(j)]
        if not options:
            out.append(dict(**record,available=False));continue
        w=min(options,key=lambda q:q["bits"])
        diam=[float(np.max(pdist(x[g])))+2*h for g in w["groups"]]
        out.append(dict(**record,available=True,diameter=diam,sites=len(w["groups"][0]),
                        coverage=np.size(w["groups"])/len(x),gain=(base-w["bits"])/base,
                        model=w["model"],groups=w["groups"]))
    return out
