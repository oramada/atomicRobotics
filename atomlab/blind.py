"""Geometry-blind H2 and H3 routes. Consume signed intervention records, never XYZ or anatomy."""
from dataclasses import dataclass
import json
from pathlib import Path
import numpy as np
from .io import arrays,need,save,ledger,disjoint,check_new
from .observer import identity
from .inference import interval,aggregate,comparison
from .laws import pred

@dataclass
class Records:
    ids: np.ndarray
    context: np.ndarray
    f: np.ndarray
    y: np.ndarray

def read(path,m,n=None):
    ids,c,f,y=arrays(path,("source","context","drive","motion"))
    need(ids.shape==c.shape==(m,) and ids.dtype.kind in "iu" and c.dtype.kind in "iu" and
         len(np.unique(ids))==m,"source blocks")
    need(f.ndim==2 and f.shape[0]==m and y.shape==(m,4,f.shape[1]),"blind panels require four response frames")
    need(n is None or f.shape[1]==n,"site indexing mismatch")
    need(np.max(abs(f))<=1 and np.max(abs(y))<=1,"signed unit scales")
    return Records(ids,c,f.astype(float),y.astype(float))

def cuts(tr,kind):
    # Fit only the component of influence identifiable from available signed inputs.
    d=tr.f-tr.f.mean(0)
    m,n=d.shape
    inv=d.T@np.linalg.inv(d@d.T+.01*np.eye(m))
    K=np.stack([(inv@(y-y.mean(0))).T for y in tr.y.transpose(1,0,2)])
    A=(K*K).sum(0);A=A+A.T
    idx=np.flatnonzero(A.sum(1)>1e-12)
    if len(idx)<4:return [],int(np.linalg.matrix_rank(d))
    B=A[np.ix_(idx,idx)]
    z=1/np.sqrt(B.sum(1))
    _,U=np.linalg.eigh(np.eye(len(z))-z[:,None]*B*z)
    masks=set()
    for v in U[:,1:17].T:
        order=idx[np.argsort(v,kind="stable")]
        for q in sorted({2,4,8,16,32,len(z)//8,len(z)//4,len(z)//2}):
            if 2<=q<=len(z)//2:
                for sub in [order[:q],order[-q:]]:masks.add(tuple(sorted(map(int,sub))))
    def cost(s):
        I=list(s);t=A[np.ix_(I,I)].sum()
        return (A[I].sum()-t)/(t+1e-12)
    regions=sorted(masks,key=lambda s:(cost(s),s))[:64]
    def track(s):
        path=[s]
        for t in range(1,4):
            if kind=="H2":path.append(s);continue
            power=(K[t][:,list(s)]**2).sum(1)
            if power.sum()<=1e-12:return None
            path.append(tuple(sorted(map(int,np.argsort(-power,kind="stable")[:len(s)]))))
        if kind=="H3" and len(set(path))==1:return None
        return path
    paths=[p for s in regions if (p:=track(s)) is not None]
    pairs=[]
    for i,a in enumerate(paths):
        for b in paths[i+1:]:
            if not set(a[0]).intersection(b[0]):
                pairs.append([a,b])
                if len(pairs)>=64:break
        if len(pairs)>=64:break
    return pairs,int(np.linalg.matrix_rank(d))

def project(t,path):
    # Same forecast horizon and exogenous drives for all predictors.
    x=[];y=[]
    for s in path:
        a=t.f[:,s[0]]
        x.append(np.column_stack([a.mean(1),np.sqrt((a*a).mean(1)),t.f.mean(1),
                                  t.y[:,0,s[0]].mean(1),t.y[:,1,s[1]].mean(1)]))
        y.append(np.column_stack([t.y[:,j,s[j]].mean(1) for j in (2,3)]))
    return np.stack(x,1),np.stack(y,1)

def predict(tr,te,pair):
    X,Y=project(tr,pair);Z,V=project(te,pair)
    shared=pred(X.reshape(-1,5),Y.reshape(-1,2),Z.reshape(-1,5),.01).reshape(V.shape)
    untied=np.stack([pred(X[:,i],Y[:,i],Z[:,i],.01) for i in range(2)],1)
    global_features=lambda t:np.column_stack([t.f,t.y[:,0],t.y[:,1]])
    whole=pred(global_features(tr),Y.reshape(len(Y),-1),global_features(te),.01).reshape(V.shape)
    # Each region predicts its partner after training on its own examples.
    cross=np.stack([pred(X[:,1-i],Y[:,1-i],Z[:,i],.01) for i in range(2)],1)
    return V,dict(shared=shared,untied=untied,whole=whole,cross=cross,zero=np.zeros_like(V))

def nominate(p,args):
    tr=read(args.fit,512);n=tr.f.shape[1]
    need(n<=p["analysis"]["max_points"],"dense implementation limit")
    va=read(args.selection,512,n);disjoint(tr,va)
    pairs,rank=cuts(tr,args.kind)
    rows=[]
    for pair in pairs:
        y,v=predict(tr,va,pair)
        extra=sum(1+len(t) for s in pair for t in s)*int(np.ceil(np.log2(n+1)))
        score={k:8+extra+32*q+float(np.sum((v[k]-y)**2))/(2*.05**2*np.log(2))
               for k,q in dict(shared=12,untied=24,whole=4*(3*n+1),zero=0).items()}
        gap=min(score[h] for h in ("untied","whole","zero"))-score["shared"]
        rows.append(dict(pair=pair,bits=score,advantage=gap))
    rows.sort(key=lambda q:-q["advantage"])
    save(args.out,dict(kind=args.kind,fit=ledger(tr),select=ledger(va),n=n,fit_file=identity(args.fit),
        config_file=identity(args.config),selection_file=identity(args.selection),rank=rank,
        selected=rows[0] if rows and rows[0]["advantage"]>64 else None,candidates=rows))

def confirm(p,args):
    r=json.loads(Path(args.lock).read_text())
    need(r["config_file"]==identity(args.config) and r["fit_file"]==identity(args.fit),"mismatched lock")
    need(r["selected"] and r["kind"] in ("H2","H3"),"no blind nominee")
    tr=read(args.fit,512,r["n"]); te=read(args.confirmation,16384,r["n"]); new=read(args.transfer,16384,r["n"])
    disjoint(tr,te,new)
    for t in (te,new):check_new(t,r)
    def errors(t):
        V,h=predict(tr,t,r["selected"]["pair"])
        return {k:np.minimum(1,np.abs(V-y)).mean(axis=(1,2)) for k,y in h.items()}
    e,z=errors(te),errors(new)
    ids,live,sham=arrays(args.edits,("source","targeted","sham"))
    need(ids.dtype.kind in "iu" and np.array_equal(new.ids,ids) and
         live.shape==sham.shape==ids.shape and np.all((live>=0)&(live<=1)&(sham>=0)&(sham<=1)),
         "matched edit losses on transfer sources required")
    gates={"accuracy":interval(-e["shared"],1,p,-.1),"untied_NI":comparison(e["untied"]-e["shared"],p,-.05),
           "whole_NI":comparison(e["whole"]-e["shared"],p,-.05),"signal":interval(e["zero"]-e["shared"],2,p,.05),
           "cross":interval(-e["cross"],1,p,-.10),"transfer":interval(-z["shared"],1,p,-.10),
           "specific_edit":interval(live.astype(float)-sham,2,p,.05)}
    save(args.out,dict(kind=r["kind"],scope="functional or process evidence only, subject to external calibration",
                        lock=identity(args.lock),effects=gates,decision=aggregate(gates)))

def edit_schedule(p,args):
    """Evaluator-only schedule after the blind lock. Never called from nomination."""
    from scipy.optimize import linear_sum_assignment
    from .io import Body
    r=json.loads(Path(args.lock).read_text())
    need(r["config_file"]==identity(args.config) and r["kind"] in ("H2","H3") and r["selected"],"no valid lock")
    b=Body.read(args.body,p["analysis"])
    n=r["n"]
    need(len(b.x)==n,"material index count")
    pair=r["selected"]["pair"]
    active=np.zeros((4,n),bool)
    for path in pair:
        for i,mask in enumerate(path):active[i,mask]=True
    if r["kind"]=="H2":
        ids=np.flatnonzero(active[0]);other=np.flatnonzero(~active[0])
        need(len(other)>=len(ids),"insufficient exterior, assay unavailable")
        chi=b.c[:,1]
        _,j=linear_sum_assignment(abs(chi[ids,None]-chi[other]))
        control=np.zeros_like(active);control[:,other[j]]=True
    else:control=np.roll(active,1,axis=0)
    need(np.any(control!=active),"indistinguishable intervention")
    with open(args.out,"xb") as out:
        np.savez(out,targeted=1.-.25*active,sham=1.-.25*control)
