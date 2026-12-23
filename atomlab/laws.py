"""Explicit predictive model classes, fitted with no confirmation data."""
import numpy as np
from .boundary import groups_ok
from .io import need

def design(p,ids,scale,external=None):
    # Source columns outside a proposed occurrence, evaluated in pre-probe geometry.
    out=np.zeros((len(p.f),len(ids),len(scale)))
    allsites=np.arange(p.f.shape[1]) if external is None else external
    if not len(allsites):return out
    for r,pose in enumerate(p.pose):
        for start in range(0,len(ids),64):
            idx=ids[start:start+64]
            r2=np.sum((pose[idx,None]-pose[allsites])**2,axis=2)
            for k,s in enumerate(scale):
                w=np.exp(-r2/(2*s*s))
                w[idx[:,None]==allsites]=0
                out[r,start:start+len(idx),k]=(w@p.f[r,allsites])/(1+w.sum(axis=1))
    return out

def quant(x):
    return np.asarray(x,dtype=np.float32).astype(np.float64)

def ridge(x,y,lam):
    a=x-x.mean(axis=0)
    b=y-y.mean(axis=0)
    if a.shape[1]<=len(a):
        w=np.linalg.solve(a.T@a+lam*np.eye(a.shape[1]),a.T@b)
    else:
        w=a.T@np.linalg.solve(a@a.T+lam*np.eye(len(a)),b)
    return quant(w),quant(y.mean(axis=0)-x.mean(axis=0)@w)

def pred(x,y,q,lam):
    w,c=ridge(x,y,lam)
    return np.clip(q@w+c,-1,1)

def smooth(p,body,scales):
    m,n=p.f.shape
    z=design(p,np.arange(n),scales)
    coeff=np.broadcast_to(body.c,(m,n,4))
    feat=np.concatenate([p.f[...,None],z],axis=2)
    return np.concatenate([feat,coeff,(coeff[:,:,:,None]*feat[:,:,None,:]).reshape(m,n,-1)],axis=2).reshape(m*n,-1)

def baselines(train,test,body,a,models=None):
    lam=a["ridge"]
    scales=a["distance_scales"]
    m,n=train.f.shape
    X=smooth(train,body,scales);Z=smooth(test,body,scales)
    w,c=ridge(train.f,train.y,lam)
    out={"whole":np.clip(test.f@w+c,-1.,1.),
         "smooth":pred(X,train.y.ravel(),Z,lam).reshape(test.f.shape),"zero":np.zeros_like(test.f)}
    # A single rank is locked by selection. Fixed-parameter feature map with trainable readout.
    u,d,v=np.linalg.svd(w,full_matrices=False)
    for rank in sorted({min(n,r) for r in [4,16,64]}):
        if models is not None and 'rank'+str(rank) not in models:continue
        left=quant(u[:,:rank]*d[:rank]);right=quant(v[:rank])
        b=quant(train.y.mean(0)-train.f.mean(0)@left@right)
        out['rank'+str(rank)]=np.clip(test.f@left@right+b,-1.,1.)
    def hidden(z):
        rng=np.random.default_rng(217)
        t=z.reshape(-1,n,z.shape[1])
        z=np.concatenate([t,np.broadcast_to(t.mean(1,keepdims=True),t.shape)],axis=2).reshape(len(z),-1)
        for _ in range(2):
            z=np.tanh(z@(rng.normal(size=(z.shape[1],64))/np.sqrt(z.shape[1]))+rng.normal(size=64)*.1)
        return z
    out['nonlinear']=pred(hidden(X),train.y.ravel(),hidden(Z),lam).reshape(test.f.shape)
    return out

def parameter_count(name,n,g=None):
    if name=="smooth":return 25
    if name=="zero":return 0
    if name=="whole":return n*(n+1)
    if name=="nonlinear":return 65
    if name.startswith("rank"):return n*(2*int(name[4:])+1)
    k,r=np.shape(g)
    return (25 if k*r<n else 0)+(k if name=="untied" else 1)*r*(r+(1 if name=="additive" else 4))

def length(panel,yp,a,name,g=None):
    n=panel.f.shape[1]
    structure=8+(mask_bits(g,n) if g else 0)+a["code_bits"]*parameter_count(name,n,g)
    return structure+bits(panel,yp,a)

def local_features(p,g,scales):
    # [sample, occurrence, target role, exterior response features]
    n=p.f.shape[1]
    return np.stack([design(p,idx,scales,np.setdiff1d(np.arange(n),idx)) for idx in g],axis=1)

def modular(train,test,groups,a,base,query_groups=None):
    g=groups_ok(groups,train.f.shape[1])
    q=groups_ok(groups if query_groups is None else query_groups,test.f.shape[1])
    need(g.shape[1]==q.shape[1],"role count must be preserved")
    lam=a["ridge"];scales=a["distance_scales"]
    x=train.f[:,g];y=train.y[:,g];z=test.f[:,q]
    A=local_features(train,g,scales);B=local_features(test,q,scales)
    m=len(test.f);k=q.shape[0];r=g.shape[1]
    result={name:base.copy() for name in ["additive","coupled"]}
    result["additive"][:,q]=pred(x.reshape(-1,r),y.reshape(-1,r),z.reshape(-1,r),lam).reshape(m,k,r)
    if query_groups is None:result["untied"]=base.copy()
    for role in range(r):
        X=np.concatenate([x,A[:,:,role]],axis=2)
        Z=np.concatenate([z,B[:,:,role]],axis=2)
        target=y[:,:,role]
        result["coupled"][:,q[:,role]]=pred(X.reshape(-1,r+len(scales)),target.ravel(),Z.reshape(-1,r+len(scales)),lam).reshape(m,k)
        if query_groups is None:
            for j,idx in enumerate(q[:,role]):
                result["untied"][:,idx]=pred(X[:,j],target[:,j],Z[:,j],lam)
    return result

def loss(p,yhat):
    return np.minimum(1.,np.abs(p.y-yhat)).mean(axis=1)

def bits(p,yhat,a):
    # conditional Gaussian codelength; all common additive constants cancel
    return float(np.square(p.y-yhat).sum()/(2*np.log(2)*a["sigma"]**2))

def mask_bits(groups,n):
    k,r=np.shape(groups)
    return (2+k*r)*int(np.ceil(np.log2(n+1)))
