"""Versioned study matrix and explicit assembly operators for engineered arms only."""
from itertools import product
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial import Delaunay
from .io import need,save,arrays
from .search import schedule

def irregular(points,vertices,fields):
    need(fields.shape==(len(vertices),5),"five affine field values required")
    mesh=Delaunay(vertices)
    s=mesh.find_simplex(points)
    need((s>=0).all(),"outside field support")
    t=mesh.transform[s]
    b=np.einsum("nij,nj->ni",t[:,:3],points-t[:,3])
    vals=np.einsum("ni,nij->nj",np.column_stack([b,1-b.sum(1)]),fields[mesh.simplices[s]])
    return vals[:,0],np.array([0,0,.25,.5])+np.array([1.,1.,3.75,1.5])/(1+np.exp(-np.clip(vals[:,1:],-50,50)))

def plan(p,args):
    rows=[]
    for substrate,encoding,seed,arm in product(p["substrates"],p["representations"],range(1,7),p["arms"]):
        rows.append(dict(substrate=substrate,encoding=encoding,seed=seed,arm=arm,permit_catalog=arm in ("P","H"),
                         task_selection=arm!="N0",primary=[encoding,seed,substrate]==p["primary"] and arm!="N0"))
    save(args.out,dict(matrix=rows,generations=list(schedule()),launches=0,note="base schedules only. Origin uses separate paired E and N0 without reward-gradient mutation."))

def catalog(p,args):
    # The exported body no longer contains template membership.
    xyz,c,offset,tags,R,t=arrays(args.spec,("xyz","properties","offset","type","rotation","translation"))
    m=len(offset)-1;k=len(tags);h=p["physics"]["h"]
    need(args.arm in ('P','H') and 1<=m<=({'P':1,'H':4}[args.arm]),"illegal catalog arm")
    need(xyz.shape==(len(c),3) and c.shape==(len(xyz),4) and np.all(c>=[0,0,.25,.5]) and np.all(c<=[1,1,4,2]),"physical master arrays")
    need(offset.dtype.kind in 'iu' and offset.shape==(m+1,) and offset[0]==0 and offset[-1]==len(xyz)
         and (np.diff(offset.astype(np.int64))>=4).all(),"master boundaries")
    need(tags.dtype.kind in 'iu' and tags.shape==(k,) and k>=2 and tags.min()>=0 and tags.max()<m,"type choices")
    need(R.shape==(k,3,3) and t.shape==(k,3) and np.allclose(R@R.transpose(0,2,1),np.eye(3),atol=1e-8,rtol=0)
         and np.all(np.linalg.det(R)>0),"proper poses")
    masters=[slice(int(i),int(j)) for i,j in zip(offset[:-1],offset[1:])]
    need(all(np.linalg.matrix_rank(xyz[s]-xyz[s].mean(0))>=2 for s in masters),"collinear master")
    x=np.vstack([xyz[masters[i]]@r.T+q for i,r,q in zip(tags,R,t)])
    mat=np.vstack([c[masters[i]] for i in tags]);v=4*np.pi*h**3/3
    need(not cKDTree(x).query_pairs(2*h-1e-10),"overlap")
    need(np.all(v*np.array([p["physics"]["rho"]*len(x),mat[:,1]@mat[:,1],mat[:,0]@mat[:,0]])
                <=args.tier*np.array([1.15,.035,.065])),"budget")
    order=np.lexsort(x.T[::-1])
    with open(args.out,"xb") as stream:np.savez(stream,xyz=x[order],properties=mat[order])
