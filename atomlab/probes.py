"""Reference free-cloud probe driver. A separate diagnostic from a full mission simulation."""
import numpy as np
from .material import internal
from .io import need,Body

def pulse(body,x0,pattern,p,dt,steps,amplitude=.02):
    """Paired scalar transduction perturbation at rest. Clipped central sensitivity of terminal z.
    No external contacts here. Use only in a diagnostic panel; the perturbation
    is forbidden as an input to the policy during whole-body learning.
    """
    need(dt>0 and steps>=1 and 0<amplitude<=.05,"probe schedule")
    need(x0.shape==body.x.shape and pattern.shape==(len(x0),) and np.max(abs(pattern))<=1,"probe inputs")
    vol=4*np.pi*p["h"]**3/3;mass=p["rho"]*vol
    inertia=.4*mass*p["h"]**2
    def integrate(sign):
        x=x0.astype(float).copy();v=np.zeros_like(x);w=np.zeros_like(x);z=np.zeros(len(x))
        for j in range(steps):
            gain=1+sign*amplitude*pattern
            u=min(.5,8*j*dt)
            terms=internal(x,v,w,z,body.c,u,gain,p)
            v+=dt*terms["force"]/mass
            w+=dt*terms["moment"]/inertia
            x+=dt*v
            z=np.clip(z+dt*terms["rate"],-1.,1.)
            need(np.isfinite(x).all() and np.isfinite(z).all(),"nonfinite diagnostic")
        return z
    return np.clip((integrate(1)-integrate(-1))/(2*amplitude),-1.,1.)

def acquire(p,args):
    from .io import arrays
    body=Body.read(args.body,p["analysis"])
    ids,ctx,poses,drives=arrays(args.schedule,("source","context","pose","drive"))
    m=len(ids);n=len(body.x)
    need(ids.shape==ctx.shape==(m,) and len(np.unique(ids))==m and m>=2 and ids.dtype.kind in 'iu' and ctx.dtype.kind in 'iu',"one row per integer source")
    need(poses.shape==(m,n,3) and drives.shape==(m,n),"schedule dimensions")
    need(args.steps>0 and args.dt>0,"positive time schedule required")
    y=np.stack([pulse(body,x,d,p["physics"],args.dt,args.steps) for x,d in zip(poses,drives)])
    with open(args.out,"xb") as h:
        np.savez(h,source=ids,context=ctx,pose=poses,drive=drives,response=y)
