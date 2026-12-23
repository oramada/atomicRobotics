"""Local force and response kernel only. No labels, time integration, policy or body selection."""
import numpy as np
from scipy.spatial import cKDTree
from .io import need

def internal(x,v,spin,z,c,u,gamma,p):
    """Return forces, spin moments, dz/dt, total potential, contact loss and signed input.
    External contacts must also enter the z gradient; use response() with their derivative.
    """
    h=p["h"]; lam=p["lambda"]; K=p["K"]; G=p["Gamma"]; delta=p["delta"]
    vol=4*np.pi*h**3/3
    n=len(x)
    need(x.shape==v.shape==spin.shape==(n,3) and z.shape==(n,) and c.shape==(n,4),"kernel shapes")
    need(abs(u)<=1 and np.all(np.abs(z)<=1),"unbounded drive or state")
    b,chi,eta,kappa=c.T
    r=h*np.exp(lam*z)
    F=np.zeros_like(x,dtype=float); T=F.copy()
    grad=vol*kappa*z
    potential=float(grad@z/2)
    dissip=0.
    ij=cKDTree(x).query_pairs(2*r.max()*(1+delta),output_type="ndarray")
    if len(ij):
        i,j=ij.T
        dx=x[j]-x[i]; d=np.linalg.norm(dx,axis=1)
        need(np.all(d>=1.4*h),"resolution fault: core separation")
        s=r[i]+r[j]; q=d/s; normal=dx/d[:,None]
        comp=np.maximum(1/q-1,0); a=-comp/q**2
        t=np.clip((q-1)/delta,0,1)
        B=(1-t*t)**2; Bprime=-4*t*(1-t*t)/delta
        k=K*h**3; coh=G*h**2*b[i]*b[j]
        potential+=float((.5*k*comp**2-coh*B).sum())
        deriv=k*a-coh*Bprime
        for side in (i,j):
            np.add.at(grad,side,-lam*r[side]*q*deriv/s)
        ai=dx*(r[i]/s)[:,None]; aj=ai-dx
        slip=v[j]+np.cross(spin[j],aj)-v[i]-np.cross(spin[i],ai)
        wn=(slip*normal).sum(axis=1)
        wt=slip-wn[:,None]*normal
        cn=.5*h*h*np.sqrt(p["rho"]*K)
        damp=(cn*np.minimum(wn,0)*(q<1))[:,None]*normal
        damp+=(-p["mu"]*k*a/s/np.sqrt((wt*wt).sum(axis=1)+p["epsilon"]**2))[:,None]*wt
        f=(deriv/s)[:,None]*normal+damp
        np.add.at(F,i,f); np.add.at(F,j,-f)
        np.add.at(T,i,np.cross(ai,damp));np.add.at(T,j,np.cross(aj,-damp))
        dissip=float((slip*damp).sum())
    drive=vol*chi*gamma*u
    dz=response(z,eta,vol,drive,grad)
    return dict(force=F,moment=T,rate=dz,energy=potential,loss=dissip,
                power=float(drive@dz),grad=grad,drive=drive)
def response(z,eta,vol,drive,grad):
    rate=(drive-grad)/(vol*eta)
    return np.where(((z>=1)&(rate>0))|((z<=-1)&(rate<0)),0.,rate)

def field(points,centers,widths,coefficients,bias):
    """Irregular radial basis; outputs occupancy score and four material fields."""
    need(np.all(widths>0) and coefficients.shape==(len(centers),5),"basis")
    output=[]
    for start in range(0,len(points),1024):
        r=np.linalg.norm(points[start:start+1024,None]-centers,axis=2)/widths
        output.append((np.maximum(1-r,0)**4*(4*r+1))@coefficients+bias)
    a=np.vstack(output)
    return a[:,0],np.array([0,0,.25,.5])+np.array([1,1,3.75,1.5])/(1+np.exp(-np.clip(a[:,1:],-50,50)))
