"""Potential for one unordered internal pair. No contact solver or exterior work here."""
import numpy as np
from .io import need

def potential(law,dx,z,b,p,directors=None,field=None):
    """Dimensionless energy only. Anisotropy needs unit directors, field needs two scalar states."""
    d=np.linalg.norm(dx);h=p["h"]
    need(d>=1.4*h and np.shape(z)==np.shape(b)==(2,),"invalid pair")
    z=np.asarray(z);b=np.asarray(b);K=p["K"];G=p["Gamma"];delta=p["delta"]
    lam=p["lambda"];r=np.full(2,h,dtype=float);extra=0.
    if law=="dilation":r=h*np.exp(lam*z)
    elif law=="affinity":b=b*(1+.5*z)/1.5
    elif law=="anisotropic":
        need(np.shape(directors)==(2,3) and np.allclose(np.linalg.norm(directors,axis=1),1.,rtol=0,atol=1e-8),"unit directors")
        r=h*np.exp(lam*z*(3*(np.asarray(directors)@(dx/d))**2-1)/2)
    elif law=="elastic":K=K*np.exp(.5*z.sum())
    elif law=="field":
        need(np.shape(field)==(2,) and np.isfinite(field).all(),"two field values")
        r=h*np.exp(lam*np.tanh(field))
        extra=.5*h**3*max(0.,1-d/(4*h))**4*(field[0]-field[1])**2
    else:raise ValueError("unknown law")
    q=d/r.sum()
    A=.5*max(0.,1/q-1)**2
    B=(1-np.clip((q-1)/delta,0,1)**2)**2
    return float(K*h**3*A-G*h**2*b.prod()*B+extra)

def site_energy(law,z,kappa,h,field=None):
    w=kappa*z*z/2
    if law=="field":
        need(field is not None and np.isfinite(field),"missing field")
        w+=(field-z)**2/2
    return float(4*np.pi*h**3/3*w)

def conservative(law,dx,z,b,p,directors=None,field=None):
    """Internal conservative pair force on i, two torques and energy derivatives.
    dx = x_j - x_i. Scatter the opposite force to j. Add the on-site terms separately.
    No friction, fixture, drive, state update or integrator is implicit here.
    """
    energy=potential(law,dx,z,b,p,directors,field)
    d=np.linalg.norm(dx);n=dx/d;h=p["h"];lam=p["lambda"];delta=p["delta"]
    z=np.asarray(z,float);b=np.asarray(b,float)
    r=np.full(2,h,dtype=float);dr=np.zeros(2);drpsi=np.zeros(2)
    K=p["K"];bp=b;torque=np.zeros((2,3))
    if law=="dilation":
        r=h*np.exp(lam*z);dr=lam*r
    elif law=="affinity":bp=b*(1+.5*z)/1.5
    elif law=="anisotropic":
        a=np.asarray(directors,float);cosine=a@n
        g=(3*cosine**2-1)/2
        r=h*np.exp(lam*z*g);dr=lam*r*g
    elif law=="elastic":K=K*np.exp(.5*z.sum())
    elif law=="field":
        psi=np.asarray(field,float);u=np.tanh(psi)
        r=h*np.exp(lam*u);drpsi=lam*r*(1-u**2)
    s=r.sum();q=d/s;w=np.clip((q-1)/delta,0.,1.)
    B=(1-w*w)**2;Bprime=-4*w*(1-w*w)/delta
    comp=max(0.,1/q-1)
    G=p["Gamma"]*h**2
    du=-K*h**3*comp/q**2-G*bp.prod()*Bprime
    gradz=-du*q*dr/s
    gradpsi=-du*q*drpsi/s
    radial=du/s
    if law=="anisotropic":
        coeff=-du*q/s*3*lam*r*z*cosine
        angular=coeff@a
        tangent=(angular-n*(angular@n))/d
        torque=-np.cross(a,coeff[:,None]*n)
    else:tangent=np.zeros(3)
    if law=="affinity":gradz-=G*B*(b/3)*bp[::-1]
    if law=="elastic":gradz+=.25*K*h**3*comp**2
    if law=="field":
        l=max(0.,1-d/(4*h));gap=psi[0]-psi[1]
        radial-=.5*h**2*l**3*gap**2
        gradpsi+=h**3*l**4*gap*np.array([1.,-1.])
    return dict(energy=energy,force_i=radial*n+tangent,torques=torque,grad_z=gradz,grad_field=gradpsi)
