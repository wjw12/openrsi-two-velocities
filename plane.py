"""Anisotropic parity-constrained Dirac zero modes, numpy + scipy."""
import numpy as np
from scipy.optimize import minimize

slow,fast=(13-np.sqrt(19))/30,(13+np.sqrt(19))/30
original=[1.7557,1.1188,.021,.3413,5.8352,-.5154,0,0,0]
bubble=[1,0,0,1,1,0,0,0,0]

def grid(n):
    theta=(np.arange(n)+.5)*(np.pi/n)-np.pi/2
    t=np.tan(theta)
    return t[:,None],t[None,:],np.outer(1+t*t,1+t*t)*(np.pi/n)**2

def cost(par,mesh,c1=slow,c2=fast):
    c,a,d,k,m,b,f,g,l=par
    x,y,w=mesh
    s=x*x+y*y
    r=1/(1+s)
    # anisotropy decays at infinity, leaving an antiholomorphic tail
    h=(x*x-y*y)*r
    F=r+a*r**2+d*r**3+f*r**2*h+g*r**3*h
    Fx=2*x*(-r*r-2*a*r**3-3*d*r**4+f*r**3*(1-3*h)+g*r**4*(1-4*h))
    Fy=2*y*(-r*r-2*a*r**3-3*d*r**4+f*r**3*(-1-3*h)+g*r**4*(-1-4*h))
    z=1/(1+m*(x*x+k*y*y))
    H=c*(z+b*z*z+l*z**3)
    if np.min(F/r)<.01 or np.min(H/z)<.01: return 1e5
    Hz=-c*m*(z*z+2*b*z**3+3*l*z**4)
    X=x*F
    G=2*F+x*Fx+y*Fy
    J=2*x*Hz
    p=(X*G+H*J)/(X*X+H*H)
    q=(X*J-H*G)/(X*X+H*H)
    # Im(D W1) = x Fy-y Fx, divided by -yF
    po=4*x*(f*r**3+g*r**4)/F
    qo=-2*(c2/c1)*k*Hz/F
    return c1/4*np.sum(w*(2*(p*p+po*po)+6*(q*q+qo*qo)))

if __name__=='__main__':
    opt=minimize(cost,original,args=(grid(64),),method='L-BFGS-B',
                 bounds=[(.1,5),(-2,6),(-3,5),(.05,5),(.2,20),(-2,2),(-4,4),(-4,4),(-2,2)],
                 options=dict(ftol=1e-13,maxiter=500))
    print(opt.message)
    best=opt.x.round(7).tolist()
    print(best)
    print('bubble exact',6*np.pi*(fast*fast+slow*slow)/fast)
    for n in (160,320,640,1280):
        mesh=grid(n)
        print(n,cost(bubble,mesh,fast,slow),cost(original,mesh),cost(best,mesh))
