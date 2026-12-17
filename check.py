"""Independent six-site-control reconstruction, Gauss-Legendre integration."""
import numpy as np
from scipy.special import roots_legendre
Q=np.array([[1,-1,0],[1,1,-2]],float).T/np.sqrt([2,6])
c,R=np.linalg.eigh(Q.T@np.diag([.7,.4,.2])@Q)
B=Q@R
def field(t,X):
    x=t
    y=X/c[0]
    r=1/(1+x*x+y*y)
    h=(x*x-y*y)*r
    f=r+(-.3225185+.6221077*h)*r**2+(1.4347357+.4665601*h)*r**3
    z=1/(1+4.97287*(x*x+.4012992*y*y))
    return np.array([x*f,1.3440939*z*(1-.2184613*z-.1873693*z*z),-y*(f+1.5043997*r**2-1.2935787*r**3),x*0])
def direct(n):
    nodes,w=roots_legendre(n)
    a=np.pi/2
    t=np.tan(a*nodes)
    w=a*w*(1+t*t)
    t,X=np.meshgrid(t,t*c[0],indexing='ij')
    u,v=np.split(field(t,X),2)
    ut,vt=np.split(field(t+1e-20j,X).imag*1e20,2)
    ux,vx=np.split(field(t,X+1e-20j).imag*1e20,2)
    # D = partial_t + i c partial_X
    total=err=0
    for vec,rhs in [(u,ut-c[:,None,None]*vx),(v,vt+c[:,None,None]*ux)]:
        A=np.einsum('ji,jkl->klij',B,np.einsum('ja,akl->jkl',B,vec))
        b=rhs.transpose(1,2,0)[...,None]
        d=A.swapaxes(-1,-2)@np.linalg.solve(A@A.swapaxes(-1,-2),b)
        err=max(err,np.max(np.abs(A@d-b)))
        total+=np.sum(np.outer(w,w)*np.sum(d[...,0]**2,axis=-1))*c[0]/4
    print(n,total,err)
    assert err<1e-11 and abs(total-11.53867)<.001
for n in [320,640]: direct(n)
