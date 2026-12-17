"""Unbalanced arms. Independent odd x and y modes in both channels."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import roots_legendre
from multiprocessing import Pool
from search import basis

def make(n,m,sw,imag=0):
    a,w=roots_legendre(n)
    c,d=(13+np.array([-1,1])*np.sqrt(19))/30
    if sw:c,d=d,c
    b=d/c
    t,s=np.meshgrid(np.pi*a/2,np.pi*a/2)
    x=np.tan(t).ravel(); y=np.tan(s).ravel()
    r=1/(1+x*x+y*y)
    X=r*x*x;Y=r*y*y
    w=np.outer(w,w).ravel()*(np.pi**2*c/16)*(1+x*x)*(1+y*y)*r*r
    C,Cx,Cy=np.split(basis(X,Y,r,m,1,1,0),3,axis=1)
    Cx*=2*x*r; Cy*=2*y*r
    k=len(C)
    li=[]
    # Direct derivative of r^z x^p y^q P, divided by r²
    def jet(p,q,z):
        M=r**(z-2)*x**p*y**q
        xx=M*(Cx+(p/x-2*z*x*r)*C)
        yy=M*(Cy+(q/y-2*z*y*r)*C)
        return M*C*r,xx,yy
    def add(i,p,q,z):
        T,Z,Y=jet(p,q,z)
        li.append((i,T,Z,Y))
    add(0,1,0,2);add(1,0,1,2);add(2,0,0,1);add(3,1,1,2)
    add(0,2,0,2);add(1,1,1,2);add(2,1,0,2);add(3,0,1,2)
    if imag:
        add(3,0,0,1);add(2,1,1,2);add(3,1,0,2);add(2,0,1,2)
        add(0,1,1,2);add(1,0,2,2)
    Q=1/(r+X+Y/b**2)
    ld=len(li)*k+1
    A=np.zeros((ld,8,len(r)))
    for l,(i,T,Z,Y) in enumerate(li):
        z=A[l*k:l*k+k]
        ss=-1 if i==1 else 1
        z[:,i]=ss*T;z[:,4+i]=ss*Z;z[:,4+(i^1)]=(b if i>=2 else 1)*ss*(-1 if i%2 else 1)*Y
    A[-1,2]=x*Q;A[-1,3]=-y*Q/b;A[-1,6]=2*Q**2
    R=A.reshape(ld,-1)
    def cost(p):
        z=(p@R).reshape(8,-1)
        z[0]+=x;z[1]-=y;z[4]+=2
        grad=np.zeros_like(z)
        total=0
        for i in (0,1):
            U,V,G,H=z[i::2]
            den=U*U+V*V
            P=(U*G+V*H)/den
            T=(U*H-V*G)/den
            gp=4*P*w/den; gt=12*T*w/den; gd=-gp*P-gt*T
            grad[i]=gp*G+gt*H+2*gd*U
            grad[i+2]=gp*H-gt*G+2*gd*V
            grad[i+4]=gp*U-gt*V
            grad[i+6]=gp*V+gt*U
            total+=w@(2*P*P+6*T*T)
        return total,R@grad.ravel()
    return cost,k

def opt(arg):
    sw,imag,amp,seed=arg
    m=2
    cost,k=make(28,m,sw,imag)
    rng=np.random.default_rng(seed)
    x=np.zeros((8+6*imag)*k+1)
    x[:4*k]=np.loadtxt(f'{m}-28-1-1-{sw}.txt').ravel()
    x[-1]=amp
    x[4*k:-1]+=rng.normal(size=len(x)-4*k-1)*.08
    lower=[(-.95,9)]*(2*k)+[(.03,8)]*k+[(-10,10)]*(5*k)
    if imag:
        x[8*k:9*k]=.4
        lower+=[(.03,8)]*k+[(-8,8)]*(5*k)
    lower+=[(-2,2)]
    res=minimize(cost,x,jac=True,bounds=lower,method='L-BFGS-B',options=dict(maxiter=500,ftol=1e-11,maxcor=30))
    check=make(92,m,sw,imag)[0](res.x)[0]
    print(arg,res.nit,res.fun,check,res.x[-1],flush=True)
    np.savetxt(f'asym-{seed}.txt',res.x)
if __name__=='__main__':
    with Pool(4) as pool:
        pool.map(opt,[(sw,im,amp,i) for i,(sw,im,amp) in enumerate((a,b,c) for c in (0,.5,1.,1.5) for b in range(2) for a in range(2))],chunksize=1)
