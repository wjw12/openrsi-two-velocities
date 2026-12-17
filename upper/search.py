"""Mixed phase polynomial search in homogeneous Bernstein coordinates."""
from math import comb
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import minimize
from multiprocessing import Pool

def basis(X,Y,r,m,a,b,k):
    Q=r+a*X+b*Y
    T=[]; TX=[]; TY=[]
    for j in range(m+1):
        for l in range(m+1-j):
            t=(a*X)**j*(b*Y)**l*r**(m-j-l)*comb(m,j)*comb(m-j,l)/Q**(m+k)
            T.append(t)
            TX.append(t*(j/X-(m+k)*a/Q+k))
            TY.append(t*(l/Y-(m+k)*b/Q+k))
    return np.concatenate([T,TX,TY],axis=1)

def grid(n,m,a=1,b=1,sw=0):
    nodes,w=roots_legendre(n)
    c,d=(13+np.array([-1,1])*np.sqrt(19))/30
    if sw:c,d=d,c
    z=d/c
    r,h=np.meshgrid((1+nodes)*.5,np.pi*(1+nodes)*.25)
    r=r.ravel(); h=h.ravel()
    X=(1-r)*np.cos(h)**2; Y=(1-r)*np.sin(h)**2
    w=np.outer(w,w).ravel()*np.pi*c/16
    C=basis(X,Y,r,m,1,1,0)
    E=basis(X,Y,r,m,a,b,1)
    I=basis(X,Y,r,m,a,b,2)
    u=X*r
    def cost(co):
        co=co.reshape(4,-1)
        A,ax,ay=np.split(co[0]@C,3); B,bx,by=np.split(co[1]@C,3)
        H,hx,hy=np.split(co[2]@E,3); K,kx,ky=np.split(co[3]@I,3)
        F=1+r*A; V=1+r*B
        G=2+A+B+2*X*(ax-2*A)+2*Y*(by-2*B)
        L=2*(ay-2*A-bx+2*B)
        J=2*(hx-H)-z*(K+2*Y*(ky-2*K))
        N=K+2*X*(kx-2*K)+2*z*(hy-H)
        den=X*F*F+r*H*H; e=V*V+u*K*K
        P=(F*G+H*J)/den; Q=(X*F*J-r*H*G)/den
        T=(-V*L+K*N)/e; S=(-V*N-u*K*L)/e
        f=w@(2*u*(P*P+T*T)+6*(Q*Q+S*S))
        gp=4*u*P/den; gq=12*Q/den; gd=-(gp*P+gq*Q)
        gt=4*u*T/e; gs=12*S/e; ge=-(gt*T+gs*S)
        gf=gp*G+gq*X*J+gd*2*X*F
        gh=gp*J-gq*r*G+gd*2*r*H
        gg=gp*F-gq*r*H; gj=gp*H+gq*X*F
        gv=-gt*L-gs*N+ge*2*V
        gk=gt*N-gs*u*L+ge*2*u*K
        gl=-gt*V-gs*u*K; gn=gt*K-gs*V
        def pull(M,t,tx,ty):return M@np.concatenate((w*t,w*tx,w*ty))
        da=pull(C,r*gf+(1-4*X)*gg-4*gl,2*X*gg,2*gl)
        db=pull(C,r*gv+(1-4*Y)*gg+4*gl,-2*gl,2*Y*gg)
        dh=pull(E,gh-2*gj-2*z*gn,2*gj,2*z*gn)
        dk=pull(I,gk-z*(1-4*Y)*gj+(1-4*X)*gn,2*X*gn,-2*z*Y*gj)
        return f,np.concatenate([da,db,dh,dk])
    return cost

def initial(m):
    return np.repeat([0.,0.,1.,0.],(m+1)*(m+2)//2)

def check():
    for sw in [0,1]:
        val=grid(24,2,sw=sw)(initial(2))[0]
        c=(13+(2*sw-1)*np.sqrt(19))/30
        exact=6*np.pi*(376/900)/c
        print('bubble',sw,val,exact)
        assert abs(val-exact)<1.e-6
        cost=grid(25,3,2,.7,sw)
        rng=np.random.default_rng(4341)
        q=initial(3)+.1*rng.standard_normal(40)
        _,g=cost(q)
        for i in range(3):
            z=rng.standard_normal(40); t=1e-6
            slope=(cost(q+z*t)[0]-cost(q-z*t)[0])/(2*t)
            print('direction',i,g@z,slope)
            assert abs(g@z-slope)<1e-5*max(1,abs(slope))

def optimize(args):
    m,n,a,b,sw=args
    cost=grid(n,m,a,b,sw)
    q=initial(m)
    k=len(q)//4
    result=minimize(cost,q,method='L-BFGS-B',jac=True,bounds=[(-.95,20)]*(2*k)+[(.05,20)]*k+[(-20,20)]*k,
                     options=dict(maxiter=1400,ftol=1e-13,gtol=1e-8,maxcor=32))
    q=np.round(result.x,7)
    val=grid(80,m,a,b,sw)(q)[0]
    label='-'.join(str(a) for a in args)
    print(label,'iters',result.nit,'opt',result.fun,'grid80',val,'min/max',np.min(q),np.max(q),flush=True)
    np.savetxt(label+'.txt',q.reshape(4,-1),fmt='%.7f')

if __name__=='__main__':
    check()
    cases=[(m,28,a,b,sw) for m in (1,2,3,4,5) for a,b,sw in ((1,1,0),(4,2,0),(1,1,1),(.6,2,1))]
    with Pool(4) as pool:pool.map(optimize,cases,chunksize=1)
