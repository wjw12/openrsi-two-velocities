"""Rational certificate for the weighted sphere lower bound. Python 3.9+."""
from fractions import Fraction as Q
from math import isqrt, factorial
from functools import lru_cache
from floor import pi_floor

M = 112
R = 10**10
L = 2**14
BOUND = Q(459,100)

def ceil(x):
    return -(-x.numerator//x.denominator)

def moments():
    """Upper bounds for the mean denominator via cellwise Cauchy-Schwarz."""
    p = pi_floor()
    assert Q(3141592653589,10**12) < p < Q(22,7)
    # Uniform |Z| in [0,1] and uniform azimuth in a quadrant.
    angles = []
    for j in range(M):
        t = (2*j+1)*p/(4*M)
        sine = sum((-1)**k*t**(2*k+1)/factorial(2*k+1) for k in range(10))
        assert 0<=sine<=1
        # Midpoint curvature errors. 10^-12 covers arctan and sine remainders.
        width2 = Q(11,7*M)**2
        u = max(0,int(R*(sine**2 - width2/12-Q(1,R))))
        w = ceil(R*(sine**4 + width2/6+Q(1,R)))
        angles.append((u,w))
    out=[]
    for i in range(M):
        z=Q((i+1)**3-i**3,3*M**2)
        zz=Q((i+1)**5-i**5,5*M**4)
        l=int(R*z)
        a=ceil(R*(1-2*z+zz))
        t=int(R*(1-z))
        b=int(R*(z-zz))
        for u,w in angles:
            y=t*u//R
            yz=b*u//R
            out.append((R-l,y,a,R-2*y+(a*w+R-1)//R,R-l-y-yz))
    return out

def average(cells,p,q):
    a,b,c=4*p*p,q*q,4*p*q
    total=0
    for z,y,f,g,h in cells:
        radical=R*(a*f+b*g+c*h)
        # ceil of root rounded up even on exact squares.
        denom=3*q*R+6*p*z-(4*p+q)*y+isqrt(radical)+1
        assert denom>0
        total+=(4*q*R**2)//denom
    return Q(total,len(cells)*R)

def lines():
    low=Q(435889894,10**8)
    high=Q(435889895,10**8)
    assert low**2 < 19 < high**2
    areas=[4*pi_floor()*t/30 for t in (13-high,13+low)]
    cells=moments()
    tests={int(100000*Q(21,20)**i) for i in range(-72,103)}
    tests.update([227000,49000])
    result=[[],[]]
    for p in sorted(tests):
        t=Q(p,100000)
        mean=average(cells,t.numerator,t.denominator)
        for j in (0,1):
            result[j].append((int(R*areas[j]*mean)*L,ceil(R/t)))
    return result

def verify():
    coef=lines()
    @lru_cache(None)
    def best(i,x):
        return max(coef[i],key=lambda h:h[0]-h[1]*x)
    # x,y stand for squared norms multiplied by L.
    seen = depth = 0
    stack=[(0,8*L,0,8*L,0)]
    while stack:
        a,b,c,d,n = stack.pop()
        seen+=1
        depth=max(depth,n)
        if 3*Q(a+c,4*L)>BOUND:
            continue
        # Tangent lower bound on the diagonal cost via weighted AM-GM.
        t=Q(max(1,isqrt(R**2*(c+d)//(a+b))),R)
        u=Q(9,8)-3*t/8
        v=Q(9,8)-3/(8*t)
        p,q=best(0,(a+b)//2)
        r,s=best(1,(c+d)//2)
        def ok(x,y):
            gap=BOUND-(u*x+v*y)/L
            return gap<0 or Q(9*(p-q*x)*(r-s*y),4*(L*R)**2)>gap**2
        if p>=q*b and r>=s*d and all(ok(x,y) for x in (a,b) for y in (c,d)):
            continue
        if min(b-a,d-c)<=1:
            raise ArithmeticError('unresolved box',a,b,c,d,L)
        e,h=(a+b)//2,(c+d)//2
        stack.extend((x,y,z,w,n+1) for x,y in ((a,e),(e,b)) for z,w in ((c,h),(h,d)))
    print('mean grid',M,'lines per speed',len(coef[0]))
    print('verified J >=',BOUND,'boxes',seen,'max depth',depth)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    verify()
