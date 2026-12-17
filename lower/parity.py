"""Exact common-parity exclusion, using the affine scalar envelope from floor.py."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
from floor import coefficients, L, D, pi_floor

# The parameters tested below normalize H² and ||a||² without factors.
U=2**15
unit=10**8
def upper_root(x):
    assert x>=0
    return Q(isqrt(x.numerator*unit**2//x.denominator)+1,unit) if x else Q(0)
@lru_cache(None)
def forms():
    floors=coefficients()
    return [[(p//L,b) for p,b in lines] for lines in floors]
@lru_cache(None)
def lower(j,x):
    d,n=x.denominator,x.numerator
    best=max(p*d-b*n for p,b in forms()[j])
    return max(Q(0),Q(best,d*D))
def verify(cost,eps,splits=(Q(1),),tight=False):
    assert 0<cost<=24 and eps>=0 and all(0<t<=1 for t in splits)
    assert Q(578,1000)**2>Q(1,3)
    hi=Q(435889895,10**8)
    v=(13+hi)/(13-hi)
    g=Q(101,25)
    assert hi**2>19 and v**2<g and (v-1)/(v+1)<Q(336,1000)
    s=(g-1)**2/Q(48,100)-(1+2*g+Q(4,3))
    assert s**2<4*(g+2)*(g-Q(16,27))
    slow=4*pi_floor()*(13-Q(435889895,10**8))/30
    zoom=1 if cost<=12 else 2
    pending=[(0, 8*zoom*U, 0, 4*zoom*U, 0)]
    seen=depth=0
    def exclude(l,h,p,r):
        if l>2*cost/3:return True
        S=cost/3-l/2
        if p>S:return True
        A=upper_root(r)
        def residual(s):
            if not tight:return (s*A+upper_root(h/2))**2
            return s*s*r+Q(48,100)*h+Q(672,1000)*s*upper_root(r*h)
        E=lower(0,(A+eps)**2)
        G=lower(1,(upper_root(residual(1))+eps)**2)
        if (upper_root(S-p)+eps*Q(578,1000))**4<E*G:return True
        for t in splits:
            R=(upper_root(S-(1-t*t)*p)+eps)**2
            B=lower(0,((1-t)*A)**2) if t<1 else slow
            C=lower(1,residual(1-t))
            if R<min(B,C):return True
            if B<=R<C and R*(R-B)<E*(C-R):return True
            if C<=R<B and R*(R-C)<G*(B-R):return True
        return False
    while pending:
        a,b,c,d,n=pending.pop()
        seen+=1
        depth=max(depth,n)
        if exclude(Q(a,U),Q(b,U),Q(c,U),Q(d,U)):
            continue
        if min(b-a,d-c)<=1:
            raise ArithmeticError('unresolved box',a,b,c,d,U,cost,eps)
        m,k=(a+b)//2,(c+d)//2
        pending.extend((x,y,z,w,n+1) for x,y in ((a,m),(m,b)) for z,w in ((c,k),(k,d)))
    print('excluded A <=',cost,'for epsilon <=',eps,'boxes',seen,'depth',depth)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    verify(Q(47,4),Q(0))
    verify(Q(577,50),Q(1,100))
    split=(Q(1),Q(5,6),Q(3,4),Q(9,10))
    verify(Q(1217,100),Q(0),split,True)
    verify(Q(577,50),Q(51,1000),split,True)
    verify(Q(1063,100),Q(127,1000),split,True)
