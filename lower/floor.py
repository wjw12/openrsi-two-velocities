"""Exact lower bound on the two-variable envelope. Standard Python 3."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

# dyadic endpoint grid and outward coefficient scale
L = 2**14
D = 10**10
GOAL = Q(4238, 1000)
SX, SY = Q(1174,1000), Q(2838,1000)
TMAX = 896

def pi_floor():
    def partial(n, x):
        return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n))
    # Machin identity and alternating arctangent sums.
    return 16*partial(12,Q(1,5))-4*partial(3,Q(1,239))

def sinh_bounds(z):
    assert 0 < z <= 7
    lo = sum(z**j/factorial(j) for j in range(1,44,2))
    hi = lo + z**45/factorial(45)/(1-z*z/(46*47))
    return lo,hi

def coefficients():
    r0, r1 = Q(435889894,10**8), Q(435889895,10**8)
    assert r0*r0 < 19 < r1*r1
    assert 131/(39*r1) > Q(7705,10000)
    speed = ((13-r1)/30,(13+r0)/30)
    a = [4*pi_floor()*c for c in speed]
    lines = [[],[]]
    for j in range(1,TMAX+1):
        t = Q(j,256)
        lo = sinh_bounds(t)[0]
        hi = sinh_bounds(2*t)[1]
        b = -int((-D)//(lo*lo))
        for k in (0,1):
            p = int((D*a[k]*2*t)//hi)
            lines[k].append((p*L,b))
    return lines

def verify():
    lines = coefficients()
    @lru_cache(None)
    def best(k,x):
        return max(lines[k], key=lambda pair:pair[0]-pair[1]*x)
    # Each tuple encodes an interval by integer endpoints divided by L.
    stack = [(0, 8*L, 0, 16*L, 0)]
    seen = depth = 0
    while stack:
        a,b,c,d,n = stack.pop()
        seen += 1
        depth = max(depth,n)
        if Q(a,L)/SX + Q(c,L)/SY > GOAL:
            continue
        p,q = best(0,(a+b)//2)
        r,s = best(1,(c+d)//2)
        def good(x,y):
            f,g = p-q*x,r-s*y
            cost = Q(x,L)/SX + Q(y,L)/SY
            return cost>GOAL or Q(9*f*g,4*(D*L)**2) > (GOAL-cost)**2
        if p>=q*b and r>=s*d and all(good(x,y) for x in (a,b) for y in (c,d)):
            # Geometric mean of two nonnegative affine functions is concave.
            continue
        if b-a <= 1 or d-c <= 1:
            raise ArithmeticError('unresolved box',a,b,c,d,L)
        e,h = (a+b)//2,(c+d)//2
        for x,z in ((a,e),(e,b)):
            for y,w in ((c,h),(h,d)):
                stack.append((x,z,y,w,n+1))
    print('verified J >=',GOAL,'boxes',seen,'max depth',depth)
    print('The proof bounds the infimum, without identifying an extremizer.')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions required')
    verify()
