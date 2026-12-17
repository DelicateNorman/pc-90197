"""Certified finite checks for the spheroid determinants; proofs use (12), not samples."""
from math import comb
from fractions import Fraction as Q
from flint import arb, ctx
ctx.prec = 512

def ball(q):
    return arb(q.numerator)/q.denominator

def leg(j):
    # Rodrigues coefficients of the same parity as j
    return {j-2*k: Q((-1)**k*comb(j,k)*comb(2*j-2*k,j),2**j)
            for k in range(j//2+1)}

def moments(c,n):
    if not c:
        v = [arb(2)/(2*k+1) for k in range(n+1)]
        return v,v
    x = ball(c)
    y = abs(x).sqrt()
    j = [2*(y.atan() if c>0 else y.atanh())/y]
    k = [j[0]/2 + 1/(1+x)]
    for i in range(n):
        j.append((arb(2)/(2*i+1)-j[i])/x)
        k.append((j[i]-k[i])/x)
    return j,k

def dot(poly, values, shift=0):
    return sum(ball(a)*values[(k+shift)//2] for k,a in poly.items())

def verify(A,B,C,D):
    return A>0 and A*D-B*C>0

size = 0
for aspect in [Q(1,7),Q(1,3),Q(3,4),Q(1),Q(4,3),Q(3),Q(7)]:
    first,second = moments(aspect-1,86)
    last = arb(1)
    for L in range(3,22):
        m = 2*L-2
        p,q = leg(m),leg(m+2)
        A,B = dot(p,first,m),dot(q,first,m)
        C,D = dot(p,second,m+2),dot(q,second,m+2)
        assert verify(A,B,C,D)
        assert not verify(A,B,-C,-D)
        assert not verify(A,B,A,B)
        basis = {2*k:(-1)**k*comb(L,k) for k in range(L+1)}
        t = ball(aspect)*dot(basis,second,2)/dot(basis,first)
        assert 0<t and t<last
        if aspect==1:
            assert t.contains(arb(1)/(2*L+3))
        if L==3:
            print("kappa",str(aspect),"t_3",t.str(14))
        last = t
        size += 1
print(size,"strict determinants and ratios; reversed and repeated rows rejected")

def moment(k,p):
    return sum(Q((-1)**i*comb(k,i),2*i+p+1) for i in range(k+1))
for j in range(3,101):
    a = moment(j-1,4)/moment(j-1,2)
    b = 2*moment(j,4)/moment(j,2)
    assert (a,b)==(Q(3,2*j+3),Q(6,2*j+5)) and b>a
print("tilt ratios from polynomial moments: 98 degrees")
