"""Compare physical kernels in ball coordinates against the ridge formulas.
Double precision quadrature; diagnostics, not a proof."""
import numpy as np
from numpy.polynomial.legendre import leggauss, Legendre
from math import factorial

def compare(k,n):
    s,wt=leggauss(n)
    # Q=|A(X e3-theta)|^2 with A=diag(1,1,1/sqrt(k))
    a,b,c=1-s*s+s*s/k,-2*s/k,1/k
    # Taylor coefficients of Q^(alpha) by Q Y'=alpha Q' Y
    def expansion(alpha):
        val=[a**alpha]
        for i in range(12):
            prev = val[i-1] if i else 0
            val.append(((alpha-i)*b*val[i]+(2*alpha+1-i)*c*prev)/((i+1)*a))
        return val
    g,h=expansion(-2.5),expansion(-3.5)
    def axial(Y,p):
        return (s*s*Y[p]-2*s*Y[p-1]+Y[p-2])/k
    maxerr=0
    D=1+(k-1)*s*s
    for p in range(2,11,2):
        # N_33 and 4th axial derivative of |x|/(8*pi).
        real1=(2*axial(g,p)-(1-s*s)*g[p])/(2*np.sqrt(k))
        real2=3*(1-s*s)*(4*axial(h,p)-(1-s*s)*h[p])/(4*np.sqrt(k))
        for j in range(p+2,p+9,2):
            poly=Legendre.basis(j)
            for power,r in enumerate((real1,real2),1):
                observed = np.dot(wt, r*poly(s))
                expected = (poly.deriv(p+2)(0)/factorial(p)
                            *np.dot(wt,s**p*(k*s*s/D)**power*poly(s))/2)
                maxerr=max(maxerr,abs(observed-expected))
                if p==2 and j==4:
                    assert abs(observed+expected)>1.e-4
                    assert abs(observed-expected/2)>1.e-4
                    if k!=1:
                        assert abs(observed*np.sqrt(k)-expected)>1.e-4
    return maxerr

for n in [80,152]:
    errors=[compare(k,n) for k in (.5,.8,1,1.25,2)]
    print(f"order {n}: 200 volume-kernel checks; max discrepancy {max(errors):.3g}")
    assert max(errors)<1.e-7
print("sign, half-factor and omitted volume Jacobian controls rejected")
