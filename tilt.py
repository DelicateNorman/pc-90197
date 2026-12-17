"""Rank test (9) from direct spherical harmonic integration, for illustration."""
import numpy as np
from scipy.special import sph_harm_y
from numpy.polynomial.legendre import leggauss

def experiment(n):
    s,wt=leggauss(n)
    phi=np.arange(2*n)*np.pi/n
    s,phi=np.meshgrid(s,phi,indexing="ij")
    wt=np.broadcast_to(np.array(wt)[:,None],s.shape).ravel()*np.pi/n
    s,phi=s.ravel(),phi.ravel()
    x=np.sqrt(1-s*s)*np.cos(phi)
    def modes(j):
        return sph_harm_y(j,np.arange(-j,j+1)[:,None],np.arccos(s),phi)
    basis = [modes(j) for j in range(11)]
    least=1.
    for j in range(3,11):
        low=np.vstack(basis[:j]).conj()*wt
        high=basis[j].T
        for d in [0,.025,.3,-.4]:
            D=1+d*x*s
            a=(low*(s/D))@high
            b=(low*(s**3/D**2))@high
            spectrum=np.linalg.svd(np.vstack([a,b]),compute_uv=False)
            assert np.count_nonzero(spectrum<1.e-10)==(2 if d==0 else 0)
            if d:
                least=min(least,spectrum[-1])
            wrong=np.vstack([a, a])
            assert np.linalg.svd(wrong,compute_uv=False)[-1]<1.e-12
    return least
v1,v2=experiment(24),experiment(38)
print(f"tilted tests: minimum singular values {v1:.9g}, {v2:.9g}")
assert abs(v1-v2)<1.e-10 and v2>1.e-6
print("rank checks passed; at zero tilt and with duplicated first block two directions are missed")
