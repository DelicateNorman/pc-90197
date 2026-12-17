"""High precision quadrature from the physical Hessians; does not use moments.py."""
import mpmath as mp
mp.mp.dps = 65

def evaluate(k,grid):
    # Recompute p=2,4,6,8,10 and j=p+2,...,p+8.
    total = {}
    for s,wt in grid:
        a,b,c=1-s*s+s*s/k,-2*s/k,1/k
        def seq(alpha):
            v=[a**alpha]
            for n in range(10):
                v.append(((alpha-n)*b*v[n]+(2*alpha+1-n)*c*(v[n-1] if n else 0))/((n+1)*a))
            return v
        g,h=seq(mp.mpf('-2.5')),seq(mp.mpf('-3.5'))
        def axial(Y):
            return (s*s*Y[p]-2*s*Y[p-1]+Y[p-2])/k
        P=[1,s]
        for n in range(1,18):
            P.append(((2*n+1)*s*P[n]-n*P[n-1])/(n+1))
        for p in range(2,11,2):
            phys=[(2*axial(g)-(1-s*s)*g[p])/(2*mp.sqrt(k)),
                  3*(1-s*s)*(4*axial(h)-(1-s*s)*h[p])/(4*mp.sqrt(k))]
            for j in range(p+2,p+9,2):
                for l in range(2):
                    key=(p,j,l)
                    scalar=wt*P[j]
                    left,right=total.get(key,(0,0))
                    total[key]=(left+scalar*phys[l],right+scalar*s**p*(k*s*s/(1+(k-1)*s*s))**(l+1)/2)
    errors=[]
    for (p,j,l),(left,right) in total.items():
        r=(j-p-2)//2
        right*=(-1)**r*mp.factorial(2*j-2*r)/(2**j*mp.factorial(r)*mp.factorial(j-r)*mp.factorial(p))
        errors.append(abs(left-right))
        if (p,j)==(2,4):
            assert min(abs(left+right),abs(left-right/2))>mp.mpf('1e-4')
            if k!=1:
                assert abs(left*mp.sqrt(k)-right)>mp.mpf('1e-4')
    return max(errors)

for count in [64,112]:
    x,w=mp.gauss_quadrature(count,'legendre')
    grid=list(zip(x,w))
    err=max(evaluate(mp.mpf(k),grid) for k in ('0.5','0.8','1','1.25','2'))
    print("65 digits; order",count,"200 checks; max discrepancy",mp.nstr(err,6))
    assert err<mp.mpf('1e-18')
print("sign, half factor and Jacobian controls rejected")
