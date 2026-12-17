---
title: "Single-loading stability near spheroids and generic ellipsoids"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90197 · partial solution"
---

# The result

Consider exactly the homogeneous isotropic whole-space inclusion problem of [P]. Thus $\mu>0$, $3\lambda+2\mu>0$, the fixed transformation stress is $S=a I+d ee^T$, $|e|=1$, $d\ne0$, and
$$
 \operatorname{div}\big(2\mu\varepsilon(u)+\lambda\operatorname{div}(u) I
                 - S\chi_\Omega\big)=0,\qquad
 u\in L^6,\quad Du\in L^2,\qquad
 \varepsilon(u)=\operatorname{sym} Du .
$$
Use $e=e_3$ by choice of axes. Define
$$
 t=\frac{a\mu}{(\lambda+\mu)d},\qquad
 R(\Omega)=\frac{\mu}{|d|}\left(\frac1{|\Omega|}\int_\Omega
   |\varepsilon(u)-\langle\varepsilon(u)\rangle_\Omega|^2\right)^{1/2}.
$$
Here $\langle\cdot\rangle_\Omega$ denotes the volume average. Only one measurement of strain in the inclusion is used. Write $B$ for the unit ball and $E=b_0+A_0 B$, $\det A_0>0$, for a fixed ellipsoid. Near $E$ use small $C^4$ radial graphs in reference ball coordinates. Normalize by fitting a nearby ellipsoid:
$$
 \Omega=b+A D_h,\qquad
 D_h=\{r\theta:0\le r<1+h(\theta),\ \theta\in S^2\},
 \qquad h_0=h_1=h_2=0 .
 \tag{1}
$$
Here $h_j$ denotes the degree $j$ spherical harmonic component. Use $A=A_0 C$ with $C$ symmetric positive definite near the identity. All norms of $h$ below are on the sphere.

**Theorem.** In each statement there is a sufficiently small neighborhood and a constant $K$ independent of $\Omega$ there. Material and stress are fixed.

1. **All aligned spheroids**, of arbitrary finite positive aspect ratio. Write $A_0$ as a positive multiple of $\operatorname{diag}(1,1,\kappa^{-1/2})$, $\kappa>0$, and put $D(s)=1+(\kappa-1)s^2$. For $t\ne0$ we have
$$
 \|h\|_{H^{1/2}}\le K R(\Omega)
 \quad\text{unless}\quad
 t=t_L=\kappa\frac{\int_{-1}^1 s^2(1-s^2)^L/D(s)^2\,ds}
                        {\int_{-1}^1 (1-s^2)^L/D(s)\,ds}
 \quad\text{for some }L\ge3.
 \tag{2}
$$
At any such ratio,
$$
 \|h-h_L\|_{H^{1/2}}+\|h_L\|_2^2\le K R(\Omega).
 \tag{3}
$$
In particular there is still rigidity. The resulting exponent $1/2$ in $\|h\|_{H^{1/2}}\le K' R^{1/2}$ is optimal. **The perturbed inclusion need not have any symmetry.**

2. **Generic ellipsoids.** For each fixed axis $e$, outside a countable union of proper real analytic zero sets in the positive definite shape matrices $A_0 A_0^T$, the linear bound in (2) holds for **every** fixed $t\ne0$. This is a full-measure residual set independent of $t$. No exceptional stress ratios are needed there.
3. **Every ellipsoid at $t=0$.** We have $\|h\|_{H^{-1/2}}\le K R(\Omega)$. On aligned spheroids no larger Sobolev index works in this linear estimate.

Thus in all three cases uniform strain implies an ellipsoid. The estimates are local; there is no claim about arbitrary Lipschitz inclusions. Constants need not be uniform as $t\to0$ or as aspect ratios degenerate. In fact for $t$ restricted to a compact subset of $\mathbb R\setminus\{0\}$ and fixed Lamé parameters, one can take a common neighborhood for rigidity in parts 1 and 2, as explained below.

Our proposal [P] gave qualitative local results at a sphere and, with possible exceptional stress ratios, at general ellipsoids. We recall its potential and mode calculations to make the proof self-contained. The new ingredients include a norm estimate using interior regularity, a simultaneous rank test independent of the ratio, a way to remove the infinite tail in the quadratic obstruction and a strict resolvent inequality for all aspect ratios.

# From strain to two potentials

Use the Fourier convention $\partial_j\mapsto i\xi_j$. With $\chi=\chi_\Omega$, define $N,P$ by multipliers $|\xi|^{-2},\xi_3^2|\xi|^{-4}$ on $\chi$. Put $W=P-tN$, $\beta=(\lambda+\mu)/(\lambda+2\mu)\in(0,1)$. Inverting the longitudinal and transverse stiffnesses gives
$$
 \mu u/d=\beta\nabla W-e_3\partial_3 N .
$$
This gives the unique energy solution by Plancherel, Sobolev and coercivity. Compare [Y, (1)–(9)] with an opposite Newton-potential convention. Use the field
$$
 F=(\nabla\partial_3 N,D^2W).
$$
On $\Omega$ this is an affine function of $\mu Du/d$. Indeed the skew part determines $N_{13},N_{23}$, and
$\mu\operatorname{div}u/d=(\beta-1)N_{33}+\beta t$ there since $\Delta N=-1$, $\Delta P=N_{33}$. The displacement identity then determines $D^2W$. Conversely $F$ determines the scaled gradient.

Consequently the $L^2$ distance of $F$ from constants on $\Omega$ is comparable to $R(\Omega)$. Here volumes are bounded above and below and we use Korn's inequality modulo skew matrices after subtracting an affine displacement. For uniformity, subtract from any displacement its full average gradient times $x$. Pull back the remainder to $E$ by a map with derivative uniformly close to $I$. Its pulled-back gradient has mean bounded by $o(1)$ times its $L^2$ norm by change of variables, and the symmetric gradient changes by at most such an error as well. Apply fixed-domain Korn modulo constant skew matrices (the mean skew part minimizes the error) and absorb. Such maps follow directly by a radial graph cutoff.

For (1), vary the translation and symmetric $C$ in the reference coordinates and project the new radial error onto degrees zero through two. At the ball the derivative in a translated center $v$ and symmetric increment $M$ is $-v\cdot\theta-\theta^TM\theta$, an isomorphism onto the nine dimensions. The implicit function theorem applies to these nine integrals by transverse radial intersection. The resulting $h$ tends to zero in $C^4$ by differentiation of the radial intersection equation, and the parameters tend to $b_0,A_0$. This also fixes the normalization uniquely nearby.

# A shape estimate with two different norms

In coordinates $b+A x$ call the field $F_A(h)$. Its entries have degree-zero multipliers on $\chi_{D_h}$:
$$
 -p z/D,\qquad -p p^T (z^2/D-t)/D,\qquad
 p=A^{-T}\xi,\quad z=p_3,\quad D=|p|^2 .
 \tag{4}
$$
Let $T_A h$ be the same multipliers applied to $h\,dS$ on the unit sphere, restricted to $B$. We suppress $t$. The unperturbed field $F_A(0)$ is constant in $B$, as also follows from the plane formula below. For $A$ in a compact neighborhood of $A_0$, there is a map $\Phi_h:B\to D_h$ uniformly close to the identity in Lipschitz norm with
$$
 \|F_A(h)\circ\Phi_h-F_A(0)-T_A h\|_{L^2(B)}
      \le C \|h\|_{H^{9/4}}\|h\|_{H^{1/2}},
 \qquad
 \|T_A h\|_{L^2(B)}\le C\|h\|_{H^{1/2}}.
 \tag{5}
$$

Here are details, refining the energy argument of [P]; compare the coordinate approach of [N] for dilatational loading. Extend $h(\theta)\theta$ componentwise by harmonic extension inside the ball and decaying harmonic extension outside, multiplying by a fixed smooth radial cutoff supported in $1/2<|x|<2$, equal to one near the sphere. Denote this continuous vector field by $V$. Then
$$
 \|DV\|_2\le C\|h\|_{H^{1/2}},\qquad
 \|DV\|_\infty\le C\|h\|_{H^{9/4}} .
$$
Indeed the radial powers in degree $j$ are $r^j,r^{-j-1}$ with total Dirichlet energy proportional to $(2j+1)$ times squared boundary norm. The gradients in each degree are bounded by $C(1+j)^{3/2}$ times its boundary norm by the addition theorem and its differentiated version (the sum of squared tangential gradients of a degree basis is constant by rotation and integrates to $j(j+1)$ times the dimension). Sum by Cauchy–Schwarz and use boundedness of multiplication by a coordinate on these Sobolev spaces. The map $\Phi_h=I+V$ is bi-Lipschitz for small data and maps $B$ onto $D_h$.

Use $J=A(I+DV)$, $v(x)=\mu u(b+A\Phi_h(x))/d$. In the gradient energy space the weak equation is
$$
 \int_{\mathbb R^3}(\mathcal C:\operatorname{sym}(Dv J^{-1})):
      \operatorname{sym}(Dw J^{-1})\det J
  =\int_B (S/d):\operatorname{sym}(Dw J^{-1})\det J ,
$$
with $\mathcal C$ the elasticity tensor divided by $\mu$. Coercivity is uniform by change of variables and whole-space Korn. All coefficients are smooth in $DV$ with bounded derivatives through order two.

For the reference solution $v_0$ we need $\|Dv_0\|_\infty\le C$ on the cutoff annulus, on both sides. Each degree-zero field here has a kernel consisting of a multiple of $\delta_0$ and an even, homogeneous degree $-3$ principal value kernel of mean zero on the sphere. Indeed before the linear change these are second derivatives of $1/(4\pi |x|)$ and fourth derivatives of $-|x|/(8\pi)$ up to signs. Their classical kernels have zero annular integral by the divergence theorem and homogeneity of the preceding derivative. The principal value and the distribution agree off zero and differ by a homogeneous point term. An invertible linear change preserves the annular cancellation by radial integration and the bounds are uniform. To integrate against $\chi_B$, at a point distance $d_0$ from the sphere, shells of radius $r<d_0$ give zero. On $d_0\le r\ll1$ the angular cap differs from a hemisphere by area $O(r+d_0/r)$, by the equation of the sphere. The hemisphere integral vanishes by evenness. Integration in $dr/r$ gives a uniform bound, and larger radii are harmless.

Write the weak equation as $B_h v=\ell_h$, and put
$B_0 v_1=\ell'_0[h]-B'_0[h]v_0$. Testing gives $\|Dv_1\|_2\le C\|DV\|_2$ by the bounded reference gradient. The residual of $v_0+v_1$ has dual norm at most $C\|DV\|_\infty\|DV\|_2$: the quadratic coefficient errors acting on the background use $\||DV|^2\|_2$, and $(B_h-B_0)v_1$ uses the sup norm times $\|Dv_1\|_2$. Coercivity and the identical product estimates in $DvJ^{-1}$ give the claimed remainders for the pulled-back field.

On each compact subset of $B$ the derivative at fixed observation points is $T_A h$ by direct shell integration, since the varying shell stays away from that subset. The observation shift adds zero at first order because the reference field is constant. This identifies the energy derivative almost everywhere, proving (5), initially on smooth data and then by the estimates. In particular $T_A$ is bounded from $H^{1/2}$ to ordinary $L^2$.

# Degree separation and the half-order gain

Let $\sigma$ be probability measure on $S^2$, $Z_j$ the Legendre polynomial with $Z_j(1)=1$, $\Pi_j$ harmonic projection, and $L^2_w$ the probability norm on $B$ with weight proportional to $1-|x|^2$. For one entry with symbol $m$, the plane calculation of [P] gives
$$
 T_m f_j(x)=-\int Z_j''(\omega\cdot x)m(\omega) f_j(\omega)\,d\sigma(\omega)
 \tag{6}
$$
on a degree $j$ input. In fact the inverse Fourier kernel is $-(2\pi)^{-1}\int m(\omega)\delta''(\omega\cdot x)d\sigma(\omega)$ by even polar inversion. The sphere layer sliced at $\omega\cdot y=s$ has density $2\pi Z_j(s) f_j(\omega)$ by circular averaging for $|s|<1$; only this interval enters. For a ball volume instead the slice is $\pi(1-s^2)$, proving constancy.

Projection of uniform probability on $S^6\subset\mathbb R^7$ to the first three coordinates gives the stated ball weight. The ridges $Z_j''=3C_{j-2}^{5/2}$ lift to harmonics of degree $j-2$ there, with directions padded by zeros. Thus $T_m f_j$ is a polynomial of degree at most $j-2$ orthogonal to all lower degrees in $L^2_w$. The addition theorem on $S^6$ gives the inner product of two ridges as $15 Z_j''(\omega\cdot\eta)/(2j+1)$ (the degree $n$ dimension is $(2n+5)C_n^{5/2}(1)/5$).

Twice telescoping $Z_{k+1}'-Z_{k-1}'=(2k+1)Z_k$ gives the Legendre expansion of $Z_j''$. Using the addition theorem on $S^2$ then yields
$$
 \|T_m f_j\|_w^2=\frac{15}{2j+1}
 \sum_{k=j-2,j-4,\ldots\ge0}
 \frac{(j-k)(j+k+1)}2\,\|\Pi_k(m f_j)\|_2^2 .
$$
The weights including the prefactor are bounded below uniformly. For $j\ge3$ it follows that $\|T_A f_j\|_w$ dominates
$$
 \|\Pi_{\le j-1}(z f_j/D)\|_2+
 \|\Pi_{\le j}((z^2/D-t)f_j/D)\|_2 ,
 \tag{7}
$$
and vanishes exactly when (7) does. Indeed in (4) one can replace the free factors $p_i$ by $\omega_i$ through invertible output-index changes. For functions $q$ of parity $b\bmod 2$, $b\ge1$,
$\|\Pi_{\le b}q\|^2\le3\sum_i\|\Pi_{\le b-1}(\omega_i q)\|^2$.
Only degree $b$ loses a fraction; its retained fraction is $b/(2b+1)$, since the lowering part for a solid harmonic $H_b$ is $\partial_i H_b/(2b+1)$ and the summed derivative norms squared equal $b(2b+1)\|H_b\|^2$. Orthogonality after summing follows from $\sum\omega_i^2=1$. Apply this once and twice respectively.

**Interior estimate.** For inputs starting at degree three,
$$
 \sum_{j\ge3}(1+j)\|T_A h_j\|_w^2
 \le C \inf_{\text{constant }c}\|T_A h-c\|_{L^2(B)}^2 .
 \tag{8}
$$
To prove it, take one entry $U$ of $T_A h-c$. It solves the square of a constant-coefficient elliptic second-order equation in $B$, since multiplying (4) by $D^2$ gives polynomials and the data are supported on the sphere. More precisely the fourth-order operator has symbol $D^2$. For a ball of radius $r$ whose double lies inside, we have
$$
 \|\nabla U\|_{L^2(B_r)}\le C r^{-1}\|U\|_{L^2(B_{2r})}.
$$
This is the interior estimate by rescaling. Alternatively, reduce by a bounded linear change to biharmonicity. A smooth radial averaging kernel of unit mass with zero second moment at scale comparable to $r$ reproduces biharmonic functions (their spherical means are affine in squared radius by the harmonic mean value property for the Laplacian). Differentiate the convolution and use the $L^1$ derivative bound. Choose the scale sufficiently small for the linear change.

Partition $B$ smoothly into strips $1-|x|\asymp2^{-k}$, $k\ge0$, including a core for $k=0$, with derivatives of the cutoffs bounded by $C2^k$. Write $U=\sum U_k$ accordingly. Let $a_k$ be its ordinary $L^2$ norm on slightly enlarged strips of bounded overlap, so $\sum a_k^2\le C\|U\|_2^2$. On lifting each piece to $S^6$,
$$
 \|U_k\|_{L^2(S^6)}\le C2^{-k/2}a_k,\qquad
 \|U_k\|_{H^1(S^6)}\le C2^{k/2}a_k .
$$
The second estimate uses the preceding interior bound on a bounded-overlap cover at strip scale and the fact that the tangential gradient of a lift is bounded by the Euclidean gradient. Both estimates use the ball weight.

Project on $S^6$ to degrees with $1+\text{degree}\in[2^m,2^{m+1})$. By taking the better of the two bounds and the spherical eigenvalue formula, $2^{m/2}$ times the projected norm of $U_k$ is at most $C 2^{-|m-k|/2}a_k$. The discrete convolution inequality shows the lift of $U$ has $H^{1/2}$ norm bounded by $C\|U\|_{L^2(B)}$. Its positive-degree components are exactly the lifts of the entries of $T_A h_j$ by (5), (6) and density; constants affect only degree zero. This proves (8).

# The linear tests

Use $z=v\cdot\omega$, $D=\omega^TM\omega$ on the frequency sphere. The following bounds are uniform near any fixed $A_0$.

* For $t=0$ pairing the second term of (7) with a unit input $f_j$ gives a lower bound $c\|z f_j\|_2^2\ge c'/(2j+3)$. For the last inequality rotate to the direction of $v$; in azimuthal mode $m$ the squared raising coefficient of multiplication by $\omega_3$ is $((j+1)^2-m^2)/((2j+1)(2j+3))$ by the associated Legendre recurrence.
* For $t$ near any fixed nonzero value, (7) on unit inputs is bounded below by a positive constant in all sufficiently large degrees. Otherwise along a sequence $j\to\infty$ with (7) tending to zero, pair the first term before taking its norm with $v\cdot\nabla H_j$, using the real solid harmonic extension $H_j$ of the input. This has norm $O(j)$. Integration by parts gives
$$
 \int\frac{zf_j}{D}v\cdot\nabla H_j
 =(j+\tfrac12)\int\frac{z^2 f_j^2}{D}
 -\frac{|v|^2}2\int\frac{f_j^2}{D}
 +\int\frac{z(v\cdot M\omega) f_j^2}{D^2}.
$$

Indeed $v\cdot\nabla H_j=jzf_j+\nabla_S z\cdot\nabla_S f_j$ and $\Delta_S z=-2z$. Dividing by $j$ forces $\int z^2 f_j^2/D\to0$. Pairing the second projection with $f_j$ contradicts $|t|$ bounded below. It suffices to treat real inputs throughout. For finitely many remaining degrees, a positive lower bound holds by continuity near any parameter pair with no kernel in those degrees.

**Aligned spheroid.** Ignore the common scale of $A_0$ and put $s=\omega_3$, $w=\omega_1+i\omega_2$. The first test in (7) has kernel precisely the real span of $\operatorname{Re}w^j,\operatorname{Im}w^j$. They belong by azimuthal frequency. To see the upper bound two, the projection of $z f_j/D$ to degree $j-1$ alone is onto. Indeed if a degree $j-1$ solid harmonic $G$ is in the adjoint kernel write $zG=K+DQ$ with $K$ harmonic of degree $j$ and $Q$ homogeneous of degree $j-2$. Such splitting follows from dimensions and the fact that a harmonic $DQ$ would be orthogonal to $Q$ on the sphere, forcing $Q=0$. Testing against $K$ gives $\int K^2/D=0$. Then the positive definite ternary quadratic $D$ divides $zG$, hence divides $G$ by irreducibility, again impossible for a nonzero harmonic. The dimension difference is two.

On this kernel only degree $j$ and azimuthal orders $\pm j$ can contribute to the second projection. It vanishes precisely for $t=t_j$ of (2). These ratios strictly decrease with $j$: the expectation of $\kappa s^2/D(s)$ under density proportional to $(1-s^2)^j/D(s)$ strictly decreases on reweighting by $1-s^2$ (strictly negative covariance). In particular at most one degree is missed.

**Simultaneous generic test.** A necessary condition for a kernel at *any* $t$ is
$$
 \Pi_{\le j-1}(z f_j/D)=
 \Pi_{\le j-1}(z^3 f_j/D^2)=0.
 \tag{9}
$$
Test the second part of (7) against $z$ times a polynomial of degree at most $j-1$ and use the first part. For a fixed $j$ the Gram determinant of the map in (9) is real analytic in $A_0$ by compact integration, and unchanged under right orthogonal changes of ball coordinates. In particular we can evaluate it analytically on positive definite shape matrices by the positive square root.

It is not identically zero. Use $p=(\omega_1+\delta s/2,\omega_2,\sqrt{1-\delta^2/4}\,s)$ so $D=1+\delta s\omega_1$ and one may replace $z$ by $s$ in (9). If kernels existed along nonzero $\delta\to0$, take real unit inputs $f_\delta$ converging along a subsequence to $f=\operatorname{Re}(c w^j)$ with $c\ne0$ by the first test at zero. Put $q=\bar w^{j-1}$. For every degree $j$ input $g$ one has
$$
 \int g s^3 q=\alpha\int g s q,\qquad
 \alpha=\frac3{2j+3},
$$
since only the mode proportional to $s w^{j-1}$ contributes. Subtract $\alpha$ times the first test against $q$ from the second, divide by $\delta$ and pass to the limit. The constant term cancels for each $f_\delta$ without differentiating it. This yields
$$
 \alpha\int f s^2\omega_1 q=2\int f s^4\omega_1 q.
$$
But the first integral without $\alpha$ is nonzero, and the right side divided by it is $6/(2j+5)\ne\alpha$. Indeed azimuthal averaging of $f\omega_1 q$ gives $c(1-s^2)^j/4$ for $j\ge3$, and
$\int s^4(1-s^2)^k ds/\int s^2(1-s^2)^k ds=3/(2k+5)$ on $[-1,1]$ by parts. Thus the determinant is nonzero for sufficiently small nonzero tilts at each fixed degree. The exceptional union over $j$ is null and meagre by the real analytic zero-set theorem. The roles of the quantifiers matter: the small tilt used to test a determinant need not work simultaneously in every degree.

# Passing to nonlinear estimates

All constants below can be taken locally uniform in $A$ and, in the nonzero cases, in $t$ near its reference value. Put $R=R(\Omega)$ and $B_h^*=\|h\|_{H^{9/4}}\|h\|_{H^{1/2}}$. By (5), taking distance from constants gives
$$
 \inf_c\|T_A h-c\|_{L^2(B)}\le C(R+B_h^*).
$$
Use (8) and the degree bounds (7). At $t=0$ the result is
$\|h\|_{H^{-1/2}}\le C(R+B_h^*)$. Interpolation gives
$B_h^*\le\|h\|_{H^{-1/2}}\|h\|_{H^{13/4}}$,
so the second term can be absorbed for small $C^4$ data. Here and below use squared spectral weights $(1+j(j+1))^s$ in $H^s$. If $t\ne0$ and there are no missed degrees, the same estimate holds with $H^{1/2}$ on the left, giving the claimed linear bound immediately.

At an aligned resonance $t_L$, omit the whole degree $L$, writing $g=h-h_L$, $\epsilon=\|h_L\|_2$. Thus
$$
 \|g\|_{H^{1/2}}\le C(R+B_h^*),\qquad
 B_h^*\le C_L\epsilon^2+o(1)\|g\|_{H^{1/2}} .
$$
In the second bound the only problematic mixed product is controlled by
$\epsilon\|g\|_{H^{9/4}}\le(\epsilon^2+\|g\|_{H^{1/2}}\|g\|_{H^4})/2$.
Consequently $\|g\|_{H^{1/2}}\le C(R+\epsilon^2)$.

Suppose (3) fails in arbitrarily small neighborhoods with unbounded ratio, allowing $t\to t_L$. The last bound implies that along such a sequence $\epsilon>0$ and $R=o(\epsilon^2)$. Pass to a subsequence with
$$
 h_L/\epsilon\to H,\qquad g/\epsilon^2\rightharpoonup G
 \quad\text{in } H^{1/2}.
$$
The first convergence is strong in every norm by finite dimension. Since the degree $L$ output has weighted norm $O(\epsilon^2)$ by (8), $T_0 H=0$, where from now on $T_0$ denotes $T_{A_0}$ at **the resonant ratio**. Hence
$H=\operatorname{Re}(c w^L)$, $c\ne0$.

**Removing the tail.** We claim that in the open ball
$$
 T_0 G-\tfrac12(1+x\cdot\nabla)T_0(H^2)
 \quad\text{is a polynomial of degree at most }L-2 .
 \tag{10}
$$
In fact on compact subsets expansion at fixed observation points gives, with $T_A$ using the current ratio,
$$
 F_A(h)-F_A(0)
  = T_A h-\tfrac12(1+x\cdot\nabla)T_A(h^2)
    +O_{\rm loc}(\|h\|_\infty\|h\|_2^2).
$$
For a classical kernel $K_A$ in (4) the signed shell integrand is $r^2 K_A(x-r\theta)=r^{-1} K_A(x/r-\theta)$. Taylor expansion in $r$ at one gives this formula, uniformly on compact sets separated from the shell. These points lie in the measured interior eventually; by the strain bound the left side differs from a constant by $o(\epsilon^2)$ there in $L^2$.

Divide by $\epsilon^2$. The terms $T_A h_L/\epsilon^2$ are polynomials of degree at most $L-2$ by (6), so disappear modulo that finite-dimensional closed space of distributions. The remaining linear term converges to $T_0 G$ against compactly supported tests by smooth kernels on the sphere and weak convergence. In the quadratic term $h^2/\epsilon^2\to H^2$ in $L^1$, giving (10). In particular no bound on $(A-A_0)/\epsilon$ or $(t-t_L)/\epsilon$ is required.

As $H^2$ has degree at most $2L$, (10) makes $T_0 G$ a polynomial of degree at most $2L-2$. The weighted orthogonality in (6), boundedness in (5) and injectivity above $L$ imply $G_j=0$ for every $j>2L$. This is essential: for a nonspherical spheroid the rational multipliers need not kill high degrees in a derivative test at a point.

**Two orders at the center.** For even $p>L-2$ take $\partial_3^p$ of (10) at zero, in ball coordinates. It gives
$$
 \partial_3^p T_0\left(G-\tfrac{p+1}{2}H^2\right)(0)=0.
 \tag{11}
$$
By (4), with $c_*=\kappa-1>-1$, two linear combinations of the entries have symbols
$$
 s^2/(1+c_*s^2),\qquad s^4/(1+c_*s^2)^2 .
$$
Use the axial entries, scaling away nonzero factors and adding a multiple of the first to remove $t_L$.

Put $m=p+2$. For input $f$ in (11), only its azimuthal average $\sum b_j Z_j(s)$ matters. Formula (6) gives two zero sums with columns
$$
 b_j Z_j^{(m)}(0)
 \begin{pmatrix} I_j(c_*)\\ -I'_j(c_*)\end{pmatrix},
 \qquad
 I_j(c)=\int_{-1}^1\frac{s^m Z_j(s)}{1+c s^2}\,ds ,
 \qquad j=m,m+2,\ldots,2L .
$$
The Legendre derivatives in columns $m,m+2$ are nonzero by their leading and next-to-leading coefficients.

**Strict determinant.** For each even $m\ge2$ and $c>-1$,
$$
 I_m(c)\ne0,\qquad (I_{m+2}/I_m)'(c)<0 .
 \tag{12}
$$
Set $y=s^2$, $n=m/2$. The polynomial $Z_m(\sqrt y)$ is degree $n$, orthogonal on $[0,1]$ to smaller degrees for weight $y^{-1/2}$. Its roots $y_i$ are simple and interior by orthogonality. Interpolate $F(y)=y^n/(1+cy)$ at those $n$ roots by a polynomial of degree $<n$. Its error has the sign of $\prod_i(y-y_i)$ away from the roots since $F^{(n)}(y)=n!/(1+cy)^{n+1}>0$. Pair with $Z_m(\sqrt y)$ to obtain $I_m(c)>0$.

Now in the orthonormal even Legendre basis $e_j=Z_j/\|Z_j\|_{L^2(ds)}$, multiplication by $s^2$ is tridiagonal with strictly positive adjacent entries by the three-term recurrence. Let $J$ be its compression to degrees $\ge m+2$, $u=e_{m+2}$, and $b=\langle u,s^2e_m\rangle>0$. For $Y=s^m/(1+c s^2)$ the projection of $(1+c s^2)Y$ to this tail is zero. Hence
$$
 \frac{\langle Y,u\rangle}{\langle Y,e_m\rangle}
 =-c b\,\langle u,(I+cJ)^{-1}u\rangle .
$$
Since $0\le J\le I$ the inverse exists, and the derivative of the right side is $-b\|(I+cJ)^{-1}u\|^2<0$. The left side is a positive constant times $I_{m+2}/I_m$, proving (12).

Finally take $p=2L-4$ in (11), which exceeds $L-2$ even for $L=3$. There are exactly two possible columns; (12) forces both coefficients zero. Take $p=2L-2$ instead. Just the top column remains, again with zero coefficient. Subtract the two conclusions at degree $2L$. They require zero zonal coefficient there for $H^2$. Its azimuthal average is $|c|^2(1-s^2)^L/2$ with nonzero term of degree $2L$ (here $c$ is the amplitude of $H$). This contradiction proves (3).

For sharpness take $A=A_0$, $b=b_0$, $t=t_L$ and $h=\epsilon\operatorname{Re}w^L$. This already satisfies (1), so no fitting changes the example. Its linear layer vanishes. By (5) and comparison with strain, $R=O(\epsilon^2)$, while (3) gives the matching lower bound. The normalized $H^{1/2}$ error is a fixed positive multiple of $|\epsilon|$. Thus no exponent greater than $1/2$ works in that estimate. Finally, the sequential argument allowed variation of $t$ near each fixed nonzero ratio, with the one degree omitted at the central resonance even if nearby values are nonresonant. A finite cover gives the asserted common rigidity neighborhood on compact sets avoiding zero.

**Sharpness of the weak norm.** On any aligned spheroid let $f_j$ be a real $L^2$-unit sectoral harmonic proportional to $\operatorname{Re}w^j$, $j\ge3$. Indicate the ratio explicitly by $T_{A,t}$. Since $T_{A_0,t_j} f_j=0$ and the layer is affine in $t$,
$$
 \|T_{A_0,0} f_j\|_2
 \le t_j \|(T_{A_0,1}-T_{A_0,0})f_j\|_2
 \le C t_j(1+j)^{1/2}\le C'(1+j)^{-1/2}.
$$
Indeed $D(s)$ is bounded above and away from zero at fixed aspect ratio, and the average of $s^2$ with weight $(1-s^2)^j$ is $1/(2j+3)$. In any putative linear estimate $\|h\|_{H^r}\le K R$ at $t=0$, first take $h=\eta f_j$ and let $\eta\downarrow0$ at fixed $j$. These graphs are already fitted, and (5) gives $\|f_j\|_{H^r}\le C K\|T_{A_0,0}f_j\|_2$ with constants independent of $j$ after this limit. Thus $r\le-1/2$. Likewise (5) alone excludes $r>1/2$ for any of the nonzero-ratio linear estimates. The comparison with $t_j$ here is an identity between explicit multipliers, not an assumption of additional uniform fields.

# Relation to earlier work

* [P] Our [Commons proposal #2021](https://github.com/OpenRSI-Foundation/physics-commons/issues/2021), [fixed supporting notes](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/921932287b7226992df1dd4e9901c118cc9ccd97/eshelby), especially fields, shape, modes, local and ellipsoid. The proposed local sphere proof used polynomial multipliers at the reference ball. A rational symbol at an arbitrary spheroid is the reason for (10) and (12).
* [Y] Yuan, Huang and Wang, [arXiv:2203.00365v1](https://arxiv.org/pdf/2203.00365v1), Sections 2–3, in particular Proposition 3.1 and Theorems 3.1–3.3. We impose neither a second material nor a prescribed ellipsoid-matched field. For the distinction from conditions on the eigenvalues of the interior strain, compare Ammari et al. [arXiv:0909.1969v1](https://arxiv.org/pdf/0909.1969v1), Theorems 1.1–1.2.
* [N] Ni, [arXiv:2610.13400v2](https://arxiv.org/pdf/2610.13400v2), including Supplement Section S2. This treats dilation; here $d\ne0$ and the extra kernel at (2) changes the stability exponent.
* Problem status comparison: [Open Problems in Mechanics, EL01-R1](https://github.com/GenerativeMechanicsLab/mechanics-open-problems/blob/7b773d8b5265d6f161164171253ff8a379ed1ac6/content/problems/EL01.json).
