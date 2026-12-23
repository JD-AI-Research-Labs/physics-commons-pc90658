# A cylinder estimate for the three-dimensional intersection exponent

## Theorem

Start independent standard Brownian motions $W,X$ at independent uniform points of the unit sphere in $\mathbb R^3$. Let $\sigma_R,\tau_R$ be their respective first hits of radius $R$, and let $Q_R$ denote the conditional probability given $W$ that $X[0,\tau_R]$ avoids $W[0,\sigma_R]$. Then

$$
 \boxed{\xi_3(1,1)<17/20.}
$$

We use the known asymptotics $\mathbb E Q_R=R^{-\xi_3(1,1)+o(1)}$ and $\mathbb E Q_R^2=R^{-1+o(1)}$ as in [Liu, (1.3)–(1.4)](https://arxiv.org/pdf/2609.18643#page=2) and [Gao, Li, Liu and Qian, §2.4](https://arxiv.org/pdf/2507.20324). This proof estimates the moment of order $33/2$. It uses no numerical simulation or capacity estimate for Brownian motion. The arithmetic part is [documented separately](arithmetic.md).

All logs are natural. The fixed width in log radius is $H=2/3$. Area measure on $S^2$ is probability area, denoted by $d\theta$.

## 1. A local spectral bound

Use the product cylinder $D=[0,H]\times S^2$ with probability volume $dx\,d\theta/H$. Its real orthonormal Neumann eigenfunctions are
$$
 \Phi_{lnm}(x,\theta)=c_l(x)\mathcal Y_{nm}(\theta),\qquad
 c_0=1,\quad c_l=\sqrt2\cos(l\pi x/H)\quad(l\ge1)
$$
where the $\mathcal Y_{nm}$ form an orthonormal system of spherical harmonics with $1\le m\le 2n+1$ at degree $n\ge0$. Eigenvalues are $\Lambda_{ln}=(l\pi/H)^2+n(n+1)$.

For any probability measure $\mu$ on $D$ write
$$
 Y_{ln}=\sum_m\frac{|\mu(\Phi_{lnm})|^2}{\Lambda_{ln}},
 \qquad (l,n)\ne(0,0).
$$
Suppose their sum is finite. Put $b_*=19/20$, and choose $b\in[0,b_*]$ maximal such that for $\lambda=b(1+b)$,
$$
 \lambda\sum_{ln}\frac{Y_{ln}}{1-\lambda/\Lambda_{ln}}\le1 .
 \tag{1}
$$
Sums of these energies omit the constant eigenfunction. This is a measurable choice, by continuity and monotonicity below $\lambda=2$. For infinite energy set $b=0$.

If a Lipschitz function $F$ vanishes near the support of $\mu$, then
$$
 \int_D|\nabla F|^2\ge\lambda\int_D |F|^2.
 \tag{2}
$$
Indeed, the mean of $F$ is minus the integral of its centered part against $\mu$. Bound its square by Cauchy–Schwarz with weights $\Lambda_{ln}-\lambda$ and use (1). Equivalently, $\lambda$ times the squared mean is at most the energy of the centered part minus $\lambda$ times its squared norm. Spectral approximation is valid in both the uniform and form norms, for example by even periodic reflection in the first variable followed by heat smoothing on the product and truncation of the smooth expansion. The approximants need only have integrals tending to zero against $\mu$.

Write $Y_1=Y_{01}$, $Y_2=Y_{02}$ and $Y_3$ for the sum of all remaining nonconstant contributions. The addition theorem and Jensen give $Y_1\le3/2$, $Y_2\le5/6$. The three groups have eigenvalues at least $2,6,12$ respectively. Define
$$
 c_1^*=0.012,\qquad c_2^*=0.0308,\qquad c_3^*=0.0462 .
$$
We will use
$$
 e^{-11b}\le e^{-11 b_*}+\sum_{i=1}^3 c_i^*Y_i.
 \tag{3}
$$
This is automatic at the cap or for infinite energy. Otherwise (1) is an equality, giving $\sum_i Y_i/(1-\lambda/L_i)\ge1/\lambda$ with $(L_1,L_2,L_3)=(2,6,12)$. To minimize the cost on the right of (3) fill group one up to its cap or until the constraint is met, then group two, then group three. Indeed each unit of the constraint supplied by group $i$ costs $c_i^*(1-\lambda/L_i)$, increasing in $i$. The minimum is nonincreasing in $b$ since the feasible set expands. The [certificate](verify.py) checks that the minimum at $j/2000$ is greater than $e^{-11(j-1)/2000}$ for $1\le j\le1900$. This proves (3). The different prices in this step use the deterministically bounded contribution of the lowest two angular degrees.

## 2. Escape and an exponential weight

For $\log R\ge 1+H$, let $N=\lfloor(\log R-1)/H\rfloor$, $T=NH$. In the block $jH\le t\le(j+1)H$ use the part of $W$ between its **first** hits of radii $e^{jH}$ and $e^{(j+1)H}$, $0\le j<N$. Section 3 specifies a probability measure supported on this portion inside the block, in log radius and angle. Denote the resulting $b$ values by $b_j$ and write $b(t)=b_j$ inside that block. We claim for every $0<\epsilon<1$,
$$
 Q_R\le C_\epsilon
 \exp\left(T/2-(1-\epsilon)\int_0^T(1/2+b(t))\,dt\right).
 \tag{4}
$$

Keep only the compact prefix $K=W[0,\sigma_{\exp T}]$. First use a smooth compact obstacle inside the ball of radius $R$ containing $K$ in its interior. Let $u$ equal the probability of hitting the outer sphere before this obstacle. It is harmonic off the obstacle, is one at the outer sphere and extends by zero onto and inside the obstacle. Put
$$
 U(t,\theta)=u(e^t\theta),\qquad V(t,\theta)=e^{t/2} U(t,\theta).
$$
Off the obstacle $(-\partial_t^2-\Delta_{S^2}+1/4)V=0$. Testing with $\varphi(t)^2 V$ for a real Lipschitz weight zero at $\log R$ gives
$$
 \int\left(|\nabla(\varphi V)|^2+\tfrac14|\varphi V|^2\right)\,dt\,d\theta
 =\int|\varphi'|^2 V^2\,dt\,d\theta .
 \tag{5}
$$
There is no boundary term at the obstacle since $V$ vanishes there. For weights constant near $-\infty$ the identity follows by truncation, using boundedness and local Lipschitz continuity of $u$ at the origin.

Use $\varphi(t)=\exp((1-\epsilon)\int_t^T(1/2+b(s))\,ds)$ for $0\le t\le T$, extend constantly to the left, and decrease linearly to zero on $[T,T+1]$, then keep zero. On each block apply (2) to $\varphi V$ with its own measure. Since $\lambda+1/4=(1/2+b)^2$, (5) gives
$$
 \frac{\epsilon}{4}\int_0^T \varphi^2 V^2\,dt\,d\theta
 \le\int_T^{T+1}e^t\,dt .
$$
The angular mean of $U^2$ is nondecreasing. In fact $\Delta u^2=2|\nabla u|^2$ weakly, including at the boundary where $u^2$ and its first derivatives vanish, so the spherical means about the origin are nondecreasing. On $[0,H]$, $\varphi\ge e^{-3H/2}\varphi(0)$. Thus the last inequality bounds the square of the mean of $U(0,\cdot)$ by $C_\epsilon^2 e^T/\varphi(0)^2$.

Now use smooth obstacles contained in shrinking distance neighbourhoods of $K$, obtained for instance from regular levels of mollified distance. Avoidance probabilities converge by bounded convergence since a compact path disjoint from $K$ is at positive distance from it. Avoiding the entire trace has probability at most that of avoiding $K$. This proves (4).

## 3. Random measures and moments

In each block restart the clock at the first hit of the lower sphere, using $du=dv/|W_v|^2$ in physical time $v$. Conditional on the entrance direction, the shifted log radius $Z$ is Brownian motion with drift $1/2$ from zero, independent of the spherical Brownian motion $\Theta$ started at that direction. This follows from the generator
$$
 \tfrac12 r^2\Delta_{\mathbb R^3}=
 \tfrac12(\partial_Z^2+\partial_Z+\Delta_{S^2})
$$
and uniqueness of the product diffusion law. Equivalently see [Pitman and Yor, Eq. (108)](https://arxiv.org/pdf/1802.09679#page=56). The path almost surely avoids the origin. Write $T_H$ for the first time $Z$ reaches $H$. Use the measure
$$
 \nu(du)=\mathbf1_{\{0\le Z_u\le H,\ u\le T_H\}}du,\qquad
 A=\int\nu(du),\qquad
 \mu=\frac1A\int\delta_{(Z_u,\Theta_u)}\,\nu(du).
$$
The occupation time $A$ is almost surely positive and finite by continuity and positive drift. Excursions below zero are allowed and omitted from $\nu$. All the energies are measurable by integration and countable summation.

A common rotation of the angular path does not change $Y_{ln}$, because each degree space is rotation invariant. Consequently the conditional distribution of $b_j$ given the whole past up to the entrance is fixed. Successive conditioning at the first hits proves independence and identical distribution. We do not assume independence of overlapping path pieces.

We establish below with the [arithmetic estimates](arithmetic.md) that
$$
 p:=\mathbb E e^{-11b_j}<e^{-127/60}.
 \tag{6}
$$
Given (6), take $q=33/2$, so $qH=11$. From (4) and independence,
$$
 \mathbb E Q_R^q\le C_\epsilon^q e^{q\epsilon T/2}
 \left(\mathbb E e^{-11(1-\epsilon)b_j}\right)^N .
$$
Take the upper limit of logs divided by $\log R$ and then let $\epsilon$ decrease to zero. This bounds the upper limit by $(\log p)/H$. By Hölder,
$$
 \mathbb E Q_R^2\le
 (\mathbb E Q_R)^{(q-2)/(q-1)}
 (\mathbb E Q_R^q)^{1/(q-1)} .
$$
The stated first and second moment asymptotics now imply
$$
 \xi_3(1,1)\le1-\frac{(-\log p)/H-1}{q-2}
 <1-\frac{127/40-1}{29/2}=\frac{17}{20}.
$$

## 4. Mean energy through a killed resolvent

Write $q_n=n(n+1)/2$, $\ell_n=\sqrt{n(n+1)}$ for $n\ge1$. Set $q_0=0$ and **use $\ell_0=1$** for the purely radial modes. For $\ell>0$ the Neumann inverse of $-\partial_x^2+\ell^2$ on $[0,H]$ has kernel with respect to Lebesgue measure
$$
 N_\ell(x,y)=\frac{\cosh(\ell x)\cosh(\ell(H-y))}{\ell\sinh(\ell H)}
 \quad(0\le x\le y\le H)
$$
extended symmetrically. This follows from the derivative jump $-1$ and the endpoint conditions. It equals $\sum_{l\ge0} c_l(x)c_l(y)/(H[(l\pi/H)^2+\ell^2])$, absolutely and uniformly for each $\ell>0$.

For $a\ge0$ define
$$
 Z_n(a)=H(2n+1)\mathbb E\left[e^{-aA}\iint
 N_{\ell_n}(Z_s,Z_t)e^{-q_n|s-t|}\,\nu(ds)\nu(dt)\right].
 \tag{7}
$$
For $n=1,2$ let $Z_n^{\rm c}$ use only the constant radial term $1/(H\ell_n^2)$ in place of $N_{\ell_n}$. Given the radial path, the identity
$$
 \sum_m \mathbb E[\mathcal Y_{nm}(\Theta_s)\mathcal Y_{nm}(\Theta_t)]
 =(2n+1)e^{-q_n|s-t|}
$$
holds for any initial angle by the spherical heat equation and addition theorem. Thus for $n\ge1$ the integral $\int_0^\infty a Z_n(a)\,da$ gives $\mathbb E\sum_l Y_{ln}$, using $\int_0^\infty a e^{-a A}da=A^{-2}$. The versions with $Z_n^{\rm c}$ give $\mathbb E Y_n$ for $n=1,2$. Every term here, including the difference after removing a constant radial mode, represents an expected sum of squared coefficients and is nonnegative.

For $n=0$, the integral includes a contribution of exactly one from the constant. The remaining eigenvalues have been shifted up by one. Since $(\pi/H)^2>20$, we have
$$
 \mathbb E\sum_{l\ge1}Y_{l0}
 \le \frac{21}{20}\left(\int_0^\infty a Z_0(a)\,da-1\right).
 \tag{8}
$$

To compute (7) let
$$
 d_n=n+\tfrac12,\qquad k_n=\sqrt{d_n^2+2a},\qquad
 L_n(x)=\cosh(k_n x)+(d_n/k_n)\sinh(k_n x).
$$
Let $G_n(x,y)$ be the occupation density of $Z$ killed at $H$ and discounted up to time $u$ by $\exp(-q_n u-a\int_0^u\mathbf1_{[0,H]}(Z_s)\,ds)$. Write $U_a(x)=\mathbb E_x e^{-aA}$. For $x,y\in[0,H]$ the formulas are
$$
 \begin{aligned}
 G_n(x,y)
 &=2e^{(y-x)/2}\frac{L_n(\min(x,y))\sinh(k_n(H-\max(x,y)))}{k_n L_n(H)},\\
 U_a(x)&=e^{(H-x)/2}\frac{L_0(x)}{L_0(H)}.
 \end{aligned}
 \tag{9}
$$
Indeed conjugating by $e^{-x/2}$ removes the drift in the backward equation. Below zero the bounded branch before conjugation is proportional to $e^{nx}$, giving derivative-to-value ratio $d_n$ at zero for the conjugated solution. The displayed Green function for $0<y<H$ has derivative jump $-2$ at $y$, is zero at $H$ and matches at zero. Use the continuous kernel values at the endpoints. The terminal solution $U_a$ has value one at $H$ and constant continuation to the left. These conditions verify (9) by Itô's formula, integrating $G_n$ against a continuous test function before applying the formula. One can stop first at bounded times and pass to the limit by boundedness of the solutions and $\mathbb E T_H\le2H$, the latter by stopping $Z_u-u/2$ at $T_H\wedge t$.

Ordering the pair of times and using the Markov property gives
$$
 Z_n(a)=2H(2n+1)\int_0^H\!\!\int_0^H
 G_0(0,x)G_n(x,y)U_a(y)N_{\ell_n}(x,y)\,dx\,dy .
 \tag{10}
$$
The same substitution for the constant radial kernel gives $Z_n^{\rm c}$. In (10) the order of the times fixes $x$ as the earlier level, which may be either larger or smaller than $y$.

The [remaining estimates](arithmetic.md) give finite mean energy and prove (6) by integrating (10) with explicit error bounds.
