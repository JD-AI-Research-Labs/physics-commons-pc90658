# A bound from the angular traces of a Brownian path

## Theorem

Let $W,X$ be independent standard three-dimensional Brownian motions started independently and uniformly on the unit sphere. Write $\sigma_R,\tau_R$ for their first hits of radius $R$, and let $Q_R$ be the conditional probability given $W$ that their two traces up to those times are disjoint. Then

$$
\boxed{\xi_3(1,1)<7/8=0.875.}
$$

We use the known exponents $\mathbb E Q_R=R^{-\xi_3(1,1)+o(1)}$ and $\mathbb E Q_R^2=R^{-1+o(1)}$ in the normalization of [Liu, (1.3)–(1.4)](https://arxiv.org/pdf/2609.18643#page=2). See also [Gao, Li, Liu and Qian, §2.4 and p. 2](https://arxiv.org/pdf/2507.20324). We will bound a higher moment and interpolate. All logarithms are natural.

## 1. An angular inequality

Use probability area measure on the unit sphere throughout. Suppose $\mu$ is a probability measure supported on a closed set $S$ of the sphere. Let $\mathcal E$ be its energy

$$
\mathcal E=\sum_{n\ge1}\sum_{m=1}^{2n+1}
\frac{|\mu(Y_{nm})|^2}{n(n+1)}
$$

in a real orthonormal spherical harmonic basis. For every Lipschitz function $f$ vanishing on a neighborhood of $S$,

$$
\int |\nabla_{S^2} f|^2\ \ge\ \lambda\int f^2,\qquad
\lambda=\frac{1}{\mathcal E+1/2}.
$$

Indeed, write $f=\bar f+g$ with $g$ of zero surface mean. Since $\int f\,d\mu=0$, Cauchy–Schwarz in the nonconstant harmonics gives $|\bar f|^2=|\int g\,d\mu|^2\le\mathcal E\int|\nabla_{S^2}f|^2$. The spherical spectral gap gives $\int g^2\le\tfrac12\int|\nabla_{S^2}f|^2$. Add these inequalities. One can first approximate by smooth functions in the uniform and first-order Sobolev norms, using the dual estimate on the centered smooth functions and then taking the limit. Set $\lambda=0$ at infinite energy.

## 2. Escape past a fixed trace

Fix a width $h>0$ and take $R$ large. Use only the compact prefix $K=W[0,\sigma_{R/e}]$. Set $T=\log R-1-h$. At level $0\le t\le T$ let $\mu_t$ be the angular probability measure in the [local-time lemma](local-time.md). It lives on the directions of $K$ at radius $e^t$. Use $\lambda(t)$ from Section 1 with its energy $\mathcal E_t$. This works at almost every level on a common probability-one set. We show the pathwise inequality

$$
 Q_R\ \le\ \sqrt{3}\exp\left(-\int_0^T
       \nu(t)\,dt\right),\qquad \nu(t)=\sqrt{1/4+\lambda(t)}-1/2. \tag{1}
$$

First surround $K$ by a smooth compact obstacle inside the open ball of radius $R$, with $K$ in its interior. Let $u(x)$ be the probability to reach the outer sphere before hitting this obstacle. Thus $u$ is harmonic off the obstacle, equals one on the outer sphere and extends by zero onto and inside the obstacle. It vanishes on a neighborhood of $K$.

Write $U(t,\theta)=u(e^t\theta)$ and $S(t)=\int U(t,\theta)^2\,d\theta$, where $d\theta$ is probability area measure. In the open ball, $\Delta(u^2)=2|\nabla u|^2$ weakly. There is no boundary mass because $u^2$ and its first derivatives vanish at the obstacle boundary. Spherical integration yields

$$
 S''+S'=2\int (U_t^2+|\nabla_{S^2}U|^2)\,d\theta .
$$

This holds almost everywhere with $S'$ locally absolutely continuous. In particular $S'\ge0$ by integrating $(e^t S')'\ge0$ from $-\infty$, using local Lipschitz continuity of $u$ at the origin.

To avoid division by zero set $M=\sqrt{S+\delta^2}-\delta$ with $\delta>0$. By $(S')^2\le4S\int U_t^2\,d\theta$ and Section 1,

$$
 M''+M'\ge\frac{\lambda S}{\sqrt{S+\delta^2}}\ge\lambda M,\qquad M'\ge0.
$$

Put $Y=e^{t/2}M$ and $a=1/4+\lambda\in[1/4,9/4]$. Compare $Y''\ge aY$ on $[0,T]$ with $z''=az,\ z(0)=1,\ z'(0)=1/2$. This gives $Y(t)\ge M(0)z(t)$ by the nonnegative Volterra kernel $(t-s)a(s)$ and $Y'(0)\ge M(0)/2$. The positive comparison solution has logarithmic derivative $v=z'/z$ satisfying $v'=a-v^2$ and $1/2\le v\le3/2$ by scalar comparison. Tangency of the square root gives

$$
 \sqrt a\le v+\frac{v'}{2v},\qquad
 \int_0^T\sqrt a\,dt\le\log z(T)+\tfrac12\log 3 .
$$

Since $M(T)\le1$, we obtain $M(0)\le\sqrt3\exp[-\int_0^T(\sqrt a-1/2)\,dt]$. Send $\delta$ to zero and bound the surface mean of $u$ at the unit sphere by its RMS.

Finally take smooth compact neighborhoods of $K$ contained in its shrinking distance neighborhoods. Such sets follow by mollifying the distance and using regular values. Avoidance probabilities converge by bounded convergence since a compact trace avoiding $K$ has positive distance from it. The resulting escape probability past $K$ is at least $Q_R$ because we discarded the last part of $W$. This proves (1).

## 3. Use all radii without assuming independent sphere sections

Put $b_t=\nu(t)$ and $N=\lfloor T/h\rfloor$. For $q>2$, discard the nonnegative remaining part of the integral and apply Jensen's inequality to the **uniform offset** $s$,

$$
\begin{aligned}
 Q_R^q
 &\le 3^{q/2}\exp\left(-q\int_0^h\sum_{j=0}^{N-1}b_{s+jh}\,ds\right)\\
 &\le \frac{3^{q/2}}h\int_0^h
       \prod_{j=0}^{N-1} e^{-qh b_{s+jh}}\,ds .
\end{aligned}
$$

For each fixed $s$ the factors depend on consecutive path pieces and are independent with a common distribution by the [local-time lemma](local-time.md#independence-for-a-fixed-offset). The angular entrance point shared by pieces does not change the conditional law of the energy. Taking expectations gives

$$
 \mathbb E Q_R^q\le 3^{q/2}p^N,\qquad
 p=\mathbb E \exp[-qh\nu(0)] .
$$

Write $b=\nu(0)$ and $y=\mathcal E_0+1/2$. Almost surely $y b(1+b)=1$. By tangency at $b=1/7$,

$$
 1+b\le(8/7)\exp(7b/8-1/8).
$$

For $qh>7/8$, put $d=qh-7/8$. Using $b e^{-db}\le 1/(ed)$ gives

$$
 p=\mathbb E[y b(1+b)e^{-qh b}]
 \le \frac87\frac{\mathbb E\mathcal E_0+1/2}{d}\,e^{-9/8}.
$$

Only the mean energy is needed. If $p\le e^{-A}$ then $\mathbb E Q_R^q\le R^{-A/h+o(1)}$. Hölder's inequality implies

$$
 \mathbb E Q_R^2\le
 (\mathbb E Q_R)^{(q-2)/(q-1)}
 (\mathbb E Q_R^q)^{1/(q-1)} .
$$

Using the two known exponents and dividing logarithms by $\log R$ shows

$$
 \xi_3(1,1)\le 1-\frac{A/h-1}{q-2}. \tag{2}
$$

## 4. A rational certificate

Take $h=\log(3/2)$ and $q=22$. By the [local-time lemma](local-time.md),

$$
 \mathbb E\mathcal E_0
 =\sum_{n\ge1}\frac{2n+1}{n(n+1)}\,F(z_n),\quad
 z_n=\frac{2n+1}{3(1-(2/3)^{2n+1})},\quad
 F(z)=\frac{2(z\log z-z+1)}{(z-1)^2}.
$$

Use the first $D=20$ terms directly. For $n>D$, $F(z)=2\int_0^1(1-s)/(1+(z-1)s)\,ds$ decreases, so we can replace $z_n$ by $(2n+1)/3$. With $k=n-1$ the new summand is exactly

$$
 \frac6{k^2}\left(1+\frac1{4n(n+1)}\right)
 \left[\log\frac{2k+3}3-1+\frac3{2k+3}\right].
$$

The bracket is bounded above by $\log(2k/3)-1+3/k$ using $\log(1+x)\le x$. For $x\ge a=D-1/2$ the function $(\log(2x/3)-1)/x^2+3/x^3$ is convex. The second derivative of its first term is $(6\log(2x/3)-11)/x^4>0$. Bound each midpoint value by the integral over the centered unit interval. The tail is at most

$$
 6\left(1+\frac1{4D(D+1)}\right)
 \left(\frac{\log(2a/3)}a+\frac3{2a^2}\right).
$$

The [certificate](verify.py) uses only rational arithmetic. It reduces logarithms to $1\le x\le2$ by powers of two. With $w=(x-1)/(x+1)$, it sums $2\sum_{j=0}^{11}w^{2j+1}/(2j+1)$ with remainder between zero and $2w^{25}/(25(1-w^2))$.

The [integer upper bounds](check_output.txt), divided by $10^{12}$, give a prefix below 3.931286 and tail below 0.813368. Thus $\mathbb E\mathcal E_0<M=949/200$. Put

$$
 A=\frac98+\log\left[\frac{7(22h-7/8)}{8(M+1/2)}\right].
$$

The same logarithm enclosures verify $A-(7/2)h>1/10000$. In particular $p\le e^{-A}$ and (2) gives $\xi_3(1,1)<1-(7/2-1)/20=7/8$. No numerical estimate of a Brownian path distribution is used.
