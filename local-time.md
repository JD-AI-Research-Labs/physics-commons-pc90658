# The angular measure on a Brownian sphere section

## Statement

Let $W$ be standard Brownian motion in $\mathbb R^3$ started anywhere on the unit sphere. Write $\sigma_r$ for the first hit of radius $r$. Fix a logarithmic width $h>0$. For each $t\ge0$ use just the time interval

$$
[\sigma_{\exp(t)},\sigma_{\exp(t+h)}].
$$

Within that interval form a probability measure $\mu_t$ on the angular locations at radius $\exp(t)$ using normalized local time, as specified below. Use real spherical harmonics $Y_{nm}$ orthonormal **for probability surface measure** $dA/(4\pi)$ on $S^2$, with $m=1,\ldots,2n+1$ at degree $n$. Define

$$
\mathcal E_t=\sum_{n=1}^\infty \frac{1}{n(n+1)}
   \sum_{m=1}^{2n+1}\left|\int Y_{nm}\,d\mu_t\right|^2.
$$

Put
$$
\psi_n=\frac{n+1/2}{1-\exp(-(2n+1)h)},\qquad
x_n=\frac{\psi_n}{\psi_0}-1.
$$

Then for every fixed $t$,

$$
\boxed{\displaystyle
\mathbb E\mathcal E_t
=\sum_{n=1}^\infty\frac{2n+1}{n(n+1)}
  \frac{2[(1+x_n)\log(1+x_n)-x_n]}{x_n^2}<\infty .}
$$

The energy is measurable in the level and the sample path. For each fixed offset $s\ge0$ the random variables $\mathcal E_{s+jh}$, $j=0,1,\ldots$, are independent and identically distributed. No independence across offsets is asserted.

## Radial clock and support

Start the clock afresh at the first hit of $\exp(t)$ and condition on the past up to this hit. In physical time $v$ after that hit put $du=dv/|W|^2$. In clock time $u$ the shifted log radius $Z=\log |W|-t$ and direction $\Theta=W/|W|$ have the law of **independent** processes, a Brownian motion with drift $1/2$ started at zero and spherical Brownian motion started at the given direction. Indeed the generator in the new clock is

$$
\frac12 r^2\Delta_{\mathbb R^3}
=\frac12(\partial_Z^2+\partial_Z+\Delta_{S^2}),
$$

the product generator with unique diffusion law. Equivalently use the [Brownian skew product of Pitman and Yor, Eq. (108)](https://www.stat.berkeley.edu/users/aldous/205B/pitman_yor_guide_bm.pdf#page=56) and Itô's formula for the log radius. The path avoids the origin almost surely. We stop at $T=\inf\{u:Z_u=h\}$, finite almost surely. During this interval the radius may go below its starting value.

Write $L_u$ for local time of $Z$ at zero, with normalization $(2b)^{-1}\int_0^u {\bf1}_{\{|Z_v|<b\}}\,dv$ in the limit $b\downarrow0$. Set $L=L_T$. For a continuous test function $F$ define

$$
\int F\,d\mu_t=\frac1L\int_0^T F(\Theta_u)\,dL_u .
$$

We show below that $0<L<\infty$ almost surely. The measure is supported on the required angular section by continuity and the support of $dL_u$. For joint measurability one may use the global log-radius process in the same clock from the start of $W$. Its local times have a jointly continuous version, by the Brownian local-time theorem and absolute continuity under constant drift on each bounded time interval. Restrict its level-$t$ local time to the two measurable first-hit times above, taking increments from the first hit. Stieltjes sums for each harmonic are measurable, as is the countable series. On the exceptional set of zero total local time one can assign a point mass at the entrance angle with infinite energy. By Fubini, almost surely the formula with finite energy applies at almost every level.

## Killed inverse local time

Here is the resolvent calculation with all factors for this clock. For general background see [Pitman and Yor on inverse local times, Sections 2.4, 2.6 and 2.7](https://statistics.berkeley.edu/sites/default/files/tech-reports/607.pdf). For $q\ge0$ and $k=\sqrt{1/4+2q}$, set

$$
G_q(y)=e^{-y/2}\frac{e^{-k|y|}-e^{-k(2h-y)}}{k},\quad y\le h.
$$

It is bounded, vanishes at $h$ and solves $(G_q''+G_q')/2=qG_q$ away from zero. Its derivative has jump $-2$ at zero. Thus Itô–Tanaka applied to $e^{-qu}G_q(Z_u)$ up to $T$ gives

$$
\mathbb E_0\int_0^T e^{-qu}\,dL_u=G_q(0)=\frac{1-e^{-2kh}}{k}.
$$

One can stop first at $T\wedge b$ and pass to $b\to\infty$ by bounded convergence for the terminal value and monotone convergence for local time.

For $\ell>0$ let $D_\ell=\inf\{u<T:L_u>\ell\}$, infinite if the set is empty. The subprobability transform

$$
F_q(\ell)=\mathbb E[e^{-q D_\ell}\mathbf 1_{\{D_\ell<T\}}]
$$

uses zero on the killed event, also for $q=0$. On survival $Z_{D_\ell}=0$ and $L_{D_\ell}=\ell$. The strong Markov property gives $F_q(\ell+b)=F_q(\ell)F_q(b)$ for positive arguments. Integrating over $\ell$ and changing variables by inverse local time gives $\int_0^\infty F_q(\ell)\,d\ell=G_q(0)$. Thus the monotone multiplicative function is

$$
F_q(\ell)=\exp[-\ell/G_q(0)].
$$

In particular $L$ has the exponential distribution of rate $\psi_0$. For the spherical decay rate $q_n=n(n+1)/2$ we have $k=n+1/2$ and $1/G_{q_n}(0)=\psi_n$.

## Pair average including the random denominator

For $0<a<b<l$ the joint identity is

$$
\mathbb E\!\left[e^{-q_n(D_b-D_a)}\mathbf 1_{\{L\in dl\}}\right]
=e^{-\psi_0 a}e^{-\psi_n(b-a)}
  \psi_0 e^{-\psi_0(l-b)}\,dl.
$$

The factors come respectively from surviving to $D_a$, the discounted increment to $D_b$ and the remaining unweighted local time, by the strong Markov property at the two inverses. The formula only concerns $L>b$.

For any fixed angular starting point and times $u\le v$,

$$
\sum_m\mathbb E[Y_{nm}(\Theta_u)Y_{nm}(\Theta_v)]
=e^{-q_n(v-u)}(2n+1).
$$

Indeed the heat semigroup acts on each degree by this exponential. The sum of squares at a point is rotation invariant and integrates to $2n+1$ in the chosen probability normalization. Condition on the radial path and apply this identity at $D_a,D_b$. Using the two orders of a pair of local times and ignoring the null diagonal gives

$$
\begin{aligned}
\frac{1}{2n+1}\sum_m\mathbb E\left|\int Y_{nm}\,d\mu_t\right|^2
&=\int_0^\infty\!\psi_0 e^{-\psi_0 l}\frac{2}{l^2}
  \int_0^l(l-d)e^{-(\psi_n-\psi_0)d}\,dd\,dl\\
&=2\int_0^1\frac{1-z}{1+x_n z}\,dz\\
&=\frac{2[(1+x_n)\log(1+x_n)-x_n]}{x_n^2}.
\end{aligned}
$$

The second line substitutes $d=lz$ before integrating out $l$. This keeps the normalization by the realized squared local time. Each fixed-degree pair integral is justified by boundedness of the harmonics and the normalized measure. The degree contributions to the energy are nonnegative, so monotone convergence gives the claimed sum. Since $x_n$ grows linearly for fixed $h>0$, the summand is $O(\log(n+1)/n^2)$.

## Independence for a fixed offset

The energy of any given trajectory segment is unchanged by a common rotation of the whole segment because each degree space transforms orthogonally. Conditional on the entire history up to $\sigma_{\exp(t)}$, the post-hit segment has the fixed clock law above with the specified entrance direction. Any two entrance directions are related by a rotation. Consequently **the full conditional distribution of the energy** is independent of the past and of $t$. For consecutive levels $s+jh$ the next entrance time is the preceding terminal time. Conditioning successively proves the asserted independence even though the directions at the junctions are shared.
