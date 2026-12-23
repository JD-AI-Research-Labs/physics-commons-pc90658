# Integrating the mean block energy

We use the notation and equation numbers of [the proof](proof.md). The [certificate](verify.py) needs Python 3.9 or later and no packages.

## 1. Uniform bounds and angular tail

For $n\ge0$ and $0\le x,y\le H$,
$$
 G_n(x,y)\frac{U_a(y)}{U_a(x)}\le \frac{2}{k_n+d_n}\le\frac1{d_n}.
$$
To verify this from (9), write
$$
 L_n(x)=e^{k_n x}(1+d_n/k_n)(1+r_n e^{-2k_n x})/2,
 \qquad r_n=(k_n-d_n)/(k_n+d_n).
$$
After removing $e^{(y-x)/2}$ the Green kernel is at most $(1+r_n)e^{-k_n|x-y|}/k_n$. The drift factor cancels the opposite factor in the ratio of terminal solutions. The remaining ratio $L_0(y)/L_0(x)$ is at most $e^{k_0|y-x|}$ since $0\le L_0'\le k_0 L_0$. Use $k_0\le k_n$ and $(1+r_n)/k_n=2/(k_n+d_n)$.

The Neumann kernel integrates to $1/\ell_n^2$ in $y$. Also $\int G_0(0,x)U_a(x)\,dx=\mathbb E[A e^{-a A}]$ by the Markov property. Thus
$$
 Z_n(a)\le \frac{4H}{\ell_n^2}\mathbb E[A e^{-a A}].
 \tag{11}
$$
In particular all energies have finite total expectation, because
$$
 \mathbb E\frac1A=\int_0^\infty U_a(0)\,da
 \le 2e^{H/2}\int_0^\infty k e^{-kH}\,dk=\frac{2e^{H/2}}{H^2}.
$$
Here $k=k_0$ and the lower limit was relaxed from $1/2$ to zero. Since $e^{1/3}<1.4$, the contribution from degrees $n>N$ is bounded by
$$
 \sum_{n>N}\int_0^\infty a Z_n(a)\,da\le\frac{17}{N+1}.
 \tag{12}
$$

## 2. A positive quadrature for the random denominator

Use $N=256$ and define
$$
 D(a)=\frac{21}{20}c_3^* Z_0(a)+c_3^*\sum_{n=1}^N Z_n(a)
 -\sum_{n=1}^2 (c_3^*-c_n^*)Z_n^{\rm c}(a).
$$
This has the representation $\mathbb E[e^{-aA}D_0]$ for a nonnegative random variable $D_0$ independent of the parameter $a$. Indeed each group of squared coefficients has positive weight, using unnormalized occupation in (7) of the proof. By (3), (8) and (12),
$$
 p\le e^{-209/20}+\int_0^\infty a D(a)\,da
 -\frac{21}{20}c_3^*+\frac{17c_3^*}{N+1}.
 \tag{13}
$$

For every $A>0$, with $l=\log 2$,
$$
 l\sum_{j\in\mathbb Z} (2^j A)^2 e^{-2^j A} >0.9997 .
 \tag{14}
$$
Here is a direct error bound. Periodize $f(x)=e^{2x-e^x}$ with period $l$, multiplying the periodization by $l$. The left side is this continuous function at $\log A$. Its mean is $\int_{\mathbb R} f(x)\,dx=1$, and its Fourier coefficient at index $m\ne0$ equals $\int f(x)e^{-2\pi i m x/l}\,dx$. Move the contour by $-(4i/3)\operatorname{sgn}m$ using the exponential decay at both ends of this strip. The magnitude is at most
$$
 e^{-(4/3)2\pi |m|/l}
 \int_{\mathbb R}e^{2x-\cos(4/3)e^x}\,dx
 < e^{-12|m|}/(0.23)^2.
$$
We used $2\pi/l>9$ from $\pi>3.14$, $l<0.694$, and $\cos(4/3)>0.23$ by its alternating series through degree six. The sum of both tails is below $0.0003$, proving (14) by absolute Fourier convergence.

Multiplying (14) by $D_0/A^2$ and taking expectations bounds the integral in (13) from above. The omitted terms satisfy
$$
 l\sum_{j<-9\ \mathrm{or}\ j>11} 2^{2j}D(2^j)<10^{-4}.
 \tag{15}
$$
Indeed $D(a)\le\sum_{n\ge0} Z_n(a)\le 8H\mathbb E[A e^{-a A}]$ by (11), including $\ell_0=1$. At the small end use $\mathbb E A\le2H$ and $\sum_{j<-9}4^j=4^{-9}/3$. At the large end use $A e^{-a A}\le a^{-1}e^{-a A/2}$ and $U_{a/2}(0)\le 3e^{-H\sqrt a}$. Starting at $a=4096$, the ratio of consecutive terms $a e^{-H\sqrt a}$ is below $1/2$. Thus the large end is bounded by $48H\cdot4096e^{-64H}<10^{-10}$. These loose bounds suffice.

Consequently
$$
 \int_0^\infty a D(a)\,da
 \le \frac{0.694\sum_{j=-9}^{11} 4^j D(2^j)+0.0001}{0.9997}.
 \tag{16}
$$

## 3. Exact evaluation up to outward rounding

Here is the integral implemented by the program. Split (10) at $x=y$ and swap the integration variables in the second triangle. Inside the first triangle use $w=H-y$. The drift exponentials in the three factors from (9) multiply to $e^{H/2}$ in both orders. With $k=k_n$, $\ell=\ell_n$, the result is
$$
 Z_n(a)=
 \frac{8H(2n+1)e^{H/2}}
 {k_0 L_0(H)^2\,k L_n(H)\,\ell\sinh(\ell H)}
 \int_{\substack{x,w\ge0\\x+w\le H}} P(x,w)\,dx\,dw
$$
where
$$
 \begin{aligned}
 P(x,w)={}&L_n(x)\sinh(kw)\cosh(\ell x)\cosh(\ell w)\\
 &\times\left[\sinh(k_0(H-x))L_0(H-w)
                  +L_0(x)\sinh(k_0 w)\right].
 \end{aligned}
$$
For $Z_n^{\rm c}$ omit both $\cosh$ factors and replace $\ell\sinh(\ell H)$ by $H\ell^2$. Expanding into exponentials reduces the integral to
$$
 \int_{x,w\ge0,\ x+w\le H} e^{zx+z'w}\,dx\,dw
 =\frac{F(z)-F(z')}{z-z'},\qquad
 F(z)=\frac{e^{Hz}-1}{z}.
$$
This follows by integrating first along $x+w=t$ and then from zero to $H$. For overlapping exponent intervals evaluate $F'(y)=(H e^{Hy}-F(y))/y$ on their convex hull by the mean value theorem. The program checks every denominator interval for exclusion of zero.

The function named 'simplex' forms exponents $ik+j\ell+rk_0$ with $i,j,r\in\{-1,1\}$. In the constant radial case $j\ell$ is omitted. For a given exponent set $L=(1+i d_n/k)/2$, $R=i/2$ and $p=e^{-r k_0H}$. The left and right coefficients of the first product in brackets, including $L_n(x)$ and $\sinh(kw)$, are $-rpL/2$ and $(1-r/(2k_0))pR/2$. Those for the second are $(1+r/(2k_0))L/2$ and $rR/2$. Combine every left exponent with every right exponent. The two $\cosh$ factors give a common $1/4$ if used.

Interval endpoints are signed integers in units $10^{-55}$. Addition, products, quotients and square roots use exact integer operations with outward rounding. To enclose $e^x$ for $0\le x\le1024$ the program first evaluates the positive exponential series through degree 60 at $x/1024$ with the tail bounded by $3/61!<10^{-55}$, then squares ten times. Negative arguments use reciprocals. All decimal constants in the proof represent exact rationals.

The [saved output](check_output.txt) bounds the finite weighted sum in the numerator of (16), before adding $0.0001$, by $0.163652$. Using the internal enclosures in (13) gives $p\le0.118376<0.120432\le e^{-127/60}$, proving (6).
