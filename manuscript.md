# Spectral threshold and minimum number of levels for a strong Markovian Mpemba effect

**Abstract.** We determine when a finite Pauli master equation with a common coupling on every pair of levels permits a Gibbs preparation that cancels the slowest relaxation mode. For downward rates proportional to $d^{s-1}e^{-cd}/(1-e^{-d})$ at dimensionless gap $d$, the sharp threshold is $s=2$. At and below it, every upper energy tail is ordered by preparation temperature at every finite time, and the slow-mode amplitude has a strictly nonzero derivative. Above it, three levels suffice at any prescribed positive finite nonbath temperature, with one exception. For the cubic law without a cutoff, three levels cannot cancel the mode and four are necessary and sufficient. A fourth level at the maximum of the absorption rate controls the splitting of two slow modes. The exclusion proof uses weighted averages over lower energies and applies even when ordered pure initial states lose their order. At threshold, arbitrarily small variations in pair couplings can defeat the exclusion if the spectrum may also vary.

## 1. Introduction

A sample prepared farther from a thermal bath can overtake a nearer one during relaxation. A small projection on a slowly decaying eigenmode can give this advantage [1]. If the projection vanishes, the asymptotic decay rate itself changes [2]. This strong Mpemba effect depends on which transitions are physically available. Tuning each edge of a rate matrix separately gives much more freedom than tuning the energies while keeping a single bath law.

Avitan, Factor and Gelbwaser-Klimovsky [3, Eq. (5) and Supplement S4] predicted exclusion for $s\leq2$ in a bosonic rate model. Their route to arbitrary size uses a conjecture about testing the original rates on every triple of levels. The implication from failure of all triplet tests to absence of the effect in the full system has public four-state counterexamples [4,5]. These use independently chosen rates. The spectral prediction calls for a proof that uses the common gap dependence directly.

Three-level geometry yields conditions for anomalous relaxation [6]. A monotone-coupling theorem [7] rules out mean-energy crossings under an order preserved for all pure starts. That order can fail in our problem. At $s=2,c=0$ with energies $0,1,2$ in thermal units, the state at 2 jumps to the ground faster than the state at 1. Its ground probability is therefore larger at small positive times. Since every pair communicates, comparability and compatibility with energy in Ref. [7] force the ordinary energy order. We prove that thermal starts still retain this order by using a larger cone of observables.

Different measures of relaxation can have different crossing times [8]. Related exact exclusions are known for complete-graph Metropolis dynamics [9], and a review is given in Ref. [10]. Bera, Walker and Vucelja [11] studied the uniqueness of a strong Mpemba temperature for three levels. We ask when such a temperature can be prescribed under one specified rate law, and how few levels suffice. We also separate exact mode cancellation from ordering of the entire probability distribution.

### 1.1 Model and conventions

Fix a bath inverse temperature $0<\beta_b<\infty$ and distinct energies. Set $x_i=\beta_b E_i$ in increasing order, $N\geq2$, $\theta=\beta_{\rm in}/\beta_b$ and $c=1/(\beta_b\Delta_c)$, allowing $c=0$ for no cutoff. Use a common rate scale as the time unit. With $p=s-1$, write

$$
 D(d)=e^{-cd}G(d),\qquad G(d)=\frac{d^p}{1-e^{-d}},\qquad
 U(d)=e^{-d}D(d),\qquad d>0. \tag{1}
$$

Here $D$ is the downward rate and $U$ the upward rate. We use the power convention of [3]. If the power multiplying the Bose factor is called the spectral exponent, its threshold is **one**. The generator acts on column observables and distributions multiply it from the left,

$$
 (Lf)_i=\sum_{k\ne i}q_{ik}(f_k-f_i),\qquad
 q_{ik}=\begin{cases}D(x_i-x_k)&k<i,\\ U(x_k-x_i)&k>i.\end{cases}
$$

Write $P_t=e^{tL}$, $g_\theta(i)=e^{-\theta x_i}/Z_\theta$, $\pi=g_1$ and $a_\theta(t)=g_\theta P_t$. Detailed balance makes $L$ self-adjoint for the inner product weighted by $\pi$. Write $0,-\mu_2,\ldots,-\mu_N$ for its eigenvalues, with $0<\mu_2\leq\cdots\leq\mu_N$. When $\mu_2$ is simple, let $v$ be a real unit eigenfunction in this inner product. Its amplitude is $b(\theta)=g_\theta v$, with $b(1)=0$. In particular, for $N\geq3$ and a simple gap,

$$
 \frac{a_\theta(t)_i}{\pi_i}-1=e^{-\mu_2 t}b(\theta)v_i+O(e^{-\mu_3 t}). \tag{2}
$$

We compare two preparations on the same side of the bath. The farther one has smaller $\theta$ for cooling and larger $\theta$ for heating. A smaller absolute amplitude for the farther preparation gives the asymptotic effect. We call a nonbath zero of $b$ at a simple slow eigenvalue a strong effect. A simple zero in temperature additionally has $b'\ne0$. We specify finite-time observables separately. We assume nonnegative finite preparation inverse temperatures, population dynamics without coherences, no missing edges, and a common rate prefactor except in the explicit robustness test. All results are for the stated rate equation. An experimental implementation would also have to resolve the relevant splittings and justify the weak-coupling approximation.

### 1.2 Main results

**Theorem 1 (exclusion).** For $s\leq2$, every $c\geq0$ and every finite spectrum as above, the following hold.

1. For any nonconstant nondecreasing observable $f$ and every finite $t\geq0$,

$$
 \frac{\partial}{\partial\theta}\,g_\theta P_t f<0
 \qquad(0\leq\theta<\infty). \tag{3}
$$

In particular this holds for the energy and every nontrivial upper tail.

2. The slowest nonstationary mode is simple. Its sign can be chosen so that $b'(\theta)<0$ throughout the same interval. Neither the direct nor inverse slow-mode effect occurs.

3. At each finite time the Pearson divergence $\chi^2(a_\theta(t)\Vert\pi)$ increases strictly with distance in $\theta$ from the bath on either side. The same holds for the relative entropy $D_{\rm KL}(a_\theta(t)\Vert\pi)$ on the hot side. Thus even a transient reversal of all convex divergences is excluded.

**Theorem 2 (minimum size).** Let $s>2$, $0\leq c<\infty$ and $0<\theta_*<\infty$, $\theta_*\ne1$. The minimum number of distinct energy levels that permits a simple slow mode with

$$
 b(\theta_*)=0,\qquad b'(\theta_*)\ne0 \tag{4}
$$

is four if $(s,c)=(4,0)$ and three otherwise. The construction allows the spectrum to depend on $\theta_*$. A small change of parameters preserves a nearby zero, with its temperature allowed to shift. For each constructed system and each fixed intermediate preparation between $\theta_*$ and 1, the preparation at $\theta_*$ eventually has smaller divergence simultaneously for every strictly convex generator of a classical $f$-divergence.

The distinction between the uncut and cutoff laws occurs for the power $p=3$ multiplying the Bose factor. It concerns cancellation of a slow mode. A transient crossing, or even a nonmonotone amplitude without a second zero, is a different criterion. Our proof of the lower bound of four applies to cancellation only.

## 2. An order adapted to Gibbs preparations

Let $w_i=e^{cx_i}$, $W_j=\sum_{k\leq j}w_k$. Enlarge the cone of increasing functions to

$$
 \mathcal{C}=\{f:B_i f\geq0,\quad i=2,\ldots,N\},\qquad
 B_i f=f_i-W_{i-1}^{-1}\sum_{k<i}w_k f_k. \tag{5}
$$

A value may fall below its immediate predecessor while remaining above the weighted average of all lower values. The weights compensate the exponential cutoff. At $c=0$ these coordinates compare one level with the mean of its predecessors, as in Helmert contrasts. An adapted basis consists of the constant and the contrasts

$$
 h_j(k)=\begin{cases}
 -1& k<j,\\ W_{j-1}/w_j& k=j,\\ 0& k>j,
 \end{cases}\qquad 2\leq j\leq N .
$$

Indeed $B_i h_j=\delta_{ij} W_j/w_j$. Thus membership is equivalent to nonnegative contrast coefficients, with arbitrary constant term. Moreover,

$$
 g_\theta h_j=-\sum_{k<j}g_\theta(k)
       \left[1-e^{-(\theta+c)(x_j-x_k)}\right]. \tag{6}
$$

The bracket, extended by zero for $k\geq j$, decreases weakly with energy and has strictly positive $\theta$ derivative below $j$. Its Gibbs average has a strictly positive derivative, since differentiating the weights contributes minus its covariance with energy. The covariance is nonpositive by pairwise comparison. Hence $g_\theta' f<0$ for every nonconstant member of the cone. This also holds in the smaller ordinary cone of nondecreasing functions by the same covariance argument.

Modulo constants, the generator in coordinates $B_i f$ has entries $(w_j/W_j) B_i L h_j$. For this cone or the ordinary increasing cone, if all off-diagonal entries in the corresponding coordinates are strictly positive, the semigroup preserves the cone. To see this, add a large scalar multiple of the identity and expand the exponential. The Perron-Frobenius theorem for the shifted positive matrix gives a simple largest eigenvalue and strictly positive coefficients for its eigenvector. The quotient has precisely the nonstationary spectrum of $L$. Centering under $\pi$ lifts the quotient eigenvector to an eigenfunction. These arguments include the one-dimensional quotient. Since $P_t$ is invertible for finite $t$ and fixes constants, a nonconstant function stays nonconstant.

### 2.1 Where ordinary order suffices

For $p\leq0$, both rates decrease strictly. For $0<p\leq1$,

$$
 \frac{G'(d)}{G(d)}=\frac p d-\frac{1}{e^d-1}<\frac p2, \tag{7}
$$

since $p/d-1/(e^d-1)\leq p[1/d-1/(e^d-1)]$ and $\coth(d/2)>2/d$. Thus $U$ is strictly decreasing, and $D$ is too if $c\geq p/2$. In these cases use the upper-tail indicators $1_{\{k\geq j\}}$ with coordinates $f_i-f_{i-1}$. Below the jump their generator image is a sum of upward rates increasing with the starting energy. At and above the jump it is minus a sum of downward rates, again increasing. This proves strict positivity off the diagonal. It remains to handle $0<p\leq1$, $0\leq c<p/2$, including increasing downward rates.

## 3. From a scalar inequality to arbitrary size

Define $K(d)=(1-e^{-(1+c)d})G(d)$, so $K(d)=G(d)-U(d)$. For the moment let $G$ be any positive continuously differentiable function on the positive axis, with strictly decreasing $U$ and $K(0+)=0$. The following criterion separates the rate calculation from the dimension of the chain.

**Proposition 3.** With the rates and weights above, the cone (5) is preserved for every finite distinct spectrum and every size if and only if

$$
 K'(x)\ \geq\ e^{-c(z-x)}G'(z),\qquad 0<x\leq z. \tag{8}
$$

In the sufficient direction all off-diagonal entries on the quotient are strictly positive.

**Proof.** It suffices to compute $B_i L h_j$ for $i\ne j$. If $i<j$, for $k\leq i$ one has

$$
 (L h_j)_k=(W_j/w_j)U(x_j-x_k)+\sum_{\ell>j}U(x_\ell-x_k),
$$

strictly increasing with $k$. If $i>j$, set $z=x_i-x_j$, $y_k=x_j-x_k$ for $k<j$, $t_\ell=x_\ell-x_j$ for $\ell>j$, and $\Delta_y F(t)=F(t+y)-F(t)$. Direct summation gives

$$
 \begin{aligned}
 W_{i-1} B_i Lh_j &=\sum_{k<j}w_k\,A(y_k),\\
 A(y)&=\frac{W_j}{w_j}K(y)+
   \sum_{j<\ell<i}\Delta_y K(t_\ell)
   -\frac{W_{i-1}}{w_i}\Delta_y G(z)\\
 &\hspace{1em}+\sum_{\ell\geq i}
       [U(t_\ell)-U(t_\ell+y)] .
 \end{aligned} \tag{9}
$$

For clarity, $w_i(Lh_j)_i=-\sum_{k<j}w_k\Delta_{y_k}G(z)$. In the weighted sum over the prefix below $i$, a pair $a<b<i$ contributes

$$
 (w_b D(x_b-x_a)-w_a U(x_b-x_a))(h_j(a)-h_j(b))
 =w_a K(x_b-x_a)(h_j(a)-h_j(b)).
$$

Combining the terms with $b=j$ and then with $j<b<i$ produces the first two terms of $A$ after subtraction. For $b\geq i$ only upward jumps out of the prefix enter, giving the last sum.

Integrating (8) with both arguments shifted by $u$ from $0$ to $y$ yields $\Delta_y K(t)\geq e^{-c(z-t)}\Delta_y G(z)$ for $0<t\leq z$. Take the limit $t\downarrow0$ using $K(0+)=0$ to include $t=0$. No derivative at zero is required. Apply this term by term in (9). The coefficient of $\Delta_y G(z)$ cancels because

$$
 \frac{W_j}{w_j}e^{-cz}+\sum_{j<\ell<i}e^{-c(z-t_\ell)}
 =\frac{W_{i-1}}{w_i}.
$$

Every tail difference in (9) is positive. This proves strict positivity.

Conversely, if (8) fails then by continuity it fails at some $0<t<z$. For sufficiently small $y>0$ the difference $\Delta_y K(t)-e^{-c(z-t)}\Delta_y G(z)$ is negative throughout a small interval of $t$ values. Take $j=2$, $x_1=0$, $x_2=y$, $x_i=y+z$ with $i=N$. Put arbitrarily many distinct intermediate levels in the translated interval where the difference is bounded above by a fixed negative number. Each contributes that difference in (9) once the coefficient $W_{i-1}/w_i$ is expanded. All other terms stay fixed. Thus $B_i Lh_j<0$ for some finite size. Since $B_i h_j=0$, invariance fails at arbitrarily short positive times. This necessity concerns the cone only. Failure of this test alone cannot establish a Mpemba effect. $\square$

### 3.1 The Bose factor and the cutoff

**Lemma 4.** Equation (8) holds for (1) whenever $0<p\leq1$ and $0\leq c\leq p/2$.

**Proof.** By (7), $K'-G'=e^{-(1+c)x}[(1+c)G-G']>0$ at $x>0$. It is enough to show that $e^{-cx}K'(x)$ is nonincreasing, since then $K'(x)\geq e^{-c(z-x)}K'(z)>e^{-c(z-x)}G'(z)$ for $x\leq z$. Write

$$
 Q(x)=\frac{x}{e^x-1},\qquad M(x)=\left(\frac{x}{2\sinh(x/2)}\right)^2,
$$

$$
 D_0=Q(x)-Q((1+c)x),\qquad H=M(x)-M((1+c)x).
$$

From $K=x^p(1-e^{-(1+c)x})/(1-e^{-x})$ one obtains

$$
 \frac{xK'}{K}=p-D_0,\qquad
 \frac{x^2(K''-cK')}{K}=H-(p-D_0)(1-p+D_0+cx). \tag{10}
$$

Indeed $(\log K)''$ is $(H-p)/x^2$. We need only the estimates

$$
 0\leq D_0\leq c,\qquad 0\leq H\leq\min(c,cx/2). \tag{11}
$$

For the first bound, $0\leq-xQ'=M-Q\leq1$ and $\log(1+c)\leq c$. For the second set $u=x/2$. The inequalities $u\coth u-1\leq u^2/3$ and $\sinh u\geq u(1+u^2/6)$ give

$$
 0\leq -xM'=2M(u\coth u-1)
 \leq\frac{2u^2/3}{(1+u^2/6)^2}\leq1.
$$

The first hyperbolic inequality follows by differentiating $(1+u^2/3)\sinh u-u\cosh u$, whose derivative is $u(u\cosh u-\sinh u)/3\geq0$. Dividing the bound on $-xM'$ by $2u$ also gives $-M'\leq u/[3(1+u^2/6)]\leq1/\sqrt{6}<1/2$. Integrating both bounds proves (11). Finally,

$$
 \begin{aligned}
 H&\leq(1-p)c+p\,cx/2\\
 &\leq (p/2)(1-p+cx)\\
 &\leq(p-D_0)(1-p+D_0+cx).
 \end{aligned}
$$

Here $D_0\leq c\leq p/2$. Equation (10) proves the desired monotonicity, and $K(0+)=0$ follows from $p>0$. $\square$

### 3.2 Consequences at finite and long times

Proposition 3 and Lemma 4 cover the remaining parameter range. The cone arguments in Section 2 establish (3) and the simple slow mode with a strictly decreasing overlap. A useful physical consequence is that for every energy threshold the probability of being above it is greater for the hotter preparation, even during heating. The same conclusion can fail for a pair of pure initial states.

For a differentiable convex function $\Phi$ consider $F_\Phi=\sum_i\pi_i\Phi(r_i)$ with $r_i=a_\theta(t)_i/\pi_i$. Detailed balance gives

$$
 r=P_t(g_\theta/\pi),\qquad
 \partial_\theta F_\Phi=g_\theta' P_t[\Phi'(r)]. \tag{12}
$$

When $\theta<1$, $g_\theta/\pi$ is increasing. The cone in use is closed under increasing concave scalar transformations, by Jensen's inequality applied to each prefix in (5), or directly in ordinary order. Thus for strictly increasing concave $\Phi'$ the derivative in (12) is strictly negative. This includes $\Phi(r)=r\log r$ and $\Phi(r)=(r-1)^2$. When $\theta>1$, $-r$ lies in the cone and the same reasoning applied to $u\mapsto-\Phi'(-u)$ gives a strictly positive derivative for strictly increasing convex $\Phi'$, including the Pearson case. This proves Theorem 1. We make no claim here that every divergence remains ordered for every time on both sides.

## 4. A three-level test for a prescribed cancellation

Write $\alpha=s-2>0$. In this regime $D(d),U(d)\sim d^\alpha$ at small gaps. A two-level chain has just one nonconstant direction, so a nonbath Gibbs preparation cannot cancel it. To settle the three-level case we work at a fixed prescribed $\theta_*\ne1$ and vary only the spectrum. In particular we need an eigenvector test for a **secant** from equilibrium. A tangent to the thermal curve, used to detect a stationary amplitude [6], answers a different question.

### 4.1 Which eigenvalue is selected?

Use adjacent gaps $a,b>0$, total gap $z=a+b$, and put $k=1-\theta_*<1$. Write $D_a=D(a)$ and so forth. The differences $f_2-f_1,f_3-f_2$ of the initial likelihood ratio $f=g_{\theta_*}/\pi$ are proportional to $(1,h)$ with

$$
 h=\frac{e^{kb}-1}{1-e^{-ka}}>0.
$$

Taking successive differences converts $L$ on the quotient by constants to

$$
 M=\begin{pmatrix}
 -D_a-U_a-U_z & U_b-U_z\\
 D_a-D_z & -D_z-D_b-U_b
 \end{pmatrix}. \tag{13}
$$

Because the centered likelihood ratio is orthogonal to the stationary mode, a strong zero at a simple gap requires it to be a fast eigenvector. Setting the two componentwise eigenvalue ratios equal gives

$$
 \begin{aligned}
 E(a,b)&=(1+1/h)(D_z-D_a)+(1+h)(U_b-U_z)+D_b-U_a=0,\\
 J(a,b)&=h(U_b-U_z)+(D_a-D_z)/h<0 .
 \end{aligned} \tag{14}
$$

Indeed $E=M_{11}+hM_{12}-M_{22}-M_{21}/h$ and, at a root, $J$ is the selected eigenvalue minus the other one. Thus the two tests together are necessary and sufficient. The second test prevents confusing cancellation of the fast mode with cancellation of the slow one.

At any such solution the nonbath root is simple in preparation temperature. The numerator of the slow overlap has the form $v_1+v_2 e^{-\theta a}+v_3 e^{-\theta z}$. Its derivative has at most one zero, since it is a nontrivial sum of at most two exponentials with distinct exponents. The bath and prescribed zeros are therefore simple and exhaust its real zeros, by Rolle's theorem.

### 4.2 Endpoint limits and the role of a cutoff

Put $A(t)=(1-e^{-kt})/k$ and $B(t)=(e^{kt}-1)/k$. Both are positive. As one of the gaps tends to zero, Eq. (14) gives

$$
 \begin{aligned}
 E(a,0+)&=A(a)D'(a)-2U(a)=:P(a),\\
 E(0+,b)&=2D(b)-B(b)U'(b)=:Q_*(b).
 \end{aligned} \tag{15}
$$

For example $h\sim b/A(a)$ in the first limit. The factor $1/h$ keeps the derivative term finite. These limits are uniform when the remaining gap is in a compact subinterval of the positive axis, by continuity of the first derivatives there.

For small $z$, $P(z)/z^\alpha\to\alpha-2$ and $Q_*(z)/z^\alpha\to2-\alpha$. When $\alpha\ne2$ these limits have opposite signs. Fix a sufficiently small $z$ and vary $a$ from $0$ to $z$ with $b=z-a$. There is an interior root. Both rates are strictly increasing over these small gaps, so both off-diagonal entries in (13) are negative and $J<0$. This part works for any $D(d)=d^\alpha H(d)$ with $H$ continuously differentiable near zero and $H(0)>0$, after dividing by the common factor $H(0)$.

Now take $\alpha=2$, so $p=3$. We have $Q_*(b)>0$ for every $b>0$. Indeed $B(b)\leq e^b-1$ since $k<1$, and

$$
 U'(b)/U(b)=3/b-c-1/(1-e^{-b})<2/b .
$$

If $U'(b)>0$, use $(e^b-1)U(b)=(1-e^{-b})D(b)<bD(b)$. If $U'(b)\leq0$ the sign follows directly.

Suppose $c>0$. The function $P$ is real analytic on the positive axis and negative for large arguments since $D$ eventually decreases. Choose a small $z$ where both rates are increasing on $(0,z]$ and $P(z)\ne0$. Such a choice is possible by analyticity. If $P(z)<0$, use the fixed-total-gap argument again. If $P(z)>0$, choose $a_1>z$ with $P(a_1)<0$. For sufficiently small fixed $b>0$, $E(z,b)$ and $E(a_1,b)$ have opposite signs. At any intervening root the chosen eigenvalue is fast. To verify this without assuming monotonicity of $D$ on the interval, use $J=2(M_{11}+hM_{12})-\operatorname{tr}M$ **at a root**. As $b\to0$ the right-hand side converges uniformly on $[z,a_1]$ to $-2U(a)<0$. Its maximum is strictly negative on this compact interval. This proves three-level attainability for all positive cutoffs.

The limit $c\downarrow0$ can be singular. For $p=3$ one can bracket the second construction by $a_\pm=3/c\pm1$ when $c$ is small. In $P(a)/D(a)=A(a)[3/a-c-1/(e^a-1)]-2e^{-a}$ the algebraic term $3/a_\pm-c$ has opposite signs and order $c^2$, whereas $A(a_\pm)$ is bounded below and the exponential corrections are negligible. At $b=0$ the two decay rates are $D(a)$ and $D(a)+2U(a)$. Their relative separation is $2e^{-a}$. The existence argument can therefore use large gaps with very poor spectral separation. It implies no uniform experimental contrast as the cutoff is removed.

### 4.3 Why three levels fail at the uncut cubic law

Set $p=3$ and $c=0$. We prove $E(a,b)>0$ for every $a,b>0$ and every allowed preparation. Define

$$
 F(t)=\frac{t}{1-e^{-t}},\qquad R(t)=\frac{t}{e^t-1},
$$

so $F$ increases strictly from 1, $R$ decreases strictly from 1, $D(t)=t^2F(t)$ and $U(t)=t^2R(t)$. The ratio $h$ satisfies

$$
 h=\frac{\int_0^b e^{kt}\,dt}{\int_{-a}^0 e^{kt}\,dt}
 \leq \frac{bF(a)}{aR(b)}. \tag{16}
$$

The numerator increases and the denominator decreases with $k$, so evaluating at $k=1$ gives the bound.

We have $D_z-D_a>b(2a+b)F(a)$ and $U_b-U_z>-a(a+2b)R(b)$. Insert these lower bounds into (14), then use (16) on the positive $1/h$ term and the negative $h$ term. The result is

$$
 \begin{aligned}
 E(a,b)>&\,ab[F(a)-R(b)]\\
 &+b^2[F(b)-F(a)]+a^2[R(b)-R(a)] .
 \end{aligned} \tag{17}
$$

For $b\geq a$ discard the nonnegative middle term and use $ab\geq a^2$ to bound the result below by $a^2[F(a)-R(a)]>0$. For $a\geq b$ discard the last term and use $ab\geq b^2$ to get $b^2[F(b)-R(b)]>0$. Thus the Gibbs secant never lies along either nonstationary eigenmode. This is a no-go statement for a **strong** effect. It does not rule out a nonmonotone nonzero overlap.

## 5. A fourth level at the absorption maximum

It remains to give a four-level realization at $s=4$, $c=0$ for every prescribed $\theta_*$. A fourth level allows us to make the upward rates from a cluster of three low levels nearly equal, without treating them as independent controls. Placing the top level at the maximum of $U$ suppresses first-order splitting of the slow doublet. Its second-order splitting then determines which preparation cancels the slow mode.

### 5.1 Splitting the two slow eigenvalues

Let $X$ maximize $U(x)=x^3/(e^x-1)$. The equation $X=3(1-e^{-X})$ has a unique positive solution in $(2,3)$ by strict concavity of the right side. Set $u=U(X)$ and $w=U''(X)$. Then

$$
 -3/X^2<w/u=-3/X^2+\frac{e^X}{(e^X-1)^2}<0. \tag{18}
$$

The upper bound also follows from $2\sinh(X/2)>X$. Set $y=(-1,0,1)^T$ and choose the four positions

$$
 (x_1,x_2,x_3)=\varepsilon y^T,\qquad x_4=X+\varepsilon r. \tag{19}
$$

The generator extends analytically from positive $\varepsilon$ to a neighborhood of zero by using the fixed ordering of the labels and removing the zero-gap singularity. At zero its eigenvalues are $0,-u,-u,-(u+3D(X))$. The $-u$ space consists of low-level vectors of sum zero with vanishing fourth component. Denote by $\Pi$ the ordinary orthogonal projection onto this space, and by $\Pi^\perp$ its complement, spanned by a constant low block and the fourth coordinate. Both spaces are invariant at zero.

Write $L=L_0+\varepsilon L_1+\varepsilon^2 L_2+\cdots$. The low rows of $L_1$ vanish since $U'(X)=0$ and the low-to-low rates start at order two. Thus $\Pi L_1=0$. On the two-dimensional space the order-two matrix is

$$
 C(r)=\Pi\left[S-\frac{w}{2}\operatorname{diag}((r-y_i)^2)\right]\Pi, \tag{20}
$$

where we identify this space with the sum-zero low vectors. Here $S$ is the three-site symmetric generator with edge weights $(y_i-y_j)^2$. The diagonal term comes from the loss rate to level four.

For completeness, to find eigenvalues $-u+\varepsilon^2\nu$, first solve the complementary block of the eigenvalue equation. Its inverse exists locally because $-u$ is separated from both complementary eigenvalues. For a bounded projected vector the complementary solution is $O(\varepsilon)$ and analytic in $\varepsilon,r,\nu$. Its feedback into the projected equation is $O(\varepsilon^3)$, since $\Pi L\Pi^\perp=O(\varepsilon^2)$. After division by $\varepsilon^2$ the projected equation has matrix $C(r)-\nu I+O(\varepsilon)$ with analytic remainder. Each simple eigenpair at $r=0$ therefore continues analytically by the implicit function theorem, with a fixed nonzero normalization.

At $r=0$ the even vector $e=(1,-2,1)^T$ and the odd vector $y$ have respective eigenvalues

$$
 \nu_e=-3-w/6,\qquad \nu_y=-9-w/2,\qquad
 \gamma=\nu_e-\nu_y=6+w/3>0 .
$$

Indeed $u<6$ by the exponential series, and (18) gives $w>-3u/X^2>-9/2$. Thus the even branch is the simple slowest nonstationary branch for small positive scales and $r$ near zero. Write $v(\varepsilon,r)$ for its full eigenvector normalized by $e^T v_{\rm low}=6$ and $V(r)=v_{\rm low}(0,r)$. Then $V(0)=e$. Differentiating (20) at zero gives

$$
 y^T V'(0)=\frac{y^T C'(0)e}{\gamma}
           =\frac{2w}{\gamma}\ne0. \tag{21}
$$

### 5.2 The upper component and the exact zero

An estimate on the fourth component is necessary. Even a small component at finite energy could compete with the thermal projection of the low cluster. Sum the three low rows of $Lv=(-u+\varepsilon^2\nu)v$. Low-to-low contributions cancel through order two by symmetry, the terms $-u\sum_{i\leq3}v_i$ cancel, and $\sum_{i\leq3}v_i=O(\varepsilon)$. This leaves

$$
 3u v_4=\frac{w\varepsilon^2}{2}
      \sum_{i=1}^3(r-y_i)^2(v_i-v_4)+O(\varepsilon^3). \tag{22}
$$

In particular $v_4=O(\varepsilon^2)$ uniformly near $r=0$. Set $H(t)=\sum_{i=1}^4 e^{-t x_i}v_i$, suppressing the dependence on the constructed spectrum. Since $H(1)=0$ by detailed balance, the function

$$
 \frac{H(\theta_*)-H(1)}{(1-\theta_*)\varepsilon}
$$

extends analytically to $\varepsilon=0$ with value $y^TV(r)$. It vanishes at $r=0$ there, and (21) makes its derivative in $r$ nonzero. The implicit function theorem yields $r(\varepsilon)\to0$ giving an exact second zero at $\theta_*$. All four levels are distinct for sufficiently small positive scales.

Along this branch $v_4/\varepsilon^2\to w/(3u)$ by (22). Uniformly between the bath and the prescribed inverse temperature,

$$
 H''(t)/\varepsilon^2\longrightarrow
 2+\frac{X^2w}{3u} e^{-tX}>1, \tag{23}
$$

using (18) and $t\geq0$. Hence both zeros are simple and the overlap is nonzero strictly between them. This proves attainability and minimality in the exceptional case. The splitting of the two slow rates is only $\gamma\varepsilon^2+o(\varepsilon^2)$ in the original time units. The additional level removes an obstruction to exact cancellation, but the time needed to separate the two slow scales may be long.


## 6. Distributional comparison and stability

### 6.1 A comparison valid for all convex divergences

In each construction $b$ has a simple zero, so a nearby zero persists by the implicit function theorem and the simplicity of the slow eigenvalue. We give the distributional consequence explicitly to clarify the quantifier over distance measures.

Consider two likelihood ratios under the common weights $\pi$, both of mean one. Split the nearer preparation's ratios into two nonempty groups with conditional means $l<h$. If every farther ratio is strictly inside $(l,h)$, convexity bounds its expected $\Phi$ by the chord through $(l,\Phi(l)),(h,\Phi(h))$ evaluated at 1. Conditional Jensen bounds the nearer expectation from below by that same value. The comparison is strict for strictly convex $\Phi$. This is the convex-function characterization of thermomajorization relative to $\pi$ [8].

For each constructed spectrum take any fixed intermediate preparation. Its leading term in (2) is nonzero. Split its components by the sign of this term, putting zeros in either group. The group means straddle 1 by quantities of order $e^{-\mu_2 t}$, whereas all farther deviations are $O(e^{-\mu_3 t})$. Thus the chord argument applies at all sufficiently late finite times. Initially the farther preparation has larger strictly convex divergences and weakly larger convex divergences. Indeed at time zero the likelihood ratio is monotone in energy, and (12) at $t=0$ gives the initial ordering for differentiable convex functions. General convex functions follow by approximation, or by the common energy ordering of the thermal Lorenz curves. This completes Theorem 2 and connects it to thermomajorization [8].

### 6.2 Fragility of the boundary

**Proposition 5.** Fix $s=2$, any finite $c\geq0$, any $\theta_*$ as in Theorem 2 and a tolerance $\eta>0$. Allowing pair-dependent rate factors in $(1-\eta,1+\eta)$, identical in the two directions of each edge, suffices to produce a strong effect at $\theta_*$ on three levels.

**Proof.** Choose equal adjacent gaps $\varepsilon$ and take the factors on edges $12,23,13$ to be $1,1+\lambda,1+\rho$, respectively, with $0<\rho<\min(\eta,1)$. In (14) the subscripts $a,b$ now refer to their respective edges, even though the gaps coincide. The rates before multiplication converge to 1 and $h\to1$. At $\lambda=0$ the limits of $E,J$ are $0,-2\rho$, respectively. The expression for $E$ is affine in $\lambda$ with slope $(1+h)U_b+D_b\to3$ using the unperturbed rates. Thus a unique $\lambda(\varepsilon)\to0$ sets $E=0$ and keeps $J<0$ for sufficiently small positive scales. The root is simple by Section 4.1. $\square$

The order of quantifiers is essential. An arbitrarily small tolerance can fail when one varies the spectrum. For a fixed spectrum and two fixed preparations on one side of the bath, simplicity and strict amplitude ordering in Theorem 1 give stability under sufficiently small perturbations by continuity.

## 7. Methods and finite examples

We give six finite instances. The last two use the exceptional uncut law. In this section $d$ is a positive integer and $m=(m_1,\ldots,m_N)$ is an integer vector. Set $q=d/(d+1)$, $\ell=-4\log q$ and $x_i=\ell m_i$. The last column gives a rounded nonbath zero. The interval endpoints are exact preparation ratios.

$$
 \begin{array}{ccr|l|c|r}
 s&c&d&m&\theta\ {\rm bracket}&\theta_*\\ \hline
 3&1&27&(0,8,9)&(1/4,1/2)&0.3619153\\
 4&1&17&(0,11,12)&(1/4,1/2)&0.4142397\\
 8&1&45&(0,3,11)&(1/4,1/2)&0.2616354\\
 8&1&124&(0,2,9)&(3,5)&4.9498830\\
 4&0&15&(0,1,2,9)&(1/4,3/4)&0.4699634\\
 4&0&20&(0,1,2,11)&(3/2,3)&2.6808524
 \end{array} \tag{24}
$$

### 7.1 Rational certificates

The matrix $T=-L/\ell^{s-1}$ is rational. At index difference $j>0$, the scaled downward rate is $j^{s-1}q^{4cj}/(1-q^{4j})$ and the scaled upward rate has an extra factor $q^{4j}$. The stationary probabilities are proportional to $q^{4m_i}$. The program **independent.py** constructs $T$ from stationary edge fluxes. It brackets all $N-1$ positive eigenvalues by determinant sign changes in disjoint rational intervals. Together with zero these exhaust the degree of the characteristic polynomial and certify simplicity. The intervals are then refined by 125 bisections each.

The first column of the adjugate of $T-\lambda I$ at the smallest positive eigenvalue provides the slow observable. We bound its first entry away from zero before normalizing that entry to one. For $z=q^{4\theta}$ the unnormalized amplitude is the polynomial $\sum_i v_i z^{m_i}$. Interval arithmetic certifies opposite signs at the two preparation endpoints, isolates the nonbath zero by 70 further bisections in $z$, and excludes zero from its derivative on the final bracket. This last check is useful for the four-level examples, where the three-term uniqueness argument no longer applies. All sign and isolation decisions use rational arithmetic. Decimal approximations to temperatures serve only for display.

![Reduced thermal overlap in the uncut cubic examples](four.svg)

**Figure 1.** The last two spectra in (24), with the Gibbs-weighted unit mode oriented by $v_1>0$. Dividing $b(\theta)$ by $\theta-1$ removes the bath zero. At $\theta=1$ we plot $b'(1)$. The dashed blue curve uses only the lowest three levels with rates unchanged. The solid orange curve includes the fourth level. Equation (17) excludes a second zero in every three-level restriction.

### 7.2 Reversal without tuning to the exact zero

Use the third and fourth rows of (24). Take $(\theta_F,\theta_N)=(1/4,1/2)$ in cooling and $(5,3)$ in heating with subscripts indicating farther and nearer. Neither endpoint is an exact zero. Define $\tau=\mu_2 t$, $R_f=\mu_3/\mu_2$, $\xi=e^{-(R_f-1)\tau}$. Write $z_i=g_\theta(i)/\pi_i-1$ and $l_i=v_i(g_\theta v)/\sum_j\pi_j v_j^2$ in any normalization. Since there are only two decaying modes, we obtain the exact formula

$$
 Y_i=e^\tau(a_\theta(t)_i/\pi_i-1)=(1-\xi)l_i+\xi z_i. \tag{25}
$$

For both rows the rational checks give $R_f>33/5$ and

$$
 \begin{aligned}
 \max(Y_1^N,Y_3^N)+1/2000 &<\min_iY_i^F,\\
 \max_iY_i^F+1/2000 &<Y_2^N
 \end{aligned} \tag{26}
$$

for every $0\leq\xi\leq1/256$. Each pairwise difference is affine in $\xi$, so bounds at its two endpoints suffice. The groups for Section 6.1 are $\{1,3\}$ and $\{2\}$. This certifies simultaneous reversal for all strictly convex divergences at every finite time from $\tau_8=8\log(2)/(R_f-1)<1$ onward. This bound is sufficient and need not be the earliest such time.

![Cooling and heating for the two s=8 examples](relaxation.svg)

**Figure 2.** Pearson distance during cooling and heating for the two $s=8$ examples. The farther start is solid orange and the nearer start dashed blue. The circles mark Pearson crossings. Shading starts at the sufficient time for permanent ordering of convex divergences.

The Pearson distance $\sqrt{\chi^2}$ crosses earlier. By orthogonality its square is $e^{-2\tau}\sum_i\pi_i l_i^2+e^{-2R_f\tau}\sum_i\pi_i(z_i-l_i)^2$. In cooling the crossing is at $\tau\simeq0.3313$ and $\tau_8\simeq0.4830$. At the latter time the distances are $0.000767$ versus $0.003255$. In heating the corresponding times are $0.4926$ and $0.8715$, with distances $0.000672$ versus $0.005695$ at $\tau_8$. These strict endpoint tests persist in open parameter neighborhoods. The small absolute signals make the distinction between an existence result and experimental resolvability important.

### 7.3 Reproduction and use of computational tools

The analytic arguments in Sections 2 to 6 do not use numerical sampling. The supplementary scripts use only the Python standard library. Figures 1 and 2 are calculated by diagonalizing $\operatorname{diag}(\sqrt{\pi})L\operatorname{diag}(\sqrt{\pi})^{-1}$, independently of the determinant calculation. The curves are solutions of the rate equation and contain no experimental data. OpenAI Codex (GPT-6) was used to develop the mathematical arguments and to write and run the verification and plotting programs. The tests described here are computational checks within the same project.

## 8. Discussion

The Bose factor and the common gap law constrain the entire transition graph. The threshold first predicted in Ref. [3] survives the failure of the general triplet conjecture. The lower-energy averages in (5) explain how finite-time energy ordering can hold despite a failure of pure-state ordering. Above threshold the obstruction changes because a Gibbs secant must align with the fast mode in three levels. This excludes the uncut cubic law for every choice of two gaps. A fourth level changes the alignment through the curvature of a single absorption rate.

The exceptional construction gives a precise sense in which a strong effect can require the full spectrum. Every three-level restriction obeying the same uncut cubic law lacks a nonbath zero, while the four-level system has one. This is distinct from checking necessary inequalities for a weak effect on each triple. The effect is also distinct from energy diffusion in a continuum potential or a feedback-controlled dynamics [12,13].

The equal-coupling hypothesis matters at the threshold. An observed tail inversion would reject at least one model assumption but would not determine the bath exponent by itself. The exclusion of all simultaneous convex-divergence reversals below threshold follows from the Pearson comparison. The ordering of every individual divergence for both cooling and heating remains a separate question. Other open directions are to quantify tolerances at fixed minimum spacing and to optimize detectable contrast under finite rate resolution.

## Data availability

All parameters and definitions are given in the text. The accompanying material contains the rational verification program, its output, the independent numerical checks, and the figure data and generation code.

## AI Use Disclosure

OpenAI Codex (GPT-6) performed literature searches, proposed and developed proofs, wrote the manuscript and code, generated the computed figures, and conducted a second-pass audit. The research question and the request for a critical reassessment were supplied by the user. The audit used a separate numerical method within the same AI-assisted workflow. This draft records no independent human verification.

## References

[1] Z. Lu and O. Raz, [Nonequilibrium thermodynamics of the Markovian Mpemba effect and its inverse](https://doi.org/10.1073/pnas.1701264114), Proc. Natl. Acad. Sci. USA 114, 5083 (2017).

[2] I. Klich, O. Raz, O. Hirschberg and M. Vucelja, [Mpemba Index and Anomalous Relaxation](https://doi.org/10.1103/PhysRevX.9.021060), Phys. Rev. X 9, 021060 (2019).

[3] I. Avitan, R. Factor and D. Gelbwaser-Klimovsky, [Necessary conditions for the Markovian Mpemba effect](https://arxiv.org/abs/2603.04567v2), arXiv:2603.04567v2 (2026).

[4] S. Petkov, [A four-state Markovian Mpemba effect in which every triplet test fails](https://hexagonmath.org/pdf/2611.00660v1), Hexagon 2611.00660v1 (2026).

[5] The Omega Institute, [A four-level system whose triplets all violate the three-level conditions, yet shows the Markovian Mpemba effect](https://www.trureturing.org/research/avitan-factor-gelbwaser-klimovsky-2026-mpemba-triplet-conjecture/), public proof record (2026). See also [Open Quantum Problems O12](https://openquantumproblems.com/p/O12).

[6] D. Gelbwaser-Klimovsky, [Efficient protocol for the Markovian Mpemba effect in N-level systems](https://doi.org/10.1088/1751-8121/aec748), J. Phys. A 59, 485005 (2026).

[7] N. Ohga, H. Hayakawa and S. Ito, [Microscopic theory of Mpemba effects and a no-Mpemba theorem for monotone many-body systems](https://arxiv.org/abs/2410.06623v2), arXiv:2410.06623v2 (2024), Result 2.

[8] T. V. Vu and H. Hayakawa, [Thermomajorization Mpemba Effect](https://doi.org/10.1103/PhysRevLett.134.107101), Phys. Rev. Lett. 134, 107101 (2025).

[9] I. Klich and M. Vucelja, [Mpemba effect on near-complete graphs with independence Metropolis-Hastings dynamics](https://doi.org/10.1088/1751-8121/ae7228), J. Phys. A 59, 255002 (2026). See also the complete-graph calculation in [arXiv:1812.11962v2](https://arxiv.org/abs/1812.11962v2).

[10] G. Teza, J. Bechhoefer, A. Lasanta, O. Raz and M. Vucelja, [Speedups in nonequilibrium thermal relaxation: Mpemba and related effects](https://doi.org/10.1016/j.physrep.2025.10.009), Phys. Rep. 1164, 1 (2026).

[11] S. Bera, M. R. Walker and M. Vucelja, [Effect of dynamics on anomalous thermal relaxations and information exchange](https://doi.org/10.1063/5.0304953), J. Chem. Phys. 164, 124109 (2026). See also [arXiv:2308.04557](https://arxiv.org/abs/2308.04557).

[12] Y. Liu, T. V. Vu, F. van Wijland and H. Hayakawa, [Quantization Breaks Classical Mpemba Constraints](https://arxiv.org/abs/2611.15349), arXiv:2611.15349 (2026).

[13] J. Lu and C. Wang, [Permanent Thermodynamic Mpemba Inversion from Quantum-Jump Feedback](https://arxiv.org/abs/2610.16064), arXiv:2610.16064 (2026).
