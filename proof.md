# Stationary nutation periods of a symmetric top

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

Fix both conserved angular momentum components of a symmetric top. Vary only its energy. Even when there is just one potential well, the time for the axis to nod down and back can have two separate peaks.

## Question

Consider the harmonic Lagrange top with transverse moment of inertia one. Write $u=\cos\theta$ for the vertical component of the symmetry axis. The external potential in our units is $u+\gamma u^2$ with $\gamma>0$. Let $j$ and $s$ be the vertical and body-axis angular momenta, and take
$$
       A=(j-s)^2/4>0,\qquad B=(j+s)^2/4>0.
$$
With a constant subtracted from the energy the motion satisfies
$$
 \tfrac12\dot\theta^2+V(u)=h,\qquad
 V(u)=u+\gamma u^2+\frac A{1-u}+\frac B{1+u}.
$$
Let $h_0=\min_{-1<u<1}V(u)$. For $h>h_0$ the two turning points $a<b$ in $(-1,1)$ solve $V(u)=h$. Define the nutation period by
$$
 T(h)=\sqrt2\int_a^b
       \frac{du}{\sqrt{(1-u^2)(h-V(u))}} .
$$

**For every fixed $A,B,\gamma>0$, does $T'(h)$ have at most three distinct zeros on $h_0<h<\infty$?**

The count excludes steady precession at $h=h_0$. The derivative is taken at fixed momenta.

\newpage

## Results for review

**Theorem 1.** For all $A,B,\gamma>0$, the number of zeros is at most five, even with multiplicities.

**Theorem 2.** For each fixed $\gamma>1/2$ there exists $\epsilon>0$ such that for every $0<A,B<\epsilon$ there are exactly three zeros. They are simple and give two maxima separated by a minimum. The same conclusion holds for the explicit example
$$
                       \gamma=2,\qquad A=B=1/1000 .
$$
No relative size condition on $A,B$ is needed in the first assertion.

**Theorem 3.** In the ordinary gravity case $\gamma=0$ with $A,B>0$, let $u_0$ minimize $V$ and put $c_0=h_0-2u_0$. There is exactly one critical energy if
$$
                8c_0^2+8c_0u_0-u_0^2<15 .
$$
It is a simple maximum. Otherwise $T'(h)<0$ throughout $h>h_0$, including the case of equality in the parameter test.

## Strategy

For the harmonic top we use the elliptic curve of the motion. A differential equation for the periods produces a sextic polynomial whose zeros control stationary periods. The positions of three possible poles in the equation matter to the count. A separate argument handles the ordinary top by comparing ratios of two positive series.

Sections 1–4 prove Theorem 1. Sections 5–6 prove Theorem 2, with the finite example certified separately from the small-parameter argument. Sections 7–8 prove Theorem 3. Section 9 discusses the remaining gap.

\newpage

# 1. Mechanical reduction and endpoints

The rotational kinetic energy in Euler angles is
$$
 \tfrac12(\dot\theta^2+\dot\phi^2\sin^2\theta)
     +\tfrac12 I_3(\dot\psi+\dot\phi\cos\theta)^2,\qquad I_3>0.
$$
The momenta conjugate to $\phi,\psi$ are $j,s$. At fixed values the energy includes
$$
   \frac{(j-su)^2}{2(1-u^2)}+\frac{s^2}{2I_3}
   =\frac A{1-u}+\frac B{1+u}
                         +\frac{s^2}{2I_3}-\frac{s^2}{2}.
$$
Subtracting the last two terms gives the stated energy $h$. All positive $A,B$ are realized, for instance by $j=\sqrt A+\sqrt B$, $s=\sqrt B-\sqrt A$. Their positivity keeps the motion away from the Euler angle singularities at either pole.

For $\gamma\ge0$ the function $V$ diverges at both ends and $V''>0$ in the interior. There is a unique nondegenerate minimum at $u_0$. The equation for $u$ is $\dot u^2=2f(u)$ with
$$
 \begin{aligned}
 f(u)&=(1-u^2)(h-V(u))\\
     &=\gamma u^4+u^3-(h+\gamma)u^2+(B-A-1)u+h-A-B.
 \end{aligned} \tag{1}
$$
Doubling the travel time between the two roots gives the period in the question. It is the period of the tilt, regardless of how much the top precesses during one cycle.

For $\gamma>0$ the roots of $f$ are
$$
                     l<-1<a<b<1<r,
$$
since $f(-1)=-2B$, $f(1)=-2A$ and the leading coefficient is positive. At $h=h_0$ the interior pair coalesces and the two outer roots remain simple. For $\gamma=0$ there are three roots $a,b,r$ with $r>1$ and the same coalescence.

\newpage

## Analyticity

For $h>h_0$ the roots are simple. Factoring out $(u-a)(b-u)$ in the integral and mapping $[a,b]$ affinely to $[-1,1]$ proves real analyticity of $T$. Its derivative also has a finite limit at $h_0$. Indeed near $u_0$ use the analytic coordinate
$$
         v=(u-u_0)\sqrt{\frac{V(u)-h_0}{(u-u_0)^2}}
$$
with positive derivative. After putting $v=\sqrt{h-h_0}\,y$ the period is the integral of an analytic function of $v$ times $(1-y^2)^{-1/2}$ on $[-1,1]$. Odd terms integrate to zero, giving analyticity in $h-h_0$.

# 2. Elliptic invariants

In this section and through Section 6 assume $\gamma>0$. For $f=a_4 u^4+a_3u^3+a_2u^2+a_1u+a_0$ use
$$
 \begin{aligned}
 I&=12a_4a_0-3a_3a_1+a_2^2,\\
 J&=72a_4a_2a_0+9a_3a_2a_1-27a_4a_1^2\\
   &\hspace{19mm} -27a_3^2a_0-2a_2^3 .
 \end{aligned}
$$
Writing $x=h+7\gamma$ and $\tau=108\gamma$, substitution of (1) gives
$$
             I=x^2+p,\qquad J=2x^3-\tau x^2+q x+w \tag{2}
$$
for coefficients $p,q,w$ independent of $x$. A prime on a function of energy will mean $d/dh=d/dx$.

Let $\alpha=f'(l)$, $\beta=f''(l)/2$, $\chi=f'''(l)/6$ where these three derivatives are in $u$. Set
$$
             X=\frac{\alpha}{4(u-l)}+\frac{\beta}{12}.
$$

\newpage

Here $\alpha<0$, so $X$ increases on $[a,b]$. The identities
$$
 \begin{aligned}
 P(X)&=4X^3-gX-v,\qquad g=I/12,\quad v=J/432,\\
 P(X)&=\frac{\alpha^2 f(u)}{16(u-l)^4},\qquad
 \frac{dX}{\sqrt{P(X)}}=\frac{du}{\sqrt{f(u)}}
 \end{aligned} \tag{3}
$$
follow by expansion. For example $I=\beta^2-3\alpha\chi$ and $J=9\alpha\beta\chi-27\gamma\alpha^2-2\beta^3$ in the expansion about $l$. Let $e_1<e_2<e_3$ be the images of $a,b,r$ respectively. These are the three real roots of $P$. Put
$$
 d=e_3-e_1,\qquad z=(e_2-e_1)/d,\quad
 M=1-z+z^2,\qquad
 K(z)=\int_0^{\pi/2}\frac{d\theta}{\sqrt{1-z\sin^2\theta}} .
$$
We use the parameter convention for $K$. Substitution of $X=e_1+(e_2-e_1)\sin^2\theta$ gives
$$
              T=\frac{\sqrt2}{\sqrt d}K(z),\quad
              I=16d^2 M,\quad
              Y:=\frac J{2I^{3/2}}=
              \frac{(1+z)(1-2z)(2-z)}{2M^{3/2}} . \tag{4}
$$
The last two identities follow from $e_1+e_2+e_3=0$.

## Signs of the derivatives

The parameter $0<z<1$ gives
$$
                \frac{dY}{dz}=-\frac{27z(1-z)}{4M^{5/2}}<0.
$$
Hence $-1<Y<1$. Also $M^{1/4}K(z)$ is strictly increasing with positive derivative for $0<z<1$. Indeed $K'/K\ge1/4$ by log convexity of the integral and its value and derivative at zero.

\newpage

For log convexity, each positive integrand is log convex in $z$, and integrating preserves this by Hölder's inequality. Adding $(2z-1)/(4M)$ to the bound $1/4$ gives a strictly positive result. Thus $T$ is a positive constant times $I^{-1/4}$ times a strictly decreasing function of $Y$ with strictly negative derivative.

Define
$$
   L=4I^3-J^2,\qquad D=2IJ'-3JI'.
$$
Then $L>0$ and $Y'=D/(4I^{5/2})$. We obtain the following sign rules.
$$
 \begin{array}{lll}
 x\ge0,\ D\ge0,\ (x,D)\ne(0,0) &\Longrightarrow&T'<0,\\
 x\le0,\ D\le0,\ (x,D)\ne(0,0) &\Longrightarrow&T'>0.
 \end{array} \tag{5}
$$

At $x_0=h_0+7\gamma$ we have $I>0$, $L=0$ and $D<0$. In fact $z$ vanishes like a positive constant times $\sqrt{x-x_0}$ by the nondegenerate minimum and the regular transformation (3). Formula (4) gives $Y=1-27z^2/8+O(z^3)$ there. This gives the strict sign by the formula for $Y'$.

If $x_0\le0$ we also have $D<0$ throughout $[x_0,0]$. At $x_0$ the sign of $D$ implies $J'<0$ since $J>0$ and $I'\le0$. On this interval $J''=12x-2\tau<0$, hence $J'<0$ throughout. As long as $J>0$,
$$
                    D'=2IJ''-I'J'-6J<0 .
$$
If $J$ reaches zero the expression for $D$ itself stays strictly negative while $J\le0$. This proves the claim.

In particular all poles introduced by dividing by $D$ on the open energy interval occur at $x>0$, and $T'$ is strictly negative at every such pole.

\newpage

# 3. A differential equation for the period

Let $T_0=T$ and
$$
                  T_1=\sqrt2\int_{e_1}^{e_2}\frac{X\,dX}{\sqrt{P(X)}} .
$$
For $x>x_0$ their derivatives satisfy
$$
 \binom{T_0'}{T_1'}=
 \begin{pmatrix}
       U & W\\ -gW/12& -U
 \end{pmatrix}
 \binom{T_0}{T_1},
 \qquad
             U=-\frac{L'}{12L},\qquad W=\frac{2D}{L}. \tag{6}
$$
Here and below $P(X)$ is the cubic of (3).

To justify differentiation, at any fixed energy take a small contour enclosing the first two roots and avoiding the third. A branch of the square root exists along a neighborhood of the contour since it encloses two zeros. The contour integrals equal twice the real integrals up to a common sign, by shrinking around the cut. Locally in energy the contour stays fixed, so differentiation under the integral is allowed.

For $i=0,1$ let $(u_i,w_i)$ denote the corresponding row of the matrix in (6), and put
$$
 \begin{aligned}
 H_0&=-2W X^2+2U X+g W/3,\\
 H_1&= 2U X^2-g W X/6-v W/2 .
 \end{aligned}
$$
Direct expansion gives
$$
 X^i(g'X+v')=2(u_i+w_iX)P+2P\partial_X H_i-H_i\partial_X P .
$$
For this check use $g^3-27v^2=L/6912$ and
$W=3(2gv'-3vg')/[2(g^3-27v^2)]$.
Divide by $2P^{3/2}$ and integrate. The last two terms give the exact differential $d(H_i/\sqrt P)$, proving (6).

\newpage

## Scalar form

Where $D\ne0$, eliminating $T_1$ yields
$$
 T''-\frac{W'}W T'
  =\left(U'+U^2-\frac{g W^2}{12}-U\frac{W'}W\right)T .
$$
Consequently
$$
          \left(\frac{L T'}D\right)'=\frac{R}{D^2}\,T,\tag{7}
$$
where
$$
 R=D\left(\frac{9I(I')^2-(J')^2}{36}-\frac{L''}{12}\right)
                    +\frac{L'D'}{12}. \tag{8}
$$
For the cancellation use
$$
       (L')^2-4I D^2=4L\big(9I(I')^2-(J')^2\big)
$$
by inserting the definitions of $L,D$. In particular (8) is polynomial even at the apparent singularities in (7).

By (2),
$$
 \begin{aligned}
   L&=4\tau x^5+O(x^4),\qquad D=2\tau x^3+O(x^2),\\
   9I(I')^2-(J')^2&=24\tau x^3+O(x^2),\\
   R&=-2\tau^2 x^6+O(x^5).
 \end{aligned}
$$
Thus $R$ has degree six and is eventually negative. At a root of $D$ with $x>x_0$ we have
$$
          L'=\frac{3I'}I L>0,\qquad R=\frac{L'D'}{12}. \tag{9}
$$
Indeed $J'=3JI'/(2I)$ there, and $x>0$ by Section 2. These signs will keep some of the sextic roots outside every interval where $T'$ might vanish.

\newpage

# 4. Counting zeros, including multiple poles

Let $m$ be the number of components of $\{x>x_0:D<0\}$. It is at least one since $D(x_0)<0$, and every component is bounded since $D$ is eventually positive. By (5) and the signs for $x\le0$, all zeros of $T'$ occur in these components.

Suppose $N$ is the total multiplicity of the zeros of $R$ inside the components. Then
$$
       \#\{\text{zeros of }T'\text{ with multiplicity}\}
                      \le N+m-1 . \tag{10}
$$
Indeed apply Rolle's theorem to $L T'/D$ separately on each component. The derivative has exactly the zeros of $R$ there with the same multiplicities by (7) and positivity of $T$. A zero of order $k$ contributes $k-1$ derivative zeros there and two consecutive distinct zeros require an intervening derivative zero. The first component gives one extra derivative zero if there is any interior zero, since $L T'/D$ extends to zero at $x_0$ by Section 1. This also bounds any finite selection of zeros and excludes an infinite count.

## The roots outside

At least $m$ distinct zeros of $R$ on $x>x_0$ are outside the open negative components.

- Consider the gap between any two successive components, including the endpoints of the gap. If $D$ has a multiple zero in it then $R=0$ there by (9). This includes a gap consisting of a single point. Otherwise $D$ crosses from negative to positive and then from positive to negative at the two ends. By (9), $R$ has opposite signs there.
- At the right end of the last component a multiple root again gives a zero of $R$. A simple crossing gives $R>0$, and $R$ is eventually negative.

These gaps are disjoint. Thus $N+m\le6$, which with (10) proves Theorem 1. More generally the count is at most the total real root multiplicity of $R$ on $x>x_0$, minus one.

\newpage

# 5. Two separated peaks for small momenta

Fix $\gamma>1/2$. At $A=B=0$ the external potential $V_*(u)=u+\gamma u^2$ has its minimum at $-1/(2\gamma)$, strictly inside the physical interval. The limiting minimum and the two pole energies are
$$
 h_*=-1/(4\gamma),\qquad
 h_-=\gamma-1,\qquad h_+=\gamma+1,
 \qquad h_*<h_-<h_+.
$$
As $A,B\downarrow0$, $h_0\to h_*$ by comparison with the value at the limiting minimizer, and $h_0\ge h_*$.

## At most three zeros

At zero parameters the polynomial (8) factors as
$$
 \begin{aligned}
 R_*&=-2916(h-h_-)^2(h-h_+)^2 Q,\\
 Q&=8y^2+10y+8\gamma^2+1,\qquad y=\gamma(h-\gamma).
 \end{aligned} \tag{11}
$$
For example this follows by inserting
$$
 I=h^2+14h\gamma+\gamma^2+3,\qquad
 J=2(h+\gamma)(h^2-34h\gamma+\gamma^2-9).
$$
The quadratic $Q$ is strictly positive for $h\ge h_*$. For $\gamma^2>17/64$ its discriminant is negative. Otherwise $y\ge-1/4-\gamma^2>-5/8$, so $Q$ is increasing there, and its value at $h_*$ is $(4\gamma^2-1)(2\gamma^2+1)>0$.

Hence on the limiting physical half-line $R_*$ has just two double roots. The leading coefficient stays fixed and nonzero as $A,B$ vary, so by continuity of the multiset of roots at most four roots counted with multiplicity can lie on $h>h_0$ for all sufficiently small positive $A,B$. The last assertion of Section 4 bounds the count for $T'$ by three.

\newpage

## At least three zeros

The limiting polynomial in (1) is
$$
              f_*(u)=(1-u^2)(h-V_*(u)).
$$
For any fixed $h>h_*$ distinct from $h_-,h_+$ its four roots are real and distinct. The two middle roots enclose exactly the physical interval where $f_*>0$ inside $(-1,1)$. The roots and the nonsingular factors in the period integral converge by continuity. Thus $T(h)$ has a finite positive limit at each such $h$.

At $h=h_-$ the pole $u=-1$ becomes a double root, and $f_*(u)$ is positive just to its right with a quadratic zero there. The integral of $1/\sqrt{f_*}$ diverges logarithmically on that side. At $h=h_+$ the same occurs from the left of $u=1$. In both cases
$$
                  T(h)\longrightarrow\infty\qquad (A,B\to0^+).
$$
Indeed on each compact subinterval where $f_*>0$ in the physical interval, the corresponding part of the integral converges. Those limiting integrals can be made arbitrarily large near the double root.

Choose fixed energies $H_1,H_2,H_3$ so that
$$
            h_*<H_1<h_-<H_2<h_+<H_3.
$$
For all sufficiently small $A,B>0$, the five energies are in the open energy interval and the four successive differences of $T$ have signs $+,-,+,-$. The mean value theorem gives four ordered points where $T'$ has these signs. Hence $T'$ has at least three distinct zeros. Since our upper bound also counts multiplicity, the three zeros are simple and give two maxima separated by a minimum.

The argument does not require a relationship between the rates at which the two parameters approach zero.

\newpage

# 6. An example with exactly three critical energies

Take $\gamma=2$, $A=B=1/1000$. For $h=0,1,2,3,4$ the following are strict bounds.
$$
 \begin{array}{r|rr}
 h & \text{lower bound on }1000T & \text{upper bound on }1000T\\ \hline
 0&3308&3309\\
 1&4545&4546\\
 2&3437&3438\\
 3&3863&3864\\
 4&2730&2731
 \end{array}
$$
In particular all five energies are above the minimum, as can also be seen by testing $u=-1/4$.

For each energy the roots of $1000 f$ are isolated by the successive endpoints
$$
                         -3,-1,-1/4,1,3 .
$$
The program checks the opposite signs at each pair of endpoints, performs 140 sign-checked bisections per root and forms interval enclosures of $d,z$ in (4). The common additive shift $\beta/12$ cancels in differences of the $X$ values. It then uses the arithmetic-geometric mean identity
$$
 K(z)=\frac{\pi}{2\,\operatorname{AGM}(1,\sqrt{1-z})}.
$$
After nine iterations the arithmetic and geometric entries bound the mean from above and below. With 200-bit Arb ball arithmetic the resulting period bounds imply the table. By the argument at the end of Section 5 the successive differences force three distinct zeros.

The polynomial $R$ from (8) has just four real roots in all. For the exact rational inputs, write $S=R/\operatorname{lc}(R)$ for the monic polynomial. The Sturm sequence starting with $S,S'$ and taking negative remainders ends in a nonzero constant and has signs
$$
 \begin{array}{c|rrrrrrr}
 -\infty&+&-&+&-&-&+&-\\
 +\infty&+&+&+&+&-&-&-
 \end{array}
$$
so the number of roots is $5-1=4$. Section 4 now gives an upper bound of three with multiplicities. This finishes Theorem 2.

\newpage

# 7. The ordinary Lagrange top

Let $\gamma=0$. The cubic in this case allows a more direct comparison, giving the exact count for all $A,B>0$.

Use the upper exterior root $c>1$ as parameter and write
$$
        a=m-\sqrt r,\qquad b=m+\sqrt r,\qquad x=c-m.
$$
Here $x,r$ are new variables only for Sections 7–8. The exterior root $c$ increases strictly with energy since $dc/dh=(c^2-1)/[(c-a)(c-b)]>0$. At $h=h_0$ we have $m=u_0$, $r=0$, $c=c_0=h_0-2u_0$ by the sum of the roots. For $h>h_0$ the turning points move apart, so $dr/dc>0$.

By evaluating the cubic at $\pm1$ and comparing the coefficient of $u$ we obtain
$$
 m=\tfrac12\left(\frac A{1-c}+\frac B{1+c}\right),\qquad
 r=m^2+2cm+1+A-B .
$$
Writing $p=dm/dc$, differentiation gives
$$
 p=\frac{1+m^2-r-2cm}{2(c^2-1)},\qquad
               \tfrac12\,dr/dc=(c+m)p+m . \tag{12}
$$
The formulas extend to $c_0$, with $dr/dc>0$ there by the nondegenerate minimum and the finite positive value of $dc/dh$.

The substitution $u=m+\sqrt r\cos\theta$ gives
$$
 T=\sqrt2\int_0^\pi(x-\sqrt r\cos\theta)^{-1/2}\,d\theta .
$$
Let $t=r/x^2\in[0,1)$ and put
$$
                 Q=\frac{2x(1-p)}{dr/dc}.
$$

\newpage

## Sign comparison

Define
$$
 H(t)=\frac{\int_0^\pi \cos\theta\,(1-\sqrt t\cos\theta)^{-3/2}\,d\theta}
             {\sqrt t\int_0^\pi (1-\sqrt t\cos\theta)^{-3/2}\,d\theta}
$$
with the limiting value at zero. By differentiating the period integral in $c$ and collecting the two terms, the sign of $T'(h)$ is that of
$$
                             H(t)-Q . \tag{13}
$$
For instance after removing a positive common factor from $dT/dc$, the remaining expression is
$(dr/dc)H(t)/(2x)-(1-p)$. This also shows that the multiplicities agree at an interior zero.

Expand the integrals using
$\pi^{-1}\int_0^\pi\cos^{2n}\theta\,d\theta=\binom{2n}{n}/4^n$.
With the rising factorial $(a)_k$ put $d_n=(3/2)_{2n}/[4^n(n!)^2]$. Then
$$
 H(t)=\frac{\sum_{n\ge0}(1-1/(4n+4)) d_n t^n}
             {\sum_{n\ge0}d_n t^n},\qquad
 \frac{d_{n+1}}{d_n}=1-\frac1{16(n+1)^2}.
$$
In particular $H(0)=3/4$ and $3/4\le H(t)<1$.

Let $N$ have probabilities proportional to $d_n t^n$. Differentiation for $0<t<1$ gives
$$
 H'(t)=\frac1{4t}\left[(1+\mathbb E N)\mathbb E\frac1{1+N}-1\right]
       \le \frac{\mathbb E N}{4t}\le\frac1{4(1-t)}. \tag{14}
$$
The last inequality follows from $\Pr(N\ge j)\le t^j$ since $d_n$ decreases. The bound extends to zero by analyticity. We will only need this upper bound on the derivative.

\newpage

# 8. Every crossing has the same direction

We show that whenever $Q=H(t)$ the difference $Q-H(t)$ has strictly positive derivative in $c$, including a possible initial contact at $c=c_0$.

Use scaled variables
$$
 u=\frac m x,\qquad v=\frac{1-m^2}{x^2},\qquad
 Z=\frac{1}{2x}\frac{dr}{dc},
$$
where in this calculation $u$ is a ratio of root coordinates. A dot now denotes $x\,d/dc$. By (12),
$$
 \begin{aligned}
 p&=\frac{v-t-2u}{2(1+2u-v)},\quad
 Z=(1+2u)p+u,\quad Q=(1-p)/Z,\\
 \dot u&=p-u(1-p),\qquad \dot v=-2up-2v(1-p),\\
 \dot t&=2Z(1-tQ).
 \end{aligned} \tag{15}
$$
At a crossing write $q=Q=H(t)$, so $3/4\le q<1$. We have $1+2u=(c+m)/(c-m)>0$ and $Z>0$. Eliminating $p,v$ at this point gives
$$
   Z=\frac{1+3u}{1+q(1+2u)},\qquad
   v=\frac{2+6u+(1+q(1+2u))t}{q+3}.
$$
In particular $J_0=1/(1+3u)>0$ and $\dot t>0$. These facts hold at a crossing without requiring global monotonicity of $t$.

To compute the slope one can use
$$
         Q=\frac{2+6u+t-3v}{v-(1+2u)t}.
$$
The denominator is $2(1+2u-v)Z>0$, since $1+2u-v=(c^2-1)/x^2$. Differentiate before substituting the crossing values.

\newpage

Substitution from (15) and collecting powers of $J_0$ gives
$$
 \begin{aligned}
 \frac{\dot Q}{\dot t}
   =\frac{q+3}{18(1-t)(1-qt)}
   \big[&12q-q^2(1+3t)+2(q+3)^2J_0\\
        &+(3q^2t-q^2+9qt+3q+18)J_0^2\big].
 \end{aligned}\tag{16}
$$
Both variable coefficients in the brackets are positive. The constant term is at least $8q\ge6$. Hence at every crossing
$$
        \frac{\dot Q}{\dot t}
              \ge\frac{(15/4)\,6}{18(1-t)}
              >\frac1{4(1-t)}\ge H'(t).
$$
This proves the claimed crossing direction and simplicity.

## End values

At the initial point, (12) gives
$$
       Q(c_0)=\frac{2c_0^2+2c_0u_0-u_0^2-3}{1-u_0^2}.
$$
At the other end $c\to\infty$ because $h=c+2m$ and $|m|<1$. There $m=O(1/c)$ and $p=O(1/c^2)$ from the explicit root formula, so $dr/dc=O(1/c)$ and $Q\to+\infty$.

Thus a crossing occurs exactly when $Q(c_0)<H(0)=3/4$. If equality holds, the one-sided slope just proved makes $Q-H$ positive immediately to the right. In all cases the common direction of every zero precludes further crossings. The strict inequality is equivalent to
$$
                 8c_0^2+8c_0u_0-u_0^2<15 .
$$
Finally (13) gives the sign pattern in Theorem 3.

\newpage

# 9. A test for possible counterexamples

The proof of Section 4 gives a necessary condition for a negative answer. At least five real roots of $R$ counted with multiplicity must lie in $h>h_0$. This is an algebraic condition involving only $A,B,\gamma$. It can be tested without numerical differentiation of elliptic integrals.

For rational data, enclose the minimizer of $V$ by bisecting the monotone function $V'$ on $(-1,1)$. If the resulting interval is $[u_1,u_2]$ and $v$ is any interior test point of the physical interval, convexity gives
$$
           h_0\ge V(v)+\min_{i=1,2}\{V'(v)(u_i-v)\}.
$$
Use the last bisection point for $v$. Count the real roots of the sextic from that rational lower bound through positive infinity, including multiplicities. A count of $N$ proves that the number of stationary energies is at most $N-1$. This is a sufficient exclusion test when $N\le4$. A larger count leaves the question open for those parameters.

The supplied program applies the test to all 343 triples in which each parameter ranges independently over
$$
                 1/1000,\quad1/100,\quad1/10,\quad1/2,\quad1,\quad2,\quad10.
$$
The results are
$$
 \begin{array}{c|rrrr}
 \text{upper bound on stationary count}&0&1&2&3\\ \hline
 \text{number of triples}&157&137&18&31 .
 \end{array}
$$
A second program constructs the polynomial directly with rational coefficient arrays, uses separate lower bounds on each summand of the potential over the minimizer interval, and counts roots by rational Sturm sequences. All sextics on this grid are square-free. The results agree.

The table does not establish equality for each triple. The table gives no results on the intervening ranges of parameters.

\newpage

## How to check the example and the threshold

The symbolic checks include the cubic transformation, both exact differentials in (6), the passage to (8), the factorization (11), the explicit sextic count and the ordinary-top identity (16).

For a separate numerical path, factor the quartic in the original cosine coordinate and put $u=(a+b)/2+(b-a)\cos\theta/2$. The transformed period has the regular integrand
$$
                 \frac{\sqrt2}{\sqrt{\gamma(u-l)(r-u)}}
$$
on $[0,\pi]$. In the cubic case omit $\gamma(u-l)$. The roots can be differentiated using $du_i/dh=(u_i^2-1)/f'(u_i)$ for the derivative of $f$ in the physical coordinate. Numerical integration of this expression and its energy derivative checks the example. For the ordinary top, tests with $u_0=0$ use $A=(c_0-1)/2$, $B=(c_0+1)/2$ below, at and above $c_0=\sqrt{15/8}$. These direct checks are diagnostic only.

## References

S. R. Dawson, H. R. Dullin and D. M. H. Nguyen, [The Harmonic Lagrange Top and the Confluent Heun Equation](https://arxiv.org/abs/2111.14052v2), Section 5 and the subsequent analysis of the critical values of the energy-momentum map. Their classification includes a change at a quadratic-to-linear potential ratio of $1/2$. Here we vary energy at fixed momenta within a regular family and ask about stationary values of its period.

H. R. Dullin, [The Lagrange top and the fifth Painlevé equation](https://arxiv.org/abs/2310.05533v1), equations (3)–(4), gives the kinetic energy, cyclic momenta and reduced potential convention. We use time-independent coefficients.

The arithmetic-geometric mean identity in Section 6 is [NIST DLMF 19.8.5](https://dlmf.nist.gov/19.8.E5) with the modulus there equal to $\sqrt z$ here.
