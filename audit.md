# Audit of the stationary period bounds

## Mechanical checks

The conserved momenta are the vertical component $j$ and the body-axis component $s$. Subtracting the cyclic kinetic term at fixed $j,s$ gives the constant shift $s^2/(2I_3)-s^2/2$. The inverse formulas $j=\sqrt A+\sqrt B$, $s=\sqrt B-\sqrt A$ work for every positive input pair. The factor $\sqrt2$ in the period includes both traversals. The physical interval is $-1<u<1$. No continuation through a pole is required when $A,B>0$.

The equation for the equilibrium in the tilted variable has a strictly positive second derivative. In the quartic case the signs at both poles and both infinities give exactly two exterior roots. The coalescence at the minimum is a double root with the outside pair still simple. The local square-root coordinate for the potential gives a period analytic up to that energy. The lower endpoint itself is excluded in counting stationary periods.

## Period equation

Translation of the quartic and the reciprocal-root change give (3). The map is increasing on the physical interval, which matters in using the first two roots of the cubic for the real period. The elliptic parameter in (4) equals the squared modulus. In that convention the logarithmic derivative of the complete integral starts at $1/4$, and the negative part from differentiating $M^{1/4}$ is strictly smaller off the endpoint.

The period derivatives in Section 3 are contour derivatives. Direct differentiation of the improper integrals at fixed physical endpoints would introduce nonintegrable endpoint terms. Both exact differentials were checked by polynomial identities. The scalar equation also follows by checking that, after multiplication by $f^{5/2}$, the integrand of $LD T''+(L'D-LD')T'-RT$ in the original variable is in the span of $P'f-3Pf'/2$ for monomials $P$ of degree at most six, with all primes in the latter expression taken in the physical variable. A separate symbolic elimination gave rank seven before and after adding the target for generic parameters. Identity (6) gives a direct argument throughout the regular range.

At zeros of $D$ the scalar equation is used only on the neighboring open intervals. The sign calculation shows $T'<0$ at each such point, and $R=L'D'/12$ there. An isolated even zero of $D$ inside a negative interval costs one root of $R$ but also splits the interval. Other gaps and the last component require distinct outside roots. At the first component the finite limiting value of $T'$ and the zero of $L$ give an extra endpoint for Rolle's theorem. These checks are needed for the bound with multiplicities.

## Sharp lower example

At zero momenta and fixed $\gamma>1/2$ the limiting minimum is interior. The two equal-root energies at the poles are distinct from the minimum and from each other. The quadratic in (11) has a negative discriminant for $\gamma^2>17/64$ and is increasing on the relevant half-line for $1/4<\gamma^2\le17/64$. At the lower endpoint its value is $(4\gamma^2-1)(2\gamma^2+1)$. This keeps the other two roots of the sextic away from the physical half-line even along sequences with very different rates of decay of $A$ and $B$.

For the explicit example the Sturm sequence starts with the monic normalization of the sextic and its derivative. Its sign changes at negative and positive infinity are five and one respectively. The original leading coefficient is negative. Working directly with the original polynomial and its derivative reverses every sign and preserves both counts. The exact polynomial is square-free. The interval program brackets all four turning roots at five energies, then encloses the period by upper and lower arithmetic-geometric mean iterates. Increasing the common parameter too far breaks a root bracket. Using only eight bisections, one mean iteration, or a single traversal fails the requested period intervals. The direct evaluation with 66 decimal digits integrates the regular factored expression in the original coordinate without using an elliptic integral or the transformed cubic.

## Ordinary top

The exterior root grows since $f_h(c)=1-c^2<0$ and $f_u(c)>0$. The interval between the turning points grows, so the denominator of $Q$ is strictly positive. No monotonicity assumption on $t$ is made. At a crossing $1+2u>0$ and the identity for $Z$ forces $1+3u>0$. The explicit slope comparison then applies even at $t=0$. An independent algebraic substitution verifies (16). The numerical checks at equilibrium cosine zero use $c_0=1.25,\sqrt{15/8},2$ and seven positive energy increments from $10^{-16}$ to five. The observed sign sequences are consistent with the one-sided equality case. The proof of that case uses the derivative inequality.

## Rational parameter tests

An early coefficient generator introduced floating-point halves in two coefficients. The final program passes twice the sextic through an integer polynomial check before generating its evaluation function and rejects inexact values. It uses exact fractions, a tangent lower bound from bisection of $V'$ and a square-free decomposition with multiplicity weights. The independent check builds 36 times the sextic with rational polynomial arrays, uses a termwise energy bound and applies the rational Sturm rule directly. All 343 grid sextics are square-free, and the results agree. The special grid program rejects any violation of its simplicity or endpoint assumptions. The general program accepts positive rational inputs, including triples with repeated sextic roots. Bounds on finitely many triples leave unrestricted parameters unresolved.

## Literature scope

We checked the Euler-angle Hamiltonian, conserved momenta and subsequent bifurcation conditions in Dawson, Dullin and Nguyen, and equations (3)–(4) and the fixed-momentum reduction in Dullin. The quadratic-to-linear ratio $1/2$ also occurs in the bifurcation classification of the harmonic top. The present derivative is taken along a regular energy interval at two fixed momenta. The NIST identity was checked for its modulus convention. Searches covered critical nutation periods, twist and precession in the ordinary and harmonic Lagrange top, and the Physics Commons catalog and issue titles. We found no resolution of the stated stationary period count. The search cannot establish novelty.
