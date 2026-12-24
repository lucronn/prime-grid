# Can a tighter carry bound remove an entire field?

## Result · December 23, 2026

Every entry in the [unit-weighted quadratic grid](gfn_family_four_sign_units.md)
needs **at least 29 more bits per raw coefficient** beyond ten native
fields and free parity under the uniform centered recovery rule below.
Even granting ten ideal 32-bit fields leaves at least nine more bits.
The calculation covers all three weights, both norm orientations and
every allowed height. The obstruction already occurs on the first
square of one admissible checkpoint.

| Cap per field | Ten-field product divided by $H_0^8$ | Necessary bits, independent | Current rule, independent | Necessary bits, coupled | Current rule, coupled |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | .000010004506 | 29 | 30 | 29 | 30 |
| $2^{31}-1$ | .0077071574 | 19 | 20 | 20 | 20 |
| $2^{32}-1$ | 8.431616 | 9 | 10 | 9 | 10 |
| Ideal $2^{31}$ | .0089509260 | 19 | 20 | 19 | 20 |
| Ideal $2^{32}$ | 9.165748 | 9 | 10 | 9 | 10 |

The [integer replay](gfn_family_four_sign_floor.py) uses the ten largest
distinct primes congruent to one modulo $2^{19}$ under each physical cap.
The ideal products are $2^{310}$ and $2^{320}$. Give every position
the same b additional bits above parity. For ten-field product P the
centered interval then has half-width $2^bP$. All columns grant the
best possible $D_k=H_0^8$. The current-rule columns omit the small
predecessor debit and use $5413/.995$ or $7695/.995$ times that minimum.
They describe optimistic requirements of the existing sufficient rule.

## Recovery contract and checkpoint

Use $n=2^{21}$, $j=n/4$, $J^n=-1$, $W=J^j-J^{3j}$. In one sign use
$S=-\sigma W$. In the coupled representation use $S=WT$ with $T^2=1$.
Write $\alpha=x+yS$, $x$ even, $\Delta=\alpha^8=A+BS$,
$r=x+y\sqrt2$, $v=|x-y\sqrt2|$, $H=rv$. The grid has
$H\ge H_0=833544587590$ and $r<h=1087000$.
For $\lambda=S-1$ and $k=0,1,2$ set

$$
c+dS=\lambda^k\Delta^2,\qquad
D_k=\sqrt{c^2+2d^2}\ge H^8 .
$$

Require each fixed incoming checkpoint to admit a redraw with independent
uniform 16-bit midpoints and loss probability at most $2\cdot10^{-11}$
per attempt. Count any weighted raw coefficient outside the centered
interval as a loss. The bound applies even if the draws are reused at
later steps. The following checkpoint is chosen before the draws.

Let $g=1+J+\cdots+J^{n-1}$. Take $G=g$ in one plane and
$G=g(1+T)-2$ in two. Its coefficients are signs in every plane.
Start with $X=\Delta G/2$. Both A and B are even.
Each plane has norm at most $(A+2B)/2$ in the coefficient maximum.
On this input the rounding vector is

$$
z=\left\lfloor G/2+\Delta^{-1}JG/2+U+e\right\rfloor ,
\qquad \|e\|_\infty\le2^{-19}.
$$

Indeed $\|\Delta^{-1}\|_\infty\le R/H^8$ in operator norm, where
$R=A+2B<2h^8$. The perturbation from the second term and e together
is below $2^{-17}$. Thus z consists of independent fair choices
between zero and the corresponding sign in G, with no ambiguities.
Set $E=G-2z$. After the redraw the operand is
$Y=\Delta E/2+Jz$. Its weighted raw square satisfies

$$
\lambda^kY^2=(c+dS)E^2/4+F,\qquad
\|F\|_\infty\le 2n\cdot7(R+1)<2^{-128}H_0^8 .
$$

The factor two allows both planes in a convolution. The unit operator
has row sum at most seven. The two omitted products are
$\lambda^k(\Delta E Jz+(Jz)^2)$.

In one plane $g(J-1)=-2$ makes g a unit in the odd quotient.
The minus two in the coupled G gives projected inputs $-\Delta$
and $\Delta(g-1)$. Since $(g-1)(J-1)=-1-J$ and both $J-1$ and
$J+1$ divide $J^n-1=-2$ for even n, these are units too.
Here $\Delta=J$ in each quotient.

## One coefficient in exact blocks

For independent fair signs $\epsilon$ define

$$
U=[J^{n-1}]\epsilon^2/4,\qquad
V=[J^{n-1}]W\epsilon^2/4.
$$

The leading coefficient of interest is $cU\pm dV$ in one plane.
In two planes take the coefficient of T at this same position.
Its leading value is a sum of two independent copies of $cU+dV$.
To see this, swap the two input lanes in each odd quarter. A term in
U uses two opposite-parity quarters, because the subscripts sum to
$n-1$ and their residues modulo j sum to $j-1$. A term in V uses two
equal-parity quarters since the shift is odd in units of j. Swapping
therefore changes the cross terms of U and the same-lane terms of V
into the sum of two separate scalar expressions. The replay checks
all 65,536 pairs of two-plane blocks.

Pair residues $a$ and $j-1-a$ modulo j. Each pair uses eight distinct
signs, four in each of two vectors x and y. Define

$$
Z_t=\tfrac12\sum_{i=0}^3(-1)^{[i>t]}x_i y_{(t-i)\bmod 4}.
$$

The block contributes $(Z_3,Z_2-Z_0)$ to $(U,V)$. Enumeration of
all 256 sign patterns gives the following equality in distribution
with four independent fair signs $a_1,a_2,a_3,a_4$ and one independent
fair bit B.

$$
(Z_3,Z_2-Z_0)\ \overset{d}{=}\
\left((a_1+a_2)/2+B a_3,\ 2B a_4\right).
$$

For p planes put $\ell=pj/2$. There are $\ell$ independent blocks.
Let $L\sim\operatorname{Bin}(\ell,1/2)$ count active B bits. Write
$S_m$ for the sum of m fair signs. Given L the total pair has law

$$
(A+C,2E'),\quad
A=S_{2\ell}/2,\quad C=S_L,\quad E'=S'_L ,
$$

with independent sums conditional on L. This handles dependence
between the original U and V exactly.

## Lower probability over all weight ratios

Cover $(|c|,|d|)$ by the ten cones between consecutive rays
$(10-i,i)$ for $0\le i\le10$. For cone i, starting at zero, put
$x=19-2i$, $y=2i+1$, $R_0=\sqrt{x^2+2y^2}$. For one and two
planes respectively take $(s,w)=(3020,3000),(4270,4240)$.
Choose the next strictly larger even integers a and b above
$sx/(2R_0)$ and $sy/R_0$. The replay checks with integer squares
at both endpoints that

$$
2a|c|+2b|d|>(w+1)D_k .
$$

The triangle inequality extends this to the whole cone. Choose the
signs of A and C to agree with c and that of $E'$ to agree with the
signed d. Require magnitudes at least a, a and b respectively. Also
allow the opposite orientation. These disjoint events guarantee a
weighted magnitude above $wD_k$ even after the predecessor debit.

With probability at least half, $L\ge\ell/2=m$. For any even
$t\ge2$, the one-sided sign-sum tail at t increases when two
more signs are added to an even count. The change equals one
quarter of the difference in the probabilities at $t-2$ and t.
For an odd count reserve its last sign and raise the required
threshold on the even count by two. Consequently a lower bound
for the two orientations together, including the draw of L, is

$$
\Pr(S_{2\ell}/2\ge a)\cdot
\Pr(S_m\ge a+2)\cdot
\Pr(S_m\ge b+2),
$$

where the factor two from the two
orientations cancels the lower bound of one half on $L\ge m$.

For each centered binomial of even size N, start with the Wallis
central lower bound $\sqrt{7/(11(N+1))}$ using $\pi<22/7$.
Round down to 160 binary fractional bits, recur by the exact
adjacent-mass ratio with downward rounding, and retain only offsets
through 8,192. The smallest certified lower probabilities over the
ten cones are $3.49846\cdot10^{-11}$ and $3.50889\cdot10^{-11}$
respectively. Each exceeds the attempt budget on one coefficient.

## Candidate dependence and scope

The necessary condition is $2^bP>wD_k\ge wH^8$. No choice of
orientation, height or allowed weight escapes it within this grid.
At the native cap, even 29 extra bits require
$H\le896492930618$ independently or $H\le858551386686$ coupled.
An unbalanced embedding can require more precision at the same H.
The existing eleven-field guards already imply the new lower bounds.

This proof addresses arbitrary starting checkpoints and a fixed
centered lift. Reachability on actual Euler trajectories, correlated
draws, nonlocal recovery, repairs and a different radix require
separate analyses. It supplies no primality verdict or timing credit.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_four_sign_floor.py
~~~

One low-priority M4 thread took .10 CPU / .11 wall seconds with
19,038,208 bytes peak RSS. All probability and capacity decisions
use integer arithmetic.
