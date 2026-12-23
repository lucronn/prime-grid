# Can known residues shorten the Lucas–Lehmer test?

## Protocol before the replay · December 23, 2026

The [Miller comparison](mersenne_miller_depth.md) counts a
dependent chain per base. Look for a real depth saving on the
Mersenne proof itself. Test the ordinary seed 4 at every odd
prime exponent through 1,279. Compare the standard terminal
zero with the two signed rotations of 1 predicted one step
earlier. Use an independent quadratic-integer power calculation
for all three ending states. Include both predicted signs, a
one-sign control, and the composite $M_{11}$. Inspect the
exponent 334,424,399 by integer inequalities alone.

For stopping at least two steps early, bound how many signed
powers of two are needed to describe a possible passing state.
A pilot proof by simultaneous approximation suggested nine terms
at two steps. Test a different proof using integer minors, with
a predicted exclusion through 19 terms. Extend it to more steps
via the exact trace polynomial. Precompute the largest weight
excluded at each depth by the stated determinant inequality,
including the existence of a long gap between terms. Require a
control where the modular equations actually fail to lift.

* Enumerate both signs of each possible bit at all odd prime
  exponents through 31, with repeats through weight two. Test
  suffix lengths two through five, wrap and cancellation included.
  Check the cluster equalities and determinant bounds against
  the congruence, and include cases where the size test fails.
* On small Mersenne primes compute the minimum signed weight on
  the circle by an independent search and compare with the bound.
  On larger known primes use a two-state carry calculation. Verify
  every excluded weight against actual passing states through the
  last 16 steps or the length of the test, whichever is shorter.
  These are arithmetic controls, with no model training or
  candidate selection.
* Measure costs on one low-priority CPU thread. Distinguish a
  saved mathematical step from a measured end-to-end timing gain.
  Retire the sparse endpoint route if it fails to extend the
  one-square reduction at comparable lookup cost.

### Strengthening the calculation before measuring the weights

Two deductions improve the 19-term target. At full column rank
every augmented minor is even. Also split the lifted clusters at
zero carries and charge each nonzero gap to its own part of the
absolute coefficient sum. Two independent derivations suggested
that the resulting bound reaches 21 terms at two missing squares.
Use the combined bound and check both refinements. Record the first
weight where the bound ceases to apply. Test the same argument with
higher trace polynomials before inferring any gain in depth.

### Additional two-step check after the first replay

The first result excluded weights through 21 at two steps.
At weight 22, use a minimum representation, so its exponents
are distinct. Test the additional bound from keeping all
same-position equations and extending a basis of these first.
Check the predicted upper bound 322,961,408 for the augmented
determinant after the evenness adjustment. Verify all 23 possible
ranks of the tie equations. This extension concerns the two-step
endpoint only.

## An exact one-square saving

Let $p$ be an odd prime, $M=2^p-1$, $s_0=4$ and
$s_{i+1}=F(s_i)=s_i^2-2\bmod M$. Put $h=(p+1)/2$. Then

$$
 M\text{ prime}\quad\Longleftrightarrow\quad
 s_{p-3}\in\{2^h,M-2^h\}\pmod M .
$$

Indeed $2^{2h}=2^{p+1}\equiv2$. If M is prime, Lucas–Lehmer
gives $s_{p-2}=0$, and a field has at most two square roots
of 2. In the reverse direction either match gives the usual
final zero by one substitution, so the Lucas–Lehmer criterion
proves primality. This direction needs no assumption about
square roots for composite moduli. [Standard test](https://www.mersenne.org/various/math.php)

At $p=334\,424\,399$ the two canonical bit patterns are the
singleton at zero-based bit 167,212,200 and its complement
in p bits. Check them after **334,424,396** updates. This saves
one of 334,424,397 updates, about 0.000000299% by step count.
An implementation still needs the canonical residue or an
equivalent equality check. Final conversion, independent proof
replay and device timing are outside this count.

## How sparse could an earlier endpoint be?

With t steps remaining, a prime's state x must satisfy
$F^{\circ(t-1)}(x)\equiv\pm 2^h\bmod M$. For the target p,
any such residue needs at least the following numbers of
terms $\pm 2^r$ even allowing cancellation, repetition and
arbitrary bit rotations modulo M.

| Steps remaining t | Minimum terms proved | Largest weight excluded by the general test |
| ---: | ---: | ---: |
| 2 | 23 | 21 |
| 3 | 11 | 10 |
| 4 | 8 | 7 |
| 5 | 6 | 5 |
| 6–7 | 4 | 3 |
| 8–9 | 3 | 2 |
| 10–14 | 2 | 1 |

The first row uses an extra argument at weight 22 below.
At t equal to 15 or 16 the test gives no positive exclusion.
These are necessary conditions for a passing endpoint. A
dense target computable by another formula, a different
certificate, or a separate screen for composites remains open.

### Turning short cyclic relations into rational equations

Fix a hypothesized representation $x=\sum_{i=1}^w e_i 2^{r_i}$
with signs $e_i$ and $0\le r_i<p$. Weight zero is impossible
since iterating F on zero gives $-2$ and then 2, neither of
which squares to 2 modulo M. Set $D=2^{t-1}$ with $t\ge2$.
Expand $F^{\circ(t-1)}(\sum e_i X_i)$ and add the opposite
signed target. Every monomial has even total degree at most D.
An upper bound A for the sum of absolute coefficients comes
from starting at w, replacing the bound by its square plus
two on each iteration, then adding one for the target.
The number of occupied positions is at most
$S=\binom{w+D}{D}+1$.

Put each term at its binary exponent modulo p. Take
$L=\lfloor\log_2 A\rfloor$. If $p>SL$ there is a circular
gap greater than L. Rotate past that gap so the first occupied
site is zero. The absolute sum of the resulting integer terms
is at most $A2^{p-L-1}<2^p$. More precisely it is at most
$2^p-2^{p-L-1}<M$ when $p-L-1>0$, as holds throughout
the stated exclusions. Since it vanishes modulo M, it is
exactly zero. All offsets below refer to this rotated order.

Within each occupied site, join consecutive terms by a
zero-gap equation. Write $a_j$ for the coefficient sum there
and $g_j$ for the gap to the next site. Integer carries obey
$a_j+c_{j-1}=2^{g_j}c_j$ with boundary carries zero. Dividing
the lower partial sum by the next power of two gives this
integer because the total is zero. Connect the last term of
one site to the first of the next only when $c_j\ne0$.
Each connected block sums to zero at its own relative offsets.
For positive gaps used in these equations,

$$
 \sum_{c_j\ne0}(2^{g_j}-1)
 \le \sum_j (2^{g_j}-1)|c_j|
 \le \sum_j |a_j| \le A.
$$

The second inequality follows by the triangle inequality and
cancellation of the two sums of absolute carries. Thus any
m selected rows have total gap at most
$G(m)=\lfloor m\log_2(1+A/m)\rfloor$ by concavity. Zero-gap
rows are included.

For a monomial with exponent vector v write its doubled
position as $v\cdot Y+b$ modulo p, initially $Y_i=2r_i$ and
$b=0$. For the target use $v=0,b=1$ since $2h=p+1$. For
each link from one term to the next impose

$$
 (v_{\rm next}-v_{\rm prev})\cdot Y
   = 2g+b_{\rm prev}-b_{\rm next}.
$$

Rotation cancels in the differences. The original exponents
give a solution modulo p. The sum of absolute right sides on
m rows is at most $2G(m)+2$ because the target has at most
two incident links.

### When the equations lift

Each coefficient row is a sum of D differences of coordinate
vectors, allowing a dummy zero vector to fill out degrees.
Every k-row square minor therefore has magnitude at most
$D^k$. Expand multilinearly in the rows. Each determinant
of coordinate differences has magnitude at most one by
expanding a row having at most one nonzero, or by zero row
sums if every row has both signs.

If the coefficient matrix has rational rank k and the system
is inconsistent over the rationals, some augmented minor of
size $k+1$ is a nonzero multiple of p. Expanding on the right
side bounds its magnitude by $D^k(2G(k+1)+2)$. At $k=w$
the determinant is even since the sum of the w coefficient
columns is even in every row. Here a nonzero minor must be
at least $2p$ in magnitude. For $k<w$ use $D^k\le D^w/2$.
Consequently rational consistency follows whenever

$$
 p>\max\{SL,\ D^w(G(w+1)+1)\}.
$$

The [checker](mersenne_ll_endpoint.py) computes the floors
with integer powers and bit lengths. For fixed t the expression
increases with w. At two remaining steps, the adjusted minor
caps are 203,423,744 at weight 21 and 432,013,312 at weight 22.

### Why a rational solution is impossible

For a rational solution Y substitute the positive real
$X_i=2^{Y_i/2}$ and use $\sqrt2$ for the target. The ratio
between the unsigned values on every connected link is still
$2^g$. Each zero block vanishes exactly, so some real sum X
of signed rational powers of two satisfies
$F^{\circ(t-1)}(X)=\pm\sqrt2$.

Put $U=F^{\circ(t-2)}(X)$. Then $U^2=2\pm\sqrt2$ in the field
generated by $\alpha=2^{1/q}$ for a common even denominator q.
All conjugates of U are real since both $2+\sqrt2$ and
$2-\sqrt2$ are positive. Write $U=\sum_{j=0}^{q-1} a_j\alpha^j$
with rational coefficients. Eisenstein at two gives all q
embeddings $\alpha\mapsto\alpha\exp(2\pi i k/q)$. The discrete
Fourier transform of the real list $a_j\alpha^j$ is therefore
real. Inverse transformation gives
$a_j\alpha^j=a_{q-j}\alpha^{q-j}$ for $1\le j<q$.
Linear independence leaves only $j=0,q/2$. Thus U is in
$\mathbb Q(\sqrt2)$, where its norm would have rational
square equal to 2. This contradiction excludes the representation.

### Extending the two-step result by one term

For minimum weight 22 the exponents are distinct. Equal
positions cancel or combine with one carry, including wrap.
Write the square with one term per unordered pair, coefficient
of magnitude one or two. Retain $-2$ at position zero and
the target at h as separate anchors. Here $A=487$.

At any site the ordinary pairs have disjoint supports, since
a fixed sum and one position determine the other position.
At most one anchor occurs there. Thus q terms at a site give
$q-1$ independent tie rows, since their vectors are affinely
independent. If the rank of all tie rows is d, every site
coefficient has magnitude at most $2(d+1)$. Starting with
zero carry, all outgoing carries have magnitude strictly
below $2(d+1)$ by the positive gap between distinct sites.
A link with a nonzero carry therefore satisfies $2^g<4(d+1)$.

Choose a row basis beginning with d independent ties. If
inconsistent over the rationals, one additional row already
demonstrates this. At most $23-d$ gaps are positive in that
subsystem. For d through 3 each is at most 3. For d from 4
through 7 each is at most 4. For larger d the sum is at most
$G(15)=75$. The total is at most 76 in all cases. The adjusted
minor bound becomes $154\cdot 2^{21}=322\,961\,408<p$.
The gap test also passes. The weight-22 exclusion and all
the smaller two-step exclusions hold for every prime exponent
above 322,961,408. This includes the full 100-million-digit
Mersenne search range.

## Reproduction

Run from this directory with a standard Python 3.10 or newer.

~~~sh
nice -n 19 python3 -B mersenne_ll_endpoint.py
~~~

For 206 exponents the one-step comparison accepted six positive
and eight negative endpoints. Using only one sign loses genuine
primes. All 192 composites failed, including $M_{11}$. An
independent trace using $(2+\sqrt3)^j$ reproduced 617 final
states. The norm is one, so doubling j squares the trace and
subtracts two. The known [Mersenne prime list](https://www.mersenne.org/primes/)
agreed through exponent 1,279.

For the signed minimum, repeated positions can always be
combined. A two-state minimum-cost calculation tries each
initial carry, each signed bit and both outgoing carries, with
the final carry equal to the initial one. The local equation
is input bit plus incoming carry equals signed bit plus twice
the outgoing carry. The two carries 0 and 1 suffice since the
signed value equals the canonical representative or that
representative minus M, with the zero case attained for free.
Breadth-first search with all rotated signed bits matched
10,403 residues through exponent 13. All 165 earlier prime
states respected the bounds.

The short sweep checked 29,360 suffixes, 60 hits and 1,818,300
minors. Each hit included a system solvable modulo p that failed
over the rationals outside the size guarantee. An independent
FLINT replay reproduced all 206 decisions, both thresholds at
every crossing and the weight-22 cap. The interval calculation
handled exact powers of two by integer equality before taking
a floor. One Apple M4 thread took 2.69 CPU / 2.71 wall seconds
for the script and 0.12 CPU / 0.14 wall seconds for that replay.
No large candidate test was run. The one-step saving gives
no measured reduction in the campaign estimate.
