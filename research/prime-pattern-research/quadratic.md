# Prefix parity and quadratic residue counts

## Protocol · 2026-12-16

Use the [TF26 random block](overlap.md) in the wide binary
population, \(m=166096404\), \(N=2^m k\pm1\) with odd
\(m\)-bit \(k\). The first route compares the parity of a
partial Jacobi sum through \(t\) with \(t\bmod2\). A composite
witness must come from \(0\le t<N\). Prove a uniform detection
rate using random endpoints by sliding a window relative to the
least prime factor. Price a block with randomness shared between
inputs, including dependence and all fallen-through cases.
Seek at least one quarter rejection up to a small error on
ordinary survivors. Challenge the result with repeated factors.

The second route replaces the hidden local character products
in the [overlap experiment](overlap.md) by a count with **no
unknown factors in its summand**. For positive units \(a,b\)
and odd \(b\), use all pairs \((x,y)\bmod N\) modulo simultaneous
negation, counting the zero vector once. Test the binary sum
\[
 \sum_{(x,y)/\pm} f_b((x^2+a y^2\bmod N)/N),\qquad
 f_b(t)=1_{0<t<1/2}\lfloor bt\rfloor\bmod2 .
\]
Derive the exact local formula including repeated primes.
Also try the kernel supported only on the residue one, and a
one-variable version with \(x^2\) using the whole interval
for the floor. Require a proof before excluding any input.
Assess Fourier evaluation by complete quadratic Gauss sums.
Determine precisely which frequencies can distinguish a prime
from a composite. A practical success needs a cheap evaluator
on unlabelled inputs and the full proof and replay budget.

* For every odd \(3\le n\le1023\), check each prefix against
  signed Jacobi sums and all cyclic windows of the chosen length
  against CRT and a pair-collision bound. Test the exact
  semiprime and prime-power cases separately. For the shared
  seed check every pair of input ranks at moduli 11, 25 and 35
  up to the smallest prime factor.
* For all odd \(3\le n\le65\), try each positive unit \(a< n\)
  and each odd unit \(b<16\). Count the quadratic fibers
  directly and by a second formula based on Ramanujan sums.
  Require exact agreement on every residue, with explicit
  checks at nonunit frequencies. Verify the predicted overlap,
  the prime test, and at least one example separating the
  treatment of square factors. Exercise both signs at
  \(m=6,\ldots,10\) via trial labels, with a common sieve
  through seven, deterministic proof and independent replay.
  Include the cost of discarded inputs and compare with
  ordinary trial division through 97. Reuse these small
  populations as arithmetic controls only.
* Use rational bounds on resources and probabilities wherever
  possible. Preserve the binary and root confirmation blocks.
  Stop at tiny controls if the proposed evaluator requires
  visiting exponentially many terms or finding factors first.

### Refinement before enumeration

Compare the two-variable count on **every residue** other than
zero with the parity of the two lists \(x^2,a x^2\) for
\(1\le x\le(n-1)/2\). Seek the corrected weight at \(p^e\)
and a point-kernel test using just these lists. Include the
Gauss-lemma kernel
\(1_{0<t<1/2}1_{\{bt\}>1/2}\) for arbitrary units \(b\),
including \(-1,2\), and a direct sign count for a single
quadratic floor. On the TF7 controls take the least positive
Jacobi-negative argument, evaluate both one-dimensional lists
at the point one, and charge the exhaustive work. Compare
prefix parities at the same point and at the half endpoint.

Test the following price targets before using any large
population. In the prefix comparison permit 88 fresh endpoints
per input with early exit, generated pairwise independently in
each round by an affine function of the sorted survivor rank
modulo the least survivor. Allow 30 million calls and 768
random words of candidate length. Target less than 0.003
total failure probability apart from absence of a prime and
the assumed timings. For the quadratic test try the previous
48-pair schedule using two random 129-bit odd units or a
gcd. Also try deterministic generators from \(-1,2\) and the
first 512 odd primes with random binary products of the
generators. Bound the proportion of composite inputs where
these generators cannot see a nonzero bilinear form. Give a
fresh cost for that schedule. Retire a projection if the
failure bounds absorb the available margin above 50%.

### Smaller generator set

The elementary middle-divisor estimate uses 512 odd primes to
absorb the range where neither a divisor nor its cofactor has
enough samples for the direct progression argument. Test whether
the first **70 odd primes** suffice by counting inverse pairs
modulo \(2^m\) with incomplete product intervals. Use elementary
stationary cancellation in complete Kloosterman sums at powers
of two. Verify the square-root bound with its gcd factor on
small powers, including one zero frequency, and compare direct
box counts on arithmetic progressions. Target total modeled
success above 50% including false passes and full verification.
Also test whether grouping consecutive equal summands in the
one-dimensional formula leaves polynomially many runs.

### Two individual 12-bit arguments

Try single primes as arguments, using the Gauss-lemma kernel
so \(-1,2\) are also available. Apply the inverse-pair bound
to residues of Hamming weight below 128 among the first 512
odd-prime symbols on any squarefree divisor above \(2^{5376}\).
For two large simple factors require a rejection rate at
least \(3/32\) on independent single odd primes. Use 320
such trials, then up to 7,200 independent trials changing the
second argument to a uniform one of the 72 smaller generators.
Bound inputs with just one large prime by their smooth
cofactors and price both stages with early exit. Check the
two-sign-bit implementation against both kernels on all small
quadratic controls. Seek a sufficient time above 0.1 seconds
per exact query, including the usual setup and proof charges.

## What an exact evaluator would buy

The two routes below have explicit formulas in the input and
short random data. Neither formula yet has a fast implementation.
Use a uniformly positioned block of \(10^8\) distinct candidates,
trial division through \(Y=2^{26}\), and ordinary independent
survivor odds as in the [original budget](overlap.md). Stop at
the first complete pass, allowing one full Lucas or Proth test
and an independent replay. A composite reaching this test counts
as a failed run. Reserve 30 days for setup, sieving, generation,
I/O and cleanup, 45 days for retries and downtime, and 26.11
days each for the proof and its replay. With 365.25 days the
balance is 20,565,792 seconds. Charge sampling, gcds, signs,
evaluation and rejected inputs within the call caps.

| Exact operation | Maximum calls | Sufficient seconds per call | Conditional chance above |
| --- | ---: | ---: | ---: |
| Parity of a partial Jacobi sum | 30 million | 0.6855 | 54.09% |
| Quadratic sum with two odd 129-bit arguments | 20 million | 1.0282 | 53.94% |
| Quadratic sum with random products of 72 generators | 20 million | 1.0282 | 53.13% |
| Quadratic sum with two individual 12-bit arguments | 150 million | 0.1371 | 52.44% |

Every probability uses the same lower estimate
\(1-\exp(-5600000\cdot1.78\cdot26/(2m))\) for the presence
of a prime, less the stated losses including 0.00068 plus
\(2^{-255}\) for the sieve size. The model assumes a previously
unsearched block and the indicated proof speeds. No combination
of these four projections is credited. [Rational calculations](quadratic.py).

## Partial Jacobi sums

For an odd \(N>1\) define
\[
 F(t)=t+\sum_{j=1}^t(j/N)\pmod2,\qquad 0\le t<N .
\]
This is the parity of the number of nonunits through \(t\).
A prime always gives zero. On **every composite TF26 survivor**
uniform \(t\) gives one with probability above **0.24999998**.
For \(R=\operatorname{rad}N\) the sign bias
\(\mathbb E(-1)^{F(t)}\) equals \(R/N\) times the bias for
\(R\), since \(R-\varphi(R)\) is odd. On a prime power \(p^e\)
it is \(p/N\). With exactly two distinct primes it is \(1/N\).
For \(R=pq\) the parity is that of
\(\lfloor t/p\rfloor+\lfloor t/q\rfloor\), also that of
\((t\bmod p)+(t\bmod q)\). The two residues are independent.

### Sliding window

For a uniform cyclic interval \(t+1,\ldots,t+l\) let \(J\)
be the parity of its nonunits. The two endpoint bits differ
by \(J\) except for a flip on a wrap. Hence
\[
 2\Pr(F=1)\ge\Pr(J=1)-l/N .
\]
An initial argument uses \(p\) the least prime factor and
\(l=(p-1)/2\). Each prime \(q\mid N\) hits the window with
probability \(l/q\), independently by CRT. The odd parity
probability for the number of hitting primes is
\(\big(1-\prod_{q\mid N}(1-2l/q)\big)/2\).
For at most 63 distinct factors the chance of a collision
at a position is at most \({63\choose2}/(2p)\) by a union
bound. This already gives detection above 0.2499927.

For a candidate with at least 64 distinct factors, at least
half the products of 32 of any chosen 64 are below \(2^m\)
by complementation. For \(d\le2^m\) the raw frequency of
multiples is at most \(1/d+1/K\le5/d\), \(K=2^{m-2}\).
The [prime reciprocal bound](probe.md) gives mass below 16
from \(Y\) to \(2^m\). Thus the chance of any such TF26
input in the block is at most
\(10^9\,16^{32}/(32!{64\choose32})<7.057\cdot10^{-7}\).

### Removing the cutoff entirely

Let \(\Pi=\prod_{q\mid N,q>p}(1-1/q)>4/5\) by the factor
count \(2m/26\). Choose \(l\) nearest \(p/(2\Pi)\). This
length is below \(0.626p\) and is used only in the proof.
Let \(U\) count the positions left uncovered by the other
primes. Its mean is \(l\Pi\). Initially its generating
polynomial is \(z^l\). Each added prime \(q>p\) changes it by
\[
 P(z)\longmapsto P(z)+(1-z)P'(z)/q
\]
since it removes one of \(u\) uncovered positions with
probability \(u/q\) given their locations.

The roots stay real and nonpositive. For distinct negative
roots the new polynomial has alternating signs at consecutive
old roots and a positive leading coefficient since \(q>l\).
There is one new root to the left and one in each gap, filling
the degree. Approximate multiple or zero roots by distinct
negative roots and take limits. By factoring the polynomial
normalized at one, \(U\) therefore has the distribution of
a sum of independent Bernoulli variables with parameters
\(a_i\). Set \(v_i=a_i(1-a_i)\), \(V=\sum v_i\). Then
\[
 |\operatorname{Cov}(U,(-1)^U)|
 \le\sum_i 2v_i\prod_{j\ne i}|1-2a_j|
 \le 2V\exp(1/2-2V)\le e^{-1/2}.
\]
Use \(|1-2a_i|=\sqrt{1-4v_i}\le e^{-2v_i}\) and
\(v_i\le1/4\). Conditional on \(U\), the remaining prime
\(p\) changes the sign with probability \(U/p\). The signed
window bias is thus
\(\mathbb E[(-1)^{l-U}(1-2U/p)]\), of absolute value at
most \((1+2e^{-1/2})/p\) since \(|p-2l\Pi|\le1\).
As \(N\ge p^2\),
\[
 \Pr(F=1)\ge \frac14-\frac{1+2e^{-1/2}}{4p}
                         -\frac{l}{2N}>0.2499999870 .
\]
Independent review supplied this stronger argument.

### Shared randomness and cost

Treat a block wrap as failure, costing below \(2^{-256}\).
Number the TF26 survivors in increasing order with ranks
\(0\le i<6.9\) million and let \(N_0\) be the least survivor.
For each of 88 independent rounds draw two uniform residues
\(A,B\bmod N_0\), and use \(t_i=A+iB\bmod N_0\).
Every difference of distinct ranks is a unit since it is
smaller than \(Y\). Thus each pair of complete input histories
is independent. The total variation distance of a single
endpoint from uniform modulo \(N_i\) is at most
\((N_i-N_0)/N_i<2^{29-m}\). Use rejection probability
\(r=0.24999998\) as a lower bound. Draw at most 768 random
words of \(2m\) bits, totaling 31,890,509,568 bytes. Each
is accepted with probability above one half. Hoeffding gives
shortfall risk below \(2^{-160}\) for 176 accepted words.
The endpoint can be generated from the rank or by advancing
the affine progression. The random data cap excludes those
derived endpoints.

The false-pass bound is \(6900000(1-r)^{88}<0.00006987\).
With early rejection the expected calls are bounded by
\(6900000/r+88<27600091\). A truncated geometric variable
has variance at most its untruncated variance, by writing
variance as half the expected squared difference of two
independent copies. Pairwise independence suffices to sum
the variance bounds \( (1-r)/r^2 \) on the composites.
Chebyshev gives risk below 0.00001438 at 30 million calls.
These use hypothetical complete histories on composites plus
at most one passing prime. Total risk apart from the prime
model and timings is below 0.000765.

## Converting the hidden character product to a quadratic sum

Use \(x_p(a)=1\) for a quadratic nonresidue at \(p\), zero
for a residue, and \(J_N(a)=1_{(a/N)=-1}\). For any units
\(a,b\) define
\[
 L_c(x)=\lfloor 2c x^2/N\rfloor\bmod2,\qquad
 Q_N(a,b)=\sum_{x=1}^{(N-1)/2}
 \left[(1+L_a(x))L_{ab}(x)+(1+L_1(x))L_b(x)\right]\bmod2 .
\]
The four bits only use the signs of centered quadratic residues.
For the 12-bit version all four multipliers have absolute value
below \(2^{24}\). The **exact** formula for arbitrary odd \(N\) is
\[
 Q_N(a,b)=\sum_{p^e\parallel N}
                  \lceil e/2\rceil x_p(a)x_p(b)\pmod2 .
\]
Consequently \(Q_N(a,b)\ne J_N(a)J_N(b)\) certifies a composite.
On squarefree inputs this recovers the previous hidden overlap.
At \(N=9,a=2,b=-1\) the new value is one, while the old
valuation-weighted value is zero.

### Why one dimension suffices

For a binary function \(f\) on residues with \(f(0)=0\),
take the parity of \(f(x^2+a y^2)\) over simultaneous sign
orbits. On these orbits the map \((x,y)\mapsto(-x,y)\)
pairs every point off the axes without changing the value.
Hence the sum equals
\[
 \sum_{x=1}^{(N-1)/2}\big(f(x^2)+f(a x^2)\big).
\]
For a nonzero output residue, each half-list counts half
the complete number of roots. In a prime-power coordinate
\(p^e\) the zero residue has \(p^{\lfloor e/2\rfloor}\)
roots. A nonzero residue can only have roots at valuation
\(2j<e\), with either zero or \(2p^j\) roots according as
its unit part is a nonsquare or a square. This follows from
the two simple roots of a unit square and their unique lifts.
Two nonzero coordinates force an even count after halving.
With only \(p\) active, twisting by \(a\) exchanges the
classes exactly when \(x_p(a)=1\). All eligible nonzero
residues at this valuation are \((N/d)u\) with
\(d=p^{e-2j}\) and \(u\) a unit modulo \(d\).

Use \(f(r)=1_{0<r<N/2}\lfloor2br/N\rfloor\bmod2\).
For an odd \(d\) the sum of these signs over all positive
half-residues modulo \(d\) is the negative Jacobi bit.
Indeed multiplication by \(b\) permutes the pairs \(\pm u\),
and flipping a pair gives a negative permutation sign.
For \(p^l\) the sign follows by induction on \(l\). Modulo
\(p\) it is the Legendre symbol by the Vandermonde determinant.
Over each residue modulo \(p^{l-1}\) the action on its lifts
is affine with slope \(b\), and translations have positive
sign. Permuting the odd-sized fibers preserves the sign of
the base permutation. CRT gives the same law for all odd
\(d\). Removing multiples of \(p\) from a half-range at
\(p^l\) therefore gives exactly \(x_p(b)\), by subtraction
of the result at \(p^{l-1}\). There are \(\lceil e/2\rceil\)
allowed \(j\)'s. This proves the formula and the four-bit
implementation, including zero residues where both signs vanish.

For positive odd \(b\) the protocol's original floor kernel
has the same parity. The sum of \(\lfloor b u/d\rfloor\)
over the half-range is the Jacobi bit by Eisenstein's lemma.
For a direct proof reduce \(bu\) modulo \(d\), fold the
remainders by sign to permute \(1,\ldots,(d-1)/2\), and
sum modulo two. Each negative fold changes the parity of one
remainder and \(b,d\) are odd. A single list with the *whole*
floor kernel gives \(Q_N(-1,b)\) regardless of the twist.
The function on nonzero residues is symmetric under negation,
so both signs in each local square class cancel when \(-1\)
is a square. When it is a nonsquare each pair contributes
the same whichever class is used.

### A point kernel and a frequency obstruction

With \(f=1_{\{1\}}\) and \(J_N(a)=1\), the twisted list
has no roots. The first list counts \(2^{\omega(N)-1}\)
root pairs of \(x^2=1\bmod N\). Its parity is one exactly
for prime powers. An odd power \(u^j,\ j\ge3\) in either
binary interval would require \(2^m\mid u\mp1\) and exceed
the interval by size. Even powers are impossible on the minus
interval modulo eight. For the plus sign a square root \(u\)
would satisfy \(2^m/\sqrt2<u<2^m\) and \(u=\pm1\bmod2^{m-1}\).
The sole possibility \(u=2^m-1\) gives an even multiplier.
Thus the point parity is the primality bit on both intervals.

Let \(V_a(X)\) have the two lists as its exponents, with
coefficients taken modulo two. At a root of order \(d\mid N\)
the value is exactly \(J_d(a)\). The complete periods in
the two half-sums cancel by pairing opposite indices, reducing
to the lists at modulus \(d\). Apply the prime-power coordinate
formula there. Summing over units at \(p^l\) produces a
Ramanujan sum at a unit frequency, \(\mu(p^l)\), so only
\(l=1\) survives. This contributes \(x_p(a)\) for odd
valuation in \(d\). In particular every unit frequency agrees
with the prime prediction. Any individual frequency with
additional information already exposes a proper gcd.

The grouped weights obey the dual statement. For the kernel
polynomial \(W(X)=\sum_r f(r)X^r\) sum its values over
primitive \(d\)-th roots, \(d>1\). The result is
\(\sum_{s\mid d}\mu(d/s)J_{N/s}(b)\) modulo two by expanding
the Ramanujan sum and using the half-range formula. Since
\(J_{N/s}=J_N+J_s\), Möbius inversion leaves \(x_p(b)\)
at prime powers \(d=p^l\), zero at mixed orders. Grouping
frequencies this way asks for exactly the hidden prime powers.

Over the complex numbers the full two-variable transform at
frequency \(j\) splits into two ordinary quadratic Gauss sums.
With \(d=N/\gcd(j,N)\), their product is
\(N(N/d)(-a/d)\), where the final parentheses denote Jacobi.
Division by the common gcd in each sum gives this identity
from \(G(u,d)=(u/d)G(1,d)\) and
\(G(1,d)^2=(-1/d)d\) for odd \(d\) and unit \(u\).
Thus the integer count at residue \(r\) is
\(\sum_{d\mid N}(N/d)(-a/d)c_d(r)\) with \(c_d\) the
Ramanujan sum. This independent check also uses the divisors.

### Constant runs

For \(a\ge2\) and odd \(b\ge3\), use the original floor
kernel \(f_b\) extended periodically, with
\(J=(b-1)/2+(((b-1)/2)\bmod2)\) jumps per period.
The sum \(f_b(\{at\})+f_b(\{t\})\bmod2\) has at least
\((a-1)J\) jumps after cancellation and they lie on a grid
of spacing \(1/(2ab)\). Up to \(l=\lfloor N/(4ab)\rfloor\)
the sequence \(x^2/N\) advances by less than that spacing,
and coprimality prevents exact hits at noninteger breakpoints.
Each complete period gives at least \((a-1)J\) changes.
For 129-bit or smaller arguments at target size,
\(\lfloor l^2/N\rfloor>N/(32a^2b^2)\), so even the initial
segment has more than \(N/(192ab)\) changes. Scanning maximal
constant runs of this kernel is exponential. Other ways of
contracting just the parity remain open.

## Screening with the four bits

Write \(\epsilon_p=e_p\bmod2,\ \eta_p=\lceil e_p/2\rceil\bmod2\)
for \(p^{e_p}\parallel N\). The disagreement on local
nonresidue columns has matrix
\[
 M_*=\operatorname{diag}(\eta)+\epsilon\epsilon^T.
\]
On a squarefree composite this is a nonzero alternating form
of rank at least two. In general \(M_*=0\) requires at most
one odd valuation, covered by the [blind-case bound](overlap.md).

For independent odd 129-bit arguments, apply the previous
short-character theorem. A proper gcd rejects immediately.
Outside a raw fraction below \(2^{-66}\), each rank-\(r\)
form has pass probability at most
\((1+2^{-r})/2+1/256\). The kernel-and-second-column proof
there applies to an arbitrary bilinear form, including rank one.
For uniform random products of fixed generators use the
restriction of \(M_*\) to their image, with no bias term.
Every generator is a unit after TF26.

Allow 48 pairs with early exit. The expected number of
nonsquarefree survivors in the whole block is at most
\(10^8(1/Y+2^{-256})\) by the [square-divisor count](subset.md).
Charge these at rank one for false passes and charge a block
with more than 100,000 of them as failure by Markov. All
other detectable composites cost at most the rank-two mean.
Conditional on the block, use independent streams of pairs
for every input. Even with the bias term, the total expected
calls on these composites plus 48 for a first prime are
below 19,000,082. Hoeffding puts overflow of 20 million below
\(2^{-128}\). False passes cost below 0.001485 for short odd
arguments and 0.001101 for the generators. The probability
of an input with no signal needs a separate bound for the
restricted generators.

### Divisors with a specified set of symbols

Use \(D=2^m,\ K=D/4\). Each raw input has \(N\equiv\pm1\bmod D\).
For any \(p\mid N\), let \(v_p\) be its column of nonresidue
bits on the generators, and for squarefree \(d\) let
\(v_d=\sum_{p\mid d} v_p\). We need to control the occurrence
of a squarefree divisor \(d\) with particular bits. A literal
CRT count works for most sizes. Near \(D\), inversion in
the known progression gives a stronger estimate.

Suppose we allow \(R\) residue classes of \(d\) modulo an
odd product \(P\) of small primes, and \(2^c<P\). For a
dyadic band \(D2^i\le d< D2^{i+1},\ 0\le i<c\), write
\(d=r+Pt\) and \(v=N/d\le D/2^i\). Each class has an
interval of at most \(D2^i/P+1\) choices of \(t\), of
length at most \(D\). The pairs satisfy
\[
 (r+Pt)v=\pm1\bmod D .
\]
We can enlarge the actual region to these two intervals.
For interval lengths \(L_1,L_2\) the count differs from
\(L_1 L_2/(2D)\) by at most \(80m^2\sqrt D\).

**Proof of the box bound.** Complete both intervals by
additive Fourier inversion modulo \(D\). For a nonzero
frequency pair \((u,v')\), changing variables to \(r+Pt\)
gives, up to phase, a Kloosterman sum of the form
\[
 \sum_{x\bmod D,\ x\ \mathrm{odd}}
 \exp(2\pi i(Ax+B x^{-1})/D),\qquad
 A=uP^{-1},\ B=\pm v'\bmod D .
\]
With \(g=\gcd(u,v',D)\) remove the common factor to obtain
\(g\) times a sum modulo \(2^b=D/g\) with a primitive
frequency pair \((A',B')\). Split
\(x=y+2^{\lceil b/2\rceil}z\). The inverse is linear in
\(z\) modulo \(2^b\). Its complete inner sum vanishes unless
\(A'y^2=B'\bmod 2^{\lfloor b/2\rfloor}\).
For \(b\ge2\) any solution requires both coefficients odd,
giving at most four odd square roots modulo the smaller power
and at most two lifts each. The case \(b=1\) is immediate.
The complete sum is bounded by \(8\sqrt{Dg}\).

For a normalized Fourier transform of an interval, the
zero coefficient is at most one. Among nonzero frequencies
divisible by \(2^j\) the sum of absolute coefficients is at
most \(m/2^j\), by the geometric sum bound and the harmonic
series. Majorize \(\sqrt g\) by the sum of \(2^{j/2}\) over
powers dividing both frequencies. Excluding the joint zero,
the weight is at most
\[
 \sum_{j\ge0}2^{j/2}(2m/2^j+m^2/4^j)<10m^2.
\]
The joint zero gives the principal term. This proves the
box bound including a zero frequency on just one side.

For \(P<2^{5300}\) and \(c\le5201\), summing over classes
and bands and dividing by \(K\) costs a raw fraction below
\[
 2c(R/P)(1+2^{-256})+2^{-256}.
\]
Indeed the endpoint factor is bounded by \(1+P/D\) and the
total normalized transform error by \(320cRm^2/\sqrt D\).
All calculations use the odd modulus for the step. A class
condition modulo eight can be dropped in this middle range.

### Random products of 72 generators

Use \(-1,2\) and the first 70 odd primes through 353.
Take two independent uniform binary masks and multiply each
chosen set, giving signed integers of at most 475 magnitude
bits. Put \(J=\sum_p\epsilon_p v_p\). The observed form is
\[
 G=\sum_p\eta_p v_p v_p^T+JJ^T .
\]
We bound the chance that a composite has \(G=0\).

For the first \(h\) odd primes let \(P_h\) be their product
and \(R_h=\prod_{i\le h}((p_i-1)/2)\).
A nontrivial squarefree \(d\mid N\) with all these signs
and those at \(-1,2\) positive has \(d=1\bmod8\) and is a
nonzero square modulo each of the \(h\) primes by reciprocity.
There are \(R_h\) classes modulo \(8P_h\). For \(h=70\) write
\(P=P_h,R=R_h\). The risk of any such divisor \(d\ge 2^{512}\)
in the block is below **0.000003007**, from three counts.

* Up to \(D\) charge each \(d\) at \(5/d\). On \([U,V)\)
  the reciprocal sum over \(R\) classes modulo \(B\) is
  at most \(R(\log(V/U)/B+1/U)\) by partial summation.
  Use \(B=8P\) and \(U=2^{512}\).
* Between \(D\) and \(D2^{460}\) use the inverse-pair bound.
  With the original 512 odd primes one can instead count all
  \(R_{512}\) classes directly up to the upper endpoint,
  charging each divisor at most once. The respective block
  costs are below \(1.478\cdot10^{-11}\) and
  \(1.516\cdot10^{-9}\).
* Above \(D2^{460}\), fix the complementary divisor
  \(v<2^{m-460}\). The \(d\)'s lie in a progression of
  step \(2D\) and length at most \(K/v+1\). Discard the
  mod-eight condition. Charging the \(R\) classes modulo
  \(P\) costs at most
  \((R/P)(1+m\log2+2^{2-460})+R\,2^{2-460}\) in raw fraction.

For \(Y<d<2^b\), define \(H(b)\) as the upper bound on the
reciprocal sum of the same positive classes, using the longest
prefix \(h\le70\) with \(8P_h\) at most the current lower
endpoint. At each step end the interval at the next binary
power above \(8P_{h+1}\), capped at \(2^b\). With 70 primes
use the rest of the range. The reciprocal estimate above gives
\(H(512)<0.002453782\).

Remove cube factors beyond TF26 at raw cost at most
\(1/(2Y^2)+2^{-256}\). For primes up to \(2^{m/2}\) sum
\(1/p^3+1/K\). For larger primes each possible cofactor
below \(2^{m/2}\) determines a unique odd cube root modulo
\(D\), and \(p<D\). All-512-bit-smooth inputs cost below
\(2^{-65}\) by the stronger [smooth estimate](primitive.md).

On the remaining inputs each column of \(G=0\) gives a
squarefree divisor with zero bit vector, formed with prime
exponents \(v_{p,i}+\epsilon_p J_i\bmod2\), since now all
\(\eta_p=1\). Every prime \(p\ge2^{512}\) must therefore
have \(v_p=\epsilon_p J\). A large repeated prime would have
zero vector itself. Two large simple primes would give a
large product with zero vector. Exactly one large prime \(q\)
remains. Write \(N=q S B^2\) with \(S,B\) the products of
the other simple and repeated primes respectively. The
diagonal of \(G\) gives \(v_B=0\), and \(v_q=J\) gives
\(v_S=0\). Hence \(S,B<2^{512}\), with at least one above
\(Y\) on a composite.

For each fixed \(S B^2\) use the Gram prime cap on the
quotient progression with \(m-3\cdot512-3\) free bits.
The reciprocal charge is at most
\(H(512)+(1+H(512))H(512)/Y\), allowing for \(B>1\).
Including endpoints costs a factor at most \(1+2^{-256}\).
The resulting block risk is below 0.008526, and below
0.008529 including all exceptions. This bound uses no
external pseudosquare table.

### Two individual 12-bit arguments

This variant avoids products in the actual evaluation. Set
\(T=2^{5376}\), \(Z=2^{1000000}\), and use the first 512
odd primes through 3,673. On the block except for a probability
below **\(3.103\cdot10^{-15}\)**, every squarefree divisor
\(d>T\) of every TF26 input has at least 128 negative bits
on these 512 primes.

To see this, put \(P=P_{512}\) and
\(R=R_{512}\sum_{j=0}^{127}{512\choose j}\).
For each of the two possible reciprocity signs modulo four
the bad classes occupy at most \(R\) residues modulo \(P\),
with \(R/P<2^{-102}\). Repeat the preceding three counts
using \(T\) as the first endpoint, dropping the mod-eight
constraint, taking \(c=5201\) since \(2^{5201}<P\), and
adding both sign choices. This gives the stated bound.

Also remove inputs with a squared prime above \(T\) by the
square-divisor bound at \(T\), and those whose \(T\)-smooth
part exceeds \(Z\). In the latter case a divisor \(u\) lies
in \((Z/T,Z]\) by multiplying the small factors in sequence.
Sum \(2/u\), shifting the exponent by \(1/5376\) as in
[the smooth estimate](primitive.md). The Euler product is
at most \(P_{\rm odd}(5376)^{-3}\), where \(P_{\rm odd}(b)\)
is the product of \(1-1/p\) over odd primes through \(2^b\).
Indeed \(1-p^{-1+1/5376}\ge1-2/p\ge(1-1/p)^3\).
This gives raw risk below \(2^{-140}\). Every remaining
input has a simple prime factor above \(T\).

Take independent uniform primes \(a,b\) from the list.
Given \(b\), the disagreement is the negative Jacobi bit
of \(a\) at the squarefree divisor
\[
 d_b=\prod_{\eta_p x_p(b)+\epsilon_p J_N(b)=1\bmod2}p.
\]
Whenever \(d_b>T\) the conditional rejection rate is at
least \(1/4\).

* With two large primes \(q,r\), the inclusion bits for
  them in \(d_b\) are the symbols of \(b\) at the odd-valuation
  parts of \(N/q,N/r\). Their XOR is the symbol at \(qr\).
  All three divisors exceed \(T\). Twice the indicator of
  at least one inclusion equals the sum of these three bits.
  Thus a large prime is included with probability at least
  \(3/8\), giving **\(3/32\)** rejection or better.
* With just one large prime \(q\), write
  \(N=q S B^2,\ S\) squarefree, \(S B^2\le Z\).
  Its inclusion bit is the symbol of \(b\) at \(S\).
  When \(S>T\) rejection is at least **\(1/16\)**.
  For \(S<T\) instead choose \(b\) uniformly from the
  72 generators above. If at least one of their bits on
  \(S\) is negative this gives at least **\(1/288\)**
  rejection with the same random \(a\).

To bound the size of the second group, for each cofactor
use the Gram prime bound with \(m-1000000-3\) free bits
on \(q\). The sum of reciprocal cofactors is at most
\(P_{\rm odd}(26)/P_{\rm odd}(5376)\), including all powers
of the primes in the band. Use the [direct log ratio](probe.md)
with error \(1.41/(26\log2)+3/8192\). The expected count
is below 781.855. Charge more than 100,000 to failure by
Markov. For the invisible \(S<T\) case the corresponding
reciprocal sum is at most
\(H(5376)+(1+H(5376))/Y\). This allows all \(B>Y\) and
includes \(S=1,\ B>1\), at block cost below 0.008578.

Use 320 first-stage trials per input and 7,200 fallback
trials, stopping at the first disagreement. Count any
composite in the first two rate classes reaching fallback
as failure. The false-pass risk, including any composite
in the third class completing fallback, is at most
\[
 6900000(29/32)^{320}+
 100000\big((15/16)^{320}+(287/288)^{7200}\big)<0.000109.
\]
The first-stage expectation is at most 105,600,320 calls
including 320 each for 100,000 exceptional inputs and the
first prime. The fallback expectation is at most 28,807,200.
Use independent preassigned streams. With caps of 110 million
and 40 million respectively each overflow probability is below
\(2^{-64}\) by Hoeffding on the corresponding truncated
counts. The second bound only needs the inputs in the third
class and one prime, since other passages were already
charged. Total risk below 0.017185 gives the last line of
the price table.

## Checks and limitations

Run [python3 -B quadratic.py](quadratic.py) and
[python3 -B quadratic_check.py](quadratic_check.py). There
were 262,143 prefix values, 363,912 sliding windows and
25,155 affine seed pairs. The 38,232 integer residue counts
matched the independent formula. All 7,488 Gauss kernels
matched the four bits, including 280 cases where the older
valuation convention differs. The checks also covered 5,744
floor kernels, 9,640 grouped traces, 832 proper frequency
orders and 402 negative twists. The 6,257 run comparisons
included 886 positive lower bounds. Complex FFT checks at
absolute tolerance \(10^{-8}\) covered 43,674 nonconstant
frequencies including 988 with one zero, and 252 boxes.
Independent review verified the quadratic and sign identities,
window bounds, inverse-pair estimate and the cost schedules.

On 992 small inputs, 454 passed TF7 and 244 passed TF97.
The point kernel kept exactly all 167 primes for a 2.71856×
uniform lift, against 1.86066× for TF97. The second list has
no roots by the twist's negative Jacobi sign. Counting the
105,356,894 first-list positions and checking both residues
cost 0.1198 seconds through proof replay, against 0.00224
on the common sieve and 0.00228 through 97. These include
preparation, discarded proposals, tests and replay. The
separate labels and factor-assisted half-endpoint check took
0.00401 seconds. The two final scripts used 0.94 seconds
wall and 0.87 CPU seconds combined with under 42.7 MiB peak
RSS on Apple M4, Python 3.14.6 and NumPy 2.5.1. Reusing
buffers cut the initial 270.5 MiB allocation peak. These
small runs give no speedup at target length.
