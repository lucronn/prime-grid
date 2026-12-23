# A primality certificate from a weighted trace on base rotations

## Protocol · December 21, 2026

For \(N=1+B^L,\ A=2L\) use the free rotation by B on
**all** nonzero residues, including nonunits. Can a single
binary-field trace distinguish primes without the unit restriction
in the [earlier prefix criterion](gfn_third_prefix.md)?
The proposed filter uses powers of the tripling permutation
with exponents up to \(P/A,\ P=B^{\lceil L/3\rceil}\).
The power length is close to one third of the old length.
The price of a trace must be included before claiming a gain.

* Predict that the total phase of tripling recovers the
  [known orientation](gfn_rational_axis.md). Weight the
  phase by a function of cycle length to remove every
  additive order having several prime divisors. Combine
  decimations over the squarefree divisors of B to isolate
  lengths divisible by \(P/A\). Require no composite pass,
  and a pass on every prime with \(P\mid\operatorname{ord}_N(3)\).
  Treat singularity as a separate outcome. Test the small
  extension by the Frobenius and inversion action, including
  a deliberately bad modulus and dropped decimations.
* Use all even B coprime to three with \(A\operatorname{rad}B\mid P\)
  through 2,000, 384, 32 and 16 at L equal to 2, 4, 8 and 16.
  No sieve, ranking or sample fit. Use deterministic FLINT
  labels, checked factorizations and orbit orders for this
  control only. Require distinct counts of primes, missed
  primes, composites and singular cases. Check the limits
  256, 20, 4 and 2 respectively also by enumerating every
  orbit, comparing the full phase and the weighted trace.
  Check representative independence by rotating each
  representative. Solve the actual binary linear systems
  by elimination at sizes through 512 binary coordinates.
  Include repeated factors and right and wrong phase weights.
* On the [shift-four grid](gfn_shift_four.md) bound the
  extension needed uniformly for all permitted odd axes
  up to 2,017 with product below \(2^{36}\). Try the first
  safe primes from seven upward, using a minimum-product
  calculation and a direct divisibility check on witnesses.
  Verify the sparse inverse bound on prime cycles and
  the first local term at one as an alternative to an
  extension. Distinguish a certificate from a cheap method
  of computing it. Use one low-priority thread, no physical
  power or cloud work and retain the entire matched bill
  in the absence of a costed evaluator.

### Additional tests after the small panel

The first panel met the certificate conditions. Try to remove
the quotient and phase weights entirely. Write J for the largest
power of four dividing A. Predict that the same filtered rational
function is the sum of the first \(\lfloor N/(3J)\rfloor\)
diagonal entries on all nonzero residues, with exponents \(P/e\).
Check every diagonal by ordinary tripling cycles on the literal
panel. Compare the first 32 positive Taylor coefficients using
integer fixed-point counts, including singular cases. Challenge
the last test by omitting one decimation. Bound the position
and exponent cost of the first nonzero coefficient on all
primes passing the original side checks. Test low-memory
series expansion at one by truncating at each step.

### Additional tests after the prefix check

The 896 independent fixed-point coefficients agreed. Check
the exact ordinary linear recurrence rank and the rank
across a binary index split for the *scalar* series. Use
all squarefree even products of 2 and a subset of 5, 7, 11,
13, 17 and all positive u through 64 whose period is at
most 1,024. Compare the reduced denominator with direct
binary polynomial gcd and the index split with independent
elimination. Test the cubic threshold also when P includes
the entire two-part of the predecessor and a shorter odd
part, keeping the same base, on the reduced panel.
Require that the first positive local degree then needs no
dyadic rescaling. Check exact margins for every physical
shift. These tests measure a representation cost, without
an assumption that the target scalar requires that representation.

## The certificate

Let \(B>0\) be even and coprime to three, L a power of
two at least two, and put
\[
 M=B^L,\quad N=M+1,\quad A=2L,\quad R=\operatorname{rad} B,
 \quad j=\lceil L/3\rceil,\quad P=B^j,\quad H=P/A.
\]
Require \(AR\mid P\). Write \(O=\operatorname{ord}_N(3)\).
The following binary rational function is **zero on every
composite**. On a prime it is nonzero exactly when \(P\mid O\).
An inconclusive outcome can therefore include a prime.

On nonzero residues modulo N group x with all its translates
\(B^i x\). Every orbit has length A since \(B^L=-1\) and
N is odd. Choose one representative for each orbit. Tripling
permutes the orbits by Q. If the chosen representatives are
\(x_i\), define a diagonal matrix W by
\[
 3x_i=B^{w_i}x_{Q(i)}\pmod N,\qquad W_{ii}=w_i\bmod2.
\]
Use the permutation matrix of Q and form
\[
 \boxed{S(X)=\sum_{e\mid R}
       \operatorname{tr}\big(W(I+X Q^{H/e})^{-1}\big)}
       \qquad\text{over }\mathbb F_2(X).
\]
One can test this by evaluation at a root of order at most
227 on the physical grid. A second version uses one coefficient
of degree at most 894 at \(X=1\) with a modified P. Both
evaluators still require a way to compute a large implicit
trace. The proof uses factorizations to analyze the trace.
The matrices and their exponents are specified by B and L alone.

### Why the phase removes mixed orders

For a cycle of Q of length \(\ell\), the diagonal of
\((I+X Q^k)^{-1}\) on that cycle is constant,
\(1/(1+X^{\ell/\gcd(k,\ell)})\), by summing a geometric
series. The sum of the shifts along the cycle is the phase
h such that \(3^\ell x=B^h x\). Changing representatives
adds a telescoping difference and has no effect.

Partition the original nonzero residues by additive order
\(m\mid N,\ m>1\). The stratum is the regular unit action
modulo m. Its quotient by B has
\(C=\varphi(m)/(A\ell)\) cycles with the same length and
phase, since it is a group on which Q acts by translation.
Consequently
\[
              B^{hC}=3^{\varphi(m)/A}\pmod m.
\]
If m has two distinct prime divisors, the right side is one
modulo every prime power in m. Each other prime q supplies
\(A\mid q-1\). Thus \(hC=0\bmod A\) and the entire stratum
drops out even before summing over e. For \(m=q^b\), reduce
the displayed power modulo q. Since \(q=1\bmod A\), it is
\(3^{(q-1)/A}\). The total phase over all strata is precisely
the negative of the [complete symbol](gfn_rational_axis.md)
in the convention using \(B^{-1}\). The phase parity here
is \([(3/q)=-1]=[q=2\bmod3]\) by quadratic reciprocity.
When this bit is one, three has the full two-part of the
group order. The cyclic unit group modulo \(q^b\) then gives
\(\ell=\operatorname{ord}_{q^b}(3)/A\).

### The divisor sum and the cubic threshold

For each prime \(r\mid R\), pair e not divisible by r with
er. If \(v_r(\ell)<v_r(H)\), the two gcds with \(\ell\)
are identical and the whole sum vanishes. Thus \(H\mid\ell\)
is necessary. At a prime power contributing above we get
\(P\mid\operatorname{ord}_{q^b}(3)\), hence \(P\mid q-1\)
because \(P\mid M\) and \(q\mid N\).

If N were composite we could write \(q=1+Pa\) and
\(N/q=1+Pb\) with a and b positive. As \(P^2\mid M\),
we have \(P\mid a+b\). Hence \(a+b\ge P\) and
\(ab\ge a+b-1\ge P-1\). This gives
\(M=P(a+b)+P^2ab\ge P^3\), impossible since \(3j>L\).
This use of the exact predecessor removes the need for a
square-root threshold. The same argument applies to any
choice with \(P\mid M,\ AR\mid P\) for which such a split
is impossible.

At a prime, three is a nonsquare since \(N=5\bmod12\).
If \(P\mid O\), put \(u=O/P\). Then \(\ell=Hu\) and
\[
 S(X)=\sum_{e\mid R}\frac{1}{1+X^{ue}},\qquad
 [X^n]S=[u\mid n]\,[\gcd(n/u,R)=1].
\]
In the last expression take zero if \(u\nmid n\).
The constant vanishes and the first nonzero term is at u.
The divisor pairs alone give the exact zero function at a
prime with \(P\nmid O\). In particular, a nonzero answer
proves primality without a heuristic assumption on O.

## Evaluating at a small root

Choose a prime \(t=2p+1\ge7\) with p prime, for which
every \(r\mid R\) avoids \(0,\pm1\bmod t\). Take a
primitive t-th root z in characteristic two. If any
inverse is singular, a prime is impossible since its
permutation cycle lengths divide M. Otherwise a nonzero
value at z suffices for the certificate, and **every**
prime satisfying the order condition gives a nonzero value.

Indeed, start with \(g(z)=1/(1+z)\) and apply the commuting
differences \(\Delta_r g(z)=g(z)+g(z^r)\) for \(r\mid R\).
Evaluate the result at \(z^u\), also primitive since
\(u\mid M\). The first difference gives
\(\Delta_2 g(z)=1/(z+z^{-1})\). It is invariant under
inversion, and its values on the p inverse pairs are
distinct, by the quadratic equation for z given their
denominator. Each remaining r cycles all p pairs since
the quotient of the multiplicative group modulo t by
signs has prime order p. A difference can turn a function
into a constant only if it was already constant. Summing
around this odd cycle first forces the constant to vanish,
then invariance forces the function to be constant. The
result is therefore nonconstant. Squaring also cycles
these pairs and the coefficients are binary. One zero
would give zeros everywhere, which is impossible.

On the physical grid \(d=\operatorname{oddpart}(B)<2^{36}\).
The product of the first 16 such t through 479 exceeds
\(2^{108}\), whereas \(\prod_{r\mid d}r(r^2-1)<2^{108}\)
for \(d>1\). At least one t works. To tighten the bound,
iterate the 304 primes from 5 through 2,017. For each
union of forbidden t keep the least product producing
the union, discarding products at least \(2^{36}\).
Smaller products dominate all later extensions. The
[calculation](gfn_rotation_trace.py) reached 8,546 masks.
The largest first usable t is **227**, attained in this
relaxation by \(47\cdot107\cdot167\cdot179\cdot353\).
The actual axes are more restricted. Working modulo
\(1+Z+\cdots+Z^{t-1}\) simultaneously represents all
primitive roots in at most 226 binary coordinates.
This bounds the scalar width, leaving the trace cost open.

## An equivalent short prefix with no phase weights

Let J be the largest power of four dividing A, so \(J=A\)
or \(A/2\). Let T be tripling on all \(1\le x<N\).
The same rational function equals
\[
 S(X)=\sum_{e\mid R}\sum_{x=1}^{\lfloor N/(3J)\rfloor}
              [(I+X T^{P/e})^{-1}]_{xx}.
\]
No unit test, quotient or choice of representatives occurs
in this formula.

On additive order m the count in the prefix is the number
of units through \(m/(3J)\) modulo m. The
[short prefix argument](gfn_third_prefix.md) gives parity
\[
 \varphi(m)/J+[m=q^b\text{ for a prime }q=2\bmod3]\pmod2 .
\]
Indeed each divisor \(v\mid m\) is \(1+Jk\), where
\(k=0,1\bmod3\). Thus \(\lfloor v/(3J)\rfloor\)
has parity \(k+[v=2\bmod3]\). Sum over the squarefree
divisor removals from m. The k terms give \(\varphi(m)/J\).
If a prime congruent to two occurs, toggling its removal
makes the second sum \(2^{\omega(m)-1}\), and otherwise
the sum is zero. The common diagonal is determined by
\(\operatorname{ord}_m(3)\). The divisor pairing removes
the stratum unless \(P\mid\operatorname{ord}_m(3)\).
In surviving strata \(2J\mid P\mid\varphi(m)\) kills the
first term. The remaining prime-power contribution agrees
with the orbit formula since the full period and the
exponents both acquire the same factor A.

For \(n>0\), each coefficient can alternatively be
computed as
\[
 [X^n]S=\sum_{e\mid R}\left\lfloor
       \frac{\gcd(3^{nP/e}-1,N)}{3J}\right\rfloor\bmod2 .
\]
For gcd G the fixed indices are the multiples of \(N/G\),
which proves the count. This formula is useful for small
checks. On a passing prime even the first nonzero n requires
\(nP=O\), the full order, in the largest direct power.
At all earlier n every composite and every prime whose
first hit is later give the same zero.

## A single binary coefficient at one

Write \(B=2^s d\) with d odd, \(F=2^{sL}\). For this
variant take \(P=F d^b,\ 1\le b\le L/2\) such that
\(P^2 d^b\ge2M\), with \(AR\mid P\). The same certificate
works. Indeed \(d^b\mid M/P\) and \(d^b\mid P\), so a
hypothetical split has \(d^b\mid a+b\) and
\(ab\ge\max(1,d^b-1)\ge d^b/2\). Its product would
exceed N. The crucial difference is that u is now odd
at a passing prime.

At the physical shifts \(4\le s\le10\), take
\[
 b=\left\lceil\frac{L(40-2s)}{3(40-s)}\right\rceil+1 .
\]
Here \(3b<L\) and \(sL-(L-3b)(40-s)\ge1\). Thus
\(F^2 d^{3b}\ge2M\) since \(d<2^{40-s}\).
The bounds \(sL+(40-s)b\) on the bit length of P range
from 123,032,972 to 139,810,190. All the primary and
alternative exponents use only the given factors of B.

For each odd \(r\mid d\) choose \(r'=\pm r=1\bmod4\)
and put \(t_r=2^{v_2(r'-1)}\). For \(d>1\) define
\[
                   k=\sum_{r\mid d}t_r-2
\]
where the sum is over distinct prime divisors. Then
\[
    [Y^k]S(1+Y)=[N\text{ prime and }P\mid O].
\]
The identity is for the rational sum after cancellation,
including if individual matrices have poles. Every physical
d exceeds one. At \(d=1\) the two-term function instead
has leading degree −2 when u is odd.

A prime-researcher supplied the following local calculation.
In \(g(X)=1/(1+X)\) replacing X by its inverse adds one,
which the final \(\Delta_2\) kills. We may use all the
signed \(r'\). In characteristic two
\[
  (1+Y)^{r'}-1=Y+Y^{t_r}+Y^{t_r+1}+O(Y^{2t_r}),
\]
also for negative exponents. Hence the first odd
difference of \(g(1+Y)=1/Y\) begins at
\(Y^{t_r-2}(1+Y+O(Y^2))\). If the current expansion
is \(Y^h(1+Y+O(Y^2))\), \(h=2\bmod4\), the next
difference applied to \(Y^h\) starts at least at
\(h+2(t_r-1)\). Applied to \(Y^{h+1}\) it gives
\(Y^{h+t_r}(1+Y+O(Y^2))\), since h+1 is odd.
The next monomial has exponent divisible by four and
starts at least at \(h+2+4(t_r-1)\) after differencing.
Higher terms cannot affect the displayed two coefficients.
Thus each subsequent odd difference raises the leading
degree by \(t_r\). The final difference at two adds the
square, preserving the positive leading degree. Substituting
\(X^u\) for X also preserves that degree for u odd.

Keeping the smallest product at each sum of weights \(t_r\)
for the same 304 primes gives **\(k\le894\)**. The relaxed
witness is \(127\cdot257\cdot769\cdot1279\). Using the
original P instead multiplies this degree by the two-part
of u, which is \(2^{s(L-j)}\). The short local coefficient
requires the modified P.

## What a direct evaluation costs

### Full inverse rows

Even combining the inverses before extracting a trace leaves
a dense row on each passing prime. In the orbit quotient set
\(V=Q^{H/R}\). Its cycles have length \(uR\). The term with
e equal to R uses every shift of V with nonzero coefficient
in its geometric inverse at z. Each proper e uses only shifts
divisible by \(R/e\). Thus at least \(u\varphi(R)\) entries
in each combined row survive. This bounds explicit row
materialization and polynomial inverses in V, including
Laurent ones. A diagonal alone has a different cost.

### Ordinary and binary linear recurrences for the scalar

Put \(D=R/2\). At a passing prime, the ordinary linear
recurrence rank of the **scalar coefficient sequence** is
exactly \(2u\varphi(D)\). Indeed, first use \(Z=X^u\).
The sum over e pairs each \(e\mid D\) with \(2e\), giving
\(Z^e/(1+Z^{2e})\). At a root of order \(c\mid D\)
put \(Z=\alpha(1+Y)\). Each multiple of c in the divisor
list contributes the same principal part \(Y^{-2}+Y^{-1}\)
since e is odd. Only \(c=D\) has odd multiplicity.
The reduced denominator after substitution is
\(\Phi_D(X^u)^2\). The fraction is proper, so the minimal
ordinary linear recurrence has degree \(2u\varphi(D)\).

Even a linear state reading the **bits** of a coefficient
index faces a large rank. Let \(u=2^v w\) with w odd.
Split \(n=x+2^b y\), all \(0\le x<2^b\), \(2^b\ge uR\),
and all nonnegative y. The matrix of answers has binary
rank exactly \(w\varphi(D)\). The only active low words
satisfy \(x=2^v\bmod2^{v+1}\). On those words the response
depends on \(n/2^v\bmod wD\) via the odd-period mask
\([w\mid m][\gcd(m/w,D)=1]\). The high step is invertible
modulo \(wD\), and the low words already cover a full
period. This gives a circulant up to repeated or permuted
rows and columns. At a root \(\xi\) of order dividing
\(wD\), the eigenvalue is the sum of \((\xi^w)^a\) over
units a modulo D. Inclusion-exclusion gives one exactly
when \(\xi^w\) has order D. In fact all subgroup sums
of odd size reduce to one when their character is
trivial and zero otherwise. The number of such indices
is \(w\varphi(D)\), and the odd period is separable.
The rank bounds the dimension across the cut in either
reading direction for a linear representation.

For the original \(P=B^j\), every prime passing the
[original full side checks](gfn_shift_four.md) has
\(I=M/O<2^{333}\), with I odd. Thus \(P\mid O\),
\(u=B^{L-j}/I>2^{218103462}\) and
\(w=d^{L-j}/I>2^{162179412}\).
Here \(L-j=5,592,405,\ B>2^{39},\ d>2^{29}\).
For the variant the odd lower bound also holds since
\(b\le j\). The displayed bounds apply on the original
all-components event, including if some checks are omitted
in the actual schedule. They rule out explicit recurrences,
the enumerated rows and coefficient scanning. A calculation
of a single trace value or local coefficient by another
method is open.

## Validation and decision

The [replay](gfn_rotation_trace.py) uses FLINT on the
reduced bases, verifies each factorization, compares the
prime-power order calculation to direct cycles and solves
small linear systems over the binary polynomial basis.
The last two columns count truncated and invalid-modulus
controls separately.

| L | Primes | Certified, either P | Composites | Singular composites | False passes dropping one term | Prime losses with bad t |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 34 | 33 | 133 | 28 | 105 | 7 |
| 4 | 19 | 19 | 45 | 16 | 29 | 2 |
| 8 | 1 | 1 | 5 | 1 | 4 | 0 |
| 16 | 1 | 1 | 5 | 1 | 4 | 0 |

These are 243 parameter rows, including repeated N across
different L and 20 rows with repeated prime factors.
Both P choices had zero false passes. The one inconclusive
prime was \(920^2+1\). Dropping \(e=R\) passes
\(8^2+1=65\). Using t=7 despite a factor congruent to
a sign loses the prime \(464^2+1\). Singularity occurs
at \(128^2+1\) with t=7. These tiny unsieved rows do
not estimate a physical rate.

At 28 literal inputs the replay covered 871,360 nonzero
residues, 162,480 orbits, 242 quotient cycles, six actual
binary inversions, 64,412 prefix positions and 896 direct
fixed-point coefficients. All agreed. Constant weights
gave a different result at 13 nonzero traces. Dropping
the last divisor also gave nonzero coefficients on nine
literal composites. The combined-row test passed on 15
short prime cases. Direct truncated series agreed in
1,540 cases and both ranks matched in all 367 cases.
A prime-researcher independently reviewed the phase,
threshold, evaluation and rank proofs, and checked the
local expansion by a separate series implementation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rotation_trace.py
~~~

Four parent runs on an Apple M4 took 3.55 CPU / 3.64 wall
seconds with a peak of 42,401,792 bytes. The independent
pilot and two series runs used 1.79 CPU / 1.85 wall seconds.
An untruncated temporary in the first independent series
run peaked at 2,306,424,832 bytes. Truncating before each
shift reduced the second series run to 15,171,584 bytes
with identical results. The parent implementation truncates
throughout. All work used low-priority local CPU, no GPU,
cloud or target power.

Under a uniform nonsquare model, a prime misses the first
order threshold with probability at most
\(9\cdot5^{-(L-j+1)}\), by a union bound on the index at
each odd prime of d. This estimate concerns random
nonsquares. At fixed three the [existing first-prime
allowance](gfn_order_remainders.md) can be retained since
the original success event implies both new order conditions.

Credit **0% saving**, **1.0000×**. Retain the
[pooled estimate](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
of 111,472.349 T4-years at score .50008795832, or
112,582.321 at .99 density. It uses 3,271,642 confirmed
44-bit survivors, conditional supply and density after the
79-bit screen and 83-bit omissions, 1,578,477 nominal initial
jobs, 3,144,414 retries and all screening, proof, independent
verification, incident and audit reserves. No candidate
was excluded or certified on the physical grid. A useful
next test must target the local trace directly. In particular,
check whether the contribution at \(X=1\) can be extracted
from individual permutation blocks without constructing
the long period, a dense inverse or a full sequence.

### Further protocol for direct local extraction

For every possible \(k=2\bmod4\) from 2 through 894 try
to recover the coefficient of a single diagonal entry from
the post-power cycle length modulo 1,024. Predict that the
minimal uniform period is the least power of two strictly
larger than \(k+2\), testing also a half-period change.
Verify all 2,048 initial lengths against literal truncated
denominators. At the alternative threshold calculate the
bit directly from the resulting small tables on all the
earlier literal rotations, including singular examples.
Check whether the same bit could be measured by a polynomial
in tripling or its powered permutations of small degree,
or by counting all diagonal entries with equal weight.

### An exact table per cycle

For each cycle of the **powered** permutation let l be
its length. The local answer needed from a position in
that cycle is
\[
       c_k(l)=[Y^k]\frac{1}{1+(1+Y)^l}.
\]
It depends only on l modulo the least power of two U
strictly greater than \(k+2\), with **\(U\le1024\)**.
This period is sharp for all positive \(k=2\bmod4\).

If four divides l, the Laurent series is a fourth power
and the answer vanishes. For odd l replacing l by \(l+U\)
changes the denominator by a term of order U, and both
denominators have simple zeros. The difference of the
inverses starts at \(U-2>k\). For l twice an odd number
the same argument gives \(U-4>k\), since k is two
modulo four and U is divisible by four. This proves
periodicity for every l.

To prove sharpness put \(V=U/2\) and
\(j_0=(k+2-V)/4\ge0\). Apply \(\Delta_{1+V}\) and
then \(j_0\) copies of \(\Delta_5\) to g. The leading-term
proof above allows repetitions and gives first degree k
with coefficient one. If V were a period, every pair
obtained by multiplying an odd argument by \(1+V\)
would give equal degree-k coefficients and cancel.
Thus V fails. Any smaller period together with U would
also give V by the gcd rule for periodic sequences.

The table therefore needs at most 128 bytes packed.
It takes the low bits of the length *after* powering
as input. The diagonal of a short power gives a divisibility
test for the length and need not reveal any of these
bits. In particular the following obstruction holds even
with arbitrary diagonal weights.

### Indistinguishable short powers

Use the full two-part P with \(4\mid H\). On a passing
prime each Q-cycle has length \(Hu\), u odd. Compare with
an abstract permutation on the same orbit set, replacing
each cycle by three with lengths \(Hu/4,Hu/4,Hu/2\).
Keep every shift label at its original position. The
result still lifts to a permutation commuting with B
by extending the action equivariantly around each orbit.
This preserves the total phase, the sign of the quotient
permutation and the entire diagonal W. The local answer
for the new permutation is zero by the divisor pairing,
since no cycle has length divisible by H.

For either permutation, every nonzero power with exponent
of magnitude below \(Hu/4\) has a zero diagonal, also
after any rotation in the lifted representation. For
each powered permutation \(Q^{H/e}\) the two versions
have all cycle lengths divisible by u, since the odd part
of \(H/e\) divides the odd part of H. Hence even the
full diagonals through power \(u-1\) agree. This excludes
extraction by such short-power queries alone, including
adaptive choices with the given identical data. Uniform
weights also give the zero trace at every passing prime
because the diagonal is constant over the even number
\(M/A\) of positions. These alternatives are abstract
permutations. They make no assertion about a second
integer candidate with the same B or about an algorithm
using the actual digit map of tripling.

The two further parent replays checked all 224 positive
degrees two modulo four through 894 at the first 2,048
lengths. Every predicted period held and every half-period
failed. The literal local bit agreed on all 17 rows with
\(d>1\), including singular inputs. Seven eligible cycle
splits passed the indistinguishability check and changed
the answer. Across the six parent runs the total was
6.21 CPU / 6.34 wall seconds, peak RSS 45,776,896 bytes.
No change in credited savings. A further test would have
to exploit the arithmetic of the actual tripling map,
for example how its digit carries transform the prefix
under iteration, beyond the diagonal observations here.
