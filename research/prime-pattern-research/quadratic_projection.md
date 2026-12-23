# Raw polynomial queries and divisor progressions

## Protocol · 2026-12-18

Keep the same pool, logarithm and two-moment assumptions as in
[the prefix test](quadratic_prefix.md) and [the sieve](quadratic_band.md).
Try to remove the explicit survivor ranks and inverse logarithms
from a query. Use all \(2^{26}\) raw labels. The question is
whether weighted extraction can be made cheap *given* a signed
divisor, and what it would cost to generate all relevant divisors.

1. Use one polynomial of degree at most five in the two digits
   of \(i\) in base \(p=9281\), with integer lifts and random
   coefficients. Test whether the constant and the ten scalar
   coordinates of five powers over the quadratic field suffice
   in place of 21 independent monomials. Keep the same weights
   everywhere. Split into arithmetic progressions by low bits,
   querying only the zero child. Test the root-only failure bound
   and the possibility of success even on a zero root. Check
   the old exponent-295 controls, sets sharing either digit,
   the two raw endpoints, minimum valuation one, and designed
   cancellations. Use no newly sampled prediction labels.
2. For a fixed squarefree divisor compare the two logarithmic
   derivatives. Use the negative one to move the logarithm
   onto the divisor. Explicitly handle both nonunit classes.
   Check direct summation, grouping by low base-p digit, and
   Euclidean summation of the polynomial against the floor
   of a linear function. Check complete raw progressions at
   the target exponent with the smallest admissible primes,
   a product and a nonresidue, without forming the targets.
   On reduced integers, compute a complete sum over divisors
   and compare the results with a different primality method.
3. Test when a truncated sum contains information beyond a
   sieve through the same depth. Challenge a short recurrence
   for the unsieved truncated sequence using a conductor bound
   at \(D=32008\) proposed by prime-researcher. Independently
   enumerate valid orders, verify the logarithms and check
   finite ranks on small cases. Charge generation, support,
   recovery, proof and independent verification. Give no
   speedup credit to a method needing unknown incidences.
   Use one low-priority core and small modular arithmetic.

### Follow-up before testing the affine version

The full polynomial passed. Try one random affine permutation
of \(\mathbb F_q,\ q=67108879\), restricted to the actual raw
pool. Keep a single interval just over 54.8–55% of the field.
Try to prove that the maximum probability of missing any three
fixed indices is attained at a three-term arithmetic progression.
Test that assertion by exhaustive enumeration at small primes,
then certify the large-field Fourier constants with rational
enclosures. Use the prior on the original pool without requiring
independence of prime locations. Charge accidental collisions
modulo 9281 and random-weight failure. Seek degree two or
less by varying the initial partition. Sum the weights over
a divisor progression using an antidifference polynomial
and two Euclidean floor sums per interval before nonunit
corrections. Test direct small intervals, wraparound, a
large-field partition, previous labels and planted cancellations.

Also test the stronger rank obstruction with the nonunit guard
before truncating at 227 or 271. Verify the two poles and the
leading difference of the cofactor logarithm directly, and
check the multiplicities in a small field. Bound separately
the translated kernel with the cutoff at the largest label.
A fixed-cutoff periodic extension beyond the input window is
only an auxiliary sequence.

## Extraction without inverse logarithms

Use the [scalar logarithm](quadratic_log.md) now reduced
modulo \(p^2=86136961\). Set \(B=29\cdot2^{332192807}\)
and \(N_i=1+B(3073+6i)^2\), \(0\le i<2^{26}\).
No raw label is a proper power. For an odd prime exponent
the base minus one would already be divisible by \(2^M\).
For a square the odd base must be \(\pm1\bmod 2^{M-1}\),
also too large. The scalar calculation showed that the only
unit labels with zero logarithm modulo \(p^2\) have factors
101 and 61. On nonunits use a zero jump. Thus
\[
 g(N_i)=-[p\nmid N_i]\sum_{d\mid N_i,\ p\nmid d}\mu(d)\ell(d)
\]
is nonzero exactly at primes. This follows from complete
additivity and the sum of the Möbius function on divisors.
The guard is essential. Omitting it can report a prime
power remaining after removing all factors of \(p\).

Choose \(\theta^2=3\) over \(\mathbb F_p\) where 3 is a
nonsquare. The label \(z=i+\theta\lfloor i/p\rfloor\)
is injective as \(p^2>2^{26}\). Take the constant 1 and
both coordinates of \(z,\ldots,z^5\) as eleven features.
Use their integer polynomial lifts in \(i,\lfloor i/p\rfloor\)
and independent uniform coefficients modulo \(p^2\)
to define \(w_i\). For one through six hits, divide their
jumps by the common minimum \(p\)-valuation, which is zero
or one. The vector of eleven weighted feature totals after
this division cannot vanish modulo \(p\). Otherwise the
Vandermonde system on the hit positions would annihilate
a nonzero vector over the quadratic field. Therefore the
total \(\sum w_i g(N_i)\) vanishes with probability at
most \(1/p\), at most \(1/p^2\) if any jump is a unit.

Start directly at the first split. At each step query the child
with next low bit zero, keeping that child for a nonzero
answer and the other child otherwise. A nonzero parent
always yields a nonzero child by addition, even if several
weights cancel. The single bound at the root covers the
whole search. The 26 calls together cover \(2^{26}-1\)
positions counting repeats. Under the [moment prior](quadratic_band.md)
the lower probability is \((47/80)(1-1/p)=0.5874366986\)
before random generation losses. A zero total may succeed
or fail, as the planted positive and negative pairs show.

[Direct checks](quadratic_projection.py) with a fixed seed
covered 255 old subsets with 248 nonempty prime supports,
252 small matrix ranks and 504 nonzero synthetic totals,
including repeated low or high digits and valuation one.
All nonzero totals led to a hit. The degree-four univariate
analogue loses a six-term fifth difference.

### Summing an incidence progression

For each squarefree \(d\) coprime to \(p\), generate roots
of \(N_i=0\bmod d\). Combine each with the query residue
by CRT and subtract the two nonunit residues \(1768,3395\bmod p\).
The query contribution of each remaining progression is
its sum of weights times \(-\mu(d)\ell(d)\).
For \(i=a+sj\), grouping \(j\bmod p\) gives degree at
most five on each class, hence six samples suffice.
A Euclidean algorithm instead takes \(O(\log p)\) steps
for fixed degree. Write
\[
 T=\sum_{0\le j<n}P(j,\lfloor(Aj+B')/m\rfloor)
\]
and substitute the integer parts of \(A/m,B'/m\) into
the polynomial, leaving \(0\le A,B'<m\). Let
\(h=\lfloor(A(n-1)+B')/m\rfloor\).
Start with \(\sum_j P(j,h)\). For each \(0\le l<h\)
subtract \(P(j,l+1)-P(j,l)\) summed over \(0\le j<r_l\),
where \(r_l=\lfloor(ml+m-B'+A-1)/A\rfloor\).
The inner sum is a polynomial in \(l,r_l\) of at most
the original degree. The new denominator is \(A\).
At \(h=0\) no correction is needed. All power-sum
denominators here are units. The method works for long
progressions and arbitrary intercepts.

All 358 short direct checks passed. On the full raw
progression at the actual exponent the two methods agreed.
CPU seconds include the small root search on the Euclidean
side. The timings are single-run observations.

| \(d\) | Roots | Weight sum | Signed contribution | Euclidean | Group by digit |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | 0 | 80572486 | 0 | 0.000126 | 0.117796 |
| 31 | 10, 30 | 61755340 | 26630153 | 0.000875 | 0.241131 |
| 37 | 9, 15 | 14194641 | 64675908 | 0.000566 | 0.259587 |
| 41 | none | 0 | 0 | 0.000011 | below resolution |
| 1147 | 681, 712, 940, 971 | 11793616 | 74979144 | 0.001933 | 0.681346 |

A full calculation on \(1+58(3i+2)^2,\ 0\le i<12\)
generated 4,629 admissible orders including 1 and found
18 incidences beyond 1. The two parity groups gave
71,001,839 and 22,612,279, matching nine prime labels.
This took 0.068223 CPU seconds versus 0.000124 for trial
primality. The whole calculation includes order generation,
root lifting and extraction. The large-label measurements
above cover only five supplied orders.

## A single affine interval with quadratic weights

After the initial design, a tighter estimate from the
independent review allowed reducing the planned fraction
to 54.7%. The next calculation is conditional on obtaining
the projected answers. Use \(q=67108879\) and a uniform
affine permutation \(z_i=ai+b\bmod q\) with \(a\ne0\).
Retain the interval \([0,k)\), \(k=\lceil0.547q\rceil
=36708557\). The 15 field positions outside the raw pool
have zero input. Use an independently random ordinary
quadratic \(w(z)\bmod p^2\) with three coefficients for
every query. First probe the lowest \(\lfloor k/3\rfloor\)
positions, then always probe the lower floor-half of the
current interval. Take the probed part on a nonzero answer
and the complement otherwise. Invert the affine map at
the last position. An out-of-range result is a failed run.
No permutation table is required.

### Worst three-point miss probability

Write \(m=q-k,\ \beta=m/q\). A pair of distinct inputs
maps to an ordered sample without replacement. Their joint
miss probability is at most \(\beta^2\). For any three
distinct inputs the images have the form
\(u,v,(1-t)u+tv\), \(t\ne0,1\). Translate the omitted
interval to \(I=[0,m)\). There are at most
\(\lceil m^2/2\rceil\) ordered pairs in \(I^2\)
with the third image also in \(I\), including \(u=v\).
Equality occurs when the three inputs are an arithmetic
progression in any order. Indeed \(2m<q\), so the
endpoints must have equal parity. Removing the \(m\)
diagonals and dividing by \(q(q-1)\) gives at most
\(\beta^2/2\) for a three-point miss.

For completeness take a shape other than an arithmetic
progression. Write \(C_j\) for the absolute normalized
Fourier coefficients of the interval, indexed by residues
of least absolute value. Then \(C_0=\beta\) and
\[
 C_j=\frac{|\sin(\pi\beta j)|}{q|\sin(\pi j/q)|},\qquad
 \frac{\#\text{pairs}}{q^2}\le\beta^3+
 \sum_{j\ne0} C_j C_{(t-1)j} C_{-tj}.
\]
The [rational check](quadratic_affine.py) uses Machin's
formula and alternating sine bounds to verify
\(C_1<U=0.315,\ C_3<L=0.096\), and
\(C_j<V=0.048\) for \(|j|\ge2,\ |j|\ne3\).
Checking 2, 4, 5, 6 and the denominator at 7 suffices.
By Parseval the energy outside \(0,\pm1\) is
\(\beta-\beta^2-2C_1^2<E=0.050\).

Exactly six triples of frequencies contain a coordinate
\(\pm1\). A second such coordinate would give a zero
frequency or an arithmetic progression. At most two of
the six contain \(\pm3\), since in that case the shape
is proportional to a permutation of \((1,2,-3)\) or
\((1,3,-4)\), each having just one ordered ratio \(\pm3\).
Let \(T\) sum the six products of the two other magnitudes.
Then \(T\le2LV+4V^2\). Those other coordinates use at least
\(2T\) of the three copies of the residual energy.
For remaining triples \(xyz\le L(x^2+y^2+z^2)/3\)
by the pairwise arithmetic-geometric mean inequality.
Consequently the Fourier error is bounded by
\[
 LE+(U-2L/3)(2LV+4V^2)=0.009426432
 < \beta^2(1/2-\beta)=0.00964482345\ldots .
\]
This proves the claimed maximum. The independent agent
checked the exceptional shapes and constants. Exhaustive
small-field checks covered 1,009 shapes at primes 5 to 97.

### Why degree two suffices

Before the first nonzero answer the queried intervals are
fixed and disjoint. Append the final implicit singleton.
If the first occupied interval has at most three hits
at distinct residues modulo \(p\), the Vandermonde argument
gives a nonzero answer except with probability \(1/p\).
All later steps then follow nonzero sums. If only the
singleton is occupied it is chosen directly. There are
at most 26 calls and at most \(k-1\) charged positions.
For a probe of size \(s\le n/2\), the worst continuation
uses at most \(n-s-1\) more positions, proving the charge
inductively.

Let \(\alpha=k/q\), \(C=1-\beta^2\),
\(D=1-\beta^2/2\). With interval lengths \(n_j\) on the
all-zero path, the chance a fixed pair falls in the same
interval is \(J=\sum_j n_j(n_j-1)/(q(q-1))=0.077572696\ldots\).
For \(h=1,2,3\) hits, the probabilities of a nonempty
sample are at least \(\alpha,C,D\), respectively.
For \(4\le h\le6\) use any three hits to get \(D\),
then subtract \(\binom h2 J/6\) for four or more
in one interval. The quadratic
\[
 Q(h)=A h-B_0 h(h-1),\qquad A=C-D/3,\quad B_0=C/2-D/3
\]
lies below those six bounds and is nonpositive at zero
and for every \(h\ge7\). The probability a particular
pair is both retained and equal modulo \(p\) is at most
\(R=k\lfloor(k-1)/p\rfloor/(q(q-1))=0.000032237\ldots\).
Union bound over pairs and take expectations under
\(1.5\le\lambda=E H\le2.2,\ E[H(H-1)]\le1.1\lambda^2\).
For a fixed placement of the true primes, randomness
comes solely from the independent permutation and weights.
The prior is used only to average the resulting bound.

\[
 \Pr(\text{locate a prime})\ge
 (1-1/p)\big[A\lambda-1.1(B_0+R/2)\lambda^2\big]-2^{-100}.
\]
The concave expression before the last loss gives
0.5001923828 and 0.5671474757 at the two endpoints.
For each uniform draw use rejection from the next power
of two, up to 128 attempts. A union bound over at most
eleven independent parameters covers exhaustion by
\(2^{-100}\) for either protocol. The fixed random seeds
in the checks are for reproducibility. The probability
calculation requires fresh uniform randomness and exact
sum evaluation. The 50% margin is small relative to the
uncertainty in the moment and hardware assumptions.

### Computing a supplied row

For an incidence progression let \(v=a'j+b'\) and
\(z=v\bmod q\). Take a cubic antidifference satisfying
\(R_0(z-q)-R_0(z)=w(z)\) modulo \(p^2\).
For \(w(z)=\sum c_l z^l\) one choice is
\(-\sum c_l q^l S_l(z/q+1)\), where
\(S_l(n)=\sum_{0\le j<n}j^l\) is its polynomial extension.
The denominator \(q\) is a unit. For threshold \(x\),
\(\lfloor(v+q-x)/q\rfloor=\lfloor v/q\rfloor+[z\ge x]\).
Substitute this floor for \(y\) in \(R_0(v-qy)\), then
subtract the expression at the upper endpoint from the
one at the lower endpoint. This gives exactly the weighted
interval indicator. Two degree-three floor sums suffice
per progression plus the two nonunit corrections.

The 140 direct interval checks passed. For the whole
retained interval at the target exponent the weight sums
at \(d=1,31,37,1147\) were 83,063,097, 60,731,487,
32,629,094 and 30,750,653. The CPU times including the
tiny root searches were 0.001121, 0.002337, 0.002007
and 0.002271 seconds. The two child intervals summed to
their parent and the last result also matched a literal
loop. The 12 fixed permutations of 255 old subsets gave
2,160 nonempty retained sets among 3,060 replays. Every
one of those 2,160 yielded a known hit. These overlapping
replays test arithmetic only. Planted zero-sum cases
showed both possible outcomes.

## Which divisor sums can actually collapse?

On the existing sieve survivors, through \(D=2^{50}\)
a divisor other than 1 can only be prime. Over that range
the cofactor version truncated at \(D\) is exactly
\((1-\omega_D(N))\ell(N)+\sum_{r\mid N,\ r\le D}\ell(r)\),
where \(\omega_D\) counts distinct prime hits through \(D\).
For any \(D\), all squarefree rows through the cutoff can
be reconstructed from the prime hits to that depth.
If there are none, both truncated derivatives give the
same values as for a prime, respectively \(\ell(N)\)
and zero in the cofactor and negative-divisor conventions.

For a squarefree product \(L\) of admissible sieve primes
there is an exact merger over the full divisor lattice.
The negative derivative on \(\gcd(N_i,L)\) is \(\ell(r)\)
if exactly one prime \(r\mid L\) strikes, zero otherwise.
Over a complete index period \(L\), its total is the
linear coefficient of
\(\prod_{r\mid L}(r-2+2\ell(r)X)\) by CRT.
Three small products through \(31\cdot37\cdot47\) checked
directly. A coprime periodic guard factors over a joint
period. The finite window generally ends partway through
a period. At \(d>2^{25}\) each root has at most two raw
positions even before applying the mask, so the fast
progression sums have little room to help in that range.

### Frequency and finite Hankel tests

Write \(R_d(i)=[d\mid N_i]\) on unrestricted integer
indices. For admissible squarefree \(d\) prime to \(p\)
each local odd prime has two distinct roots. Work in
an algebraic closure of \(\mathbb F_p\). Every additive
Fourier coefficient modulo \(d\) is nonzero because CRT gives
a product of two-root sums at each prime. Their ratio
cannot be \(-1\) since it has odd order. An order maximal
for divisibility in a finite collection thus contributes
all its primitive frequencies to any linear combination
in which it has nonzero coefficient. In particular the
indicators are linearly independent as periodic sequences.

For the unguarded negative derivative through \(D=32008\),
2,155 admissible squarefree orders including 1 give
\(L=\sum\varphi(d)=33524005\) possible frequencies.
Only the coefficient at 1 is zero modulo \(p\). Every
\(d>D/31\) is maximal, forcing 33,479,966 distinct modes.
The \(L\)-square Hankel matrix on indices \(i+j\) fits
in the raw window since \(2L-1\le2^{26}\). Its rank
is the number of surviving modes by the two Vandermonde
matrices and nonzero diagonal. Direct ranks at cutoffs
31, 37, 47, 61 were 31, 67, 113, 231. At \(D=65536\)
the 4,283 orders allow 136,774,683 frequencies and force
136,610,954. Any fixed nonzero translated filter
\(\sum_{j<2^{26}}w_j R(i+j)\) removes at most \(2^{26}-1\)
modes by the degree of its polynomial. This leaves at
least 69,502,091 on unrestricted translations.

### Guarded derivatives

Let \(E\) shift by one and \(U(i)=[p\nmid N_i]\).
The nonzero sum of \(U\) over \(\mathbb F_p\) is \(-2\),
so its representing polynomial has exact degree \(p-1\).
Its first vanishing difference has order \(p\).
For the cofactor envelope \(c(i)=U(i)(\ell(N_i)-\ell(d))\),
with the nonunit value defined separately as zero,
\[
 (E-1)^p c=(E^p-1)c=v(i)=
 \frac{-12B s_i}{1+B s_i^2}
\]
at units and zero at the two poles. It has sum zero and
\(\sum s_i v(i)=18\bmod p\). Indeed, after scaling a pole
to 1, partial fractions give
\(\sum_{z\ne\pm1}1/(1-z^2)=-1/2\). Equivalently the
[small calculation](quadratic_conductor.py) checked all
9,281 differences with \(B=8666\bmod p\). Thus \(v\)
has exact degree \(p-2\), and \(c\) has first vanishing
difference of order \(2p-1=18561\).

Multiplication by a frequency \(\zeta^i\) replaces the
annihilator \(E-1\) by \(E-\zeta\) up to a unit.
Distinct frequencies have coprime annihilators, so the
lengths add. If the resulting minimal recurrence has
degree \(r\), its leading \(r\)-square Hankel matrix is
nonsingular. A shorter annihilator on the first \(r\)
rows would give a sequence satisfying the recurrence with
\(r\) initial zeros, hence identically zero.

At cutoff 227 there are just 16 primes besides 1 and
1,677 possible frequencies. The cofactor coefficient
of the logarithm at frequency one is
\(1-\sum 2/r=7713\bmod p\) over those primes.
All frequencies have the full length, giving rank
**31,126,797**. At cutoff 271 there are 23 primes and
3,433 frequencies. The negative derivative at frequency
one has constant multiplier \(\sum 2\ell(r)/r=1708\bmod p\)
on the guard, giving rank **31,861,673**. Both fit the
finite raw window. Ten independent small-field Hankel
tests confirmed the two lengths using \(1-i^2\) and
the two roots modulo 3.

For a fixed cofactor cutoff as large as the maximum
target, use the [rough norm rectangle](quadratic_log.md).
It supplies more than \(2^{332192610}\) pairs even after
omitting all primes through \(2^{262144}\). At most
\(2^{332192609}\) pairs have norm \(d\le2^{332192609}\)
by the bounding square. Assign each remaining pair to
any maximal admissible squarefree multiple \(m\) of its
norm up to the cutoff. An \(m\) has at most 1,267 rough
prime factors. By the injection from pairs to roots,
it receives at most \(3^{1267}<2^{2009}\) pairs, summing
\(2^{\omega(d)}\) over its rough divisors.
There are more than \(2^{332190600}\) maximal orders,
each with \(\varphi(m)\ge\varphi(d)>d/2>2^{332192608}\).
This forces over \(2^{664383208}\) primitive modes on the
fixed-cutoff periodic extension. Beyond the finite pool
that extension can differ from the true derivative.
These ranks constrain linear recurrences and arbitrary
translations. They permit cancellation at a single input,
recomputation of weights after shifting, and other
arithmetic evaluators.

## Reproduction and decision

Use the [one-core command](quadratic_prefix.md) separately
on the three files. The M4 runs used the following resources.

| File | Wall seconds | CPU seconds | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| quadratic_projection.py | 2.16 | 2.06 | 59,703,296 |
| quadratic_affine.py | 0.79 | 0.74 | 58,179,584 |
| quadratic_conductor.py | 0.79 | 0.71 | 57,573,376 |

Reserve 1,000 seconds for setup and 2,300,000 T4 seconds
each for a deterministic proof and its independent replay.
The 26,935,000 seconds left in a 365-day T4 year allow
0.401363 seconds per full-pool position or 0.733753 per
affine position. These budgets must include obtaining
every projected answer, root and coefficient generation,
sampling, transfers, recovery, discards and retries.
Neither scheme has an affordable implementation of the
full signed sum. Retain the direct quadratic model of
376,890.98 T4-years at 50% and all 13,332,059 unresolved
labels. The cheap observed operations apply to small
known divisors.
