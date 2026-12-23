# Recovering a prime index from divisor sums

## Protocol · 2026-12-17

The [ordinary screen](ordinary_screen.md) produces
a dense vector of gaps with rare zeros. Test whether
a weighted aggregate can locate a prime, including the
work to form that aggregate. Keep the [inert TF28
mask](inert_cube.md), \(H=2^n,\ n=332192807\),
\(N_k=kH-1,\ k\le 2^{28},\ k=3,6\bmod9\).
Use the full 5,179,132 positions. Reuse verified
controls only. Accept no computational speedup without
an evaluator covering preprocessing, arithmetic
precision, selection, Lucas proof and independent replay.

1. For arbitrary vectors with one zero among otherwise
   independent uniform nonzero field entries, bound
   success with adaptive linear measurements. Check
   a small field by full transcripts. Compare a truncated
   product retaining total degrees through three.
   Exhaust all vectors of length five over the field
   of five elements. Check target capacity with the
   same twenty moments, shared 64-bit prime and
   simultaneous error bounds. Charge forming the
   product even if it has only ten output coefficients.
2. Try to prove a deterministic separation in
   \(v_2(\sigma_1(N_k))\). Exclude Mersenne factors,
   write \(p+1=2^a b\) with odd \(b\), and reduce
   \(k2^n=1\bmod p\) using the neighboring multiples
   of \(a\). Test whether Cauchy–Schwarz yields a
   margin of 22,000 bits even with repetitions. Check
   every \(7\le n\le16,\ k\le64\) in the two classes
   after TF64 against trial divisors. Search small odd
   inputs through 4095 for failures when weakening
   the hypotheses. Check the target constants with
   integer inequalities only.
3. Test the reciprocal weights \(Hk/\sigma_1(N_k)\)
   and the equivalent expression on \(M=\prod N_k\)
   using a single weighted sum over divisors of \(M\)
   divided by \(\sigma_1(M)\). Avoid full-size numbers.
   On all subsets of the eight deduplicated TF64 cases
   check both expressions, varying \(H\) by position
   in this toy only. Compare the first two exact
   aggregate queries with individual screening, uniform
   and TF997 through proof and replay. Include a
   deliberately low precision division and measure
   the loss of required bits. Test synthetic supports
   including no hits, boundary indices and dense
   sets to cover the decoder. No new ranking holdout.
4. Price a two-query adaptive decoder with disjoint
   groups of at most 8192 indices. Compare a single
   packed support per block and a single global
   sparse decoder. Require guaranteed recovery for
   every nonempty support for the adaptive version.
   Estimate denominator precision and product size.
   Test an extraction that works from a short
   multiplier and the ordinary series, and reject
   any method that silently assumes the individual
   valuations or the winning index are known.

### Additional protocol before the parity check

An agent suggested cancellation between twisted
ordinary divisor sums at high conductor. Test a
denominator-free binary analogue at the product
\(M\). Group divisors by residues modulo \(2^t\)
up to sign and ask whether each class has even
size. Predict vanishing via the order at one in
the cyclic group algebra over the binary field.
Check every odd \(M<2048\), \(3\le t\le11\), and
every subset of the eight TF64 cases at \(t=7\).
For the latter derive the exact non-hit order
before using the rule. Check the Jacobi product
and logarithmic derivative through degree 64 at
\(t=5\). Bound \(t\) for the whole mask using the
[proper-divisor exclusion](conic_divisor.md).
Charge the size of the input and the precision of
the required order test, including false zeros
at insufficient precision.

## A deterministic gap in the power of two

Write \(v_2\) for two-adic valuation, \(\sigma=\sigma_1\)
and \(B=2^{28}\). On every screened input,
\[
 \begin{array}{ll}
 N_k\text{ prime}: & v_2(\sigma(N_k))=n+v_2(k),\\
 N_k\text{ composite}: & v_2(\sigma(N_k))<n-22000 .
 \end{array}
\]
This is a statement about the actual mask under its
size, congruence and trial-factor conditions. It uses
no statistical assumptions. A prime-researcher agent
suggested reducing the exponent modulo a nearby
multiple of \(v_2(p+1)\) and independently checked
the sharpened bound below.

### A bound for every proper prime factor

Let \(p\mid N_k\) be a proper prime factor.
Write
\[
 p+1=2^a b,\quad b\text{ odd},\qquad
 \beta=\log_2 b .
\]
If \(b=1\), then \(2^a=1\bmod p\) and
\(k=2^{(-n\bmod a)}\bmod p\). Both positive
representatives are below \(p\) since the sieve
gives \(p>B\). Equality is impossible because
\(3\parallel k\). Thus \(b\ge3\).

We claim that
\[
 a\le 28+\beta+\sqrt{n\beta}.
\]
For \(a\le28\) this holds directly. Otherwise
write \(n=ja+d,\ 0\le d<a\).
If \(d<a-28\), reduction using \(2^a=b^{-1}\bmod p\)
gives \(k2^d=b^j\bmod p\) with \(k2^d<2^a<p\).
Equality as integers would give
\(k2^n=(p+1)^j\). Since the left side has
three-adic valuation one, this forces \(j=1\)
and \(N_k=p\), a contradiction. Therefore
\(b^j\ge p>2^a\), giving \(a^2<n\beta\).
In the remaining case use \(j+1\), obtaining
\(k=b^{j+1}2^{a-d}\bmod p\). Again integer
equality is impossible. Now \(a-d\le28\) and
\(k<p\), so \(a<(n/a+1)\beta+28\).
The positive root bound gives the claim.

### Summation, including repeated primes

List all prime factors with multiplicity as \(p_i\),
\(1\le i\le r\). Write \(a_i,\beta_i\) as above,
\(W=\sum a_i,\ C=\sum\beta_i\).
For \(p^e\parallel N\) the local divisor sum is
odd when \(e\) is even. For odd \(e\), lifting the
exponent in \((p^{e+1}-1)/(p-1)\) gives valuation
\(a+v_2(e+1)-1\le ea\). Thus \(v_2(\sigma(N))\le W\).
Also \(r\le(n+28)/28\), and the
[earlier Bernoulli bound](ordinary_screen.md) yields
\[
 2^{W+C}=\prod_i(p_i+1)
 \le N(1-1/B)^{-r}<(17/16)N<2^{n+29}.
\]
If \(W\ge n-22000\) then \(C<22029\).
Since \(3^{12}>2^{19}\), we have
\(r<12C/19\), hence \(r\le13913\).
The local inequality and Cauchy–Schwarz give
\[
 W\le 28r+C+\sqrt{nrC}<319494027<332170807,
\]
contradicting the hypothesized lower bound. This
also proves the gap for the larger additive
quantity \(W\). At a prime \(\sigma(N)=N+1\),
which gives the first line immediately.

The [small checks](dyadic_mass.py) compared the
valuation formula with trial divisors at 2,047
odd inputs and checked all 47 proper-factor instances
on the TF64 grid. That grid had 28 prime and 23
composite representations including overlaps.
Its smallest observed gap relative to \(v_2(N+1)\)
was five at 9,983. The 22,000-bit theorem is specific
to the stated target bounds. Without those conditions,
237 small composites obeyed
\(v_2(\sigma(N))\ge v_2(N+1)\ge3\), beginning at
\(39=3\cdot13\) with \(\sigma(39)=56\).

## An exact weighted prime sum

Let \(I\) be any subset of the mask and
\(M=\prod_{i\in I} N_i\), with position \(i\)
having multiplier \(k_i\). For arbitrary integral
weights \(w_i\) define
\[
 R_I(w)=\frac{\sum_{d\mid M}d
              \sum_{i\in I:\gcd(d,N_i)=1} w_i(N_i+1)}
              {\sigma(M)}.
\]
Coprimality gives \(\sum_{d\mid M,\gcd(d,N_i)=1}d
=\sigma(M/N_i)=\sigma(M)/\sigma(N_i)\).
Consequently
\[
 R_I(w)=\sum_{i\in I}w_i\frac{N_i+1}{\sigma(N_i)}
 \equiv\sum_{i\in I:N_i\ {\rm prime}} w_i
                 \pmod {2^{22000}} .
\]
Each quotient is two-adically integral. Its odd
denominator is invertible after cancellation. The
prime quotient equals one exactly. Each composite
quotient vanishes at the indicated precision. An
equivalent marked term uses \([N_i\mid d]\) and
a minus sign, since \(N_i=-1\bmod 2^{22000}\).

This formula removes the random modulus, the
need to separate small nonzero gaps from zeros,
and any upper limit on the number of primes for
the two-query variant. It gives a computational
target. The numerator is still a weighted divisor
sum at a very large product.

### Extracting an index

Order the \(h=5179132\) survivors by multiplier.
Split into 633 groups of at most 8192. In the
first query assign weight \(2^{14j}\) in group
\(j\), starting at zero. Fourteen bits hold the
count even for a full group. This uses 8,862 bits.
If the result is nonzero its first set bit divided
by 14 and rounded down locates the first group
with a prime. Query only that group, assigning
successive powers of two from \(2^0\) through
\(2^{8191}\). The first set bit now gives the
exact position. A zero first result proves that
the support is empty if the aggregate is exact.
The final Lucas proof and independent replay
are budgeted separately.

One nonadaptive weighted sum intended to recover
an index or certify emptiness for *all* binary
supports would require at least \(h\) output bits.
If two different supports give the same sum,
remove their intersection. The two disjoint
remainders have identical sums and no possible
common correct answer. With 22,000 bits per
query, packing full supports takes 236 blocks.

One global query can usually suffice under the
existing moment model. Include power sums of
one-based indices through degree 20 alongside
the group counts. Lane \(j=0,\ldots,20\) uses
\(23(j+1)\) bits, since \(h<2^{23}\).
This adds 5,313 bits, for 14,175 in total.
For a count at most 20, Newton identities over
the integers recover the monic polynomial with
those indices as roots. A scan of the mask can
find one root, charging up to \(20h\) small
integer multiply-adds. For a larger count use
the second group query. The conditional upper
bound for needing that call is
\(\binom h{20}p_{\max}^{20}/21<1.276\cdot10^{-22}\),
using \(\binom{21}{20}=21\). The time budget
below includes both calls regardless of this model.

[Decoder checks](gap_queries.py) covered 4,096
short supports, 29 target-size boundary and
sparse cases, and all 633 filled count lanes.
[Product checks](dyadic_mass.py) covered all
256 subsets of the eight TF64 inputs. The
18,225 enumerated divisors gave the expected
weighted residues and the 507 actual adaptive
queries always returned the first prime or
the empty answer. These inputs use their own
\(N_i+1\), a six-bit first sum at most and a
three-bit second sum. Both composites have at
least six bits of separation. The call count
includes the empty subset taking no calls.

### What must be computed before cancellation

For \(A=v_2(\sigma(M))\), direct division from
raw residues needs \(A+b\) bits for \(b\) output
bits. Given that precision, divide out \(2^A\)
and invert the remaining odd denominator. In
253 of 256 toy subsets the denominator already
vanished modulo 64. The maximum shift was 61.
At target every position contributes at least
three by the four-square identity, and a prime
contributes at least \(n\). With one or more
primes the first 8,862-bit query therefore needs
at least **347,739,062 raw bits** in this method.
The bit length of \(M\) itself is between \(hn\)
and \(h(n+28)\), about **215.06 TB** in binary.
It has at least \(2^h\) divisors. Even on a
machine with sufficient storage, enumerating
them is prohibitive.

The [ordinary series](ordinary_screen.md) gives
the alternative \((N_i+1)/\sigma(N_i)
=(j_i+1)/[z^{j_i}]\psi(z)^3\psi(z^4)\) at
\(j_i=(N_i-7)/8\). Its reciprocal is taken
*after* extracting each coefficient. Ordinary
power-series division convolves indices and
does not perform this operation. The control
forms a shared truncated series and reads the
requested positions. That incurs its full
prefix cost, exponential in the input length.
The only other implemented evaluation enumerates
divisors. Neither realizes the projected price.

## Why the initial linear gap sketch failed

A prime-researcher agent gave the following
adaptive measurement bound. Take an arbitrary
vector in \(\mathbb F_q^h\) with one uniformly
located zero and other entries independent
uniform nonzero. After \(r\) adaptive affine
measurements, success with a list of at most
\(s\) positions is at most
\[
 \frac{r+s}{h(1-1/q)^{h-1}} .
\]
First permit extra zeros, hiding the planted
index \(J\) in an otherwise uniform vector.
Compare with the fully uniform experiment.
Until the coordinate vector \(e_J\) enters
the span of the measured rows, \(x_J\) is
uniform on each compatible affine fiber. A
first entry at the next row is decided before
that row's answer, with identical probability
to the uniform experiment. At most \(r\) such
coordinate vectors enter the final null span.
The unexposed transcript allows at most \(s\)
further guesses. Average over \(J\), then
condition on no extra zeros. This also handles
internal random coins. For a 64-bit prime,
\(q>h(h-1)\), so universal exact recovery needs
\(r+s\ge h\). This bound concerns arbitrary
inputs. No distribution of actual arithmetic
gaps is implied.

For four entries over \(\mathbb F_{17}\), two
queries and one guess, exhaustive transcript
decoding succeeded on 12,288, 12,048 and 4,157
out of 16,384 examples for individual, adaptive
and dense rows. The upper bound is 89.96%.
A nonlinear alternative forms
\[
 \prod_i(x_i+U-iV)\bmod (U,V)^4 .
\]
With up to three zero positions \(Z\), the
lowest nonzero homogeneous part is
\(\prod_{i\notin Z}x_i\prod_{i\in Z}(U-iV)\).
Set \(V=1\) to locate the roots. All 3,125
length-five vectors over \(\mathbb F_5\) gave
the intended result or the indicated overflow.
The one-, two-, three- and four-hit capacities
have conditional lower estimates 35.7123%,
49.6026%, 53.2026% and 53.9024% after the
[64-bit fingerprint risk](ordinary_screen.md).
These use the same Bonferroni bounds on exact
counts as [the earlier decoder](theta_block.md)
with the TF28 parameters. Forming even the ten
degree-three coefficients by direct multiplication
requires every individual gap.

## A binary test without a divisor-sum denominator

The agents' character method suggested retaining
only the parity of divisor classes up to sign.
For any product \(M\) of a subset of the mask
let \(t=83065286\). The following conditions
are equivalent.

* The subset contains at least one prime.
* For every odd residue class up to sign modulo
  \(2^t\), the number of divisors of \(M\) in
  that class is even.

For a prime position, adjoining or removing
that prime pairs divisors up to sign. For the
converse use the cyclic group of odd units
modulo signs, generated by five with order
\(D=2^{t-2}\). Write \(\lambda(d)\) for the
discrete logarithm in this group. In the ring
\(\mathbb F_2[X]/((1+X)^D)\) the class vector is
\[
 \sum_{d\mid M}X^{\lambda(d)}
 =\prod_{p^e\parallel M}\sum_{j=0}^e X^{j\lambda(p)} .
\]
If all positions are composite, each \(p\)
is a proper factor of some position. The
[continuant bound](conic_divisor.md) applies
after absorbing powers of two into the exponent,
since \(3\parallel N_i+1\) excludes squares
and cubes. With \(S=83065262\), it gives
\(a=\max(v_2(p-1),v_2(p+1))<S\). Thus
\(v_2(\lambda(p))=a-2\), by lifting powers
of five. The order of the local geometric sum
at \(X=1\), before capping at \(D\), is
\[
 (2^{v_2(e+1)}-1)2^{a-2}\le e\,2^{a-2}.
\]
This follows by dividing the two binomials
with exponents \((e+1)\lambda(p)\) and
\(\lambda(p)\). Since \(a-1<\log_2 p\) and
\(2^{a-2}/(a-1)\) is nondecreasing for
\(a\ge2\), the total order is less than
\[
 \frac{2^{S-3}}{S-2}h(n+28)
 <2^{S+22}=D.
\]
For the empty subset the order is zero directly.
Thus the vector is nonzero on every all-composite
subset. This proof charges possible collective
cancellation among all prime factors at once.

The [binary check](mass_parity.py) matched 9,216
orders, including 321 collective zeros at small
modulus despite the absence of an individual
factor equal to either sign of one. For example
\(M=15,t=3\) reaches order two. The TF64
composites jointly have order six. At \(t=7\)
all 256 subsets matched the presence rule, with
252 positive. At \(t=4\) two subsets failed.

### A formal series for the same test

In the ring \(Z^{2^t}=1\) over the binary field,
set
\[
 J(Z,q)=\prod_{j\ge1}(1-q^j)(1-Zq^j)(1-Z^{-1}q^j).
\]
Taking its logarithmic derivative gives
\[
 [q^M]\frac{Z\partial_Z J}{J}
 =\sum_{d\mid M}(Z^d+Z^{-d}).
\]
At odd \(M\) distinct sign classes are disjoint
pairs of monomials. Vanishing is exactly the
criterion above. The product has constant term
one in \(q\) and the derivative respects the
ring relation. The first 64 coefficients at
\(t=5\) matched all divisor sums. The input
precision \(t\) is the bit length of a residue,
while the literal class vector needs
\(2^{83065284}\) bits. The formal identity
leaves a zero test on that vector at an index
with roughly \(1.72\cdot10^{15}\) bits. Root
and subset bisection require at most 24 such
tests. A compact order or vanishing test would
have to avoid both expansions.

## Reproduction and cost

~~~sh
nice -n 15 python3 -B dyadic_mass.py
nice -n 15 python3 -B gap_queries.py
nice -n 15 python3 -B mass_parity.py
~~~

On the eight TF64 controls, uniform, TF997 and
individual divisor screening sent 8, 6 and 6
positions through proof and found all six
primes. Their setup-through-replay costs were
0.080, 0.119 and 0.085 ms. The two aggregate
decoders each selected only the first prime,
as requested by the search objective. Each
passed proof and replay, in 1.871 ms using the
product divisors and 5.129 ms using the shared
theta prefix. This is one of six hits retained,
with five other primes deliberately untested.
These are reused small controls and noisy timings.

Conditional on fast evaluation the exact decoder
would preserve the entire mask's 54.04514%
moment lower estimate. The earlier independent
rate mixtures at relative half-widths 0.25, 0.5
and 1 give 53.17%, 50.53% and 39.44%. Reserve
76 days, 1 ms per candidate and two Lucas paths
of 332,192,983 products. At historical, doubled
and tripled rates the selection budget is
20,541,330, 16,096,639 and 11,651,949 seconds.
Two equally priced sums would have 118.87,
93.15 or 67.43 days each. If work scaled
linearly with the positions in each query,
including the second group, the limits would
be 3.9599, 3.1031 and 2.2462 seconds per input.

The proven identities have no measured search
speedup. Keep 325,150 T4-years for 50% through
proof and independent replay before overhead.
A next test is to compute the binary order
without the full group algebra, using low
coefficients of the Jacobi quotient and checking
the exact cost of truncating it in both variables.



