# Angular coefficients beyond parity

## Protocol · 2026-12-18

Test whether a lift of the [angular product](quadratic_angular_hecke.md)
computes enough of the integer count to reach the
[one-representation schedule](quadratic_scaled_class.md)
without generating individual witnesses. Count positive
representations separately for each label, and compare
with direct square pairs and FLINT on exactly the same
526 small arithmetic cases. No new prediction data.

For \(s=2^h,\ U=X+X^{-1},\ D_j=X^j+X^{-j}\),
test the proposed mod-four functional
\[
 [U^s]+2\sum_{l=1}^{h-1}[U^{s+2^l}]
\]
on \(D_j\). Seek the minimum degree of any linear
readout at precision \(2^a\) by computing its dual
coefficients on \(U^n\). Start with the walk endpoint
\(s\bmod 2s\) and a division by two over the integers.
Try to prove vanishing beyond a small multiple of \(s\)
using \((1+Y)^s\) in the group ring \(Y^s=1\).
Check the coefficients at \(a=1,2,3,4\) through
\(s=128\), all exponents \(0\) through \(16s\) and
a complete independent angular period. Count the
cost of coefficient and q precision, pairing and
recovery at each depth. Compare mod four with a
fuller binary precision covering the relevant small
square parts.

For a represented odd count with \(N=w^2p\), isolate
the case \(1<w\le2^{100}\). Use the prime-researcher
restriction on multiplicities from the actual wheel.
Test which residues reject all represented nonsingletons
in this range. Bound the extra false hits beyond
singletons if only two bits are kept. Charge the
middle and upper ranges separately. Include the costs
of the output schedule and proof replay before
crediting a target gain. Use tiny integers, one
low-priority CPU thread and no new full wheel.

### Refined test after the walk pilot

Endpoint folding and independent prime-researcher
work predict the exact valuation at \(r=s+2k\) to be
\(\lfloor k/(s/4)\rfloor+\operatorname{popcount}(k\bmod(s/4))\)
for \(s\ge4\). Test through \(r=5s\), and compare
the induced functional to direct Dickson polynomials
for an entire \(64s\) period, including zero.
Use a packed coefficient calculation at precision
16, with guard bits on every convolution. On all
21 original odd-divisor queries test the mixed
characteristic inverse-pair formula first, including
every nonunit membership. Compare the lifted two-
and four-bit counts with the unscaled square pairs.
Keep the original coprimality and wheel conditions
for projections. For extra structural controls take
\(p=97\) with products of up to three primes from
\(17,41,73\) in the square part, including repeats.
Check the possible residue counts by direct
enumeration on the seven examples proposed by the
prime-researcher agent.

## A dual coefficient with exact binary cost

Write \(L_s\) for the sum of the positive Laurent
coefficients at exponents congruent to \(s\bmod2s\).
Thus \(L_s(D_j)=[v_2(j)=h]\) for \(j\ne0\), and
constants give zero. The invariant Laurent polynomials
over the integers are exactly the polynomials in \(U\).
On monomials the unique linear readout is
\[
 c_{s,r}=L_s(U^r)
 =\sum_{\substack{j>0,\ j\le r,\ j=s\bmod 2s\\r-j\ {\rm even}}}
       \binom r{(r-j)/2}.
\]
This equals half the coefficient of \(X^s\) in
\(U^r\) reduced modulo \(X^{2s}-1\) **before**
reducing the answer modulo a power of two. Symmetry
gives equal contributions from the two signs, and
zero never belongs to the class.

For \(s\ge2\), folding the two endpoints gives
\[
 L_s(U^rD_{s/2})=L_{s/2}(U^r).
\]
Indeed the two residues \(s/2,3s/2\bmod2s\)
form exactly the class \(s/2\bmod s\).
Set \(P_i(z)=z^{2^i}D_{2^i}(1/z)\). The values
\(c_{s,r}\) below \(r=s\) vanish. Summing the
folding recurrence, starting at the odd walk
\(C_1(z)=z/(1-4z^2)\), gives
\[
 C_s(z)=\sum_r c_{s,r}z^r
   =\frac{z^s}{(1-4z^2)\prod_{i=0}^{h-1}P_i(z)} .
\]
The prime-researcher agent independently obtained
the same generating function from the two-sided walk
and derived the following valuation.

For \(h\ge2,\ D=s/4,\ r=s+2k,\ k\ge0\),
\[
 \boxed{v_2(c_{s,r})=\lfloor k/D\rfloor+
             \operatorname{popcount}(k\bmod D).}
\]
For \(h=0,1\) the corresponding \(c_{s,s+2k}=4^k\).
All other degrees have zero weight.

**Proof.** For \(m=2^i,\ 1\le t\le m/2\), the
coefficient of \(z^{2t}\) in \(P_i\) is
\[
 (-1)^t\frac{m}{m-t}\binom{m-t}{t}.
\]
This follows by the Dickson recurrence. Its valuation
is \(i-v_2(t)+\operatorname{popcount}(t)-1\), using
the binary digit sums of \(m-t,m-2t,t\). It is at
least the number of ones of \(t\), with equality
only for \(t=m/2\). Expand each reciprocal as a
geometric series in its positive-degree terms.
The endpoint terms give the denominations
\(1,2,4,\ldots,D\) in the index \(k\), each with
valuation one. Every other term costs strictly more
than its binary decomposition, including the terms
from \(1/(1-4z^2)\). Replacing any two equal smaller
denominations by their double reduces the cost.
Thus the unique minimum uses \(\lfloor k/D\rfloor\)
largest terms and the ordinary binary remainder.
This choice occurs with multiplicity one, since
each endpoint comes from its own reciprocal. It
cannot cancel with any other term.

Consequently a readout modulo \(2^a\) for \(h\ge2\)
ends exactly at degree \((a+1)s/2\) and has
\[
       \sum_{j=0}^{a-1}(a-j)\binom{h-2}{j}
\]
nonzero weights. A coefficient of valuation \(v<a\)
needs just \(a-v\) bits of the corresponding input.
The endpoint is necessary for arbitrary invariant
polynomials supplied in this basis, since the
monomial at the endpoint has nonzero output.
A specialized product or an implicit evaluation can
have additional structure.

### Two-bit formula

At \(r=s\) the weight is one. Valuation one occurs
only at \(r=s+2^l,\ 1\le l<h\). The formula at
all \(h\ge0\) is therefore
\[
 L_s(P)\equiv [U^s]P+
       2\sum_{l=1}^{h-1}[U^{s+2^l}]P\pmod4.
\]
The main coefficient needs two bits and each of
the corrections only one. At the minimum target
depth \(h=55365473\), the number of input coefficients
for one through four bits is respectively
\(1,\ 55365473,\ 1532667772574130,\)
and \(28285624371695937109042\).
This makes the extra cost of explicit higher precision
substantial even if each coefficient were already
available. The largest requested degree for two bits
is \(3s/2\), still exponential.

## The product over the integers

In the [angular construction](quadratic_angular_hecke.md)
use \(X^2=UX-1\), \(X^{-1}=U-X\). For \(F_g=A+XB\)
write \(A',B'\) for \(q\mapsto q^2\). The paired
contribution from two inverse directions is
\[
    2(AA'+BB')+U(AB'+BA').
\]
A self-inverse direction has \(B=0\) by conjugation
and contributes \(AA'\) once. Thus the same
product yields counts at any chosen binary precision
before subtracting the proper odd multiples of each
label. At accepted indices the unique odd line and
the two conjugate orientations give exactly the
integer multiplicities required by \(L_s\).

For four bits set the degree bound \(J=5s/2\)
for \(s\ge4\), or \(J=s+2\) at the smaller powers.
At this truncation \(X^{8s}=1\bmod2\), because
\((X+1)^{8s}=U^{4s}X^{4s}\) in characteristic two.
Successive squaring gives \(X^{64s}=1\bmod16\).
Even slopes modulo \(128s\) therefore suffice.
The [replay](quadratic_angular_precision.py) uses
22-bit lanes for the tiny integer polynomial products.
Even the combined inverse-pair coefficient is bounded
by \(6(J+1)15^2<2^{22}\) through \(s=128\).
A convolution with the reversed weights then extracts
the desired residue in one lane. This packing bound
is specific to the small replay.

## Which odd counts can still be composite?

For the original target input an odd count requires
\(N=w^2p\), \(p\) prime. In the small range
\(1<w\le2^{100}\) each factor of \(w\) exceeds
\(B=2^{25}\), hence \(\Omega(w)\le3\), and
\(p>2^{200000}\) implies \(p\nmid w\). By the
[integer count](quadratic_scaled_class.md),
\[
 H=\prod_{q\mid w,\ q=1\bmod8}(2v_q(w)+1)
    \in\{1,3,5,7,9,15,27\}.
\]
Modulo four this is \((-1)^{\Omega_1(w)}\) for the
number of split factors counted with multiplicity.
A nonsingleton passing the test has exactly two
split factors in \(w\), with count 5 or 9. Modulo
eight only 9 survives. Modulo sixteen no nonsingleton
survives this range. Among positive even moduli
the least working one on these counts is ten.
The binary readout uses nilpotence at two, so the
mod-ten cost would need a separate argument.

For a sharper bound put \(z=2/(B^2-1)+1/(4(B-1))\)
as in the [singleton calculation](quadratic_scaled_class.md).
For two distinct split primes the small-range mass
is at most \(z^2/2\), and for a repeated prime it is
at most \(z/B^2\). A further inert prime costs at
most a factor \(1+z\). The independent prime-researcher
bound for the additional mass is thus
\[
            (1+z)(z^2/2+z/B^2).
\]
With the same acceptance, sieve, omitted primes and
CRT charges, the extra small-range expected count
is below \(3.20930\cdot10^{-13}\) per target block.
Including the singleton term and the full middle and
upper ranges gives less than 0.00008615 expected
composite labels passing modulo four. This bound
allows a label to be chosen after seeing all counts.

## Measurements and decision

Run [quadratic_angular_precision.py](quadratic_angular_precision.py)
with the [one-core command](quadratic_prefix.md).
The 1,283 integer walk coefficients and 16,320
angular period checks passed. On 21 query levels
the lifted product used 4,382 row scans and 3,445
memberships after pairing, including 601 nonunits.
There were 7,853 packed products, 4,892 weighted
readouts and 319 label subtractions. All 526 residues
agreed modulo sixteen with independent square pairs.
All 186 FLINT primes survived at each precision.
The one-bit test admitted 23 composites and the
other tests admitted 20 each. None of the three
odd nonsingletons in this small set survived modulo
four. Separate direct examples of \(97w^2\) produced
all seven counts above, including both surviving
nonsingletons. These examples test the arithmetic
outside the large-wheel sample.

On one low-priority M4 thread construction took
0.075965 CPU seconds, recovery 0.000150 and direct
checks 0.004228. The full run with walk and
adversarial controls took 0.54 CPU seconds, 0.59
wall seconds and 50,036,736 bytes peak. The pilot
and independent derivations were extra. No GPU,
Colab, fresh prediction labels or target-size powers.

With **all** label counts available within the
[233.276105-day allowance](quadratic_single.md),
the [two prime moments](quadratic_support.md) give
a conditional discovery and proof bound of
\(47/80-0.00008615-2^{-100}\), about **58.7414%**.
This scenario uses all labels directly and has no
representation stream overflow event. It allows
1.51177 seconds per label including all shared work,
discards and recovery. A separate two-bit calculation
per label would access at least 738 trillion angular
coefficients altogether at the minimum depth. There
is no affordable coefficient generator yet. Using
the earlier streamed records instead incurs overflow
and gives the previous **50.4085%** scenario. The
direct estimate remains **400,722 T4 GPU-years** at
50% with the same proof and independent replay.
