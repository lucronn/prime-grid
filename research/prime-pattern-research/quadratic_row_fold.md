# Folding the angular correction into one row

## Protocol · 2026-12-18

Use the [two-bit dual](quadratic_angular_precision.md)
at the original one-layer spacing. Test whether the
characteristic-two correction can be incorporated
into one operand before the \(q,q^2\) product. Keep
all odd line memberships, full truncation costs and
the original divisibility inversion. Reuse the same
526 small decisions. Do not open new holdouts or
build a full target wheel.

1. At \(s=2^h,\ h\ge2\) multiply one invariant
   operand by \(K=U^{s/2}+2\sum_{j=1}^{h-1}U^{s/2-2^j}\)
   modulo four. Test its Laurent expansion as a
   step-two interval with two endpoints and a missing
   center. Check the Artin–Schreier telescoping
   argument and whether the correction can instead
   be absorbed in a changed scalar coordinate or
   identical conjugate factors. Test \(h=2,\ldots,7\)
   and all \(8s\) cyclic exponents. Retain the
   earlier integral dual as a reference.
2. Fix conjugation on individual rows by requiring
   horizontal slope two modulo eight. Use either the
   Gaussian generator exponent or the direct affine
   slope. Check the half-period difference test at
   length \(N=s/2\). Test the dual in \(V=Y-1\)
   before and after reducing individual row exponents.
   Compare the binomial inverse on one side with
   the folded upper half modulo four and the full
   higher precision shift at 16. Try a single
   coefficient at degree \(N-1\) over the integers.
   Check all ordered pairs through \(N=64\) including
   wraparound and negative differences, and verify
   the number of nonzero weights at one through four
   bits. Compare the actual row products with explicit
   slope matching and direct square pairs at all 21
   levels. Charge lookup, pairing, inversion and
   operand construction. Record extent, operation
   counts and time, with one low-priority CPU thread.
3. Bound how many separate row features are needed
   on arbitrary tag inputs and on realized Gaussian
   norms. Test an induced matching in the two-variable
   matrix **after summing the directions**. Start
   from genuine slope-one incidences on accepted
   inputs. Control collisions, repeated norm vertices,
   large contents and off-diagonal edges with and
   without the accepted mask. Require every diagonal
   to come from a genuine accepted sum at a common
   spacing. Compare with the previous
   [triangular minor](quadratic_class_product.md).
   Check the degree and content claims on integer
   rows through norm 1,023, at spacings including
   \(16,32,48,64,80,96,112,144\). Test all small
   field and integer counts before extrapolating.
   Distinguish a rank before the final coefficient
   from the cost at one specified sum.
4. Separately test if an improved sieve certificate
   makes the second bit optional at the previous
   false-hit budget. For fixed \(A\), apply the
   [progression sieve](quadratic_fiber.md) to each
   \(\beta\)-class with a prescribed small square
   divisor. Compare inclusion–exclusion on the first
   15 odd primes with a sum over all allowed odd
   integers. Test a uniform large-square bound at
   fixed \(A\) using an inverse-square congruence and
   extra inert-prime tests. Use exact finite controls
   on small moduli before relying on a Fourier
   estimate. For price calculations keep the original
   proof, replay, fixed overhead and start law.

### Refined finite tests after the first fold

For the unrestricted two-norm matrix, the prime-researcher
agent proposes using short bases of index-\(\ell\)
lattices as unit entries. Test the count of bad
short vectors, both content and divisor tails, and
a triangular minor extracted greedily. For the
accepted diagonal use the first-slope mean and the
previous third moment with no angular restriction.
Count the worst-case number of Gaussian vectors at
one norm with an elementary divisor estimate. Group
by the larger content, check both orientations and
use the long power of two in \(A+1\) to cap repetitions
of an endpoint in the accepted list. Seek rank above
\(2^{35000000}\) with all diagonal sums accepted at
one spacing. Distinguish the unmasked estimate for
every spacing. Use small incidence controls with
\(a,b\le1023\) and a toy accepted mask \(a+2b<1024\),
\(a+2b=-1\bmod128\), coprime to spacing and all
positive slopes. Test nonunit local content and
common-line multiplicities, direct determinant
orientation, congruence roots and every cross entry
of the selected minors.

For the one-bit false rate check the stronger
prime-researcher proposal uniformly in the fixed
first coordinate. Split at \(W_0=\lceil V/2^{300}\rceil\)
for the length \(V\) of the full second-coordinate
interval. Apply a complete inverse-square graph
sum modulo \((2^{55365475}L)^2\) to the central
large-square range. Use 1,024 unused inert primes
to suppress the zero frequency. Verify complete
sum cancellation on moduli \(H^2\) for
\(H=4,8,12,20,28\) by linearizing on each residue
modulo \(H\). Compare interval counts with direct
residue enumeration for unit steps including negative
ones. For the short-square part check the
progression normalization including an arbitrary
step and the original gcd conditioning. Seek a
one-bit false loss under \(10^{-7}\) per whole
block. Charge denominators only once.

### Sieve margins before the progression replay

Reprice arbitrary-step observations leaving \(2^u\)
possible second coordinates for
\(u=86500000,85000000,76000000,8000000,800000,82000,10000\).
Use Selberg cutoff bits \(u/2-1000\), with separate
order 63 and 64 bounds on the coprimality condition
at factors of \(A\). Use the split-only quotient sums
to \(2^{28}\) for missing Euler factors. Test the
10, 100, 1,000, 10,000 and 111,000 enrichment
milestones against the direct model, preserving
the absolute caps as the unconditional results.
Also try the same quotient sums on the convex
function \(2/(t^2-1)\) above the wheel, with the
15-prime tail only beyond \(2^{28}\). Test progressions
with the small square part prescribed separately.
Check exact toy gcd cancellation and the CRT root
counts for the split and omitted primes.

## Integral readout from one shifted row

There are two different ways to move the correction
to a row. The first retains simultaneous conjugation
and the variable \(U=X+X^{-1}\). The second chooses
one conjugate at the start. The latter gives an
integer identity through every precision.

### One interval in the original angular variable

At \(s=2^h,\ h\ge2,\ M=s/2\), the two-bit readout is
\([U^{s+M}]K_s(U)P(U)\bmod4\), where
\[
 K_s=U^M+2\sum_{l=1}^{h-1}U^{M-2^l}
 \equiv D_M+2\sum_{j=1}^{M/2-1}D_{2j}\pmod4,\qquad
 D_j=X^j+X^{-j}.
\]
The prime-researcher derivation puts \(w=(1+X)^{-1}\)
in characteristic two. Then \(U^{-1}=w+w^2\) and the
negative-power sum telescopes to \(w^2+w^s\).
After multiplication by \(U^M\) this is
\(X^{-M}((1+X)^{s-2}+1)\), the step-two interval
from \(-M+2\) through \(M-2\), including zero.
The constant cancels the difference between \(D_M\)
and \(U^M\) because \(D_M=U^M+2\bmod4\) by doubling.
Thus multiply just the first row by \(K_s\).
Each Laurent monomial contributes two endpoints
and one step-two interval with its center removed.
A difference array needs a constant number of updates
per input monomial before integration, shared by all
products using that row. Integration and the final
coefficient still have a price. Equal conjugate
multipliers cannot implement this filter, since at
\(X=1\) their product is a square but \(K_s(2)=2\bmod4\).

There is a separate restriction on replacing \(U\)
by a scalar formal coordinate \(F(U)=Uf(U)\) with
\(f(0)\) odd. At least \(h\) weights on powers of
\(F\) remain nonzero modulo four. Let \(t\ge1\) be
the first index with \([U^{2^t}]F\) odd, or infinity.
For \(1\le j<h\) the [dual](quadratic_angular_precision.md)
and Frobenius give
\[
 L_s(F^{s+2^j})/2
     =\sum_{l=j}^{h-1}[U^{2^{l-j}}]F\pmod2.
\]
If \(t\ge h\), all these terms survive, as does the
odd weight at \(s\). Otherwise the \(t\) high terms
with \(j\ge h-t\) survive. Moreover at each
\(r=s-(2^t-1)2^j,\ 0\le j\le h-t\), the weight
is odd. Indeed \([U^s]F^r\bmod2\) equals the
coefficient at \(2^t-1\) in \(f^{2^{h-j}-(2^t-1)}\),
which is that in \(f\), since the exponent is one
modulo \(2^t\). This also works for an even constant
shift of \(F\) because the high exponents are even
and the lower tests only use parity.

### Orient before multiplying

Put \(\ell=Zj/2=2^{h+1}m,\ N=s/2,\ r=N/2\).
Here \(j\) is the queried odd divisor, \(m\) is odd,
and \(h\ge2\). As in the [projective construction](quadratic_line_theta.md)
use signed-quotient horizontal rows \(x=(a,b)\) with
\(a>0\) odd and \(b/a=2\bmod8\). A contributing
first row has norm five modulo eight. Conjugation
exchanges slopes two and six modulo eight, and the
second row shares the first slope modulo eight.
Choosing two therefore retains exactly one orientation.
Assign the integer tag
\[
     t(x)=((ba^{-1}\bmod 8N)-2)/8 \quad (0\le t<N).
\]
The requested dyadic determinant valuation holds
exactly when \(t(x)-t(y)=r\bmod N\). The equivalent
Gaussian exponent tag is \((j(x)-1)/4\bmod N\)
in the [generator notation](quadratic_angular_hecke.md),
because \(1+2i\) has order four on even slopes modulo
eight and relative valuation increases by one. The
affine tag requires only inversion of an odd integer
at binary precision.

Keep each row on every nonisotropic odd line containing
it. Define \(P_g(q,Y)\) using the monomial at
\(i=(t+r-1)\bmod N\) for each first row, and
\(Q_g(q,Y)\) with \(l=(-t)\bmod N\) for each second
row. Both use degree in \(q\) equal to squared length.
The exact integer count is
\[
               [q^A Y^{N-1}]\sum_g P_g(q,Y)Q_g(q^2,Y).
\]
Indeed \(i+l=N-1\bmod N\) is the prescribed difference,
and the maximum sum is \(2N-2\). No wrap can give
a second answer. At accepted inputs the odd line is
unique on every contributing pair. All odd-divisor
answers use the usual descending subtraction.

### Why the upper-half shift is enough

Change basis by \(Y=1+V\). In the cyclic algebra
\(Y^N=1\) the desired coefficient is the top
\(V^{N-1}\) coefficient after reduction. For unreduced
degrees \(N-1+k\), division by \((1+V)^N-1\)
gives weights \(c_k\) with generating function
\[
 \sum_{k\ge0}c_k z^k=\frac1{(1+z)^N-z^N}.
\]
The two individually folded rows only require \(k<N\),
where \(c_k=(-1)^k\binom{N+k-1}k\).
For \(0<k<N\) the valuation is
\(\log_2N-v_2(k)\), by separating \(N/k\) and the
odd product \(\prod_{i=1}^{k-1}(N+i)/i\).
Hence modulo \(2^a\) exactly \(\min(N,2^{a-1})\)
weights suffice for these products. Under the original
invariant readout four bits took more than
\(2.82\cdot10^{22}\) weights at target depth.
Here they take eight.

Transfer those weights to the first row by replacing
\(P(V)\) with
\[
 \widetilde P(V)=\sum_{k=0}^{N-1} c_k
             \big\lfloor P(V)/V^k\big\rfloor ,
\]
where the floor discards negative powers. Terms
discarded in this shift cannot reach the desired
top degree when the other row has degree below \(N\).
Modulo four this is just
\(P+2\lfloor P/V^{N/2}\rfloor\).
For a single original monomial \(Y^i\), the integer
coefficient of \(V^j\) on the first side becomes
\[
 [z^{i-j}]\big(1+z\big)^{i-N}
 =(-1)^{i-j}\binom{N-j-1}{i-j}
 \qquad(0\le j\le i).
\]
It vanishes for \(j>i\). Thus one can form the
corrected row directly, pair it with the ordinary
Pascal row for \((1+V)^l\), and take one coefficient
at \(N-1\) over the integers.

For completeness, for unreduced inputs the last
nonzero offset modulo \(2^a\) is \((a-1)N/2\).
The denominator's interior coefficient at \(k\)
has valuation \(\log_2 N-v_2(k)\ge2k/N\), with
equality only at \(k=N/2\). Expansion of its
reciprocal proves the bound and the unique nonzero
endpoint term. For \(N\ge2^{a-1}\) one can generate
all weights from level \(2^{a-1}\) by dilating the
variable by \(N/2^{a-1}\), since the two denominator
polynomials agree modulo \(2^a\) after this dilation
by Frobenius followed by \(a-1\) squarings.

### What remains expensive

On arbitrary angular inputs the matching matrix is
an \(N\)-by-\(N\) permutation. Over the binary field
a single coefficient of degree \(J\) after separate
linear preprocessing has rank at most \(J+1\) by
convolution. Thus \(N-1\) is best possible in that
model. At the minimum target depth it is
\(2^{55365472}-1\). The raw tags permit sparse
matching without any such dense basis change.
The [two-norm bounds](quadratic_fold_rank.md) address
how much persists after identifying actual norms
and summing all odd directions.

### Reproduction

Use [quadratic_row_fold.py](quadratic_row_fold.py)
with the [one-core command](quadratic_prefix.md).
The replay checked 2,016 invariant input powers
and 5,460 ordered pairs, including wraparound,
both tag systems and the binomial formula. Sharing
across odd levels at fixed dyadic width required
254 row scans, 9,496 line comparisons and 1,198
memberships including 222 nonunits. The 188 groups
used 8,360 binomial table entries, 17,096 operand
coordinates and 57,938 integer pair products.
Direct tag matching used 2,386 lookups. Both matched
405 positive records across 526 labels after 319
subtractions. Construction took 0.002268 CPU seconds,
folded multiplication including the binomial tables
0.007560, direct tags 0.001833, inversion 0.000136
and the independent square pairs 0.003988.
The full replay used 0.27 CPU seconds, 0.30 wall
seconds and 49,250,304 bytes peak on the M4.

The [fixed-coordinate sieve](quadratic_fold_sieve.md)
also lowers the one-bit false allowance. Both estimates
retain the [proof and replay prices](quadratic_single.md).
No affordable target coefficient evaluation has
been established.

