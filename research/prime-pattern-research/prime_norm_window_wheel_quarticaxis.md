# A common third bit for two unequal norm valuations

## Protocol · December 20, 2026

On the [Hecke coordinates](prime_norm_window_wheel_quarticnormal.md)
try a common bit \(C_{25}=[q^N]\Delta^{25}\), coupled with
at least one positive pure coefficient on each axis.
Test the joint hit of \(C_{25},C_{33},C_{257}\) or
\(C_{25},C_{65},C_{129}\). Require zero squarefree
composite marks for \(N=1\bmod32\) and disjointness
from both the original \(C_9,C_{17}\) and the three-bit
cubic class at primes. Check all nonsquares through
65,536 in that progression by direct odd-square lists
and trial division in memory. Retain a repeated-factor
counterexample if one appears. Compare the union against
the original and cubic tags. No physical inputs or
device experiment. Verify the density claim separately.

## A common obstruction to squarefree products

Write \(X=T_3^2,Y=T_5^2,\ c_{ij}=[X^iY^j]T_N\).
The preceding dual calculation gives \(C_{25}=c_{11}+c_{01}\).
For squarefree \(N>1\), nonzero terms on both axes
force every prime divisor to be one modulo eight.
If there are three or more, the entire quadratic
and linear parts vanish. With two prime factors the
linear part vanishes and \(c_{11}\) is the determinant
of their two linear coefficient vectors over the binary
field. Each vector has coordinate sum zero at a prime
one modulo 16, and one at a prime nine modulo 16,
by the two norm tags. Since the product is one modulo
16 the sums agree. At sum zero the vectors are
dependent. At sum one the possibilities are \(X,Y\);
if distinct their product begins with \(XY\), so
neither pure quadratic coefficient can be one.

Thus it suffices that \(C_{25}=1\), **some pure
quadratic coefficient is one**, and some pure coefficient
on the other axis is one. This proves the two three-bit
tests above. It also explains why demanding merely
some positive term on each axis would require a
separate argument when both first pure orders exceed two.

At a prime, \(C_{33},C_{129}\) are the tags for
exact second-coordinate valuations two and three in
\(x^2+2b^2\). Likewise \(C_{65},C_{257}\) are the
tags for valuations three and four in \(x^2+y^2\).
They follow immediately from the odd-square series
and uniqueness in each Euclidean ring. Each new pair
forces zero linear terms and opposite pure quadratic
bits, so the cyclotomic specialization at one modulo
32 forces \(c_{11}=1\). The two new orientations
are disjoint from each other, from the earlier linear
hit and from the cubic hit requiring both quadratic
bits. This inference needs a squarefree input or
an additional verdict on the marks.

## Direct checks

Run the [integer replay](prime_norm_window_wheel_quarticaxis.mjs)
with the following command.

~~~sh
rtk proxy node prime_norm_window_wheel_quarticaxis.mjs
~~~

The in-memory V8 replay enumerated positive odd coordinates
and independently classified by trial division. Among
411 primes through 65,536 in this progression the four
disjoint classes had 208, 30, 24 and 25 hits. Coverage
increased from 238/411 to 287/411. No hit occurred on
1,251 squarefree composites. On 354 repeated-factor
nonsquares the counts were 21, 15, 3 and 21 with 51
distinct hits in union. The first two new composite
examples are 21,825 and 3,425. The test of all eight
columns ran in a single subsecond V8 call without CPU
or memory metering. No physical labels or device runs.

An independent prime-researcher calculation gave a
second proof of the mixed bit on products. At primes
one modulo eight the Hecke operator preserves the
span of powers 1, 9, 17 and 25. Commuting with
\(T_3^2,T_5^2\) on the duals in the previous study
gives
\(T_p\Delta^{25}=C_{25}(p)\Delta+C_{17}(p)\Delta^9+
C_9(p)\Delta^{17}\).
Taking the coefficient at the other prime gives
exactly the determinant above. The unresolved cost
is access to these coefficients at the actual height.
Retain the [paired projection](prime_norm_window_wheel_quarticturn.md)
of 269,031.04 years at .500091001.

## Sharing the two binary counts · December 20, 2026

The prime-researcher agent proposes requiring
\(C_{25}=1\) and two odd binary counts, with both
second-coordinate valuations in prescribed lists.
Check the ranges \(2,3\) for \(x^2+2b^2\) and \(3,4\)
for \(x^2+y^2\), then include the first layer of each.
Require equivalence at primes one modulo 32 to the
two new classes and then their union with the old
class. Require no squarefree composite hit in any
residue one modulo eight. Check all nonsquares to
262,144 by direct enumeration, including repeated
factors. Test the joint \(257\cdot31^2\) example.
Use the existing eight coefficients as controls.

**Proof.** Any finite list of exact valuations works
for each form. Suppose \(N>1\) is squarefree and
one modulo eight. Both representations imply every
prime is one modulo eight, by splitting in both
quadratic rings. Three or more factors give
\(C_{25}=0\) by degree. For two factors, the mixed
determinant can be one only if their local first
bits differ on at least one axis. On that axis
the second coordinate of each product is
\(a_1b_2\pm a_2b_1\), with both real parts odd.
After dividing by the minimum allowed power of two
(2 in the second-coordinate variable for the form
of discriminant −8, 4 in the Gaussian form), one
summand is odd and one even. Both positive product
representations have exactly the first valuation.
The count in any selected list is zero or two.
This also works with unbounded lists.

At primes one modulo 32, the two high counts reduce
to \(C_{33}+C_{129}\) and \(C_{65}+C_{257}\).
Equal quadratic bits give \(C_{25}=0\) when both
first bits are zero by cyclotomic specialization.
Thus only the two old asymmetric pairs contribute.
Including the first layers adds \(C_9\) and \(C_{17}\)
to the respective sums. At first-layer primes both
pure quadratic bits vanish and \(C_{25}=1\).
Each sum is a single filtered binary count, while
\(C_{25}\) remains a ternary count.

The second replay scanned all nonsquares one modulo
eight through 262,144 with no squarefree composite
passing. Among inputs one modulo 32 there were 1,428
primes, 5,205 squarefree composites and 1,495 other
nonsquares. The high counts recovered 185 primes,
the wider counts 903, and adding the separate cubic
test recovered 997. The three versions passed 62,
150 and 187 repeated-factor composites respectively.
Both 257 and 246,977 passed the two merged versions.
The separate union had the same 997 true hits with
188 repeated-factor hits. The V8 run reported .1 wall
seconds, with CPU and peak memory unmetered. This
reduces the number of representation counts needed,
with no demonstrated runtime reduction.
