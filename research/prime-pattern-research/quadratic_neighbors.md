# Splitting the first coordinate at consecutive odd norms

## Protocol · 2026-12-18

In the [one-layer family](quadratic_single.md) try
\(r=hc-1,\ s=hc+1,\ A=rs,\ h=2^{55365475}\), with
the **same** geometric windows, wheel and second
coordinate \(Z=hL\beta\). Here \(s\) denotes the
second factor. Write \(j\) for the odd label.
The proposed shortcut is to apply the determinant
test to two smaller quaternion norms and exploit
the opposite low digits before forming any products.

1. Prove supply from two forbidden residues at each
   odd wheel prime, including three. Check local
   single and two-label probabilities against all
   residue pairs at odd primes through 61 where
   the labels have disjoint signed residues. Keep
   the joint rejection law distinct from a fixed
   first coordinate. Recheck proof costs and which
   moment bounds can be retained. Use the existing
   finite wheel certificates.
2. Use the [quaternion order](quadratic_hecke_rotations.md)
   and count every product, including contents.
   Reconstruct the inverse both from uniqueness and
   from the norm-\(r\) solutions of the left ideal
   congruence. Check all ordered coprime odd norms
   at most 19 and consecutive factors \(t-1,t+1\)
   for \(t=8,16,\ldots,64\). Use noncoprime factors
   as a negative control. Verify the exact bilinear
   formula, sign quotient and both content tests.
   At \(t\le32\) compare the signed counts with
   unrestricted four squares and the positive pairs
   at every eligible multiple of eight. Keep both
   empty and imprimitive cases and count discarded
   products. The direct square pairs are the oracle.
3. Test whether quotienting the two primitive
   triples leaves a small separated determinant
   matrix at a **fixed** sum. Work with the necessary
   condition \(2^k\mid\Im(a'c')\) on the product
   before requiring the remaining digits or the
   odd level. Check compatible unit fibers modulo
   \(2^k\), torus actions, exact integer shell counts
   and their mean-square errors. Use the definite
   quaternion Hecke bound proposed by prime-researcher.
   Try to prove coverage of almost all of two affine
   charts at \(k=38000000\), including after removing
   a common quadratic-ring divisor. Compare the
   resulting binary rank with a one-year budget.
   Test all chart coordinates at \(3\le k\le9\),
   and compute binary ranks by direct elimination
   for moduli through 64 and multipliers \(1,2,16\).
   Compare with a polynomial evaluation matrix and
   the valuations of its successive differences.
   Distinguish this intermediate filter from the
   fully constrained output.
4. Use tiny exact controls, one low-priority thread
   and existing hardware projections. Charge shell
   acquisition, every discarded state, label recovery,
   proof and independent replay. Reject literal
   generation or separated linear expansion if even
   one bit per required state exceeds 233.276105 days
   at 320 GB/s. Keep all predictive holdouts closed.
   No new test on a large candidate.

### Additional protocol · a split with the original sampling law

Take \(T\) a power of two at least eight. Test a
Lipschitz quaternion fraction with \(Na+Nb=T\),
both norms odd and \(Na<Nb\), up to simultaneous
right units. Check the conjectured bijection onto
all \(\lambda\bmod T\) of squared norm \(-1\bmod 2T\)
using the scalar \(1+T/2\). Try to recover each
pair from a rank-eight lattice of index \(T^4\)
and read the determinant via one three-coordinate
dot product before recovering the final integer.
This replaces an eight-square product suggested by
prime-researcher. Check the original signs and
the unit quotient. Charge all intermediate sizes.

For \(T=8,16,32\) exhaust the residue fibers by
direct enumeration and by odd quaternion shells.
Check inversion by a centered numerator and the
unique smaller denominator, every determinant
residue, the normalization and all multiplicities.
Test omission of the scalar, the case \(T=4\),
and the complementary ordering of the norms.
For \(T=16,32,64\) use a separate enumeration of
all signed four-square vectors at the eligible
norms \(A<T^2/4,\ A=-1\bmod 2T\). Require equality
on every signed determinant divisible by eight for
each \(A\), with noncoprime labels retained in the
four-square reference. Check the exact amount of
additional recovery for odd determinant conditions,
including wrong predictions from dropping the
integer quotient. No new prime labels or holdouts.

## Supply and odds for the restricted law

Take the original \(X=2^{166096422},\ F=h^2,\ B=2^{25}\)
and \(R=13332059\). Draw \(c,\beta\) uniformly in the
integer intervals specified by
\[
 3X/4\le (hc)^2-1<3X/4+X2^{-30},\qquad
 Z_0\le hL\beta<Z_0+X2^{-55}
\]
with the [original split product and endpoints](quadratic_single.md).
Reject if \(A\) fails the full odd wheel or \((A,\beta)>1\).
The \(c\) interval has length greater than
\((8/7)2^{27682705}\) by rationalizing the difference
of square roots, since both roots are below \(7\sqrt X/8\).
It contains more than \(2^{27682705}\) integers.
The [sharper split product bound](quadratic_spectrum.md)
gives more than \(2^{86502891}\) choices of \(\beta\).

Each odd wheel prime excludes \(c=\pm h^{-1}\) modulo
that prime. At three only the zero class survives. In
the independent residue calculation the density is
\[
 \prod_{3\le p\le B}(1-2/p)
 =\rho_0^2\prod_{3\le p\le B}(1-1/(p-1)^2)
 > (1/16)^2\,2/\pi>7/2816 .
\]
Here \(\rho_0\) is the original odd wheel survival
product. The sine product uses every positive even
integer in the second product for a lower bound.
For the interval use the order-63 lower Bonferroni
sum. Since \(\sum 2/p<2\log16<6\), the independent
loss is at most \(6^{64}/64!<2^{-100}\). Counting
individual CRT residues costs at most
\(64(2\cdot2063688)^{63}<2^{1500}\) endpoint errors.
Each passing \(A\) retains more than \(4/5\) of the
second interval by the [fixed gcd bound](quadratic_single.md).
Joint acceptance exceeds \(1/512\), giving more than
**\(2^{114185587}\) starts**. Each has \(R\) distinct
pairwise coprime slots. The count of starts does not
assume disjointness between blocks.

One can test the wheel before drawing \(\beta\).
Restart both on a gcd failure for the joint law.
Allow 65,536 attempts, with exhaustion below
\(e^{-128}<2^{-184}\). With 256 attempts per integer
for rejection from a power of two the extra loss
is at most \(2^{-239}\). Expected work before any
selection is below 512 pair proposals, each charging
random bits, the square, shifts, products and up to
two gcds, in addition to interval and wheel setup.
A preselected \(c\) with only the second coordinate
redrawn instead gets the uniform fixed-\(A\) bound.

At an odd prime \(q>B\) model \((c,\beta)\) locally
as uniform except for the two points where both
\(A,\beta\) vanish. An inert prime cannot divide a
slot. At a split prime each label excludes \(2(q-2)\)
of the \(q^2-2\) pairs. Different labels exclude
disjoint sets since their signed residues are distinct.
Relative to the original one-slot singular factor
the new multiplier is
\[
 \frac{1-2(q-2)/(q^2-2)}{1-2/(q+1)}
 =1+\frac{2q}{(q-1)(q^2-2)} .
\]
Using the [split tail](quadratic_fold_sieve.md) for
\(\sum 2/(q^2-1)<2.043083\cdot10^{-9}\), the excess
of the product above one is below
\(2.043084\cdot10^{-9}\). Indeed the summands increase
by a factor below \(1+2/B\), then use \(e^x\le1/(1-x)\).
The two-slot ratio to squared singles at a split prime
is \(1-[2(q-2)/(q^2-2q+2)]^2\), so the full ratio
exceeds \(1-4.086166\cdot10^{-9}\). These are local
model calculations. The [prime-count moments](quadratic_support.md)
and the [stream mean](quadratic_reverse.md) are open
for this restricted law. In particular the old reverse
volume argument averaged over all multipliers.

Both endpoints of the correction interval give mean
1.78706359 to eight decimal places, 5,171,097 tests
under equal independent odds and **400,722 T4-years**
for 50% including one replay. The size, wheel, proof,
primitive parity and [uniform false-hit bound](quadratic_fold_sieve.md)
transfer directly. At 6.6899224 ms per square and
1 ms per doubling, each deterministic path takes
28.285 days. The original 75 days plus 1 ms per slot
reserve for generation, rejection, overhead and
retries leaves **233.276105 days** for selection with
two proof paths. These rates are projections.

### Why the neighboring factors restrict the law

If \(A=(hc-1)(hd+1)\) and \(F\mid A+1\), then
\(h\mid c-d\). For distinct positive \(c,d\) the
smaller possible product is at least
\((h-1)(h(h+1)+1)=h^3-1>X\). Thus these residues
force \(c=d\) in the original interval.

## Exact product and inverse on the two shells

Use the order \(\mathcal O=\{a+bJ:a,b\in\mathbb Z[i]\}\)
with \(J^2=-2,\ Ja=\bar aJ\). Write \(P=(a,b)\),
\(Q=(x,y)\), and
\[
 PQ=(a',b')=(ax-2b\bar y,\ ay+b\bar x),\qquad
 P^*=(\bar a,-b),\qquad n(P)=|a|^2+2|b|^2 .
\]
The units are the four Gaussian units. Taking
\(J=\mathbf j+\mathbf k\) identifies the order
with the integer Hamilton points whose last two
coordinates have equal parity. At odd norm swapping
the first and second pairs toggles this condition,
so Jacobi's formula gives exactly \(4\sigma(n)\)
points of each odd norm.

For any coprime odd \(r,s\), multiplication induces
a bijection between the two shells modulo
\((P,Q)\mapsto(P\epsilon,\epsilon^{-1}Q)\) and the
norm-\(rs\) shell. For equal products the intervening
element \(P^{-1}P'=Q(Q')^{-1}\) lies in both
\(r^{-1}\mathcal O\) and \(s^{-1}\mathcal O\), hence
is a unit. Surjectivity follows from multiplicativity
of \(\sigma\). This includes all contents. At odd
primes of one norm the other factor is invertible
locally, so coordinate contents multiply.

For \(W=PQ\) the inverse uses the right ideal
\[
 W\mathcal O+r\mathcal O=P\mathcal O
   =\{V:W^*V=0\bmod r\}.
\]
The first equality follows from \(WQ^*=sP\) and
Bézout. For the second, \(Q^*\) is a unit modulo
\(r\), so \(P^*V/r\) is integral exactly on this
ideal. A shortest nonzero vector for the weighted
norm in the leftmost lattice has norm \(r\), with
four choices \(P\epsilon\). Construct the lattice
by four left-multiplication columns and \(rI\),
then solve in dimension four. Finally \(Q=P^*W/r\).
This inverse needs a supplied point. It gives no
way to find one by determinant.

### Signed labels and primitive triples

Use the right-unit representative of each factor
with first Gaussian component horizontal (odd real
part and even imaginary part) and real part one
modulo four. Together these give each right-unit
class of products once. The product is horizontal
and may require an overall sign. In the notation
of the [Gaussian bijection](quadratic_single.md)
\[
 X'=|a'|^2-2|b'|^2,\quad Y'+iD'=a'b',\quad z=2D'.
\]
The right units preserve these values. At \(8\mid z\)
the horizontal components have odd real parts and
imaginary parts twice odd integers, by the norm
residues. In particular \(X'=3\bmod8\). The simultaneous
automorphism \((a,b)\mapsto(\bar a,-\bar b)\)
on both factors preserves \(z,X'\) and reverses
\(Y'\). At \(r=7\bmod8\) the imaginary part of
\(a\) is two modulo four, so impose
\(\Im a=2\bmod8\) to keep exactly one member of
each orbit. For \((A,z)=1\) taking absolute values
gives every positive pair exactly once for that
signed \(z\). Noncoprime labels still give the
order-16 four-square quotient.

With
\[
 \begin{array}{lll}
 u=\Im(ab), & v=\Im(a^2-2b^2), & w=\Re(a^2+2b^2),\\
 E=|x|^2-2|y|^2,& B_1=\Re(xy),& D_1=\Im(xy),
 \end{array}
\]
direct multiplication gives
\[
 D'=uE+vB_1+wD_1,\qquad
 8u^2+v^2+w^2=r^2,\qquad E^2+8(B_1^2+D_1^2)=s^2.
\]
A common divisor of either triple divides the norm
of that factor and the requested label, so remove
these points before matching.

More precisely put \(a=a_0+ia_1,\ b=b_0+ib_1\).
In \(\mathbb Z[\sqrt{-2}]\) set
\(\alpha=a_0+b_0\sqrt{-2},\ \gamma=a_1-b_1\sqrt{-2}\).
Then \(w=N\alpha-N\gamma\) and
\(\alpha\bar\gamma=v/2+u\sqrt{-2}\).
The right triple uses the Gaussian pair \(x,\bar y\)
with the second norm weighted by two. In both cases
a primitive triple is equivalent to coprimality of
the ring pair. At odd \(p\) dividing the triple
both norms and the cross product vanish modulo
\(p\). At an inert prime both entries then vanish.
At a split prime the zero cross product forces a
common prime factor above \(p\). The converse follows
by taking norms. The pair is determined by its
Hermitian Gram matrix up to a scalar of norm one.
For coprime entries Bézout forces the scalar and its
inverse integral, leaving two units on the left and
four on the right.

For either ring character \(\chi=(-2/\cdot)\)
or \((-1/\cdot)\), the primitive shell count is
\[
 4U_\chi(n)=4n\prod_{p\mid n}(1-\chi(p)/p).
\]
Apply ideal Möbius inversion to \(4\sigma(n)\),
removing the common ring divisor. The local generating
series multiplies by \((1-t)^2\) at split primes
and \(1-t^2\) at inert primes. Both rings are
Euclidean. At the target \(U_\chi(n)>0.9n\), since
\(\omega(n)/B<0.1\) for \(n=r,s\). Thus after the
unit and orientation choices there are still more
than \(0.9^2A/2\) primitive products. Each shell
alone has more than \(2^{83048209}\) distinct
primitive triples, even allowing the sign choice
on the left. A 320 GB/s stream fits fewer than
\(2^{66}\) bits in the selection window.

## Measurements

Run [the factor replay](quadratic_neighbors.py)
with the [one-core command](quadratic_prefix.md).
The local count covered 20,439 allowed pairs and
241 label sets. On 5,424 shell points it checked
3,251 distinct primitive triples, then all 45,068
coprime products and inverses, with collisions on
all 17 noncoprime controls. The eight neighboring
splits used 741 factor inputs, 22,400 products and
11,200 after sign normalization. There were 9,184
products with a common ring divisor before orientation.
Of the oriented products 2,764 passed divisibility
by eight, 1,056 were coprime to the label and 40 of
these gave imprimitive positive pairs. The smaller
direct controls checked 22,528 four-square points
and 105 positive labels, 49 empty and 78 pairs.
All matched, including both signs. CPU seconds for
the local, inverse and neighboring checks were
0.0281, 0.4458 and 0.0977. Independent prime-researcher
work supplied the inverse, local corrections,
primitive count and residue estimates.

The [fixed-shell rank calculation](quadratic_neighbor_rank.md)
tests a separated evaluation of the bilinear condition.
A [different fraction](quadratic_fraction.md) retains
the entire original first-coordinate distribution.
