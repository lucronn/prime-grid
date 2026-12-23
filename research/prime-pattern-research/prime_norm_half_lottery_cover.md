# Exact one-item recovery from three power sums

## Protocol · 2026-12-20

Use \(n=2^{23}-1\) positions on one full ordinary
progression. The mark vector ranges over **all**
binary words of weight at most three. Require a blank
on the empty set and a member of every other set.
The answer is a fixed binary linear map of the marks,
and the decoder can use any function of that answer.
Check three different restrictions on answer dimension.

1. Apply sphere packing to all binary linear answers.
   Separately impose a kernel invariant under cyclic
   shifts of the \(n\) slots.
2. Start with the three field sums of powers \(1,3,5\)
   on the full nonzero orbit in degree 23. Permit any
   linear projection, including a noncyclic one. Test
   whether every nonzero direction in the answer space
   has a representative using at most five slots.
3. For a comparison allowing errors, take triples
   uniformly from the full position set and withhold all
   other information. Bound the number of successful
   one-item answers after dropping one bit and after
   projecting to 64 bits. Keep this benchmark separate
   from any model of actual marks or use of a sieve.

An exploratory in-memory JavaScript check at \(q=32\)
used an ordered-sum recurrence. It found maximum
minimum weight five, with 14,756 of 32,768 syndromes
at that weight. The tool reported no CPU, wall or
memory counters. For a timed replay enumerate all
distinct supports through weight five independently
of the ordered counts. Check the latter against the
Walsh transform and the predicted power identities.
Require an explicit conflicting pair of supports for
every nonzero erased direction. On the triples compare
the exact intersecting and disjoint collision counts
with the subset formulas. Reject an identity on a
single mismatch. Check the physical dimensions and
fractions with integer arithmetic only.

## Exact dimension

**All 69 binary dimensions are necessary** for a
linear projection of the three power sums, and for
any linear answer with a cyclic kernel. Both bounds
permit arbitrary decoding. For unrelated linear
answers the argument below leaves dimensions 67
and 68 open.

Write \(q=2^{23},\ n=q-1\), and use each nonzero
element of \(F=\mathbb F_q\) once, for instance by
taking powers of the [degree-23 generator](prime_norm_half_lottery_tag.md).
For a set of positions \(T\), the answer is
\[
    \Phi(T)=\sum_{x\in T} s(x),\qquad s(x)=(x,x^3,x^5).
\]
This is the three-moment form of the
[geometric row](prime_moment_row.md). The present
comparison concerns the information in its reply.

### Packing and cyclic shifts

For any binary linear answer, a nonzero kernel word
of weight at most six splits into two disjoint sets
of at most three slots with the same reply. They
have no common valid output, including when one
is empty. Conversely, minimum kernel distance at
least seven makes every support of size at most
three identifiable by its reply. Thus even the
one-item requirement forces at least
\[
      \sum_{i=0}^3\binom ni
       =98\,382\,599\,875\,423\,371\,264
\]
distinct answers. This lies between \(2^{66}\)
and \(2^{67}\).

If the kernel is invariant under cyclic slot shift,
it is an ideal in \(\mathbb F_2[z]/(z^n-1)\).
The dimension of the reply space is its codimension,
the degree of the monic generator divisor of \(z^n-1\).
This polynomial is squarefree since \(n\) is odd.
All its roots lie in \(F\), and the degree of each
irreducible factor divides 23. Only \(z+1\) has
degree one. Hence the possible ranks have the form
\(23a\) or \(23a+1\). The first rank allowed by
packing is 69.

The displayed \(\Phi\) attains this bound. Its kernel
is cyclic since multiplying the addresses by the
generator multiplies the three entries by fixed
nonzero scalars. A support of \(w\le6\) distinct
nonzero elements with zero response would have
power sums one through six zero, by squaring.
For \(w>0\) the first \(w\) equations have matrix
\((x_j^i)_{1\le i,j\le w}\), an invertible Vandermonde
matrix times a nonsingular diagonal. It cannot
annihilate the all-ones vector. This also proves
the small-support uniqueness used below.

### Arbitrary projections of the three moments

The cyclic calculation alone need not apply to a
projection. We show that **every** vector of \(F^3\)
is the syndrome of at most five positions. Include
\(s(0)=0\) for padding. Let \(R_j(u)\) count ordered
\(j\)-tuples of elements of \(F\), allowing repetitions,
whose columns sum to \(u\). The additive character
sums of one column are
\[
 A(a,b,c)=\sum_{x\in F}
     (-1)^{\operatorname{Tr}(ax+bx^3+cx^5)} ,
\]
where the trace is to \(\mathbb F_2\). The trace
pairing is nondegenerate, so these are all the
characters indexed by \((a,b,c)\in F^3\).

For \((b,c)\ne(0,0)\) the exponent is a binary
quadratic form with a possible linear term. Its
polar form at \(x,y\) is
\[
 \operatorname{Tr}\big(b(x^2y+xy^2)+c(x^4y+xy^4)\big).
\]
Move the Frobenius powers on \(y\) to their
coefficients by trace invariance. The radical
condition at \(x\) becomes
\[
 bx^2+cx^4+(bx)^{q/2}+(cx)^{q/4}=0 .
\]
Raising this to the fourth power gives
\[
        c^4x^{16}+b^4x^8+b^2x^2+cx=0 .
\]
This nonzero polynomial has at most 16 roots.
The radical has dimension at most four and its
dimension is odd, since an alternating form has
even rank and the ambient dimension is 23. The
only possibilities are one and three.

To square \(A\), write the two summation variables
as \(x,x+h\) and sum over \(x\) first. Only radical
elements \(h\) remain, each contributing \(q\)
times the original sign at \(h\). The sign is a
character on the radical, so the square is zero
or \(q\) times its size. A purely linear nontrivial
character sums to zero. Consequently every
nontrivial character satisfies
\[
     A^2\in\{0,2q,8q\},\qquad
     A^5-10qA^3+16q^2 A=0 .
\]
The transform of \(R_j\) is \(A^j\). At the
trivial character \(A=q\). Inverting, with
normalization \(q^{-3}\), gives
\[
 R_5(u)=10qR_3(u)-16q^2R_1(u)+(q-2)(q-8).
\]
Away from the single-column set \(R_1(u)=0\)
and the right side is strictly positive.
Single columns already have a representative.
Delete zeros and cancel repeats in pairs to get
the asserted support bound. The covering radius
is exactly five. For \(c\ne0\), a putative
four-term representation of \((0,0,c)\) must
have fourth element \(x+y+z\). The cube sum is
\((x+y)(y+z)(z+x)\), so two elements agree.
The other two then agree as well, forcing the
fifth-power sum to vanish.

Any shorter binary linear projection of \(\Phi\)
kills some nonzero direction \(u\). Split its
representative into disjoint supports of sizes
at most three and two. Their projected replies
agree, which rules out exact one-item decoding.

## Allowing errors on a uniform triple

Here the input is uniform over the \(\binom n3\)
three-element supports. An output is successful
when it names one of those three positions. The
decoder sees only the projected reply. These counts
make no distributional assumption about the TF25
search. A public sieve can give the decoder additional
data and restrict which supports occur. A physical
error debit requires a bound for that actual joint
law. A nonlinear encoder that already knows the
support can simply send a position or blank in 23
bits.

### One erased direction

Fix any nonzero erased direction \(u\). Multiplying
the character identity by \(A\) before inversion gives
\[
 R_6(u)=10qR_4(u)-16q^2 R_2(u)+q(q-2)(q-8).
\]
The following coarse bounds suffice.

* \(R_2(u)\le2\) by small-support uniqueness.
  In \(R_3(u)\), three distinct entries give at
  most six orders. If there is a repetition then
  \(u\) is a single column, precluding a distinct
  triple even with zero padding. Thus \(R_3(u)\le3q\)
  and the fifth-power identity gives \(R_5(u)\le31q^2\).
* Two distinct four-element subsets of \(F\)
  with sum \(u\) are disjoint. Otherwise their
  symmetric difference after removing zero is a
  nonempty zero-sum support of size at most six.
  The distinct tuples therefore cost at most
  \(24\lfloor q/4\rfloor\). Specifying a repeated
  pair costs at most \(6qR_2(u)\), so
  \(R_4(u)\le18q\).

It follows that \(R_6(u)\ge q^3-42q^2\). Remove
tuples containing zero or a repeated pair at cost
at most \(6R_5(u)+15qR_4(u)\le456q^2\). Each
remaining unordered six-set gives ten unordered
partitions into disjoint triples. For fixed \(u\)
each triple has at most one partner since its
partner's full syndrome is determined. At least
one member of each pair must fail. The resulting
uniform error fraction for **any** rank loss is
at least
\[
       \frac{q^3-498q^2}{72\binom n3}>.0833 .
\]

### A fixed 64-bit projection

A projection of rank below 64 can be extended
to rank 64 and its extra replies ignored. At rank
64 the kernel has 31 nonzero directions. Fix one.
Two different triples with response difference
\(u\) can share two positions only if their
symmetric difference is the unique two-set for
\(u\). This allows at most \(\binom{n-2}2\)
unordered pairs. If they share one position, the
difference is a four-set. The disjointness argument
gives at most \(\lfloor n/4\rfloor\) such four-sets.
Each has three partitions into pairs and \(n-4\)
choices of the shared position. The two-set and
four-set cases cannot coexist at the same direction,
again by the minimum distance.

In one projected reply class, any \(s\ge1\)
successfully decoded triples all contain the same
output item. They consume \(\binom s2\ge s-1\)
intersecting pairs. Summing over all reply classes
gives a uniform success ceiling
\[
 \frac{2^{64}+31\max\{\binom{n-2}2,\,
                 3(n-4)\lfloor n/4\rfloor\}}{\binom n3}
       <.187518 .
\]
The same bound holds for a randomized decoder by
fixing its independent coins and averaging.

## Finite checks and cost

Run [the replay](prime_norm_half_lottery_cover.py)
with the [single-thread command](prime_norm_half_mix.md)
using this script name. In degree five, reduce powers
modulo \(T^5+T^2+1\). The nontrivial squared
character sums \(0,64,256\) occurred 18,259,
13,888 and 620 times. Ordered counts through six
matched the [integer Walsh transform](selector_checks.py).
All 32,768 syndromes satisfied both power identities.
Direct subsets through weight five reproduced the
minimum-weight histogram
\((1,31,465,4495,13020,14756)\).
Every one of the 32,767 nonzero directions supplied
a pair of incompatible supports with equal projected
answers. The 4,495 triples gave 2,737,455 intersecting
and 7,362,810 disjoint unordered pairs. The formulas
agreed separately in every direction.

One low-priority M4 run used **.36 CPU seconds**,
.38 wall seconds and 52,903,936 bytes peak RSS.
The earlier JavaScript check was untimed. These
tests used no production labels, GPU or cloud.
The dimension bounds grant free decoding. They
give no timing credit for acquiring a coefficient
or proving a proposed prime.
