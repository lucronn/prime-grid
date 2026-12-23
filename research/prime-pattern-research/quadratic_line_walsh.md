# Walsh summation of the actual quadratic draws

## Protocol · 2026-12-18

Use the [degree-five scan](quadratic_line_bch.md) on
the [original line](quadratic_line_cubes.md). The
[earlier Walsh sieve](quadratic_walsh.md) concerned
predictions from observations on a different interval.
Here the target is the true prime or odd-coordinate
count **of the whole new draw**, including carries,
imprimitive inputs and any repeated indices.

1. Compute the unnormalized correlation with every
   requested Walsh character by eliminating a Boolean
   quadratic on aligned address cubes. Test both the
   linear and polar terms, the sign of a nonsingular
   pair, null directions and pullback through Gray
   addressing. Include the two old 64- and 256-index
   lines, the six positive lines, direct wrapped controls,
   complete and partial batches, all nonempty subintervals
   of a four-bit draw and seeded eight- and 22-bit
   examples. Use seed 20261218. Acquire the miniature
   flags from the norm and compare with direct labels,
   then recover the exact integer sum through the Walsh
   numerator and division. Check the effect of omitting
   the division, or the quadratic part. Count all
   setup, terms, weights, zero sums and calls. Give the
   cube decomposition price for actual first queries.
2. Test how many global Walsh modes survive a typical
   fixed choice of nonconstant seed coefficients, before
   selecting the uniform additive offset. Use rank
   at the middle bit cut for the actual flag and
   projective independence over the address field.
   Check high divisibility as a possible reason to
   discard a term in the numerator. Compare with
   aggregating characters by their full pullback to
   the span of the odd powers \(v,v^3,v^5\). Distinguish
   the cost of a local table from obtaining its entries.
3. Test the more permissive hypothesis that a sparse
   selection can give enough *approximate* answers.
   Use the six-million-position plan with 1,951,424
   slots in its first query and model band 1.10–1.30
   per \(W=2^{23}\). Allow selection of the modes
   after all nonconstant coefficients are known.
   Bound the average variance retained by \(2^{67}\)
   modes using six-wise independence. Include literal
   rounding and arbitrary sparse binary estimators.
   The per-answer budget is .0003306 under the actual
   adaptive law. Price separately any conditioning on
   the random additive offset.
4. For a uniform offset try a centered Selberg majorant
   at level \(2^{1600000}\) for primes and at
   \(2^{800000}\) for numbers avoiding valuations one
   at split primes away from \(A\). The latter needs
   moduli \(q^2\) and an explicit large-square debit.
   Test relative Fourier error \(2^{-1800}\) on every
   nonconstant Walsh frequency, using two forced
   digit transitions and a high-denominator bound.
   Predeclare cutoffs 4,096 and 200,000 in denominator
   bits. Aim for respective means below .000028 and
   .000056. Apply the prime majorant also to the
   final selection of one slot from 23 adaptive sparse
   binary answers. Require a bound even if the
   underlying prime density estimate fails.
5. Check the local and centered product identities
   against full CRT tables at two and three small
   primes. Verify the frequency envelope, moment
   bound, rounding and Cauchy estimates on exhaustive
   four-bit or smaller cases with at least one
   deliberate failure when a hypothesis is removed.
   Use exact rational comparisons for target prices
   and powers or interval arithmetic with explicit
   slack. No target arrays, fresh predictor holdout,
   GPU or cloud. Use the standard single-core setup.

A working scalar answer in the previous time and
error allowances would justify independent replication.
A failure of explicit expansion leaves open other
means of obtaining a group answer.

### Refinement before replay

Use the trace form
\(\operatorname{Tr}(Av^5+Bv^3+Cv)\). Test whether every
nonlinear phase has radical dimension at most four.
Check the raised linearized equation and the sharpness
at \(A=1,B=0\) on dimensions divisible by four. Include
all nonlinear pairs at dimension four and seeded
examples at eight, twelve and 22 bits. Verify that
restricting to an affine address cube cannot increase
the absolute sum beyond the full-space maximum.
Quantify the actual lengths, ranks and read costs
for the on-demand and full-table options. Compare
the six-wise construction with a 21-bit four-wise
variant given the tiny difference in necessary slots.

For the selection bound represent all block offsets
by a common uniform word and fixed relative offsets.
Charge up to \(2^{23}\) path indicators even if the
sets of frequencies depend on the path. Use the
Walsh one-norm also for a dense binary answer with
small norm. Compare to a predictor that can choose
which coefficients to use after seeing the common
word. Restrict the claims to the stated models.

## Exact summation of a single character

Write \(D=83388608,\ R=2^D\), let \(f\) be the true
prime bit or the [odd-coordinate mark](quadratic_line_fourth.md)
on the pre-sieved raw indices, and put
\(\widehat f(\gamma)=\mathbb E_x f(x)(-1)^{\gamma\cdot x}\).
For a fixed address set \(S_0\) of size \(n\) the draw is
\[
 F(v)=a+L(v,v^3,v^5),\quad
 W_\gamma=\sum_{v\in S_0}(-1)^{\gamma\cdot L(v,v^3,v^5)},
 \quad C(a)=\sum_\gamma \widehat f(\gamma)W_\gamma
                                  (-1)^{\gamma\cdot a}.
\]
Here \(+\) is XOR and \(L\) collects the binary linear
maps \(a_1v+a_2v^2+a_4v^4\), \(a_3v^3\), \(a_5v^5\)
in every output word. Truncate the final word. With
integer transform numerators divide by \(R\) before
reducing modulo two. For the first \(1,951,424\)
positions, \(n\mathbb E f<.302507\) in the stated band.
Every nonzero single numerator contribution has absolute
value less than \(R\). None vanishes individually modulo
\(2R\).

By the nondegenerate trace pairing the exponent for one
mask equals \({\rm Tr}(Av^5+Bv^3+Cv)\) over the address
field. The polar radical consists of the solutions of
\[
 A^4 x^{16}+B^4 x^8+B^2x^2+Ax=0.
\]
Indeed the bilinear part in \(x,y\) is the trace of
\(A(x^4y+xy^4)+B(x^2y+xy^2)\). Move powers of \(y\)
onto their coefficients by inverse Frobenius, then
raise the coefficient to the fourth power. For a
nonlinear phase this bounds the radical dimension
\(r\) by four. At \(A=1,B=0\) and field degree
divisible by four the roots form the field of size
sixteen. For degree 21 the alternating rank is even,
so \(r\le3\), and \(r\le1\) for a nonzero cubic alone
by taking the square root of the equation.

On \(d\) bits eliminate each linked pair with identity
\(\sum_{x,y}(-1)^{xy+bx+cy}=2(-1)^{bc}\).
When \(b,c\) depend on other bits, retain their product
including its constant and diagonal linear terms. An
unpaired nonzero linear term cancels the sum. Otherwise
its magnitude is \(2^{(d+r)/2}\). Restricting by one
dimension drops the polar rank by at most two, so this
maximum is also valid on every affine subcube. Partition
rank intervals into aligned power-of-two blocks. The
low-byte Gray map is linear and sends each to such a cube.

### How many weights are live?

For each nonconstant mask the six-wise law gives
\[
 \mathbb E W_\gamma^2=n,\qquad
 \mathbb E W_\gamma^4=3n^2-2n,\qquad
 \mathbb E W_\gamma^6=15n^3-30n^2+16n .
\]
Adding the independent intercept only changes the sign.
Cauchy gives probability at least \(1/3\) of a nonzero
weight. Under the assumed prime fraction at least
\(2^{-24}\), the [identity minor](quadratic_line_field_trace.md)
on the raw bits has size exceeding \(2^{1339972}\).
Its rank holds over the reals too, and each global
character is separable across that cut. The mask list
for either flag therefore has at least this many entries.

Represent each mask as field trace coefficients on
the output words, padding the final mask by zeros.
Retain one nonzero representative per projective
class over the field of size \(2^{22}\), losing a
factor at most \(2^{22}\) after discarding DC.
Any two retained vectors have independent field
contractions with each random polynomial coefficient,
so their weight indicators are pairwise independent.
For \(J\) representatives, variance is at most \(J/4\).
With failure probability at most \(9/J\) at least
\(J/6\) survive. This is an obstruction to listing
all live global terms for an ordinary random draw.

Grouping by the span of the tags gives a much smaller
table. At lengths 1,873,837, 1,951,424 and 2,097,152
its dimension is 65. The first coordinate uses at most
21 bits and the other two use 22 each. Constant,
singleton and pair evaluations on each cube span
every value by degree two, giving the matching lower
ranks. For a uniform local character, the second and
fourth weight moments still hold by independence of
any four augmented binary tags. At least one third
of the table has nonzero weight. Even one bit per
such weight costs 55.60 days at 320 decimal GB/s
against 8.914–10.369 days per answer. Shortening the
field changes this price. See the
[local spectrum test](quadratic_line_local_walsh.md).

## A positive majorant on the original binary interval

Use the [centered sieve](quadratic_walsh.md) on split
primes \(q>B=2^{25}\), with the original wheel already
included in \(Z\). Write \(X_q\) for a forbidden
indicator, \(h_q\) for its periodic mean,
\(g_q=h_q/(1-h_q)\), and \(\eta_q=(h_q-X_q)/(1-h_q)\).
Extend \(g,\eta\) multiplicatively on squarefree
products of active primes. With \(Y=2^w\) set
\[
 G=\sum_{d\le Y}g(d),\qquad
 S(x)=\left(G^{-1}\sum_{d\le Y}\eta_d(x)\right)^2 .
\]
It is nonnegative and equals one when no forbidden
event occurs. Orthogonality over the complete CRT
period gives mean \(1/G\).

* For true primes take \(w=1600000,\ X_q=[q\mid N_x]\).
  The mean is \(2/q\), or \(1/q\) for \(q\mid A\).
  Every candidate exceeds \(Y\).
* For ordinary marks take \(w=800000\), omit divisors
  of \(A\), and use \(X_q=[v_q(N_x)=1]\). The mean is
  \(2(q-1)/q^2\) by simple lifting. By the
  [sign identity](quadratic_line_fourth.md) and
  [large-square estimate](quadratic_line_differences.md),
  apart from a fraction
  \(\delta\le(2.21\cdot10^{-22}+6.47\cdot10^{-27})/2^{23}\),
  a mark has \(N_x=\ell b^2\) with \(\ell\) prime and
  \(b\le2^{256+100}\). Then \(\ell>Y\), so it is covered.

The [ideal-sum calculation](quadratic_line_triple_sum.md)
at this \(Y\) gives \(I(Y)>.3115(w-20)\log 2\) and
\(I(Y)\le9.636613 G\) for the first sieve. For the
second charge one more removed Euler factor at divisors
of \(A\), adding at most \(.00003714/(1-1/B)\) in log.
The difference between the old and new two-root weights is
\[
 \frac2{q-2}-\frac{2(q-1)}{q^2-2q+2}
   =\frac{2q}{(q-2)(q^2-2q+2)} .
\]
Expand the old product as new weights plus differences.
Extending the difference factors to their full product
costs at most \(2/[B(1-2/B)^2]\) in log by summing
\(q^{-2}\) over integers. The resulting ceilings for
\(1/G\) are \(2.789500\cdot10^{-5}\) and
\(5.579278\cdot10^{-5}\) respectively.

### All nonconstant Walsh coefficients are tiny

At reduced conductor \(q^a\) a nonconstant Fourier
coefficient of \(\eta_q\) is at most
\(2/[q^a(1-h_q)]\) in magnitude. At \(a=2\) the
complete root fibers cancel leaving just the two
excluded lifts. At \(a=1\) sum the fibers directly.
Also \(\eta_q^2=g_q+(g_q-1)\eta_q\). In the expanded
square the two indices agree outside the conductor,
and this common part sums to at most \(G\). At a
prime of the conductor the three membership choices
each cost at most the preceding bound. Thus for
\(2^{j-1}<d\le2^j,\ j\le3200000\), a rational
frequency of reduced odd denominator \(d>1\) costs
at most
\[
 \frac1{dG}\left(\frac6{1-2/B}\right)^{\omega(d)}
       \le 2^{1-.896j}/G .
\]
The denominator bound uses \(Y^2\) or \(Y^4\) for
the two sieves.

On the full binary word a normalized character sum
at frequency \(\theta\) is bounded in absolute value by
\(\prod_{i=0}^{D-1}\cos(\pi\|2^{i+1}\theta\|/2)\)
by factoring over bits. Each digit transition of
the shifted fraction costs a factor \(\rho=.924\).
Partition into \(L=\lfloor D/(2j)\rfloor\) disjoint
blocks of \(2j\) digits. Shifts permute the reduced
fractions in the bin. Their \(2j\)-digit prefixes
are distinct by spacing, and each half contains a
transition since its shifted fraction is more than
\(2^{-j}\) from any integer. Hölder over blocks and
summing weighted transition patterns in one block
bound the sum of these products in the bin by
\[
 2(1+\rho^L)^{2j}\min(1,(2j)^2\rho^{2L}).
\]
The second choice designates two required changes.
For \(j\le4096\) use \(L\ge10179\) and
\(\rho^{2L}<2^{-2310}\). Through 200,000 use
\(L\ge208\) and \(2j\log_2(1+\rho^L)<.05\).
Above this use \(L\ge13\) and
\(2\log_2(1+\rho^L)<.886\). Multiplying by the
conductor bounds and summing gives, for every mask,
\[
 \left|\widehat S(\gamma)-[\,\gamma=0\,]/G\right|
       <2^{-1800}/G .
\]
This sieve supplies a bound analytically. Constructing
its full period would overwhelm the hardware budget.

## What a sparse answer can recover

Let \(p=\mathbb E f\) and \(g\) be the projection of
\(f\) onto any \(M\le2^{67}\) modes. Cauchy gives
\[
 \|g\|_2^2=\mathbb E fg
 \le\sqrt{p\,\mathbb E Sg^2}+\sqrt\delta\,\|g\|_2,
 \qquad
 \mathbb E Sg^2\le(1+M2^{-1800})\|g\|_2^2/G ,
\]
using \(\|\widehat g\|_1^2\le M\|g\|_2^2\).
Thus \(\|g\|_2^2\le\epsilon p\) for
\(\epsilon=.000056\) on ordinary marks in the model
band, or .000028 on primes with zero exception mass.

Allow a different nonconstant set \(T\) of at most
\(M\) modes after seeing the whole linear map, before
the independent offset \(a\). The expected captured
variance in the count obeys
\[
 V=\mathbb E_L\sum_{\gamma\in T}\widehat f(\gamma)^2W_\gamma^2
 \le(\epsilon p)^{2/3}
    \left(\mathbb E_L\sum_{\gamma\ne0}
          \widehat f(\gamma)^2 W_\gamma^6\right)^{1/3}
 \le np(15\epsilon^2)^{1/3}.
\]
Apply weighted Hölder for each map and then Jensen.
For \(n=1951424\), ordinary \(2^{23}p\) between 1.10
and 1.300387, the interval computation using the
unrounded energy bound gives \(np\le.302506257\)
and \(V\le.001090702\). The [six-wise odd floor](quadratic_line_bch.md)
for these flags is \(b>.2002857322\).

* A truncated count including the correct mean, clipped
  at zero and rounded, reports odd only if at least
  \(1/2\). With \(d=1/2-np\), Cantelli bounds its error
  below by \(b-V/(d^2+V)>.17308244\). For signed nearest
  rounding use Chebyshev, giving \(b-V/d^2>.17232173\).
* For any Boolean estimator \(H\) on those modes with
  mean \(t\), the joint positive probability is at most
  \(\mathbb E CH\le np\,t+\sqrt{Vt(1-t)}\).
  Apply Cauchy conditional on the map and then average.
  Minimizing the resulting error over \(t\) gives
  \(b+d-\sqrt{d^2+V}>.19754341\).

Both losses exceed the .0003306 equal error allowance.
The estimator bound concerns Boolean outputs with sparse
Walsh support. Nonlinear processing of sparse inputs can
generate many more output frequencies.

### Adaptive choice of the final index

Condition on the nonconstant maps and the relative offsets
of the independent scans. A single common uniform XOR word
remains. Suppose the only dependence of the chosen slot on
that word is through at most 23 Boolean answers. Each leaf
then selects a fixed translation of the common word.
Suppose each question on its branch admits a global Boolean
extension with at most \(M\) nonconstant modes. A question
of mean \(t\) and its complement have combined Walsh
one-norm at most \(1+2\sqrt{Mt(1-t)}\le1+\sqrt M\).
By submultiplicativity the sum of leaf one-norms is at most
\((1+\sqrt M)^{23}\). Majorize the prime bit at each leaf
by the translated \(S\), charging the constant term by
actual leaf mass. The total probability of a prime is at most
\[
          \frac{1+2^{-1800}(1+\sqrt M)^{23}}G .
\]
This is below .000028 for \(M=2^{67}\), and below .001293
even for \(M=2^{157}\), independently of the modeled prime
density. The same argument works with a direct bound on
combined one-norm. Access to the common word for arbitrary
mode or slot selection falls outside these hypotheses.

## Replay

Run the [sum](quadratic_line_walsh.py) and
[bounds](quadratic_line_walsh_bounds.py) in the
[one-thread environment](quadratic_line_supply.md).
The first checked 301 phases, 602 direct subcubes
and five radicals of dimension four. On 384 old
miniatures there were 70 primes and 63 flags. Some
small lines have \(v_2(d)=1\) outside the target
sign conditions. Acquiring the flags took .014634
CPU seconds. All 66 wrapped and 1,128 field intervals
agreed, including 6,726 repeated positions. The latter
used 408 distinct cubes, 19,584 weights with 5,419
zeros, and 36,825 active terms out of 54,144.
Dropping the sign, the quadratic part or the final
division changed 1,230 weights, 4,071 weights and
277 answers respectively. Query CPU was .056964 s.

The three target prefixes used 13, 10 and one cube.
For one field word, setup took .005846, .006726 and
.000985 CPU seconds. Summing 64 masks took .009463,
.010518 and .002168. A full target index needs many
such words. The M4 run used .64 CPU seconds, .74 wall
seconds and 61,063,168 bytes peak RSS.

The bounds replay checked 34,110 periodic coefficients,
4,128 Walsh coefficients, 3,060 projection subsets,
13,230 rational prefixes and seven even-modulus failures.
There were 36 moment identities, 24 adaptive projections,
196,096 changed parities under truncation, two rounding
checks, 120 Cauchy tests and 4,096 trees. The final
run used .64 CPU seconds, .73 wall seconds and 79,151,104
bytes peak RSS, plus .56 CPU seconds in the first pass.
An independent prime-researcher audited the majorants,
the contraction and the adaptive tree argument. The
direct search price is unchanged. The next question is
whether grouping before the contraction makes acquiring
the local coefficients feasible.
