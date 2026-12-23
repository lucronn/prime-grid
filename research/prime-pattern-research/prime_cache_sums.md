# Identifying a label from additive coordinate statistics

## Protocol · 2026-12-19

Replace the [unpaired coordinate lists](prime_cache_edges.md)
by counts and **sums** of truncated square terms.
For every actual representation in an input block
supply its first and second contributions separately
without any pairing. Use the identity
\[
 P N_e=P A+8X\sum_j h_j e_j-\sum_j u_j e_j,
 \qquad h_j=(P/r_j)b_j .
\]
Here \(A=A_0+ma\) is the all-zero label and \(P\)
is the product of the 23 sampled denominator primes.
Recover all 23 occurrence counts from the nearest
integer to the sum of normalized terms after removing
the baseline. Check the common CRT recovery, error
from truncating coordinates or their squares, and
the effect of omitting a carry or reducing precision.
Use record caps \(2^{28}\) and \(2^{32}\). Start at
2,407 leading bits and sharpen the minimum sufficient
precision. Price requesting the statistics too.

First compare fixed disjoint tag groups of sizes
one half, one quarter and one quarter, or four equal
quarters. Predict the only ordinary mark in an odd
group by the bitwise parities of the occurrence counts.
Charge the probability of three or more primes in one
group. Seek a conditional floor above half using only
one proof and one replay, with all ordinary, execution,
transfer and cap losses.

### One draw without any tag information

Try labeling a record independently from either endpoint
by a color of \(4x^2\bmod S\) or \((A-3y^2)\bmod S\),
where \(S=2^{d+1}\) divides the common step. Prove a
bound on any repeated local value using small signed
displacements, including multiple points on one label.
Test a common random linear map to 2, 4, 8 or 16 colors.
Bound the chance of missing every singleton by charging
same-color prime pairs, using a true-prime nonempty
lower bound and the actual rounded pair law. Require
that the colors and sums on each endpoint be computable
independently. Check every count, sum and final word
on small direct square pairs, including multiple marks,
opposite signs, mixed labels and composite even pairs.
A representation oracle supplying sparse endpoints
must be priced separately from the compact outputs.

### Adversarial control before running

A color of a representation may split an even composite
label across odd buckets. A random restriction that does
this invalidates charging only collisions between primes.
Test the proposed color schedule specifically against
one even pair with distinct local residues. If it fails,
reject that bound even when no two primes meet. Keep
the disjoint tag groups as the control preserving entire
labels. For an alternative independent-endpoint summary,
try overlapping tag groups encoded as the integer
multiplicity of a coordinate, or a shared-residue
lookup for the sparse source. Compare the required input
information with the ordinary scalar parity reader.

### Adaptive refinement after the fixed groups

The first sweep found 72 split-composite examples.
The color argument fails. The half, quarter, quarter
scheme passed at the larger cap, four equal quarters
at both. Test the independently suggested alternative
with two adaptive summaries. Read the entire grid.
For even parity use one bit set in the tag XOR to
split the two marks when there are two. For odd
parity use a random affine half and return the XOR of
the odd side. Score 1, 1 and \(3/4\) for respectively
one, two and three true primes. Grant nothing at
larger counts. Test a degree-six pointwise lower
polynomial through the actual cube moments, with
separate transfer for all three events. Verify every
support of size up to three on small cubes, every
affine cut including constants and repeated even
pairs. Check a wrong branch and direct reconstruction
of the high integer on a 23-tag-bit example with
the physical denominator widths and small explicit
rational numbers. Compare the total output size and
probability with the earlier group schedules.

## Two short aggregate replies

For this result each query specifies a subset of the
original tags. The source is the multiset of **actual
positive odd representations** on those labels. It may
deliver the two sides separately in any order, once per
representation. An exact query must respect the requested
tag subset, including for a second adaptive call. This
is a stronger input than the single pair of unordered
[full-grid lists](prime_cache_edges.md), which have to
reconstruct the associations by a join.

For a block write \(R\) for its record count, including
every representation of every composite. Let \(C_j\)
be the sum of bit \(j\) of the tags of all those records.
Put \(q=2^{23},\ X=2^{332192808},\ A=A_0+ma\). With
the [compact grid](prime_cube_certificate.md) we have
\[
 h_j=(P/r_j)b_j,\quad P=\prod_j r_j<2^{2369},\qquad
 P N_e=P A+8X\sum_j h_je_j-\sum_j u_je_j,\qquad
                 0\le\sum_j u_j e_j<2^{164585020+1513302}.
\]
The old \(8X\) here comes from sampling the offsets,
independently of any shortening of the parity circle.

Cap total full-grid records at \(2^b\), with
\(b=28,32,40\). Put \(t=2369+b-1,\ B=2^t\).
Request \(R\) and the sums
\[
 L=\sum_x\lfloor B\,4x^2/X\rfloor,\qquad
 J=\sum_y\lfloor B\,3y^2/X\rfloor .
\]
A single combined sum \(L+J\) suffices. With
\(A'=\lfloor BA/X\rfloor\), compute
\[
 T=\operatorname{nearest}\left[
       \frac{P(2(L+J-RA')+R)}{16B}\right].                    \tag{1}
\]
Before adding the centering term \(R/2\), the difference
of \(L+J-RA'\) from \(\sum B(N_e-A)/X\) lies between
\(-2R\) and \(R\). After centering the absolute
difference is at most \(3R/2\). Thus the rounding
argument differs from the integer \(\sum_j h_j C_j\)
by at most
\[
 \frac{3RP}{16B}+\frac{R\,2^{164585020+1513302}}{8X}
                       <3/8+2^{-100}<1/2 .
\]
This proves exact recovery of that integer. For each
\(j\), reduce \(T h_j^{-1}\bmod r_j\). Every other
\(h_i\) vanishes modulo \(r_j\), and
\(C_j\le R<r_j\), so the least residue is the full
count. Distinct sampled denominators and \(0<b_j<r_j\)
are essential.

This calculation needs only one product and a power-of-two
rounding on numbers below 5,000 bits, plus 23 short modular
reductions and multiplications after inverse setup. The
full \(A\) must still be formed. For an overflow flag
the \(b+1\) count bits suffice, since values above the
cap can saturate at \(2^b+1\). A separate sum fits
\(t+b\) bits and a combined one fits \(t+b+1\) bits.
The byte totals below pack both replies together.
These sizes exclude the original grid, reader state
and proof inputs.

Even full coordinates need not be passed to an
accumulator. An alternative is to replace \(x/2^k\)
and \(y/2^k\) by their lower truncations at \(t+3\)
fractional bits before squaring and taking the indicated
floors. In each scaled term the prior error is less
than one, by the derivative bound eight. The total
error interval before centering then becomes
\((-4R,R)\). Use \(3R/2\) for centering and one more
bit of precision in \(t\) in this variant, giving
at most \(5/16+2^{-100}\) in (1). Acquiring those
prefixes of the matched terms remains a separate cost.

### Choosing one label

The parity of \(R\) is the parity of the number of
ordinary marks. The vector \(v=(C_j\bmod2)_j\)
is the XOR of their addresses. All representations
of an even label cancel together. Start by querying
all tags. Use a second query as follows.

* On even parity and \(v\ne0\), choose any bit set
  in \(v\) and read the tags with that bit set.
  Return the XOR of this odd half. At exactly two
  marks this selects one of them. At zero parity
  and \(v=0\) the method may stop for failure.
* On odd parity choose a uniform affine bit on the
  23-bit tags, including the two constant functions.
  Query its one set. If it is odd return its XOR.
  Otherwise XOR its answer with \(v\) to obtain
  the answer on the other side. This always selects
  a singleton when there is just one mark.

At three distinct marks the affine function gives
three independent fair bits, since any three distinct
binary points are affinely independent over the binary
field. Six of the eight outcomes split them one and
two. In these cases the odd side gives the singleton.
For all equal bits the XOR of three distinct addresses
cannot equal any of them. No credit is taken above
three marks. A constant second function needs no new
read. An affine half is specified by a 23-bit vector
and one constant. For a linear projection reader the
mask can also be generated by keeping its even and
odd partial sums while processing the 23 shift factors.
Charge whatever this extra mask costs the implementation.

### Conditional discovery probability

Assume Dirichlet GRH, no prior exclusions and the
[rounded shift law](prime_cube_compact.md). For the
true prime count \(Z\), give credit \(1,1,3/4\) at
\(Z=1,2,3\), respectively, zero elsewhere. A
pointwise lower bound is
\[
 Z-\binom Z2+\tfrac34\binom Z3-\binom Z4
                 +\tfrac52\binom Z5-6\binom Z6.              \tag{2}
\]
Binomial inversion gives equality through six.
For \(Z>6\) the right side equals
\[
 7\binom Z7\left[-\frac6{Z-1}+\frac{15}{Z-2}
                                  -\frac{15}{Z-3}\right]<0 .
\]
This follows by summing the alternating truncations
for the three individual counts. Average (2) using
the [arm moment bounds](prime_project_arms.md).
At each positive coefficient include just independent
tuples with rate \((1-2^{-25})p_-^j\). At negative
ones pay for all tuples at \((1+2^{-25})p_+^j\)
and additionally charge every dependent four- or
six-set at \(1100p_+^4\) or \(200000p_+^6\).
The integer-shift lower bound is .5665166830.

Transfer the bounded payoff itself. At each shift,
a count of \(j\) is the union of \(j+1\) rectangles
in the two partial counts. This costs at most
\(9\cdot23\sqrt2\,2^{-42}<2^{-32}\) for the three
events. Allow \(2^{-30}\) in total for transfer,
sampling, distinct denominators and proof distance.
Subtract the [ordinary extra-mark debit](prime_cube_compact.md)
below .000000858 and .002002 assumed execution loss.
The bound is then .5645138242. The [mean record
count](prime_cache_edges.md) gives cap loss at most
\(q\mu/2^b\) by Markov, once for both replies, since
the second uses a subset. All bounds include one
trace-three primary and one independent signed replay.

| Cap | \(t\) | Two replies, separate sums | Two replies, combined sum | Net floor above |
|---:|---:|---:|---:|---:|
| \(2^{28}\) | 2,396 | 1,220 bytes | 614 bytes | .53326680 |
| \(2^{32}\) | 2,400 | 1,225 bytes | 617 bytes | .56256088 |
| \(2^{40}\) | 2,408 | 1,235 bytes | 623 bytes | .56450619 |

**Independent fourth-degree check.** Truncate (2)
after the fourth term. The result is
\(Z(4-Z)(Z^2-5Z+12)/24\), which is nonpositive
from four on. All triples are independent. Charge
each of fewer than \(10^{17}\) dependent quadruples
by just a triple upper bound. With \(\xi=2^{-25}\)
and \(q=2^{23}\) this gives the uniform lower bound
\[
 (1-\xi)\left(.8995+(1-3/q).8995^3/8\right)
 -(1+\xi)\left(.9^2/2+.9^4/24+
                    10^{17}(1.08\cdot10^{-7})^3\right)
              > .5580096 .
\]
Subtract \(1/512\) for the \(2^{32}\) record cap,
.002002, .000000858 and \(2^{-30}\). The remaining
floor exceeds **.55405** without the joint sieve
for dependent groups or the fifth and sixth moments.

**Fixed blocks.** For two equal halves, a half and
two quarters, or four equal quarters, stop at the
first odd group and return its XOR. Use the [degree-six
sign bound](prime_project_arms.md) averaged over the
unions to lower bound seeing an odd group. Lose at
most \(\sum_i\binom{n_i}3(1+2^{-25})p_+^3\) for
any group of size \(n_i\) containing at least three
primes on the integer law. Transfer the latter
event per group by the six rectangles for its
complement. The \(2^{-30}\) allowance covers these
and the sign transfer. At cap \(2^{32}\) the three
lower bounds are .46840883, .50376306 and .53773913.
At \(2^{28}\) four groups still give .50844504.

**Failed independent coloring.** Hashing \(4x^2\bmod S\)
and \(A-3y^2\bmod S\) gives both endpoints the same
color. It can put two different representations of
one composite in two different buckets, making both
odd. A bound charging only collisions of prime marks
would be invalid. The small controls found 72 instances
of this split for even labels. No local color rule is
used to authorize removing a tag. The adaptive call
requires the true terms for the specified **label**
subset. Without that capability the two aggregates
are insufficiently specified.

### Cost and controls

The full input, proof and replay [budget](prime_project_arms.md)
leaves 17,026,668–18,361,533 seconds for acquisition,
checks, setup overruns and retries. At equal prices
the two requests can cost at most 8,513,334–9,180,766
seconds each, including their input work. If an explicit
reader visits each positive pair once per call, the
expected total number of visits is below 16,775,618.
At the \(2^{32}\) hard cap, two complete scans could
need \(2^{33}\) visits. This leaves less than 1.99 ms
per visit at the slower proof price. Merely generating
all independently filtered inputs still costs more
than \(2^{166014375}\) visits. There is no time
measurement for extracting these two summaries without
solving the underlying membership problem.

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_cache_sums.py
~~~

The [replay](prime_cache_sums.py) tested 175 admissible
blocks with 401 actual representations on 60 small
draws. Five additional blocks were outside the
sufficient toy precision or no-wrap bound. Their
exclusion is recorded explicitly. These grids use
period \(X\) instead of \(8X\) with the corresponding
change to (1). All 58 singleton groups decoded
correctly. One mixed triple gave a wrong address.
Reducing precision, omitting the baseline and using
floor in place of nearest rounding gave respectively
120, 59 and 122 wrong count vectors. On 23,856
small support and affine-cut cases, including two
extra copies of a nuisance label, the success counts
matched exactly. Choosing the opposite branch missed
15,744. Another 69 arithmetic splits used 23 distinct
103-bit prime denominators and exact counts through
the caps. Those splits test rounding and CRT rather
than physical norm occurrence. No production labels
were evaluated.




