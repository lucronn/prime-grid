# A projected next bit before the full period starts

## Protocol · 2026-12-19

In the [quartets](quadratic_line_radius_strip_singular_grid_quartet.md),
the desired extra binary digit is the high child
indicator \(\binom{i}{R}\bmod2\) of
\(i=\log_9(w^2)\bmod2R\). For \(R=2^{s-3}\ge16\)
compare \(k\) and \(k+R/4\) in the same normalized
ternary class and physical sign. Predict that for
each \(B\mid R/2\) an early lower child and a late
upper child have equal total parity over parents
\(i=b\bmod B\) once \(k\ge R+B+4\). This is
earlier than the full width-\(2R\) stabilization
for suitable \(B\). The proposed ordinary multiplier
is \(Y^R\bmod z^{R+B}\), with \(Y=1+z\).
Require a proof controlling the transient and
both signed trivial characters. Check both
directions and the pre-cutoff failures.

* Use the residue recurrence at \(R=16,32\) and
  fresh 64 through \(k=2R+4\) before the shift.
  Test all six normalized channels at each \(B\)
  and every parent residue. Check the coefficient
  extraction by a separate Pascal transform.
  Require failures of omitting the child swap
  and of predicting agreement on individual
  parents for the same shift.
* At \(R=2^{28}\) try \(B=2^{25}\) for the
  original five multipliers at \(61,67\), and
  \(B=2^{26}\) on the 67 side when possible.
  For the paired result keep the common width
  and normalize the dyadic exponent by the
  inverse base. The early low block then maps
  the same \(q\)-source on both sides. Count the
  shifted small seeds using full factorizations
  and exact traces, with both block orientations.
  Require an odd answer in at least one signed
  class above the size cutoff, and quantify the
  resolution and admissibility for proof.
* Determine the sparsest nonzero high-child
  query implied by a truncation alone. Test the
  claimed optimality over small binary matrices.
  Reject an inference of a specific individual
  child if the available precision allows other
  answers. No target powers or accelerators.

An independent review before the run improves
the predicted signed threshold to \(k\ge R+B+1\)
and unsigned to \(k\ge R+B\) using the finite
boundary certificate. Test these as well.

## The next bit from partial precision

Write \(C(Y)\) and \(D(Y)\) for all the raw label
parities at the earlier and later heights in one
normalized cubic class and physical sign. Use
\(\mathbb F_2[Y]/(Y^{2R}-1)\), \(z=Y+1\).
At a given width the exponent is the compatible
coordinate \(i\) with \(9^i=w^2\bmod16R\).
Each parent \(0\le i<R\) has children \(i,i+R\).

The [projective transient](quadratic_line_radius_strip_singular_grid_nineform.md)
has signed order at least \(k-1\) and unsigned
order at least \(k\). In detail, for \(k=2m+1\)
the leading two possible signed coefficients at
\(2m-2,2m-1\) vanish and the unsigned word
at \(2m\) has zero constant coefficient. For
\(k=2m+2\) the signed word at \(2m\) is 0 or
12 in that certificate, with zero constant
coefficient. The unsigned order there is already
\(2m+2\). These are statements about a power
series below the precision of the working ring.
For the trivial cubic component the [moment
orders](quadratic_line_radius_strip_singular_grid_fiber.md)
are also \(k-1\) signed and \(k\) unsigned.
Changing to the exponent of nine preserves these
orders by the triangular argument in the
[adjacent-height proof](quadratic_line_radius_strip_singular_grid_auxiliary.md).

The shift \(k\mapsto k+R/4\) adds \(R/8\)
pairs, an even number. This kills the dual
sign term of the scalar on the ordinary line.
The unsigned scalar there is the same
\(\lambda\) as in the [history transfer](quadratic_line_radius_strip_singular_grid_transfer.md):
the two gauges give the same ratio of consecutive
eventual paired outputs with unit constant term.
By the first 16 coefficients and Frobenius,
\[
 \lambda^{R/8}=1+z^R+z^{3R/2}
              =Y^R+z^{3R/2}\pmod {z^{2R}}.
\]
The change in \(k\) preserves the conversion
between \(J\) and the physical sign. The trivial
and nontrivial cubic coordinates together recover
all three color components by an invertible
binary map. Thus in every such component
\[
 D(Y)+Y^R C(Y)=0\bmod z^{R+t},\qquad
 t=\min(R/2,k-1-R),
\]
in the range \(t\ge0\). Without the sign one
can use \(k-R\) in place of \(k-1-R\).

Write \(C=C_0+Y^R C_1\), and similarly for \(D\),
each half of degree below \(R\). Reducing modulo
\(z^R\) first gives the polynomial identity
\[
                C_0+D_1=C_1+D_0=H .
\]
The full difference is therefore \(z^R H\).
Consequently \(z^t\mid H\). If \(B\) is a
power of two at most \(t\), reduction modulo
\(Y^B+1=z^B\) gives **zero** for each residue
sum of \(H\) modulo \(B\). In particular
\[
 \bigoplus_{\substack{0\le i<R\\i=b\bmod B}}
       (C_i+D_{i+R})=0 .
\]
Here \(C_i,D_i\) denote individual coefficients.
One may reverse the two child choices at any
subset of the parents. This also permits odd
powering of the exponent on both sides, which
permutes the parents and interchanges some
child orientations. The proof only needs the
partial precision \(R+B\), including when
\(k<2R\). The high-plane interpretation is
\(\binom{i}{R}\bmod2=[i\ge R]\) for \(i<2R\).

### What this precision can localize

From \(z^t\mid H\) one obtains exactly the
binary masks in the span of
\(\binom{i}{j}\bmod2,\ 0\le j<t\). These are
the first \(t\) rows of the invertible binomial
transform. A bit mask indexed by \(j\) is a
monomial of degree \(\operatorname{popcount}(j)\),
at most \(r=\lfloor\log_2 t\rfloor\) for \(t>0\).
On \(h=\log_2 R\) bits any nonzero polynomial
of degree at most \(r\) has weight at least
\(2^{h-r}\). Indeed, choose a variable in a
highest-degree monomial. The difference of
the restrictions on that variable has degree
one lower, and each nonzero difference requires
at least one nonzero value. Induct from constants.
The bound is attained by an indicator of one
residue modulo \(2^r\).

Thus **\(R/2^r\) parents** is optimal from this
divisibility alone. Even with terms through
\(j=t-1\), one isolated parent is unavailable
when \(t<R\). Extra knowledge of the actual
rows could strengthen the conclusion. For example
if the complete earlier parent word were known,
the term \(z^{3R/2}C\) could be subtracted from
the full relation since this term only sees the
earlier word modulo \(z^{R/2}\).

## Actual heights, keeping a common source

Use the five \(q\)'s from the [exact-order
quartets](quadratic_line_radius_strip_singular_grid_quartet.md).
The two base intervals allow different resolutions.

| \(d\) | Least \(k\) | Greatest \(k\) | Largest power \(B\le t\) | Minimum parents |
| ---: | ---: | ---: | ---: | ---: |
| 61 | 332467781 | 332632664 | 33554432 | 8 |
| 67 | 365169530 | 365350631 | 67108864 | 4 |

Use \(B=2^{25}\) on both sides, so that the
same source indices are selected. Write \(i=dBj\)
modulo \(2R\), \(0\le j<16\), with \(d=61,67\).
For orientation zero use \(0\le j<8\) on
the base height and the complementary eight
on its shifted prime height. For orientation
one reverse these choices. Use the signed tag
\(x_d(y)\) on the earlier height and \(25x_d(y)\)
on the later one as in the quartet construction.
Each raw pair has XOR zero by the projected
identity. In fact \(d\) permutes the parents,
and \(dB(j+8)=dBj+R\bmod2R\).

The lift from \(q\) sends a square exponent
\(Bj\) to \(dBj\) by odd powering at two and
has signed tag \(x_d(y)\) at three. Hence the
two selected proper \(q\)-slices cancel, including
the orientation. Height one misses every class.
The other proper slice comes from \(d\). Before
lifting, its square must be \(1\bmod8B\) by
odd powering by \(q\). This gives just 30 and
242 positions at the two seed heights. Of
these 4 and 30 mark respectively. Lift each
by \(q\) at modulus \(9\cdot16R\), solve for
its normalized index and tag, and toggle the
appropriate answer. This calculation accounts
for all proper lifts.

The two orientations give the following lists
of odd exact-order answers, coincident here.

| \(q\) | Source tags \(y\) for either orientation |
| ---: | --- |
| 10900583 | 1, 17, 25 |
| 10901183 | 1, 5, 13, 25, 29 |
| 10902209 | 5, 13, 25 |
| 10902473 | 1, 5, 29 |
| 10905989 | 1, 13, 29 |

There are 17 in each orientation. They are
disjoint even for the same \(q,y\), since a
position has one tag and one normalized index.
After the same three possible size losses,
at least **31** entire odd collections are in
band, with distinct marked prime cores above
\(2^{54}\). The query includes the 32nd bit
and leaves three intervening bits free. Each
collection uses 32 complete signed cells, eight
per height, each with more than \(2^{332467746}\)
positions by the progression bound. It does
not isolate a 32-bit cell.

The index zero required for the deeper proof
congruence appears only on the two base heights
for orientation zero, and only on the two shifted
heights for orientation one. If a prime in that
subclass can be located, projected proof and replay
are 171.70–242.16 and 206.35–286.64 T4-days
respectively. These use the prior unmeasured
square rate and 0–1 ms per linear operation.
The largest case leaves 3.36–66.77 days with
75 reserve days. No sieve at these new resolutions
or measured prime gain. Composite ordinary marks
can account for the entire parity.

## Controls and price

The [replay](quadratic_line_radius_strip_singular_grid_fold.py)
uses the projective residue generator at full
small width \(2R\) and the independent binomial
transform. It checked 762 Pascal identities,
46,908 signed and 24,108 unsigned folded bits
at \(R=16,32,64\). There were 943 nonzero early
folded words before the applicable thresholds.
Omitting the orientation change failed on 17,874
bits and individual-parent equality failed on
126,702 comparisons across the tested projections.
The last signed failures at \(B=1,2\) were
exactly \(R+1,R+2\) at all three widths.
Exhausting the 15, 255 and 65,535 nonzero masks
at widths 4, 8 and 16 confirmed the minimum
weight at every intermediate precision.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_fold.py
~~~

The run used .58 M4 CPU, .60 wall seconds and
peak RSS 49,512,448 bytes. No high powers, training,
accelerator or cloud. The [direct comparison](quadratic_line_deep.md)
remains 252,934–253,125 T4-years for half odds.

## Adaptive orientation protocol

The matching lists in the first run were
unexpected. Before testing further, predict that
the two small complete seed lists cancel by tag
after inverse base transport with reference
height seven. Check if this explains the agreement
for every \(q\) coprime to six. Test a stronger
consequence of the freedom to exchange individual
children. For each \(q,y\), force the lower
orientation at parent zero, then allow either
choice at each other parent, using the same
normalized choice at both bases. If the predicted
total cancellation holds, the complementary
choice has the same parity. Test whether all
six tags can be made odd **simultaneously**
in each orientation. Reject on a missing tag.
Check the result analytically by the affine
form of each parity and exhaust all 128 choices
on the original five multipliers. No additional
candidate data or larger sieve.

### A six-row certificate independent of the multiplier

Write \(T_r^{(d)}(x)=\operatorname{tag}(V_r(x,2^d))\).
Since both bases are one modulo six, their norms
modulo 36 equal \(2^7\bmod36\). Similarly
\(2^{7q}=2^q\bmod36\) for \(q\ge3\). Trace
composition gives
\[
              T_d^{(q)} T_q^{(7)}
                 = T_q^{(7)} T_d^{(7)} .
\]
The tags are units at three. Modulo nine, the
roots of \(X^2-xX+2^7\) have nonsquare
discriminant modulo three. Their reductions
are units of the quadratic field of size nine,
so their eighth powers equal one modulo three,
and their 24th powers equal one modulo nine
by cubing. For \(r\) coprime to six, powering
by \(r\) is invertible on this group. The
two conjugates remain distinct modulo three.
Their norm is fixed by the input norm and
\(r\), so equality of output traces recovers
the unordered pair of roots and hence the
input trace. The sign normalization is fixed
modulo four by odd powering, and the norm
modulo three is minus one, excluding zero trace
in the quadratic field. Consequently \(T_r^{(7)}\)
permutes the six tags and depends only on
\(r\bmod24\). Directly testing the residue
classes also checks the composition above.

For each seed at \(d\) compute its inverse-base
tag \((T_d^{(7)})^{-1}\operatorname{tag}(W)\)
and its normalized dyadic index \(j\) defined
by \(W^2=9^{dBj}\bmod16R\). At multiplier \(q\)
the corresponding pair is simply
\[
                  (qj\bmod16,\ T_q^{(7)}(y)).
\]
One may therefore use 49 for the reference
calculation, since it is one modulo 16 and 24.
It is only a representative for the action on
residue classes. All target \(q\)'s still have
their primality and size checks. The two seed
lists have raw odd tags \(5,13\) and \(1,17\).
After inverse-base transport both give \(5,13\).
Thus at every common source tag the combined
number of toggles is even. This explains the
agreement of complementary orientations.

The reference supports \(A_y\) are the XORs
of the two transported seed lists. A parent
\(i\) is odd when exactly one of \(i,i+8\)
belongs to \(A_y\).

| \(y\) | \(A_y\) | Odd parents |
| ---: | --- | --- |
| 1 | 2, 9, 12, 14 | 1, 2, 4, 6 |
| 5 | 1, 2, 5, 6, 7, 13 | 1, 2, 6, 7 |
| 13 | 7, 9, 10, 11, 12, 14 | 1, 2, 3, 4, 6, 7 |
| 17 | 0, 7, 11, 13 | 0, 3, 5, 7 |
| 25 | 5, 7, 9, 14 | 1, 5, 6, 7 |
| 29 | 0, 4, 5, 7 | 0, 4, 5, 7 |

Exchanging a child changes the answer exactly
when its parent is odd. Every tag has a nonzero
odd parent, and multiplication by \(q\) permutes
parents preserving zero. Hence for each tag,
fix the desired orientation at zero. If the
answer is even, exchange the children of one
nonzero odd parent. The complementary selection
is odd as well. The choice can be made separately
for all six tags since the underlying sets are
disjoint. All 3,840 choices tested across the
five multipliers and six tags agreed with this
affine rule. Each tag had 64 winning choices out
of 128. Both orientations are achievable for
all six tags, giving 60 disjoint odd collections
and **at least 57** intact in band.

There is a stronger control for simply counting
prime cores. The last column already gives 26
odd parent quartets per \(q\) at 31 bits, by the
pure period at each fixed normalized parent.
There are therefore at least **127** disjoint
in-band odd parent quartets across the five
multipliers. This population overlaps the new
ones. Only two of the 26 per multiplier have the
parent zero needed for the proof. The added
information at the 32nd bit is one parity on
a nonlocal choice of children. From all the
odd parent counts one can already infer the
difference between any two such choices.

The [independent check](quadratic_line_radius_strip_singular_grid_fold_check.py)
confirmed the 17+17 fixed lists from signed
seeds \(W=1+4Bi\), modular powering, four bit
lifts and quadratic-ring traces. It classified
the 34 marked seeds as 33 primes and one composite,
using centered Lucas proofs for the primes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_fold_check.py
~~~

The independent run used .48 M4 CPU, .50 wall
seconds and peak RSS 47,726,592 bytes. The adaptive
test, reference extraction and final permutation
check added .13, .10 and .12 CPU, .49 summed wall
seconds, peak 29,900,800 bytes. Total for this
study 1.41 M4 CPU, 1.59 summed wall seconds.
A next test is to combine independent parity
relations on overlapping sets. Require a rank
gain on the **same** unknown child bits, excluding
all combinations already explained by parent
parities.
