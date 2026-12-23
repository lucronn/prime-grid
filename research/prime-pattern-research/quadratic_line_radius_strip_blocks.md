# A fixed 25-bit search on 512 blocks

## Frozen comparison · 2026-12-18

Use five independent [screened cubes](quadratic_line_radius_strip_cube.md)
with \(k=11\), \(n=2^{20}\), \(m=2048\) low vertices
and \(R=512\) complete high blocks. Replace the
[random affine subsets](quadratic_line_radius_strip_flats.md)
by the same list of eight binary coordinates in
all five arrays. Assign each whole block one
nonzero eight-bit tag. In order, use segments
of lengths 164, 62, 51, 25, 12, 40 and 158 with
high parts 8, 16, 32, 64, 128, 24 and zero.
Within each segment, starting at index zero,
add the index modulo eight to a nonzero high part.
For the last segment use one plus the index
modulo seven. Test the same rule using seven
coordinates, removing the 12-block segment and
adding its length to the final segment.

* Predict at least half odds at eight coordinates
  and a miss of this bound at seven. Use a common
  upper bound on the second moment of every binary
  projection by its fraction of whole blocks. Test
  all Walsh characters over the full tilted density
  interval, paying the complete screening, noise,
  selection, extraction and proof charges. Cross-check
  the Walsh counts by hand-sized integer transforms.
* Require a worst-case reply cap of 25 and deterministic
  recovery for every nonzero tag sum. Count repeated
  membership visits and the number of geometric series
  needed per initial row. Verify the filters, bisection,
  zeros and sums of two or more marks. Check all
  projected mixtures by XOR convolution on a toy
  weighted distribution and test a repeated-tag
  cancellation. Use all 512 prescribed high blocks
  on signed miniature labels at \(X=2^{11}\) and
  \(2^{13}\), \(L=1\), \(P=7\cdot17\), \(H=11\).
  Use four low vertices, six five-array draws per
  height with seed 250512. The miniature cofactor
  repeats, so only the arithmetic is tested there.
  Use one low-priority thread, no target powers.

### Smaller reply budget before the replay

The same character bound works on a prefix. Price
six independently drawn cubes with 452 or 453 of
the 512 blocks retained per cube. Partition the
first 330 blocks into consecutive intervals of
lengths 170, 84, 42, 20, 10 and 4. Question one
selects all odd block indices there plus every
later retained block. Questions two through seven
select those six intervals in order. Predict that
453 clears half with at most 23 replies, while
452 misses the bound. Charge generation of all
six sets of parameters, even on early success.

## Sampling and the cost of a subset

Keep all the [screened cube assumptions](quadratic_line_radius_strip_cube.md).
Use \(X=2^{166096417}\), \(A=X-1\), and the
755,450-bit split wheel \(L\). For signed representatives
\(y=1+2j\bmod 2Q\) use \(N_y=A^2-XL^2y^2\).
Only \(|y|<(1-2^{-27})A/(L\sqrt X)\) counts toward
discovery, with more than \(2^{82292756}\) distinct
surviving positive labels. The sole lower assumption
is .87 primes per \(2^{23}\) positive odd core
arguments before the additional split sieve.
The signed binary theta tape \(C(Z)=\sum c(j)Z^j\)
still covers the larger full positive interval.

Write \(Q=PH\) with the added split primes
\(2^{20}<q\le2^{26}\) in \(P\). Each of the \(m\)
vertices represents one set of allowed digits modulo
\(P\). They came from independently screened local
affine Boolean cubes. Modulo \(H\) use one uniform
affine function of the whole index, with any two
different positions independent. All words are
independent draws. For index \(i=v+mh\) with
\(v<m\), every high block \(h\) therefore visits
every vertex once. Truncating to a prefix of
complete blocks preserves all pair bounds.

The [outward rounding](quadratic_line_radius_strip_flats.py)
gives the following inputs with \(n=2^{20}=512m\).
Keep \(z=n\rho\) even when using fewer positions.
\[
 .141285\le z\le 1.183,\quad U=2.75\cdot10^{-6},
 \qquad J=\rho[\rho+.0000077(U-\rho)] .
\]
A true flag has marginal \(\rho\). The joint
probability is at most \(J\) on distinct vertices
and \(U\rho\) on identical vertices at distinct
positions. The latter bound comes from the
conditional upper sieve. The [cube replay](quadratic_line_radius_strip_cube.py)
and an independent prime-researcher checked these
estimates. They require the actual marginal tilt
and conditional second moment, even though all
sampled positions pass the sieve.

For a set of \(r\) whole blocks let \(K_r\) count
the true flags, and \(f=r/512\). Then
\[
 \mathbb E K_r=fz,\qquad
 \mathbb E\binom{K_r}2\le B_r
  =\binom{mr}2 J+m\binom r2(U\rho-J)\le f^2 B_{512}.
\]
Each of the two terms satisfies the last inequality
separately. This balance is why the rows use
**whole blocks**. It also holds for any XOR of them.

For every such set use the two pointwise inequalities
\[
 K_r-2\binom{K_r}2\le [K_r\text{ odd}]\le K_r .
\]
Thus the absolute expected sign is at most
\[
       a_r(z)=\max\{2fz-1,\,1-2fz+4f^2 B_{512}\}.
\]
This is convex in \(z\), so either endpoint suffices
for the maximum. For every weight in both designs
the low endpoint is larger. This controls the
complete density range, including the high end
where a signed expectation could be negative.

## From signs to discovery

A row queries the XOR on its selected blocks over
all \(g\) arrays. Let \(b\) be the number of
prescribed initial rows and \(r(t)\) the number
of selected blocks in one group for the XOR of
rows in binary vector \(t\). On the all-zero path
these are fixed rows. Character orthogonality
and independence across arrays give
\[
  \Pr(\text{all }b\text{ replies zero})
     =2^{-b}\sum_{t\in\{0,1\}^b}
                \left(\mathbb E\,(-1)^{K_{r(t)}}\right)^g
     \le 2^{-b}\sum_t a_{r(t)}(.141285)^g .
\]
The expectation refers to the specific subset for
each \(t\). The bound depends only on its size.
A first one gives a list with odd support. Query
the parity of its first half rounded down, then
keep whichever half is odd. A list of length \(s\)
needs at most \(\lceil\log_2s\rceil\) additional
replies. Overlapping masks, repeated labels and
any number of flags are allowed.

Multiply the [five-array debit](quadratic_line_radius_strip_flats.md)
of .000326 by \(g/5\) even for truncated arrays.
This includes original local sampling failures
and every possible composite or edge error over
the full planned positions. The deterministic
block design itself consumes zero further random
bits. At a recovered slot reconstruct the signed
label, check the core and require the rigorous
[quarter-power proof](quadratic_line_proth_fold.md)
and an independent replay. The probability calculation
uses exact subset answers and successful execution
within the budget.

### Five arrays, 25 replies

For the eight-bit prescription above, the seven
segments are disjoint. Nonempty characters have
weights from 12 to 314. The eight initial row sizes are
2,723,840, 2,713,600, 2,652,160, 2,088,960, 1,044,480,
522,240, 256,000 and 122,880. Each size at row \(j\)
is at most \(2^{25-j}\). The charged floor across
5,242,880 positions is **.500138127317**.
Dropping the 12-block segment into the tail gives
.499809120250 under the seven-row bound.

### Six arrays, 23 replies

Use only the first 453 blocks in each array. The
last six initial rows cover disjoint intervals
of the first 330 blocks. The first row visits
every odd block in those intervals and the whole
123-block tail. Since all six interval sizes are
even, **every character involving row one has
weight 288**. Otherwise the weight is the sum of
the selected interval sizes. With \(d=(170,84,
42,20,10,4)\), the 128-term miss bound reduces to
\[
       \frac12a_{288}^6+
       \frac1{128}\sum_{S\subseteq\{1,\ldots,6\}}
                   a_{\sum_{i\in S} d_i}^{6} .
\]
This formula uses seven ordinary parities.
The size and descent checks are as follows.

| First one at row | Slots in that row | Further replies at most | Total at most |
| ---: | ---: | ---: | ---: |
| 1 | 3,538,944 | 22 | 23 |
| 2 | 2,088,960 | 21 | 23 |
| 3 | 1,032,192 | 20 | 23 |
| 4 | 516,096 | 19 | 23 |
| 5 | 245,760 | 18 | 23 |
| 6 | 122,880 | 17 | 23 |
| 7 | 49,152 | 16 | 23 |

There are 5,566,464 distinct planned positions
before possible address collisions. The charged
success floor is **.500529519851**, against
.499897769125 at 452 blocks. An independent
exact-fraction calculation gave .5005295198516995,
or .5005300303087034 retaining \(B_r\). At the
high endpoint the relaxed calculation gave
.917699742582. The 25-reply calculation was also
independently reproduced at .5001381273178831.
These are bounds for the specified designs. The
smaller comparisons test the same bounds.

## A lower limit with hidden locations

In a model where the only information about
locations consists of the stated supply and
density constraints and the answers, **23 is
optimal for a uniform half-odds guarantee with
one final guess**. Even arbitrary binary questions
are covered by the following worst-placement
argument. It does not assert that genuine prime
locations admit a hard placement.

Use the positive odd core survivors and pair the
two signs. For each allowed residue of the positive
argument modulo \(P\), let \(M\) be its number of
positive odd core lifts. Each \(M>2^{100}\) since
the core length divided by \(2P\) exceeds
\(2^{34584700}\). Choose exactly
\(\lceil1.36\cdot10^{-7}M\rceil\) marked lifts
uniformly without replacement in each class
independently. Give the opposite sign the same
flag. Give no other arguments marks. This supplies
an admissible abstract flag population with zero
marker error. Indeed the survivor fraction on the
positive core exceeds .76936 by complete periods,
and \(.76936(1.36\cdot10^{-7})>.87/2^{23}\).
Every allowed class has fraction below
\(1.361\cdot10^{-7}\), also bounding the combined
signed class because it draws from two such
positive classes with any padding unmarked.
All required upper bounds on the population hold.

Fix the coins, all possible candidate addresses
and any independent side information. At depth 22
there are at most \(2^{22}\) distinct labels which
could be the final answer, counting all leaves
and identifying equal labels. A hit requires a
mark somewhere on this fixed list. Inspect distinct
eligible labels on the list in any fixed order.
Given earlier misses, the chance at the next label
is bounded above by
\[
 \frac{1.36\cdot10^{-7}M+1}{M-2^{22}}
                    <1.361\cdot10^{-7}.
\]
Hence the hit probability is at most
\(1-(1-1.361\cdot10^{-7})^{2^{22}}<.435\).
The replay checks the upper inequality using
the first five inclusion-exclusion terms.
Averaging over the coins gives at least one
admissible placement with this upper bound.
The result concerns hidden flags and one proposal.
Arithmetic that supplies additional information
or several terminal proof attempts changes the model.

## Arithmetic needed from the tape

For one group write \(a\) for the cube start and
\(B_i\) for the CRT directions. In the ring
\(Z^Q=1\) put
\[
   U_0(Z)=\prod_{d=0}^{10}(1+Z^{-B_d}),\qquad
   w=Z^{-B_{11}},\qquad G_l(w)=\sum_{i=0}^{l-1}w^i .
\]
The high directions double, so a high-row
polynomial \(R\) contributes the single bit
\[
                   [Z^a]C(Z)U_0(Z)R(w).
\]
For the 23-reply scheme the first polynomial is
\(wG_{165}(w^2)+w^{330}G_{123}(w)\). The rest are
\(w^sG_l(w)\) at the six interval starts \(s\)
and lengths \(l\). Thus only two ordinary series
at the first row and one at any other row suffice
per independent group. For the 25-reply design each
of the first three bits takes at most four arithmetic
progressions per segment, 28 in all. Each later
bit uses at most two contiguous segments. These
identities apply to the full signed fold and need
no extension field or nilpotent variables.

On descent order the selected list by group, block,
then low vertex. A range of whole blocks restricts
those same series. Up to two partial blocks remain.
In a partial low interval partition the vertex
indices by aligned dyadic intervals, retaining a
factor for each free bit and translating for each
fixed bit. This gives a finite coefficient identity
for every adaptive query. It also identifies the
remaining computational problem. Even the first bit
requires a sum of six sampled coefficients of a
huge theta tape.

## Cost and replay

A row of size \(s\) requires at most \(s-1\)
additional visits on descent, by induction.
Including all preceding rows, the largest separate
scan counts are 12,267,519 for the 25-reply plan and
**7,716,863** for 23 replies. The first plan can
instead produce all initial rows in one pass followed
by descent, with at most 7,966,719 visits. That
would compute every initial bit even on early success.
The second would then require up to 9,105,407 visits.

At \(k=11\) the five- and six-array random byte
caps are 3,240,455,930 and 3,888,547,116. Include
the underlying split sieve, local cube generation,
CRT, decoding and retries in the 75-day reserve.
Pay 1 ms for each planned slot and two full
25.722–38.582 day paths for deterministic proof
and replay using the [T4 projection](quadratic_line_radius_moments.md).
At 25 replies this leaves 735,348–824,242 seconds
per answer. For 23 replies with 5,566,464 used slots
the budget is 799,278–895,901 seconds per answer.
Even charging all 6,291,456 padded slots leaves
799,246–895,870 seconds per answer, or 2.382–2.670
seconds per visit at the separate scan cap.
A reply can involve several independent coefficients.
No production timing or density estimate was measured.

The [replay](quadratic_line_radius_strip_blocks.py)
agreed with all direct character counts and 12
exact XOR convolutions. All 96 queried miniature
rows agreed with the tag and interval definitions.
Of 48 miniature searches, two returned zero and
46 recovered an actual mark, all on supports
larger than two. These finite checks used short
repeating toy cofactors and positive-point tapes.
They check the masks and extraction separately
from the production moment argument. The two M4
passes used 1.06 CPU seconds, 1.13 wall seconds
and up to 60,440,576 bytes peak RSS. The two
independent price and probability checks used
.08 CPU seconds, .13 wall seconds and at most
15,679,488 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_blocks.py
~~~
Run the miniature on both prefix sizes as well.
