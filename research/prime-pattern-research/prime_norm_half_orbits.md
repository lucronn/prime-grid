# Clipping a whole group of opposite conic points

## Protocol · 2026-12-19

The [hybrid lift](prime_norm_half_hybrid.md) saves
reductions but still visits every offset. On the
original three TF25 rows take just one slot at a
time, using **all** primes from five through
\(2^{25}\), including the inert primes. Fold each
pair of opposite local points at common modulus
\(4T^2,\ T=2^p F\), where \(F\) is their product.
Try to find every signed point in the rectangle
by comparing two lists of partial translations
in a reduced basis. Preserve the final integer
norm check and the original weights.

* Predict that each set of \(2^{\omega(F)}\)
  signs has one homogeneous plane lattice and
  one independent contribution per prime to
  the offset. Intersect the translated product
  of the two projected intervals with the integer
  grid on the reduced torus. Report candidates by
  a genuine two-dimensional range query. Compare
  every candidate pair and every lift against the
  direct congruence on tiny signed boxes. Check
  signs, endpoints, wrapped intervals, repeated
  values, skew bases, nonunit derivatives, frozen
  and empty sign groups, and intervals spanning
  multiple periods. Require an actual instance
  lost by omitting the signs and another by
  forgetting periodic wrap.
* Bound work on false positives by enlarging the
  original square by a factor three on each side.
  Try to bring both list entries and lifted points
  below \(2^{110043100}\) over the whole schedule,
  before polynomial per-record overhead. Keep a
  failure allowance of \(2^{-12}\) for a cap on
  the random work. Test imbalanced splits for
  memory and include the full proof costs.
  A prime-researcher independently examined the
  additive translations, interval reporting and
  enlarged box. Reject any missing or duplicate
  lift, or failure of the geometric bound. No
  fitting, prime-rate estimation or full labels.

### Storage refinement after the first exact replays

Try charging only the order of the translation
in the lattice quotient. Predict exact order
\(l^2\), not just a bound by \(4T^2\), on changing
the sign at \(l\). Put the smallest odd primes on
the stored side. Keep the common base with the
streamed side and compare compressed queries
using the exact integer ceilings and floors with
the full-width version. Test whether reduction to
order \(l\) loses an actual contact. Measure the
raw byte counts for 8, 20, 24 and 32 stored signs.
Count the range index and working space separately.

## Result and scope

The two-list construction finds the signed points
without visiting every sign choice. With a
\(2^{-12}\) work-tail charge, it uses fewer than
**\(2^{110043080}\) list entries and candidate
lifts combined** for all \(2^{23}\) slots before
polynomial per-record costs. Its fast split needs
a table of \(2^{1031843}\) entries. Imposing a
smaller table sharply reduces the improvement.
With 20 stored signs the two projected coordinates
need 50 MiB per table before indexing, and the
work bound rises to \(2^{110730961}\). These
are bounds for this construction only. Even the
large table version is far beyond the annual
budget and above the exponent of the [earlier
higher-degree methods](prime_cube_quotient.md).

### One homogeneous lattice for a group of signs

Put \(F=W/3\), where \(W\) is the odd primorial
through \(2^{25}\), \(h=\omega(F)=2063687\),
\(T=2^pF,\ R=2^{k-2},\ k=166096420\).
Take one [fixed TF25 slot](prime_norm_half_quotient.md),
\(A=(N-31)/32\), and the graph
\[
       E(r,s)=2r^2+r+24s^2+9s=A\bmod4T^2 .
\]
Seek points in the signed box
\(-R/2\le r<R/2,\ -R/4\le s<R/4\), retaining
exactly \(E=A\) at the end. Each primitive local
point here means a point with a unit derivative
in at least one coordinate at the given prime.

At two, enumerate the \(2^p\) low graph points
modulo \(2^p\). Each fixes a coset of solutions
modulo \(4\cdot2^{2p}\) by the [last secant
bit](prime_norm_half_batch.md). At a prime \(l\mid F\)
the graph has \(m_l=l-\chi_{-3}(l)\) points.
For a low pair modulo \(l\), lift to \(l^2\) by
a single linear equation with a unit derivative.
The negative of the vector \(X=4r+1,\ Y=16s+3\)
gives the lifted opposite
\[
           (r',s')=(-1/2-r,-3/8-s)\bmod l^2 .
\]
These two low pairs are distinct since \(N\)
is a unit. The tangent rows \((X,3Y)\) are
negatives, so the entire homogeneous lattice
of lifts is identical. The slot index has been
fixed, eliminating the third column obstruction
in the [three-dimensional construction](prime_norm_half_hybrid.md).

Choose one representative per opposite pair
and one dyadic point. CRT gives one base \(v_0\)
and, for each \(l\), a vector \(v_l\) equal to
the difference of its two lifts in the \(l^2\)
component and zero in every other component.
A group consists of the pairwise disjoint cosets
\[
              v_0+\sum_{l\mid F}e_l v_l+\Lambda,
                \qquad e_l\in\{0,1\}.
\]
The plane lattice \(\Lambda\) has index \(4T^3\)
in the original coordinates. Indeed after fixing
both coordinates modulo \(T\) the remaining
linear condition has index \(4T\) by the unit
derivatives. The [hybrid kernel basis](prime_norm_half_hybrid.md)
with slot zero computes it. In \((r,2s)\)
coordinates the determinant is \(D=8T^3\).
There are exactly \(\mu T/2^h\) groups, with
\[
    \mu=\prod_{l\mid F}m_l/l=1.10264931605\ldots
\]
from the [directed product](prime_norm_half_occupied.md).
One can generate local pairs by direct scans
of the small prime rings, using at most polynomial
preparation and work per local choice. The replay
uses exhaustive local tables only at small primes.

### A planar range query with an output bound

Use the scaled coordinates throughout this part.
Gauss-reduce the common lattice, giving columns
\(b_1,b_2\) with \(|\cos\theta|\le1/2\).
Write the inverse matrix rows as \(w_i/D\)
in positive orientation. Split the signs into
lists of \(b,h-b\) variables. For each partial
sum \(v\), take the pair
\((w_1v,w_2v)\bmod D\). Include the base in
just one of the lists. An actual point must
have coordinate numerators in the intervals
\[
                 [-H_i,H_i],\qquad
                 H_i=(R/2)\|w_i\|_1 .
\]
For each entry on the streamed side, subtract
its coordinates from the two intervals and
reduce modulo \(D\). Each interval gives at most
two disjoint ordinary intervals. Use the whole
circle once if it spans at least a period.
Report the stored entries in the resulting at
most four rectangles. A range tree on the first
coordinate with sorted second coordinates at
each node takes \(O(b2^b)\) index words and
\(O((1+b)^2)\) time per query before output,
in the comparison model. Keep indices on ties.
Sorting, basis generation, point arithmetic
and reconstruction require polynomial work
in \(k\) per entry. The other list can stream.

For each report enumerate every integer translate
of each summed numerator in its interval. There
is at least one choice in each coordinate. The
two choices together give one lattice point by
the basis map. Recheck the original half-open
clip, then integer equality, and accumulate the
[original address weights](prime_norm_half_quotient.md).
This is bijective on the points in the clip.
The disjoint low classes determine the sign
choices and group, and the basis coordinates
determine the unique translation for that point.
Never identify two sign choices just because
one projection agrees.

Every tested point, including any false contact,
lies in the square of side \(3R\). Each basis
contribution has Euclidean length at most
\(R/(\sqrt2\sin\theta)\) by the row norm bound.
Their squared sum norm is at most
\[
       (1+|\cos\theta|)R^2/\sin^2\theta\le2R^2 .
\]
Thus both coordinates have magnitude below
\(3R/2\). Every report yields at least one lift,
so the same enlarged-box count bounds reports
even for a very skew basis. A prime-researcher
independently checked the cosets, the circular
window split, and this sharper angle bound.

### Compressing the stored entries exactly

Keep \(v_0\) with the streamed list. In lattice
coordinates the increment at \(l\) has exact
order \(l^2\) modulo integer translations.
It is killed by \(l^2\) by CRT. Multiplication
by just \(l\) would require the unscaled spatial
increment to lie in the tangent kernel modulo
\(l\). In fact
\[
       X(-X/2)+3Y(-Y/8)=-N/8\ne0\bmod l .
\]
For \(B\) the product of the stored primes,
the two residues of every stored entry modulo
\(D\) are consequently multiples of \(D/B^2\).
Divide them by that unit. For each ordinary
query interval round the left endpoint up and
the right endpoint down after division by the
same unit. This is exact even at endpoints and
for windows that wrap. Store the smallest \(b\)
primes to minimize the common denominator.
The following sizes use fixed packed coordinates
per entry, rounding the pair to whole bytes.

| \(b\) | Bytes per pair | Coordinate bytes in one table | Work exponent bound |
|---:|---:|---:|---:|
| 8 | 16 | 4,096 | 110,730,969 |
| 20 | 50 | 52,428,800 | 110,730,961 |
| 24 | 63 | 1,056,964,608 | 110,730,959 |
| 32 | 91 | 390,842,023,936 | 110,730,953 |

For example, before compression the fixed common
determinant at 20 signs would allow 83,048,219
bytes per pair. Indexing can store references
instead of repeating coordinates. In a packed
complete tree, \(b+1\) levels of \(2^b\) references
of \(b\) bits suffice for the second-coordinate
orders, plus a first-coordinate permutation and
any sign labels needed for reconstruction. At
20 signs these 22 reference arrays take 55 MiB.
The base, basis, CRT data, streamed offset and
multiprecision workspace are additional. These
figures describe a proposed packed implementation.

### Sizing and the work tail

Use \(b\le\lfloor h/2\rfloor\). Choose
\(j=\lceil(2k+b+10)/3\rceil\) and
\(p=j-\operatorname{bits}(F)\), so
\(2^{j-1}\le T<2^j\). The total number of
list entries across all groups and slots is
\[
           2^{23}\mu T(2^{-b}+2^{b-h}).                     \tag{1}
\]
This includes every independent base in every
slot, with at least one entry per group. At
the balanced split \(j=111074898\). The work
exponent bound is 110,730,943 at \(b=48\)
and 110,043,080 at \(b=1031843\).

Condition on slope. The [original sampler](prime_norm_prefix.md)
has \(K=2^{k+400}\) anchor words and normalized
step \(M W,\ M=2^{d-4}\). The [wheel size](quadratic_line_radius_strip_grh.md)
gives \(2p>d-4\), so the gcd of this step with
\(4T^2\) is \(G=MF=m/96\). On the full period
modulo \(G\), the spatial density of the graph
is \(\mu/G\). Each permitted spatial point
requires one anchor residue modulo \(4T^2/G\).
The larger square has unscaled coordinate lengths
\(3R,3R/2\). Counting the containing periods
in both coordinates and the anchor interval
gives an expected upper per slot
\[
  \frac{\mu(3R+G)(3R/2+G)}{4T^2}
             \left(1+\frac{4T^2}{GK}\right)
          <1.103\cdot9\cdot 2^{2k-7}/T^2 .                \tag{2}
\]
The relative endpoint errors are below \(2^{-450}\).
This calculation uses all anchors before truncation.
It allows arbitrary dependence between slots.

Cap actual lifts at the ceiling of \(2^{12}\)
times the total upper in (2). Abort on reaching
the first excess. Markov charges at most \(2^{-12}\)
probability. For the last column of the table
add (1) and this cap using the upper and lower
powers of two for \(T\), respectively. These
are counts of entries and lifts, before sorting,
membership checks and polynomial arithmetic.
For the balanced case, even the list entries
alone exceed \(2^{110043077}\). Neither the
table nor the enormous entry count is practical.

The [full TF25 design](prime_norm_half_quotient.md)
retains over \(2^{k+377}\) prime anchors per slot
and slope under Dirichlet GRH with zero prior
exclusions. Its conditional net floor after the
cap is above **.5022300253**. This still requires
acquisition, recovery and retries to fit within
16,196,707–17,719,841 seconds after 83,048,406
input bytes, .001 seconds per slot, 10,800 setup
seconds, 75 reserve days, and the [primary and
independent signed proof](prime_cube_compact.md).
The explicit construction fails the time target.

### Replays

Run [prime_norm_half_orbits.py](prime_norm_half_orbits.py)
with the [single-thread runner](prime_norm_half_mix.md).
The 48 synthetic range panels returned 7,232
correct indexed pairs, preserving duplicates.
All 42 signed panels matched direct scans, with
3,072 groups, 20,544 entries, 324 reported pairs
and 772 lifts. Of the groups 432 had nonunit
second derivative coefficient and 1,431 had a
squared basis-length ratio above four. There
were 208 reports with multiple translations,
509 points in the original clip and 33 exact
records across repeated splits. Omitting opposite
signs lost 20 and forgetting wraparound lost 29.
The 7,920 order checks passed. Compression kept
every pair, while using just the first power of
each stored prime lost 16 pairs including seven
exact points. Three replays used **.96 M4 CPU
seconds**, 1.28 summed wall seconds and 49,643,520
bytes peak RSS. These are overlapping arithmetic
checks, without physical prime testing or fitting.
