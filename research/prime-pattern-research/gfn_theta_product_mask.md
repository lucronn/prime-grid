# Ordinary parity on a clipped product with repeated representations

## Protocol before enumeration · December 21, 2026

Use the [7,342,047 clipped pairs](gfn_clipped.md#supply-and-independent-checks)
of the two original axes, retaining duplicates and 32-bit
first strikes. Test whether the [prime-core bound](gfn_theta_raw_tail.md)
and [exact small-square census](gfn_theta_raw_square.md#exact-coverage)
make all first strikes identically zero under ordinary parity.
Keep the original rate and square assumptions for the 6,151,504
survivors only. Allow no false-flag risk for added rows.
Use no per-product lookup of the sieve bitmap.

* List the positions of **all** perfect powers in the strip
  by matching divisors of \(t^a,\ 2\le a\le13\) to the two
  axes. Require 70 distinct products, compare maximal
  exponents and multiplicities, and verify by an independent
  test on the axes using squarefree kernels and explicit
  higher powers. Report maximum forbidden degree on
  both sides. Check whether a single forbidden component
  can contain an eligible edge. If it can, reject that
  component as a basis for a common kernel.
* Choose independent uniform b-bit row labels. Given them,
  choose each column label independently and uniformly
  from the orthogonal complement of the labels at forbidden
  rows of that column. Weight a cell by the dot product
  of its two labels. Require a lower bound
  \((1-2^{d-b})/2\) on one odd probe on every nonempty
  support of eligible cells if every forbidden degree
  is at most d. Permit arbitrary duplications of an unknown
  prime. Find the least b sufficient for three fresh probes
  with the annual law at .99 density. Compare to ordinary
  rank-one masks with no forbidden rows and to b below the
  predicted cutoff. Exhaust every eligible support on small
  grids, all label assignments and all projected responses.
  Include a duplicate pair missed by unweighted parity
  and a case of a missed forbidden constraint.
* Try to keep 23 binary splits by traversing the clipped
  input in axis order. Compare to the free 24-level axis
  bound. Charge the actual number of smaller-child visits
  and allow 60 seconds beyond the earlier annual setup
  for drawing and checking labels, including forbidden
  positions. Require the support and membership checks to
  use only the axes, integer bounds and the small list of
  perfect powers. No physical-size primality tests or new
  survivor labels. Aim for under two M4 CPU seconds. Report
  a query requirement, with no saving unless the aggregate
  itself can be evaluated.

### Additional controls before the probability and rank runs

The divisor enumeration found 78 cells, all squares, with
31 shared squarefree kernels and 43 touched vertices per
side. There are at most six touched neighbors at a vertex.
Check an alternative rank-six probe. Uniformly assign the
31 active kernels to the nine projective lines over the
field of eight elements with sizes \(4,4,4,4,3,3,3,3,3\).
At each touched vertex independently sample a vector uniformly
on its assigned line, including zero. Give other vertices
uniform vectors in the whole plane. Use the trace of the
determinant. Test whether three probes suffice given that
two distinct active kernels collide with probability
\(78/930\). Compare with independent line draws and with
a control that reuses the same scalar at all rows of a
kernel. Use the two-element field for direct tiny tests.
Include the fact that first-strike cells may be repeated
but always have ordinary parity zero.

Measure separately the cost of the **clipping operation**.
Compute the rank of the Boolean interval matrix over the
binary field in two ways, by its row endpoint graph and
by binary elimination, keeping every x interval. Require
agreement on all small instances as well. Compare with the
sum of rounded individual row capacities and with the rank
of several fully weighted matrices. The rank six hypothesis
is for the weights before clipping. A full unweighted
rectangular reader needs to handle the interval explicitly.
Record a bound on the number of raw axis products of two
binary masks needed to implement one clipped query by XOR.

## Removing the sieve bitmap

For \(X=(2^{48}xy)^{2^{21}}\) and \(N=X^2+1\), an odd
ordinary count requires \(N=qY^2\) with q prime. The
[unit bound](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
excludes every \(q<2^{32}\) as this unique odd-exponent
prime, while the [two orbit scans](gfn_theta_raw_square.md#exact-coverage)
exclude all squares at these primes. Thus every one of
the 908,282 known first strikes has ordinary parity zero.
Its weight is immaterial. We can work on the clipped product
before sieve or deduplication and charge the [survivor-only
square risk](gfn_theta_strip.md#conditional-risk-and-price)
once per distinct surviving product.

The [driver](gfn_theta_product_mask.py) lists every perfect
power in the strip and matches its divisors to both axes.
It independently groups the y values by squarefree kernel
and checks higher powers directly against the x axis. The
two lists agree on 78 forbidden cells at 70 distinct
products, all of maximal exponent two. Products represented
once, twice and three times number 63, 6 and 1 respectively.
There are 43 affected row indices and 43 affected column
indices, sharing 31 squarefree kernels. A row and column
with the same kernel always give a square. Thus there is
no eligible edge within a connected component of forbidden
edges. The maximum forbidden degree is six on each side.

Fix the support of eligible ordinary marks before drawing
weights. Repeated representations of one D may mark several
cells. No independence of their statuses enters. Count a
hit only when a candidate passes the deterministic proof
and replay. The existence probability uses the complete
[6,151,504-row mean](gfn_theta_full_mean.md#repricing-the-signed-gates).

## Binary ranks before clipping

For independent uniform b-bit row labels let a column draw
a uniform vector orthogonal to the labels on its forbidden
rows. Use dot products for weights. In a column with a
mark, the sum of marked row vectors is uniform and independent
of the forbidden span. Its chance of lying in that span
is at most \(2^{d-b}\) when at most d rows are forbidden.
Outside the span the column parity is conditionally fair,
independent of all other columns given the row labels.
This proves the asserted minimum. At d equal to six the
bound allows three probes at b equal to nine and four at
eight.

For the smaller determinant mask take independent scalars
at all active vertices on their assigned projective lines,
and independent full vectors at free vertices. The trace
of the determinant over the eight-element field is a binary
bilinear pairing in six coordinates. A forbidden cell uses
equal lines, so gives zero. For any marked cell, two active
kernels are different and have probability \(78/930\) of
taking the same line in the balanced assignment. On distinct
lines the restriction to just these two vertices has binary
rank three by the nondegenerate field trace pairing. If
either vertex is free, one can always restrict it to a
different line. Thus the whole masked sum has bilinear
rank at least three on this event, even with duplicates.
For a rank-r binary bilinear form and two independent
uniform inputs, the first input yields a nonzero functional
with probability \(1-2^{-r}\), then the second is fair.
The odd-probe probability is at least
\[
 (1-78/930)\frac7{16}=.4008064516129\ldots .
\]
Independent uniform lines would give \(8/9\) instead of
\(1-78/930\), insufficient for the three-probe guarantee.

The 3,860 small orthogonal assignments passed. Moving a
forbidden constraint failed 1,416 times. On 992 binary
line controls the worst probability was one quarter as
predicted, and reuse of a scalar across a kernel missed
three entire supports. Equal weights on two representations
can cancel both.

## What the clipping operation costs

There are 3,700 rows and 2,926 columns. On each x, binary
search the sorted y axis for the two interval endpoints
\([a_x,b_x)\) imposed by the product bounds. This sums to
7,342,047 positions. Rounding each row independently up to
the next power of two would require 11,114,496 slots.
The [independent mask audit](gfn_theta_product_mask_audit.md#two-paid-probes-and-a-third-search)
instead counts positive weights by prefix tables on at
most 32 labels. It proves the 24-call variant below.

To see the charge from the intervals themselves, take the
successive differences of each row, including the final
step to zero. This injective binary map gives an edge
between the two endpoints. Incidence rank equals the number
of vertices less the number of connected components, counting
isolated vertices. A spanning forest has independent edges
by leaf removal and generates every other edge on its paths.
On the actual grid the binary rank is **2,366**. Direct
elimination and the graph rule agree here and on 13,879
tiny interval matrices. The three rank-six masks drawn with
Random(20261221) have ranks 2,523, 2,522 and 2,537 after
clipping, with 3,591,584, 3,612,131 and 3,608,161 ones.
The minimum number of binary rectangle indicators whose
XOR equals a matrix on *all* entries equals its binary rank,
by matrix factorization and subadditivity. This prices that
particular implementation. A reader native to clipped
boundaries can operate differently.

## Calls, modeled prices and reproduction

With three full independent determinant probes and direct
lexicographic splitting, there are at most \(3+23=26\)
calls. A half-open subinterval in lexicographic order uses
whole rows and at most two partial rows, keeping the clip.
Asking for the smaller half makes the entire search cost
at most \(4\cdot7342047-1=29368187\) visits with direct
enumeration, including repeated reads. The .99 net floor
is .503834702748 before the optional weight-count cutoff,
with 11.607751 slower days per call. This includes one
proof, eight retries, independent verification, 60 additional
seconds, bounded draws and the .0040042001 execution risk.

The [five-coordinate refinement](gfn_theta_product_mask_audit.md#using-only-five-binary-coordinates)
achieves \(45/112\) per probe by random transposition and
separate treatment of the largest kernel. It uses the
unqueried last mask as a fallback after two even answers.
The event of three even answers is charged in full. With
a bounded weight count it requires 25 calls at rank five
or **24 calls** allowing one extra partial row at rank six,
always before clipping. The respective .99 floors for the
determinant and five-coordinate variants after all three
overflow charges exceed .503834363749 and .504515718205.
The 24-call slower limit is 1,086,485.524 seconds per
answer. None of these bounds prices a working evaluator.
The high cost of clipping motivates using an entire
[shift-44 rectangle](gfn_rectangle.md#census-and-proof).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_theta_product_mask.py
~~~

Two runs and three preliminary panel checks, including a
missing FLINT divisor-list method replaced by prime-power
expansion, used 2.33 CPU / 2.71 elapsed seconds, peak
76,840,960 bytes. The first complete run used 1.12 CPU
seconds and the regression replay 1.01. The two-second
target was exceeded by .33 CPU seconds. The inventory and
three mask constructions themselves took .369 to .408
M4 CPU seconds. No GPU, cloud or new survivor labels.
