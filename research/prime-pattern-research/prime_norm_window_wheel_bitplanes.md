# Binary planes at arbitrary heights on the joint draw

## Protocol · December 20, 2026

The [global ranking bound](prime_norm_window_wheel_globalrank.md)
leaves the middle bits open. Test whether a predictor can
use the bits of the 9,834,280 labels at any twelve binary
positions, including positions identified adaptively from
the answers. Each query gets the bit in **every label**.
Keep the original unsqueezed law, slope and all 20 shifted
wheel restrictions. Compare the expected prime yield of
a fixed top list with uniform selection at the same size.
Target an enrichment ceiling of 1.000000003011 under
Dirichlet GRH, with the same .50 necessary count. Include
a separate control on any additional computations depending
on the current labels. Estimate the data cost of extracting
the planes before considering a fitted model.

1. Write \(N=N_*+9\cdot2^h l,\ h=110730966\).
   Test the prime-researcher's suggestion that an additive
   character on \(l\bmod 2^t\) can be lifted to the
   multiplicative characters on the original low coset
   with coefficient sum at most \(2^{(t-h)_+/2}\).
   Check by an independent transform, including imprimitive
   frequencies and the point where exact linearization
   fails. Use an actual per-character prime-sum estimate.
2. On each interval between cyclic wraps, represent one
   plane as a partition by residue intervals with at most
   18 changes per candidate per period. Choose where to
   split observed planes between an additive Fourier mask
   and ordinary intervals. Optimize the gap against
   adversarially placed heights. Compare 11, 12 and 13
   planes, all-low and all-high controls. Include degree
   one million polynomial scores after the plane queries,
   fixed ties, singleton decisions and any dependence
   of later queries on earlier planes. Check both prime
   counts and actual selected mass. Reject if the worst
   proven allowance for twelve planes fails.
3. Pay for the simultaneous wheel by even and odd
   Bonferroni truncation at orders 256 and 255. Compare
   raw and prime residue laws separately. Test all
   shifted masks on small wheels and negative controls
   using the same density in both calculations and
   using one full-frequency additive transform beyond
   the linearization threshold without expanding it.
4. On small cases use radix-two heights up to eight
   for the full character calculations, compare exact
   partitions against direct wrapped bits, run all
   small gap lists, and include an adaptive feature
   selection with a frozen tie rule. Check short and
   empty intervals and charge repeated selections.
   Use one low-priority offline M4 thread with a target
   under two CPU seconds. No accelerator, cloud, training,
   full candidates or inferred physical throughput.

## Result

Under Dirichlet GRH, **twelve adaptively chosen binary
planes** across all 9,834,280 labels give at most
**1.000000003011×** the expected prime yield of uniform
selection at matched list size. This includes inspecting
middle bits, choosing the next height using all prior
answers, then sorting by polynomials of total degree
one million in all the labels with coefficients chosen
from those answers. Use fixed tie order. There is no
assumption of independence among primality indicators.
The necessary fixed list size for .50 remains 3,730,208
positions. The argument allows the full 20-panel wheel.

### From coordinates to additive and multiplicative characters

Use the [joint cyclic draw](prime_norm_window_wheel_globalrank.md)
with the original \(k=0\), \(X=T^2=2^{332192808}\).
Fix the slope, relative offsets and independent coins.
**Before** the 20 wheel constraints the reference label is
\[
 N=N_*+Q l,\qquad Q=72B=9\cdot2^h,\qquad
 0\le l<L,\qquad 2^{b-1}<L<2^b,
\]
where \(h=110730966,\ b=221461835,\ L=V^2PJ'/B\).
The residue \(N_*\) is coprime to \(Q\).
On each of at most \(n=9834280\) joint wrap intervals
all labels are \(N_*+Q(l+c_i)\) with fixed integer
\(c_i\), including any subtraction of \(L\).
Bits strictly below \(h\) are fixed. The bit at
zero-based height \(h+t-1\) is determined by the half
of the period \(2^t\) containing
\(\lfloor N_*/2^h\rfloor+9(l+c_i)\bmod 2^t\).

At one requested height the simultaneous answer is
constant between at most \(18n\) changes in one full
period of \(l\). Include the left edge to get fewer
than \(2^{28}\) pieces. Refine even a repeated answer
into its separate intervals. Each low transcript is
therefore an intersection of at most twelve periodic
interval predicates. One such predicate has normalized
additive Fourier coefficient sum at most
\(2+\log(2^t)<2^{28}\) for \(t\le b\), by the geometric
sum bound \(1/(2\min(j,2^t-j))\) off zero. Passing
to a longer dyadic period preserves this sum.
Convolution multiplies the bounds. This step must
precede the multiplicative lift.

For the latter, consider the units modulo \(Q2^t\)
and the fiber \(N=N_*\bmod Q\) of size \(2^t\).
Extend the function \(\exp(2\pi i z l/2^t)\) by
zero outside this fiber. Set \(r=(t-h)_+\).
Multiplication by any \(1+Q2^r u\) sends the index to
\[
 l+2^r N_*u+Q2^r l u
       = l+2^r N_*u \pmod{2^t}.
\]
Thus the extended function is an eigenfunction for
translation by a subgroup of size \(2^{t-r}\).
Only characters with the matching restriction occur.
There are at most \(\varphi(Q2^t)/2^{t-r}\) of these.
The squared coefficient sum is \(2^t/\varphi(Q2^t)\)
by Parseval. The absolute coefficient sum is therefore
at most \(2^{r/2}\) by Cauchy–Schwarz. This argument,
due to the prime-researcher, charges the largest low
height once for the entire additive product. The case
\(t=0\) gives the original fiber indicator.

### Splitting the adaptive queries

On each wrap interval branch on the resulting residue
interval at every question. There are at most
\(2^{28m}\) transcript paths for \(m\) planes. No
future height is assumed known at an earlier node.
Analyze each completed path separately. Clip its
heights to \([h,b]\) and sort, retaining repeats.
Use extra endpoints \(t_0=h,\ t_{m+1}=b\). A bit
with original parameter below \(h\) can be treated
as low, and one above \(b\) as high. At a positive
gap these choices are automatic. Let \(A=b-h\).

Split after \(j\) heights. The multiplicative cost
exponent is \((t_j-h)/2\) beyond the additive product.
The high predicate is a union of ordinary intervals
in the reference index. There are at most
\(2^{33+b-t_{j+1}}\) runs, since each plane has at
most \(18n\) changes per full period plus a boundary
period, and \(m\le13\). This counts even the highest
bits. The [polynomial ranking argument](prime_norm_window_wheel_globalrank.md)
permits another \(2^{67}\) factor in runs, including
singletons at roots. Any other current-label computation
must meet the same final run allowance for each path.

For some \(j\) the combined exponent satisfies
\[
 c_j=(t_j-h)/2+b-t_{j+1}
 \le A/2-\sigma_m,\qquad
 \sigma_m=\frac{A}{2(2^{m+1}-1)}.
\]
Otherwise \(x_j=t_j-h\) would satisfy
\(x_{j+1}<A/2+\sigma_m+x_j/2\) throughout. Iteration
from zero contradicts \(x_{m+1}=A\).
The chosen gap also has \(t_{j+1}-t_j\ge2\sigma_m\).
With no middle heights the low or high endpoint alone
costs zero beyond the fixed factors. Charging a full
linearization through \(b\) without splitting would
already use \(A/2\), exceeding the available exponent.

### Per-character estimate

For a consecutive index interval \([l_0,l_1)\) use
physical endpoints \(N_*+Ql_j-1/2\), lying in
\([X,2X]\). The length is exactly \(Q(l_1-l_0)\).
For any Dirichlet character used here, the sum on
primes in this interval with weight \(\log p\)
differs from its principal length term by less than
\(2^{80}\sqrt X\) under Dirichlet GRH. This is a
character estimate, stronger for the present purpose
than summing separate errors over residue classes.

To verify the constant, smooth the interval on the
log scale by averaging multiplicative shifts of log
length \(\eta=1/(32X)\). Endpoints move by less than
a quarter, preserving all integer values and changing
the integral by less than one. In the [smoothed explicit
formula](prime_norm_window_gap.md), the transform on
\(\Re s=1/2\) is bounded by
\(12\sqrt X\min(1/|s|,1/(\eta|s|^2))\).
The conductor divides \(Q2^t d\) with \(d\) a product
of at most 256 wheel primes, so \(\log(Q2^td)<2^{29}\).
The completed logarithmic derivative bound there gives
at most \(8Y(2^{29}+\log(2Y))\) zeros through
height \(Y\ge1\). For the central band and each
doubling band through \(1/\eta\) charge
\(2^{40}\sqrt X\). There are fewer than \(2^{29}\)
such bands. The remaining bands cost at most
\(2^{41}(1+j)2^{-j}\sqrt X\) each, \(j\ge0\).
Trivial zeros contribute below four by the support
away from zero. Removing the inducing prime powers
costs below \(2^{60}\) and all higher prime powers
below \(\sqrt{2X}\log(2X)\) by grouping bases.
These bounds fit the stated allowance. The earlier
[contour justification](prime_norm_window_depths.md)
applies to the two factors of inverse frequency.

### Simultaneous wheel and matched mass

At each wheel prime \(p\) let \(v_p\) be the number
of distinct forbidden residues of the reference, one
of them zero. Use \(G=P/\varphi(P)<10.289\) and
\(u=\prod_{p\mid P}(p-v_p)/(p-1)\). As in the
[shifted wheel calculation](prime_norm_window_wheel_globalrank.md),
average the entire raw calculation over uniform offsets
and multiply by \(G^{20}<2^{70}\) for the conditioned
law. Impossible offsets contribute zero. The predictor
may depend on the offsets and slope. Its dependence
on the reference itself must be via the charged rules,
including any dependence on its wheel residue.

For counting accepted raw indices exclude all \(v_p\)
residues. For counting selected primes exclude only the
\(v_p-1\) nonzero residues, as primes here exceed the
wheel. At each input, truncate inclusion-exclusion at
255 and 256 to bracket its indicator. For a fixed
intersection of excluded residues the odd modulus
\(d\mid P\) is coprime to \(Q2^t\). In the raw count
the density is \(1/d\). For the prime sum a nonzero
residue at every component gives a unit-class
indicator with multiplicative Fourier coefficient
sum one and principal coefficient \(1/\varphi(d)\).
For a low predicate of mean \(\lambda\) its principal
coefficient on the even and three part is
\(\lambda/\varphi(Q)=3\lambda/Q\). Hence the full
wheel main densities per index, including the
interval-length conversion, are
\[
 \lambda\prod(1-v_p/p)=\lambda u/G,\qquad
 3\lambda\prod(1-(v_p-1)/(p-1))=3\lambda u .
\]
The latter is a logarithmically weighted prime density.
Their ratio is \(3G\) where positive. In raw counting
each fixed odd condition costs at most \(2^t\) in
rounding discrepancy, one per low residue by CRT.

Both sums of local exclusion probabilities are
bounded by \(20\log G<47\), since
\((v_p-1)/(p-1)\le v_p/p\). The width of either
main-term bracket is at most \(47^{256}/256!<2^{-250}\)
times its unfiltered measure. The path representation
is nonnegative at this stage. When the split depends
on the leaf, the sum of the low-density times high
interval lengths still needs justification. For a
single reference, omit the wheel and apply the same
raw CRT rounding to every path at \(d=1\). True paths
partition the selected indices, so their total
surrogate measure is at most \(L\) plus the summed
rounding bound below. Thus the tail is charged once
up to that small error. Taking a separate tail for
every signed character term would be invalid.

### Physical inequalities and controls

The [wheel census](quadratic_heath.md) gives fewer
than \(2^{21}\) primes. There are fewer than
\(\sum_{j=0}^{256}\binom{2^{21}}j20^j<2^{4800}\)
signed intersections. Put
\(C_m=24+28m+33+67+4800+70+24\), charging wrap
pieces, paths, high changes, polynomial runs,
wheel terms, conditioning and all positions.
After dividing by \(L>2^{b-1}\), the margins in
bits for the summed prime and raw arithmetic errors are
\[
 b-1-166096404-80-(A/2-\sigma_m)-C_m-28m,
 \qquad 2\sigma_m-1-C_m.
\]

| Planes | Saved exponent \(\sigma_m\) | Prime margin | Raw margin |
|---:|---:|---:|---:|
| 1 | 18455144.83 | 18449986.33 | 36905242.66 |
| 11 | 13520.25 | 7801.75 | 21713.51 |
| 12 | 6759.30 | 984.80 | 8163.60 |
| 13 | 3379.44 | −2451.06 | 1375.89 |

At twelve, including both wheel tails, the difference
between expected log-weighted selected prime count
and \(3G\) times expected selected count is below
\(2^{-150}\) on the ideal law. Divide by
\(\log X\) and \(\log(2X)\) for the two bounds.
The [earlier comparison](prime_norm_window_wheel_globalrank.md)
then applies with the same finite-seed and collision
charges. The ratio for at least one expected selection
uses the same \(G\) on both sides and
\(\log(2X)/\log X=1+1/332192808\). The negative
13-plane margin is a limit of this proof.

The [replay](prime_norm_window_wheel_bitplanes.py)
checked 3,570 spectra by a transform on the cyclic
fiber, including 105 inverse transforms. A single
linear phase failed on all 21 first-frequency
examples beyond the threshold. All 2,432 adaptive
comparisons matched direct wrapped labels, including
1,278 backward queries and 1,413 ties. There were
288 raw CRT checks, 81 shifted wheels with unequal
raw and prime main densities, and 16,383 gap lists.
The adaptive test grants all prior answers at each
step and fixes ties by position.

Twelve full answers contain 118,011,360 bits or
14,751,420 packed bytes. A one-byte gather per
position per height requests 118,011,360 bytes,
before materialization, addressing and ranking.
A synthetic Python loop took 4,792,000 CPU ns on
147,456 supplied byte reads. The full reader would
also have to form the accessed bits and pay for
carries in every label. Granting free extraction
already gives the upper bound, so this loop is
only a cost control.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_bitplanes.py
~~~

One M4 thread took .65 CPU and .66 wall seconds,
peak 17,580,032 bytes. No GPU, cloud or production
labels. The prime-researcher checked the split,
subgroup argument and separate residue laws. The
wheel through \(2^{25}\), common GRH supply above
\(2^{221461835-27}\) per rank, 75 reserve days,
4,999,095.757407 projected seconds for guarded proof
and independent replay and the previous setup and
execution losses apply. The full reader would have
19,682,996.541249 seconds. The [direct .50 model](prime_norm_window_queueprice.md)
still projects about 138,000 years on one T4 with
a concurrent M4 thread. Next test a square-root
charge for the number of high intervals by bounding
the Mellin transform on all zeros jointly.
