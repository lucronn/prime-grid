# Can nearby coordinates share a prime-marker calculation?

## Protocol · 2026-12-19

Keep the [physical row and both inert bands](prime_scalar_bands.md),
including its two sampling laws, full primorial and both phases.
Use the parity of the positive odd norm representations as the
independent reference on reduced inputs. Compare the exact difference
of consecutive weighted floors to contracting the slot index first.
The target is the whole field word at the existing fixed order.
There is no fit, holdout search or change to the candidate law.

Test two proposed savings. First, combine all contributions in each
short interval of the smaller coordinate before emitting anything.
Include the aligned high row, where the true parity is known to be zero.
Test whether local cancellation or discarding low address bits evades
the [complete-output price](prime_scalar_output.md). For each accepted
physical draw bound the probability of any low hit at or above
\(2^{16384}\) having a second low or high hit within \(2^{128}\),
including repeats. Allow the whole moving low cutoff. Count only one
unsigned bin ID for each nonzero bin of width \(2^{128}\), charging
zero for the phase, delimiters and all other costs. Reject this
explicit list strategy if the chance of overrunning the entire
17,645,511 seconds at 320 GB/s exceeds one half.

Second, try common affine approximations to the floor arguments
on intervals, allowing integer wrapping and exceptional corrections.
Ask for error at most 1/32 modulo one, even for one endpoint of a
single slot. In the window \([2^{8192},2^{8192}+2^{2048})\)
take triples \(n=1+18j,n+6,n+12\) coprime to \(ms\).
Predict that a positive fraction cannot share any line by the second
difference test. Bound the probability over accepted anchors at each
slope, allowing the partition and all lines to adapt to the draw.
Count the required internal cuts plus individually corrected points.
Also check if this window has any true contributions. Reject a
method requiring more than \(2^{80}\) explicit events, even allowing
one bit per event and no other costs. A strategy certifying a whole
empty region without approximating the individual arguments needs a
different test.

### Small arithmetic controls fixed before the replay

* Use \(l=3,7,15\), \(s\) the least common multiple of 96 and the
  primorial through \(l+1\), times \(1,5,11,17\). Use the first
  16 anchors \(31\bmod96\) with \(l^2<A<s\) coprime to the base
  wheel, or all available. Include shared factors of \(A,s\).
  Compare every low word with positive odd norm counts and contract
  the true moving cut. Record cancellations before and after bins
  of widths 1, 4, 16 and 64. Test dropping the moving cut.
* For each of the straight and reversed second assignments use
  \(l=3\), guard primes 11, 17, 23 in that order, base modulus 96.
  Enumerate the first four legal positive slopes above the CRT
  residue and all legal anchors in their first period below the
  slope. Extend through eight slopes if needed for four accepted
  rows. Check both low and high words against the independent norm
  counts on the first four accepted rows, and test dropping the
  assigned guard prime from permitted high coordinates. For all
  three slots check the upper cut and the empty interval around
  \(s\). Contrast adding a true zero band with adding the aligned
  rational series from the [earlier replay](prime_scalar_bands.py).
* On \(m=30,210,\ s=m,11m\) enumerate triples starting at
  \(1\bmod18\) from 19 to 300, discarding those sharing a prime
  with \(ms\). Check the first and second circular differences
  at \(A=1+ma,\ 0\le a<257\), and both consecutive endpoints.
  Compare the best line through three points with the 1/32
  threshold, including integer wraps. For the first four retained
  triples per panel count all compatible residue pairs by rounding
  the one-dimensional residue intervals, including common primes.
  Check the product bounds and a negative control that assumes
  independence. Also check the physical inequalities by integer
  and rational comparisons, without constructing target-size
  inputs. Run low-priority, one local CPU thread only.

### Stronger test after contraction · registered before the first run

Try predicting the already contracted field value of each endpoint
using two affine functions for intercept and slot increment, followed
by the exact weighted floor operation. Allow unrestricted real slopes,
separate lines for the endpoints and free choice after seeing the
draw. The approximation now needs only the right **field value**,
with no tolerance on any argument. The paired difference alone could
be zero on an entire interval even if both endpoint values are hard.

Let \(q=24,\ h=\prod_{p\le24}p\). Take the first \(2^{70000}\)
successive \(j\) with \(n_r=1+h(qj+r)\ge 2^{3000000}\)
for all \(0\le r<q\). Retain tuples with all entries free
of primes through \(2^{100}\). Test whether the following event
forces many breaks or corrections, at both primitive phases.
For each \(n=n_r\) require
\[
 \frac{1}{4l}\le\frac{s\bmod n}{n}<\frac{1}{2l},\qquad
 \frac78\le\frac{(A-e)\bmod n}{n}<1 .
\]
Discard nonunits of \(s\). The event gives one wrap per coordinate
and hence one of many distinct suffixes. Bound the number of possible
outputs of the four-parameter line family by its hyperplane regions.
Use the actual random slope and anchor laws, second moments and
finite endpoints, and condition on guard acceptance. Reject a
representation needing more than \(2^{80}\) explicit cuts and
corrections. Check the dependence between these events.

Replay suffixes at orders 3, 7 and 15 on all denominators from
\(4l+1\) through \(12l\) and both primitive phases when distinct.
Enumerate the proposed strips over all increments and residues,
checking the wrap index, suffix uniqueness and largest atom.
Test the outside-strip control allowing a second wrap. At the
physical order check suffix injectivity by field order. Check the
hyperplane count on the four-dimensional grid of multiples of
\(1/4\) in \([0,1)\), including boundary inputs, at toy orders
3 and 7 on four consecutive indices. Check all asymptotic constants
using inequalities in small numbers or their binary exponents.

Also allow coordinates numbered by their rank after the wheel and
slope gcd filter. These coordinates need not be equally spaced. The
predictor can include a fixed additive field template depending on
the slope and endpoint, chosen independently of the fresh anchor.
Test how many matching positions are allowed by the pattern bound
before requiring an exception. For shared factors compare a second
calculation of the small three-point joint counts against a direct
CRT product grid on small odd moduli through 41. If a small panel
contains fewer than four triples, extend just that pair comparison
to the first four eligible starts without changing the first panel.

For a stricter control within the registered increment strip,
retain only \([1/(4l),9/(32l))\). This makes the largest conditional
suffix probability smaller. Include up to three separately fitted
affine pieces with arbitrary cut locations within each 24-entry
tuple. Use the whole original strip in the exhaustive small tests.
Check the restricted-strip upper endpoint and the full grid bound
independently of the small measurements.

## Contracting the slots

Write \(M_i=A+is,\ M'_i=A+s^2+is\). For either starting point \(B\)
and \(L_i=B+is\), the [norm parity](prime_scalar_boundary.md) on
slot \(i\) equals
\[
 \sum_{n^2<L_i}
 \left(\left\lfloor L_i/n\right\rfloor-
       \left\lfloor(L_i-1)/n\right\rfloor\right)\pmod2.
\]
The two arguments are consecutive integers before division. Since
\(L_i=3\bmod4\) it cannot be a square. For fixed \(n\) start at
\(h=\max(0,1+\lfloor(n^2-B)/s\rfloor)\). Write \(g=(n,s),q=n/g\).
If \(g\nmid B\) or \(h\ge l\) there is no contribution. Otherwise
the remaining positions satisfy one progression
\(i=-(B/g)(s/g)^{-1}\bmod q\), with every position allowed at
\(q=1\). On any hit all primes of \(n\) exceed \(l+1\). Hence for
\(q>1\) there is at most one position. For \(q=1\) the total at
either primitive phase is \((T^h+1)/(1+T)\). In particular \(n=1\)
drops out of both field values. This is the full-wheel version of
the [earlier progression](prime_row_lambert.md).

The high cutoff is exactly \(s+\lfloor i/2\rfloor\), by squaring
and \(l^2<A<s\). At \(s+e\) up to that cutoff the remainder is
\(A-e(i-e)>0\). At \(s-e,\ e>0\) the remainder is \(A+e(i+e)\)
while \(e(e+i+1)<s-A\). These intervals are empty. The true high
word vanishes by the inert guards. The aligned rational series
instead gives \(P_i+[i>0]\) there by the
[boundary identity](prime_scalar_depth.md). Adding the latter
requires the very low bits being sought.

## Local isolation and traffic

Take \(V=2^{16384}, W=2^{128}, U=2^{H/2}, K=2^{400}U\).
At a fixed legal slope and a uniform raw anchor, count a low hit
\(V\le n\le U\) and another hit in either band at
\(n'=n\pm h,\ 1\le h\le W\). Low coordinates are coprime to \(m\).
For an accepted high slot the only possible prime of \(m\) in
\(n'\) is its assigned guard, and it occurs at most once. Thus one
may impose the congruence for \(n'/p\), taking \(p=1\) if no guard
divides it. This \(p\) is determined by \(n'\) and the slot, and
\(p<2^{27}\). The two conditions on the anchor have combined
density at most
\[
 \frac{p(n,n'/p)}{nn'}\le \frac{2\cdot2^{27}h}{n^2}
\]
plus \(1/K\) from the finite interval. Here \((n,n'/p)\mid h\).
The restrictions used to count accepted hits can be imposed before
dividing the raw bound by the minimum acceptance .803. Sum both
signs, both bands and all \(l^2\) pairs of positions. The raw cost
is at most
\[
 4l^2\left(\frac{2^{27}W(W+1)}{V-1}+\frac W{2^{400}}\right).
\]

At \(n'=n\), separate hits require \(n\) to divide a nonzero
difference \(D=(j-i)s\) or \(D=s(s+j-i)\). In either case
\(|D|<2^{2H}\). The raw sum of \(1/n+1/K\) is at most
\[
 V^{-1/8}\prod_{\substack{p\mid D\\p>l+1}}
           (1-p^{-7/8})^{-1}+2^{-400}
 < 2^{-2048+370}+2^{-400}.
\]
There are fewer than \(2^{25}\) such primes and their individual
powers \(p^{-7/8}<2^{-18}\), giving log product below 256.
After \(2l^2\) choices and conditioning, both risks together are
below **\(2^{-227}\)**. This holds without assuming that the row
contains a prime. It includes neighbors beyond the largest allowed
low coordinate when those neighbors are high hits.

The [list bound](prime_scalar_output.md) gives probability above
.50887 of more than 18 million seconds for the sum of the base-two
logs of the counted low coordinates alone. The conditional expected
weight below \(V\) is at most
\[
 l\cdot16384(1+16384\log2+2^{-400})/.803
 <4.86\cdot10^{14}\ \text{bits}.
\]
At 320 GB/s, the chance this part costs over 200,000 seconds is
below .000950 by Markov. Every remaining isolated coordinate
contributes a nonzero bin, also after adding the true high word.
Its unsigned ID \(\lfloor n/W\rfloor\) has bit length at least
\((127/128)\log_2 n\). Since \(17800000\cdot127/128>17645511\),
the overrun probability exceeds **.50792**. Under Dirichlet GRH
the previous stopped-success argument gives an upper bound .34156.
This prices explicit bin IDs. It leaves room for streaming just a
subtotal or using bins whose IDs need far fewer bits.

## Affine accuracy on the actual wheel

Put \(Q=ms\). In the registered interval take disjoint triples
\(n,n+6,n+12\) with \(n=1\bmod18\) and \((P,Q)=1\), where
\(P=n(n+6)(n+12)\). They have pairwise coprime entries. Write
\(\rho=\varphi(Q)/Q>1/38\) by the [wheel bound](prime_scalar_output.md).
At each \(p\ge5\) dividing \(Q\) avoid three classes. The product
density is
\[
 (3\rho)^3\prod_{p\mid Q,\ p\ge5}
       \left(1-\frac{3p-1}{(p-1)^3}\right)>.00028184 .
\]
The first factors are \(25/32,49/54\). The remaining defects
sum to at most \(.8\sum_{k\ge5}k^{-2}\le.192\), using \(p=2k+1\).
The mass \(\sum 3/p\le3\log(38/3)<8\), excluding 2 and 3.
Bonferroni through order 47 loses at most \(8^{48}/48!<2^{-48}\)
and at most \(48\cdot2^{31\cdot47}\) starts from finite endpoints,
since \(Q<2^{3H/2}\). Thus there are \(N>2^{2032}\) triples.
Additionally imposing \(5\mid n+4,\ 7\mid n+10\) leaves more
than \(2^{2029}\) triples, losing a factor eight in the main term.
Those three entries are consecutive in the filtered list, as every
intervening integer is divisible by 2, 3, 5 or 7.

For either endpoint \(L=A+is-e\) the circular second difference
is \(72L/P\bmod1\). If its distance from an integer exceeds \(1/8\)
no affine fit on the triple can have all errors at most \(1/32\)
modulo one. This test is exact for one triple. Distribute the
centered second difference as errors proportional to \((1,-1,1)\)
after shifting the last lift by the nearest integer. The resulting
maximum error is a quarter of the distance.

Let \(Y_P\) indicate a failed fit. On a full period it has mean
\(3/4\) up to \(1/P\). For different triples,
\(g=(P,P')<2^{18432}\) by the nine nonzero coordinate differences.
Conditioning on the shared residue modulo \(g\) leaves independent
refined grids. The centered cross moment about \(3/4\) has absolute
value at most \(g^2/(PP')<2^{-12288}\). On the actual anchor
interval add at most \(2^{49158}/K\) per pair, and the diagonal
second moment is below .188. Thus after conditioning on acceptance,
\[
 E\left[\left(N^{-1}\sum_P Y_P-3/4\right)^2\right]<1/(4N).
\]
With failure below \(2^{-1010}\) over both endpoints, all slots
and four reads, at least \((.75-2^{-500})N\) disjoint triples per
fit force a cut or an exceptional coordinate. The smaller consecutive
subfamily gives the same result for lines in filtered rank with
failure below \(2^{-1007}\). Fits may be chosen after the draw.

The probability of even one low hit anywhere in this interval or
one high hit on its wheel units is below \(2^{-6120}\) per read
by summing \(1/n+1/K\) with the acceptance cost. Errors required
by the separate smooth approximations need not be errors of the
joint difference. The [contracted test](prime_scalar_contracted.md)
removes the approximation tolerance and treats field values directly.

## Reduced results and reproduction

The [interval replay](prime_scalar_intervals.py) matched positive
norm parities on 1,507 labels in 161 rows, six with a common factor
of anchor and slope. Of 234,593 odd coordinates tested, 1,470 proper
coordinates accounted for 1,502 hits. Ignoring the moving cutoff
changed 108 rows. Across 289 phases the nonzero bin counts at
widths 1, 4, 16 and 64 were 2,858, 2,686, 2,232 and 1,589.
The small examples do have local collisions.

Straight guards accepted 11 of 14 proposals, reversed guards eight
of ten. On four accepted rows per scheme the true high word was
zero throughout. Filtering out the assigned guard prime changed
two straight and three reversed high words. At width one, adding
the high band increased total occupied counts from 21 to 87 and
24 to 108 respectively. The signed boundary checks covered 24
slots and the aligned-series replay used one row per assignment.

Of 7,196 triple observations, 2,788 had no fit and 2,225 required
a wrap for the fit. Two panels provided fewer than four eligible
triples. Nine of 13 initial pairs and ten of 24 after extending the
pair comparison violated exact independence. The
[additional controls](prime_scalar_contracted.py) checked 190 small
complete joint grids. These are exact arithmetic checks.

Use the [same one-thread command](prime_scalar_lift.md) with
\(\texttt{prime_scalar_intervals.py}\) and
\(\texttt{prime_scalar_contracted.py}\). The two local M4 jobs
took 2.65 CPU seconds and 2.76 summed wall seconds with 53,297,152
bytes maximum RSS. No accelerator or cloud computation.
