# A prefix of survivors with one regular cube per parity query

## Protocol · December 20, 2026

The [shuffled block reader](prime_norm_window_wheel_parityblocks.md)
needs exact parity on arbitrary selected lists. Try to replace
every request, including all follow-ups, by one consecutive
raw interval of length \(4^j\) with only \(2^j\) translates
inside one cube over the binary field. Take the same
[two-coordinate draw](prime_norm_window_wheel_twooffsets.md)
and one proof with independent replay. Use the first \(K\)
live ranks in an initial raw interval of length \(H\) on
each of the 16 panels. Allow fewer than \(K\). Test whether
removing the shuffle and filling every interior strike is
possible without losing more than .1% of the conditional
calendar at the shuffled quote. Charge every repeated
address, partial block, reply, handling step and false
parity. Also price by raw terms and shifts. No service
price is established by counting translates.

1. Divide the raw interval into blocks of width \(B=4^d\).
   Clip at the end of the selected prefix and represent
   each partial length by base-four digits. On an odd block,
   divide into four quarters and query up to three in
   ascending live population. Infer the last parity on
   three even answers. Pay for a repeated live position
   every time. Charge an upper bound on all replies and
   total raw positions, including straddling a long dead gap.
   Use positions from an unused panel for an early hit.
   On the final panel recursively cap the current live
   length by half the remaining budget rounded up, then
   split the raw lengths into powers of four. Require at
   most \(16K\) touches, including all recovery, and at
   most one cube with no mask supplied per primitive parity.
2. Condition on a true prime, use the full joint law of
   first strikes through \(2^{36}\) from the
   [record calculation](prime_norm_window_wheel_earlymask.md)
   and bound expected \(\min(S,K)\) over the \(H\) raw
   candidates. Apply the reference rectangle calculation
   at every wide input. Pay one pair charge per raw pair,
   plus one per pair in the same raw block. Use the earlier
   second-order transfer for any odd nominal block. Require
   a separate debit for **every raw odd composite** even
   when it has an early strike. Compare the earlier Mertens
   interval, a tighter interval if proved, and the shuffled
   control on exactly the same survival interval. Hold
   the .002002 execution debit, proof quota and all original
   setup and raw-slot costs. Separately test skipping the
   early mask completely in a raw-work comparison.
3. At \(H=315000,315250,\ldots,342000\) and
   \(d=2,\ldots,8\), find the minimum \(K\) for the
   conservative .50 floor when possible. Check the
   predecessor and refine the winning \(H\) by every
   integer within 250. Test at 1 s per reply and report
   sensitivities at .01, 10 and 100 seconds. Charge 1 µs
   per selected position and another per raw position
   visited, one byte per raw position and reply at 320 GB/s,
   the entire early producer with the +1 µs offset and
   the previous reserve. Remove the shuffle tape, rereads
   of those bytes and the per-slot shuffle charge.
   Price a control with identical chronological blocks and
   a raw-only reader charging every position. For the no-mask
   control take \(315000\le H\le342000\), checking both sides
   of the minimum at each \(B\).
4. Exhaust small bitmaps, pairs and proof paths. Check
   first-anchor conditioning and finite ordered selections
   over complete sieve periods. Compare the predicted
   parity with literal coordinates, full series, and the
   cube representation on two disjoint ranges. Expose an
   early strike with odd norm parity, an over-budget last
   block without clipping, and a failure of an unsorted
   four-way descent. Preclude statistical transfer from
   these identity checks. Use one low-priority M4 thread,
   no production labels, fitting, cloud or GPU.

### Matched control after the first grid

On the full shuffled panel compare two estimates at 174
replies. First reuse the previous padding and search the
same nine padding choices at the sharpened survival endpoints.
Then apply the **same whole-record method** to uniform
sampling of up to \(K\) live slots from the full panel, with
no padding except to \(K\) when necessary. Bound its total
pair charge by the direct raw pair ceiling and also try the
two-anchor reciprocal live length squared if supported.
Check the same minimum and one smaller cap. In addition
check power-of-four paths with all possible marks at
length four, an initial partial cut within a long live
range, and an unsorted child. Charge both the new and old
reader at their own control costs. Verify the result with
a separate direct computation of the annual charges.

## Results

The query restriction is possible. At one second per reply,
use **325,977 raw ranks, 225,896 live slots and nominal
blocks of 1,024** in each of 16 panels. The conditional net
floor rises from .499998491914592 to **.500000000837184**
on adding the last slot per panel. The price of the regular
reader is .03284% below the best matched shuffle allowance
per live slot. This meets the .1% tolerance for regularity.
At a cost proportional to *raw width*, removing the early
sieve raises the allowable seconds per position by 3.53%.
The absolute price for computing the replies remains open.

### Filling the holes

Use the [original two-coordinate law](prime_norm_window_wheel_twooffsets.md)
with \(X=2^{332192808}\), \(D=2^{110730965}\),
\(P=\prod_{5\le p\le Y}p\) over primes, \(Y=2^{25}\).
Choose \(0\le c<P\) to make the labels 1 modulo \(P\).
For the two shifted coordinates \(v',t'\), write
\[
 N_i=X+1+D(3+18(c+P(v'+i(1+2t')))),\qquad 0\le i<2^{19}.
\]
Every fixed rank and slope has more than \(2^{173058861}\)
prime lifts on the wide intercept under Dirichlet GRH.
An early strike is a divisor in \((Y,2^{36}]\). All primes
are live. By the [norm parity criterion](prime_norm_window_strips.md)
the number of positive solutions of \(N_i=x^2+2y^2\) is odd
for primes. An odd composite count requires \(N_i=p'f^2\)
with \(p'\) prime and \(f>Y\). The
[full raw debit](prime_norm_window_wheel_twobands.md)
is already \(P_1=13404080092/10^{17}\) over all \(2^{23}\)
ranks. It covers odd composites inside the holes. The extra
repeat debit used by nonlinear count queries is redundant
for ordinary parity.

Stop before the first omitted live rank, or at \(H\).
Allow every strike before this stop in the raw sums. On the
complement of the full raw bad event the answers are exactly
the desired prime parities. By the
[cube identity](prime_norm_window_wheel_cantor.md) each
length \(4^j\) uses one binary coefficient with \(2^j\)
translated square series inside the cube, including when
the first rank is unaligned.

### Prime mass of a deterministic prefix

Use the ideal reference rectangles of side lengths \(R/2,T/2\)
from the two-coordinate law, with \(R=2^{173058804}\)
and \(T=R/2^{88}\). Fix one intercept lift giving a prime
at rank \(i\) in the common interior over the slope parameter.
The relative loss of interval length is at most \(2^{-68}\).
At each sieve prime divide by the unit anchor. The other
ranks remove distinct slope residues because the gaps are
smaller than each sieve prime. This reproduces the law of
independent uniform affine lines at the sieve primes
conditioned on \(i\) being live.

For the whole vector of first strikes use the
[signed expansion](prime_norm_window_wheel_earlymask.md)
with only the first residue digit and cutoff \(J=2^{20}\).
The mean number of striking primes is at most
\(\lambda=.37H\), since \(-\log\theta<.37\) for
\(\theta=\prod_{Y<p\le2^{36}}(1-1/p)\). With
\(\epsilon=2\cdot2^{36J}/(T/2)\) the joint error in
absolute mass is bounded by
\[
 \epsilon e^{2\lambda}+(2+\epsilon)(2e\lambda/J)^J
     <2^{-500000}.
\]
For the full panel comparison take \(J=2^{21}\) and use
\(2^{-50000}\). These errors and the common-interior loss
fit the subtraction in \(F=p_- -2^{-60}\), with \(p_\pm\)
the [wheel prime bounds](prime_norm_window_wheel_conditional.md).

For any live-dependent selector taking exactly \(\min(S,K)\)
of the \(S\) survivors, sum its inclusion probabilities in
the anchored laws. Selection implies survival, so the sum
is \(E_*\min(S,K)/\theta\) in the independent affine model.
Two ranks are independent for survival because the map to
the two values is invertible at every sieve prime. Thus
\(E_*S=H\theta,\ \operatorname{Var}_*S=H\theta(1-\theta)\).
Cauchy on \(|S-K|\) gives a selected prime mean at least
\(F L(\theta)\) on every reference rectangle, where
\[
 L(t)=\frac{Ht+K-\sqrt{(Ht-K)^2+Ht(1-t)}}{2t}.
\]
For \(0<U<H\), squaring with the positive sign gives
\(L(t)\ge U\) exactly when
\(K\ge tU+H(1-t)/(4(H-U))\). This is affine in \(t\),
so testing both ends of an enclosure suffices.

For \(A\) selected primes, with \(A_b\) in nominal block \(b\),
use \(1_{\exists b:\,A_b\ {\rm odd}}\ge
A-\binom A2-\sum_b\binom{A_b}2\). Charge every raw pair
and every within-block raw pair a second time. Put
\[
 C=(1+2^{-59})p_+^2
 \left[\binom H2+\lfloor H/B\rfloor\binom B2+
       \binom{H\bmod B}2\right].
\]
The [centered transfer](prime_norm_window_wheel_parityblocks.md)
applies to the indicator of an odd nominal block, conditional
on the shared inputs. Splitting a block preserves at least
one odd piece on an odd total. Use the same sampler, guard,
digit and .002002 execution debits, the full raw repeat
debit, the spare shuffle allowance and \(1.60\cdot10^{-19}\)
for transfer. Their sum is \(E=.00200214149138152\) rounded.
The resulting lower bound and target for the cap search are
\[
 1-(1-(F\min_t L(t)-C))^{16}-E,\qquad
 U=\frac{1-(.5-E)^{1/16}+C}{F}.
\]
For the winning cell \(C=.00095758499000405\). Use
\([.6944426057663919004,.6944643416858690331]\) outward,
from the [integrated prime-count error](prime_norm_window_wheel_cyclicpairs.md).
The upper endpoint is worse here. The predecessor check
concerns this sufficient bound.

### Recovery and total work

Convert each clipped raw piece to powers of four by its
base-four expansion. Skip pieces with no live positions.
On odd, query up to three quarters in ascending live
population and infer the last if needed. The extra live
visits on a block of population \(b>0\) total at most
\(b-1\). Indeed, if the winning queried child has size \(a\),
the unqueried suffix has at least \(a\) live positions,
paying for the recursive cost at most \(a-1\). An inferred
child has its own unused allowance. The analogous raw
charge is at most \(B-1\) since the quarters have equal
width. The extra replies and translates total at most
\(3d\) and \(3(2^d-1)\).

An early win can use a later untouched panel for the
extra live visits. On the last panel with \(n\) live
visits left, cap the next piece at \(\lceil n/2\rceil\)
live ranks, so even a win fits. An interior cut requires
\(n\le2B-2\) and leaves \(\lfloor n/2\rfloor\) on a
blank, allowing at most \(2d\) such cuts. Count one
possible terminal piece per panel and two more per cut.
A piece shorter than \(B\) costs at most \(3d\) cubes
and \(3(2^d-1)\) translates. The same caps cover a full
terminal block. With \(g=16,\ W=g(\lceil H/B\rceil-1)\),
the simultaneous ceilings are
\[
 gK,\quad gH+B-1,\quad W+3d(g+4d+1),\quad
 2^dW+3(2^d-1)(g+4d+1)
\]
for live visits, raw visits, replies and input translates.
At the primary cell they are **3,614,336, 5,216,655,
5,643 and 166,257**.

### Calendar and controls

Retain the [two-offset calendar](prime_norm_window_wheel_twooffsets.md)
with one T4, one M4 thread, 75 days reserve, one guarded
base-3 proof, independent base-6 replay, handoffs and all
raw setup. Removing the shuffle saves 134,217,728 tape
bytes and one microsecond per raw slot. The 43,774,607-byte
tape, its transfers, index handling and 52,709 padded
batches leave 19,286,789.300623 seconds before replies
and visits. At one second per reply, one microsecond per
live and per raw visit, and one byte per raw visit and reply
at 320 GB/s, the remaining 19,281,137.469616 seconds can
pay **5.334627846 s/live**, **3.696072957 s/raw**, or
**115.971884 s/translate** if the other work fits.
The live quote requires interior holes to be essentially free.

| Survival | s/reply | H | d | K | s/live | s/raw |
|---|---:|---:|---:|---:|---:|---:|
| Original | .01 | 325962 | 4 | 226435 | 5.323430 | 3.697829 |
| Original | 1 | 325998 | 5 | 226447 | 5.321647 | 3.695835 |
| Original | 10 | 326041 | 6 | 226496 | 5.316529 | 3.690419 |
| Original | 100 | 326314 | 7 | 226691 | 5.283040 | 3.658658 |
| Sharper | .01 | 326085 | 4 | 225883 | 5.336439 | 3.696435 |
| Sharper | 1 | 325977 | 5 | 225896 | 5.334628 | 3.696073 |
| Sharper | 10 | 326111 | 6 | 225944 | 5.329518 | 3.689628 |
| Sharper | 100 | 326330 | 7 | 226139 | 5.295935 | 3.658479 |

At the older 5.320855180035 s/live quote on 3,624,224
slots this saves 49,779.04 seconds, .15774% or 1.00158×.
For a matched shuffled control use 174 replies per panel
with the same sharpened endpoints. Padding to 363,433
requires 225,899 positions. For unpadded selection the
first-moment mass in units of \(F\) is at least
\[
 K/\theta_+-\ell(1-\theta_-)/(4(\ell\theta_- -K))
\]
by bounding the positive part of \(K-S\) from its second
moment around the mean. For the second moment use the
[two-anchor Taylor bound](prime_norm_window_wheel_cyclicpairs.md)
with \(\epsilon=2^{-120}\),
\(u=2+(\ell-2)(\theta_- -1/(Y-1)-\epsilon)\) and
\(v=(\ell-2)/4+4\ell^2\epsilon\). Multiply the raw pair
charge by
\[
 K(K-1)\left(\frac1{u(u-1)}
 +v((K-1)^{-3}-K^{-3})\right)
\]
and by one plus the conditional collision probability of
the shuffled partition. The shuffled floor moves from
.499999253571 to .500000789526 at \(K=225855\), allowing
5.336380381 s/live. At that quote the ordered reader
overruns by 6,334.25 seconds, .02007% of a year. Its
potential benefit lies in the structure of each query.

With no early mask use \(H\) in place of \(L\) and retain
all wheel, setup and proof costs. The best tested raw
cell has \(H=325199,\ d=5\), with .499999227206 at
the preceding width and .500000294087 there. It uses
at most 5,204,207 raw visits, 5,627 replies and 165,745
translates. Removing the batch charge leaves 19,919,554.706349
seconds before replies and visits. The resulting
**3.826503692 s/raw** beats the masked width price.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_orderedblocks.py
~~~

The [replay](prime_norm_window_wheel_orderedblocks.py)
checked 53,358 paths, including 21,782 wins obtained by
refinement, 491 long cut cases and 456 exact anchor
equalities. With all four live ranks in the first quarter
of 16, visiting that quarter first can exceed seven live
visits. A final full four-rank query with no clipping
can exceed a cap of four. On \(17+72(a+iw)\) for
\(w=1,5,11\), \(a\) in steps of seven from 0 or 2056
through the next 69, strike multiples of 5, 7, 11 and 13.
Direct counts, unrestricted series and cube parities
agreed on 718 and 725 queries. The ranges had 22 and
17 odd composite occurrences. Filling the holes changed
64 and 33 replies, exposing the need to pay for repeats.
Two low-priority M4 runs used .91 CPU and .93 wall
seconds, peak RSS 23,281,664 bytes. An independent
64-digit calculation reproduced both cap values, the
pair debit, visit ceilings and prices in .01 CPU and
.04 wall seconds, peak RSS 16,646,144 bytes. No fitting,
GPU, cloud or production search. Next test whether the
physical interval admits a faster implicit computation
than an explicit coordinate sweep.
