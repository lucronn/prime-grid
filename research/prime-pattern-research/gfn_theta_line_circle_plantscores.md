# Weighted sampling from screened real norm lines

## Protocol before the replay · December 21, 2026

The [uniform line bound](gfn_theta_line_circle_plantlines.md)
leaves nonuniform ranking open. Test whether a smooth or
peaked weighting of the remaining lift can put enough
probability on primes to fit two deterministic attempts
and independent replay in one T4-year. Give selectors
all labels to set their lines, weights, modes and masks.
Use the same 25-bit wheel, common-content removal and
optional menus of up to \(2^b\) extra primes,
\(25\le b\le512\). Allow menu choices per component.
Use zero prior exclusions.

1. Prove a common affine upper bound for the prime count
   in terms of the **survivor** count and a fixed additive
   error on any segment. Sum it over overlapping weighted
   segments of arbitrary slopes, lengths and strides.
   Include short components with no density approximation.
   Derive an effective length from the rise of nonnegative
   weights, including both boundaries. Try for the same
   384-bit and \(16(b+8)\)-bit thresholds as uniform
   sampling, with the effective length in place of raw
   length. Price both fresh and arbitrarily coupled draws.
2. Quantify the minimum mass in short pieces for two
   fresh draws to reach 50%, with and without extra screens.
   Handle an arbitrary residual with perfect prime yield.
   Relate short pieces to peaks and to actual probability
   in neighborhoods on the screened list. Include smooth
   scores, indicator sets and periodic fragmentation.
3. A harmonic score has a very short effective length
   by variation alone. Use simultaneous bounds on all
   superlevel sets to test weights \(j^{-s}\) in screened
   order for \(s=1,1.00001,1.0001,1.001,1.01\), plus
   flatter scores and a steep control. Allow prefixes
   expanding from an arbitrary center. On a verified
   supply of at least \(2^{5600000}\) survivors compare
   no extra primes with \(2^{80}\) extras. Require a
   necessary concentration threshold and include the
   full test and independent replay price. A failure
   of the upper bound to reject gives no positive signal.
4. Check all short nonnegative integer profiles against
   literal layers and a second interval decomposition.
   Include translated and interleaved rows, gaps after
   screening, multiple hits of the same point, false
   endpoint and uniform-support rules and a transfer to
   another wheel. Check the finite mass formulas against
   direct sums. Use literal primality on the toy records
   and count duplicates. No fitting or selection on
   primes. One low-priority M4 thread, target under one
   CPU second. No physical prime labels, GPU or cloud.

## A charge per weighted segment

Use [all ranks of the same progression](gfn_theta_line_circle_plant.md#generating-the-point-first).
A component is a consecutive segment in an integer
affine parameter at one rank, with every point in the
cone and at an allowed level. Allow the [fixed extra
prime screens](gfn_theta_line_circle_plantlines.md#uniform-bound-after-all-those-screens)
and optional common-content removal on that segment.
Let T, S and P count its raw points, survivors and
surviving prime records. Choose one common scale
\(384\le h\le166096419,\ z=\lfloor(h-8)/2\rfloor,\ D=2^z\).
With a menu require \(h\ge16(b+8)\). Define
\[
 (\sigma,E)=
 \begin{cases}
 (1,2^{216}) & \text{wheel only},\\
 (.991\cdot25/(b+8),2^{15(b+2)}) &\text{extra menu},
 \end{cases}
 \qquad C=.0224\cdot.808\cdot.99998\,\sigma(z+1.5).
\]
Then for **every** component, however short,
\[
                       CP\le S+D^2+E.                         \tag{1}
\]

Indeed \(C<2^{21}\), so \(T<2^{128}\) is immediate.
At larger T the [missing-root proof](gfn_theta_line_circle_plantlines.md#missing-roots-and-common-content-share-a-budget)
still applies, including \(|s_{\rm step}|<N_0\) by
the endpoint bound \(2X^2/(T-1)^2\). Radial and
fixed-divisor components have no prime. Otherwise
the large sieve gives \(GP\le T-1+D^2\) for this
fixed D, smaller than every target level. The
primitive period product B obeys
\[
 GB\ge .0224\cdot.808\cdot.999986(1-1/Y)(z+1.5).
\]
Retaining the additive residue errors separately in
the order-nine or order-15 lower bounds gives
\(S\ge vT-E\), with \(v=(1-10^{-9})B\) or
\(v=.991 B\cdot25/(b+8)\), respectively. The first
coefficient absorbs \(.4^{10}/10!\). The second
absorbs \(3.45^{16}/16!\), since \(B>.6\). Thus
\(v\le1,\ vG\ge C\). Multiply the large sieve by
v to prove (1). A selective screen that loses a
prime label only reduces the original numerator.

Give each component i an arbitrary nonnegative
height \(u_i\) on every one of its survivors.
On overlap add all contributions. Different
components can use different strides, menus and
ranks. Normalize by
\(M=\sum_i u_i S_i>0\). If the effective length
\(M/\sum_i u_i\) is at least \(2^h\), (1) gives
the one-draw bound
\[
             p_h=\frac{1+1/256+2^{-120}}{C}.                  \tag{2}
\]
This uses \(D^2/2^h\le1/256,\ E/2^h\le2^{-120}\).
The effective length is a weighted mean of component
sizes and a harmonic mean when weighting by the
component sampling probabilities. It can exceed
the shortest component by an arbitrary factor.

At \(h=384\) the upper probability is .292708.
At \(b=80,\ h=1408\) it is .280857. For fresh
conditional draws the failure probability in two
attempts is at least \((1-p_h)^2\) even after the
law changes. The 488 menu thresholds all give
success below .5. With arbitrary dependence, use
\(2p_h\), below .499 at \(h=450\) or \(18(b+8)+4\)
respectively. These statements grant free selection
and precomputation, even knowledge of all labels
when deciding the component weights.

## What a peaked score must concentrate

On a single **screened** line use the ordered
nonnegative weights \(w_1,\ldots,w_m\) and zero
boundary values. At height t split the superlevel
set into consecutive runs. Each run is exactly
one raw interval with the same screens reapplied.
Its holes at rejected levels cost nothing in this
calculation. The integral of the number of runs is
\[
 V=\sum_{j=1}^m(w_j-w_{j-1})_+
   =\tfrac12(w_1+w_m+\sum_{j<m}|w_{j+1}-w_j|).
\]
By integrating the interval indicators, (2) applies
when \(\sum w_j/V\ge2^h\). V is the minimum total
height in any positive decomposition into intervals
of this order, since the positive rise is subadditive.
Other strides can have much lower cost. For example,
a comb on every second index has a one-component
description at stride two. Reusing the original
index for each survivor retains the correct stride.

For a unimodal peak V is its height. A truncated
triangle \(w_j=(R-|j-j_0|)_+\) with both sides
present has effective length R. A union of k
disjoint separated intervals with unit weight has
effective length equal to its mean survivor count.
Positive sums of peaks can use the sum of the
individual rises. Zero-filling rejected records can
artificially increase the number of apparent peaks.

For any specified decomposition write \(\beta_h\)
for the probability assigned to components with
fewer than \(2^h\) survivors. Even if this entire
part yields primes, the one-draw chance is at most
\(p_h+(1-p_h)\beta_h\). A law reaching
\(\tau=1-1/\sqrt2\) therefore requires
\(\beta_h\ge(\tau-p_h)/(1-p_h)\). If two conditional
laws differ, at least one needs to reach that
threshold. The same necessary bound applies to a
total variation perturbation of a law capped by
\(p_h\) with the weaker right side \(\tau-p_h\),
by the event characterization of total variation.

| Minimum survivors in a long run | Short mass required, no extras | Short mass required, \(2^{80}\) extras |
| --- | ---: | ---: |
| \(2^{2048}\) | .252292 | .123920 |
| \(2^{100000}\) | .292107 | .290095 |
| \(2^{5600000}\) | .292879 | .292843 |

Values are rounded down. Every short superlevel run
contains a local maximum, taking one representative
per maximal plateau. With k peaks all short layers
fall within distance \(2^h-1\) of those peaks in
survivor order. Hence the same probability must be
present on at most \(k(2^{h+1}-1)\) positions.
This necessity is useful even when a tiny very high
spike makes the overall variation bound ineffective.

## A heavy tail can escape the variation test

Use the [primitive first-rank line](gfn_theta_line_circle_plantselberg.md#a-fragmented-rule-on-an-explicit-line)
with \(y=2\) and step L in x. Its full length is
greater than \((W-1)/(4X)-1>2^{5693437}\).
There is no fixed divisor above Y because the leading
coefficient is \(L^2\), and there is no common content.
Even the menu survival bound above supplies more
than \(2^{5600000}\) distinct survivors. No assigned
label or supply theorem requires a prime on this line.

On any such list of \(m\ge2^{5600000}\) survivors
give rank j weight \(j^{-s}\) with \(s\ge0\), in
an order whose every prefix is an interval on the
screened line. This permits expansion left or right
from an arbitrary peak. At \(s=1\) variation gives
effective length \(H_m\) of only a few million at
the minimum supply. Use the full prefix mixture.
With \(w_{m+1}=0\), length j gets probability
\(j(w_j-w_{j+1})/\sum w_i\). Its cumulative mass
strictly below \(t=2^h\) is exactly
\[
 F(t)=\frac{\sum_{j<t}w_j-(t-1)w_t}{\sum_{j\le m}w_j}.
\]
For \(s\ge1\), put \(I(t)=\int_1^t x^{-s}dx\).
Integral comparison gives
\(F(t)\le\min(1,(s I(t)+t^{-s})/I(2^{5600000}))\).
For flatter decreasing powers through \(s=1\) use
the harmonic bound. Indeed \(F(t)\) is the expectation
of \((1-(j/t)^s)_+\) under the rank law. Raising s
increases this function and shifts probability to
earlier indices by the monotone likelihood ratio.

Take successive exponents h from 384 or 1,408,
advancing by \(\lfloor h/16\rfloor\) and including
5,600,000 as the endpoint. Starting at \(p_0=1\),
a layer of length at least \(2^h\) earns each drop
\(p_{\rm previous}-p_h\) through h. Consequently
the chance is at most the final cap plus
\(\sum_h(p_{\rm previous}-p_h)F(2^h)\).
The checker bounds exponentials using 60-digit
decimal arithmetic, treating a negative exponent
below −110 as an error below \(10^{-44}\). It adds
\(10^{-33}\) to the final sum before capping at one.

| s | Prime chance upper, wheel | With \(2^{80}\) extra primes | Necessary tests, wheel / extra |
| ---: | ---: | ---: | ---: |
| 0 through 1 | .000264655 | .000852934 | 2,619 / 813 |
| 1.00001 | .006913393 | .021159514 | 100 / 33 |
| 1.0001 | .050747345 | .145019738 | 14 / 5 |
| 1.001 | .313470163 | .688276877 | 2 / 1 |
| 1.01 | .954314748 | 1 | 1 / 1 |

The last two rows leave the two-test question open.
For harmonic weights the necessary budget at the
[generic price](gfn_theta_line_circle_cofactor.md)
is 613.813043 / 190.845290 T4-years, using the
unrounded bounds, 7,390,834.534344016 seconds per
test, 75 reserve days and one independent replay.
At 1.0001 it is 3.718360 / 1.610547 T4-years.
The top \(2^{80}\) ranks of a harmonic sample
carry at most \((1+80\log2)/(5600000\log2)<.000015\).
A sequential walk must therefore pass that many
survivors with probability greater than .999985.
Random access would need to price selection of the
rank, the actual index, the screen and any rejected
draws. These necessary budgets grant every such
operation zero time. No acquired saving is credited.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_plantscores.py
~~~

The [checker](gfn_theta_line_circle_plantscores.py)
reconstructed 2,187 profiles by literal layers and
a stack sweep with 14,506 pieces total. Dropping
the left boundary failed 1,458 times and dropping
the additive charge failed 3,504 artificial-label
checks. The two steps 48 and 480 gave 306 distinct
levels. The same six-prime screen retained 99 and
66, with 39 and 23 primes by division. Four overlapping
triangles of strides 1, 2, 5 and 7 gave prime weight
60/131 and 76/131. The decomposition preserved all
24 positive overlaps and the prime numerator. These
short arithmetic fixtures have only 21 units of
component height on total weight 131, far below the
required effective length. They test identities.
The checker also verified 76 prefix-mass identities.
There is no extrapolation of those toy prime rates.
