# Supply bound for clipped Gaussian product screens

## Protocol before counting · December 21, 2026

The [single complete rectangle bound](gfn_gaussian_norm.md#one-complete-product-grid-has-insufficient-supply)
does not cover shared-axis rectangles or clipped products.
Test a bound on the total number of eligible products per
distinct oriented axis key. Retain \(L=77137927\),
\(U=90999986\), \(m=2^{22}\). Each axis may contain any
Gaussian integers up to rotation by a unit. Exclude common
three. Allow the same axis key to be reused in any number of
blocks on its own side. Permit any subset of products inside
the annulus and count every collision as useful.

For the direct split sieve based on the power \(2m\), require
both conjugate orientations of each admitted candidate.
Allow a single pair of orientations to cover both signs.
Try to bound the total supported signed candidates per
combined key below 650. First check R=22,000, then minimize
the certified bound over all integer R from 10,000 through
50,000. Use an integer weight \(\lceil2^{20}/\sqrt r\rceil\)
at norm r. Charge large-norm edges wholly to the larger
vertex. For the remaining graph use the weighted row sums
on both sides and the arithmetic-geometric mean inequality.
Check the low-norm limit and the optimizing cut independently.
Check the method exhaustively on small annuli including
squares, empty sets, rotations and common-three entries.

Compare the previous 4,800 oriented key count with the
number needed to fill 1,570,382 jobs at deep survival
fractions 1, .50, .45, .40 and .35. Compute a reference
screening budget by transferring the prior total costs,
replacing just the initial arithmetic with the exact
Gaussian endpoint charges and using a linear price per
oriented key as a sensitivity. Report both measured-rate
scenarios, include retry, proof, verification and overhead,
and keep the cost model distinct from the deterministic
support bound. Reject direct price transfer if even the
most favorable height fails. No price credit or prediction
of a physical deep count from this combinatorial experiment.

## Extra two-adic suffix test after the first prices

The minimum-height calculation used the guaranteed
\(53m/2\) plain steps. Extra factors of two can reduce
the price further. To challenge a rejection based on
this transfer, count the valuation of every norm and
allow the best 1,570,382 signed labels by trailing zero
count, regardless of clipping or screening losses.
Grant the lower endpoint height on every job. Retain
the same fixed fees and screening rate. Require an
integer count of every valuation class and direct
checks on the prior sample. Use a second counting
method for the most heavily populated classes.
Test whether survival .45 or .40 still eliminates a
price advantage at both phase rates.

## Bound for clipped products

Fix a root of minus one at a split prime. One projection
of the input and its conjugate supply the two possible
roots in the [split screen](gfn_gaussian_norm.md#split-and-inert-divisors).
For a given orientation, powering to \(2m\) and matching
minus one covers both signs, with a direct check to
assign the hit. A complete direct screen requires both
oriented products. They are distinct modulo units for
\(0<b<a\). An oriented product determines at most one
such conjugate pair up to units. Hence two edges are
needed to support the two signed labels, and **the
number of fully supported signed labels is at most
the number of edges**. This is an incidence count
for literal oriented keys on each side, even with
repeated use across rectangles. It allows all collisions
to be useful. Cheaper ways to generate conjugate keys
or different descriptions of the products require their
own cost model.

Use one vertex per oriented axis value modulo the four
units, represented by \(x>0,y\ge0\). Let \(c_s\) be the
number with norm s after removing common three. Join
vertices of norms r and s when \(L\le rs\le U\).
Choose \(R\ge\sqrt U\). No edge joins two vertices above
R. Charge each such exterior edge to its one high vertex.
For a vertex of norm \(r>R\), put \(b=\lfloor U/r\rfloor\).
Its degree is bounded by
\[
 \sum_{\lceil bL/U\rceil\le s\le b}c_s,\qquad
 1\le b\le\lfloor U/(R+1)\rfloor.
\]
The lower endpoint relaxes \(s\ge L/r\). Take the maximum
over b, which is nonincreasing in R.

All remaining edge endpoints have norms between
\(\lceil L/R\rceil\) and R. Use the exact positive weight
\(w(r)=1+\lfloor\sqrt{\lfloor(2^{40}-1)/r\rfloor}\rfloor\).
Charge an edge \(w(s)/(2w(r))\) to its r endpoint and
the reciprocal ratio divided by two to its s endpoint.
The charges sum to at least one by AM–GM. The greatest
interior charge per vertex is bounded by
\[
 \max_{r:c_r>0}\frac{1}{2w(r)}
 \sum_{\lceil L/r\rceil\le s\le\min(R,\lfloor U/r\rfloor)}
 c_sw(s)
\]
over the remaining interval. This term is nondecreasing
in R. Prefix sums and binary search for the first crossing,
checking also its predecessor, suffice for the stated
range of cuts.

At R=22,000 the two bounds were 446 and \(1973291/3630\).
At R=17,951 and 17,952 the exterior fell from 541 to 537
while the interior stayed at \(9896577/18368\), attained
at r=13,037. Thus each key supports at most **538.794480**
signed labels on average, or at most **2,586,213** at 4,800
keys. A separate implementation used
\(c_s=\sum_{d\mid s}\chi_4(d)\) when three does not divide s,
and zero otherwise. It reproduced all 50,000 multiplicities
and the bound. Exact small maximization covered 4,473,088
pairs of subsets by taking the best second subset for
each first subset.

## Conditional prices and trailing zeros

The [previous nominal model](gfn_joint_exposure.md#repricing-at-a-slower-measured-control)
uses 1,570,382 paid jobs and 3,128,327 retry starts. Deduct
456,567,813,436,966 mixed and 66,045,530,868,146 plain
initial steps and 1,953.673723792 screening years from
the old full costs. Carry forward the remaining 3,870.098130
/ 3,957.714209 T4-years, including setup, retries, recovery,
proof replay and audits. Price the new screen linearly
per oriented key at the old screening cost divided by
4,800. Charge the new initial computation by bit height
and suffix. This is a price sensitivity at equal job count.
Neither equal discovery odds nor the transfer of the
phase and screening rates to Gaussian arithmetic is established.

If the fraction surviving on the chosen inventory is at
most 1, .50, .45, .40 or .35, the respective necessary key
counts are **2,915, 5,830, 6,477, 7,287 and 8,328**. With
the guaranteed plain suffix alone, at the minimum height
the earlier and slower rates allow 6,431 / 5,793 keys to
break even. At maximum height they allow 5,642 / 4,906.
The shallow sample lower limit gives no upper limit on
survival on a selected grid.

Write \(v=v_2(G)\) and \(\gamma=(1+i)^v\delta\).
The coordinates of \(\delta\) have opposite parity. If
\(e=v_2(\Re\delta\ \Im\delta)\), the first squaring makes
the real part odd and gives imaginary valuation \(e+1\).
Every further squaring adds one. Since
\((1+i)^{vm}=2^{vm/2}\), this gives
\(v_2(T)=vm/2+22+e\). In the half exponent
\(F^2G^m/2+\sigma FT\), the first summand has strictly
larger valuation. The exact plain suffix is therefore
\(53m/2+vm/2+22+e\).

Dividing the annulus by \(2^v\) in norm preserves the
symmetry lines as a set. Count positive odd and even
coordinates in either order by fixing the odd coordinate
and counting exact powers of two in the other. This
uses one representative per orbit under rotation and
conjugation, then both signs. A second count in the
open octant with either parity gives the cumulative
number with valuation at least v, starting 9,676,776,
4,838,214, 2,418,920 and 1,209,368. All 27 cumulative
counts matched. There were 162 nonempty classes, with
last pair (24,1). The original 4,096 ranks passed a
direct check using 22 normalized Gaussian squarings.

Granting the best 1,570,382 suffixes even if unscreened
adds 11,658,425,022,994 plain steps in place of mixed
steps. Granting the minimum height everywhere as well,
the affordable key counts rise to **6,555 / 5,843**.

| Assumed maximum survival | Minimum keys | Earlier T4-years | Slower T4-years |
| ---: | ---: | ---: | ---: |
| 1 | 2,915 | 110,871.941 | 124,716.149 |
| .50 | 5,830 | 112,058.390 | 125,902.599 |
| .45 | 6,477 | 112,321.729 | 126,165.937 |
| .40 | 7,287 | 112,651.412 | 126,495.620 |
| .35 | 8,328 | 113,075.115 | 126,919.323 |

At .45 the earlier price changes from a loss to a
31.894-year margin (.028387%, 1.000284×) under these
two simultaneous grants. The slower price loses .204881%
(.997955×). At .40 both lose, by .265046% / .466725%
(.997357× / .995354×). These bounds are conditional
on the stated fixed debit, phase prices, screen price
and survival cap. They measure no new physical speedup.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_clip.py
~~~

The two [replays](gfn_gaussian_clip.py) used .84 M4 CPU /
1.34 wall seconds, peak RSS 36,765,696 bytes. The separate
divisor-sum check used .20 CPU / .39 wall seconds, peak
RSS 23,592,960 bytes.

## Joint price test before counting

At .45 survival the earlier margin relies on combining
the shortest length with the longest suffixes. Partition
the integer norm interval into 128 nearly equal bins.
For each bin count the exact norm valuations by differences
of cumulative open-octant counts. Underprice every job
using its bin's minimum bit length, granting the largest
possible even-coordinate valuation. Take the cheapest
1,570,382 signed labels from the entire raw population
without any losses. Charge the same key and fixed costs.
Check totals against the previous independent suffix
census, test the lower endpoints by interval arithmetic
and require agreement of the direction of the .45 price
test at 64 and 128 bins. Keep the .50 case as a control.

## Joint price results

For each norm bin \([l,h]\), evaluate
\(1+\lfloor m(53+\log_2 l)-2^{-90}\rfloor\)
with 144-bit intervals. The subtracted term covers both
signs by the [size bound](gfn_gaussian_norm.md#certificate-and-distinctness).
For each v difference the cumulative counts in the
annuli scaled by \(2^v\) and \(2^{v+1}\). The resulting
multiplicities agree at every v with the full (v,e)
census. Permit \(e=\lfloor\log_2\sqrt{\lfloor h/2^v\rfloor}\rfloor\)
for all entries of that class. Since a coordinate cannot
exceed this radius, the payment is a lower bound at
the two tariffs where plain steps are cheaper. Sort by
that payment and fill the quota ignoring all strikes.

| Bins | Initial T4-years, earlier / slower | Affordable keys | Full price at .45 |
| ---: | ---: | ---: | ---: |
| 64 | 105,873.358 / 119,614.494 | 6,412 / 5,738 | 112,379.695 / 126,208.447 |
| 128 | 105,874.679 / 119,615.954 | 6,409 / 5,735 | 112,381.016 / 126,209.907 |

The .45 case requires at least 6,477 keys. The apparent
earlier margin disappears even at the favorable prices.
At 128 bins this case costs **27.393 / 301.931 extra
T4-years**, losses of .024381% / .239803% (.999756× /
.997608×). At .50 the lower prices are 112,117.677 /
125,946.568, a possible .210003% saving (1.002104×)
at the earlier rate and a .030651% loss (.999694×) at
the slower one. Both statements depend on the specified
survival cap and price transfer. A different cost per
key could move these thresholds. The extended replay
used 1.38 M4 CPU / 1.75 wall seconds, peak RSS 37,273,600
bytes, included in the current command above.
