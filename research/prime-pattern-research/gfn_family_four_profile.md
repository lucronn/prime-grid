# Can higher power residues identify a better list of fourth-power inputs?

## Protocol before reduced outcomes · December 23, 2026

Use $P=(4z^4)^N+1$, $D=4N$. The [new order](gfn_family_four_joint.md)
already prices the mixed phase at 1.007 times the control and the
other phases at 498989671330/489359784594. First bound any further
reduction at the two 85-bit quotas from choosing cheaper jobs in the
40-bit inventory. Then ask if information from outside the paid
screen can cut the number of tests at equal odds.

For each prime $q>X$ give a predictor the coset of $z$ modulo
$k$th powers in the nonzero residues. Use the product of modeled
survival probabilities with the undisclosed residue uniform in
its coset, independently across q. This generalizes the
[quadratic signs](gfn_family_square_sign.md) to arbitrary fixed
indices, including simultaneous even and odd symbols. A preliminary
estimate using one number field per input suggests that $k=120$
has under 0.5% modeled spread at the 85-bit cut and that even
$k=840$ may have under 1% selection gain at realistic list sizes.
Check this using directed arithmetic, allow the height variation
and find where the bounds cease to suffice. Use the smaller of
the smooth bounds at log widths $2^{-3}$ through $2^{-13}$.
Check the exact local count independently on small fields.

### Reduced test fixed in advance

* For development take $N=2$, $2^{19}\le z<2^{19}+2^{18}$.
  Replicate at $N=4$, $2^{20}\le z<2^{20}+2^{18}$. Keep odd
  z coprime to three that are not perfect powers. Use distinct
  inputs in disjoint intervals with no shared odd part. Keep
  the existing reserved datasets sealed. Use one low-priority
  CPU thread, without a cloud device.
* Pay an exact screen through $X=128D$. For $X<q\le 8X$
  score by the sum of log survival in the observed cosets with
  **k = 120**, thereby including orders dividing 120. A zero
  residue always survives. Use the same input to test $k=2$ as
  a diagnostic. No selection or fitting on prime labels.
  Use increasing z to break ties. Compare with exact screening
  through $8X$, charging feature generation and every screened
  candidate. Require every eligible nonzero local probability
  to be strictly below one.
* Within each of the 32 successive equal-width input blocks
  keep the highest scoring half, rounding down. Measure lift in
  proved primes against a uniform list of the same size in each
  block. Also measure recall and the fraction surviving the
  extra band. **Primary test** repeats the ranking after the
  exact extension, on identical survivors. This checks whether
  an apparent gain predicts anything beyond the primes used
  to build the feature. Freeze each list before labeling.
* For the primary test use 16,383 within-block randomizations
  conditional on positive counts, PCG64 seed 20261224000 + N.
  Use the following 16,383 draws for a paired block bootstrap.
  Require at least 5% excess prime yield at both powers with
  a one-sided p below .025 and a 95% bootstrap lower limit
  above one for each. Require savings in CPU time per positive
  against exact screening at the same quota and a credible
  scaling mechanism before proposing a larger experiment.
  Check labels by two proof paths. No target prime yield or
  device saving is credited from reduced tests.

Use integer scores by rounding each log survival contribution
to the nearest $10^{-13}$ before summing. As a matched cost
control draw a list of the same size in each block after exact
extension with PCG64 seed 20261224100 + N. Repeat its proof
work and that of the primary ranked list for time per prime.
A full independent verification of every label is separate
from timing these alternative policies.

### Diagnostic follow-up before fresh inputs

The original order-120 primary test failed on both powers.
The sign diagnostic retained 1,741 positives versus 1,677.40
expected at $N=2$, then 1,450 versus 1,426.80 at $N=4$,
on deep survivors. Check whether this excess replicates.
Use $2^{21}$ and $2^{22}$ as respective starts and $2^{19}$
successive integers at each start. Preserve the eligibility,
cut, extension, 32 blocks and half quotas. Use only $k=2$
after exact extension. Add 1,000 to the three random seeds.
Compare a separate quadratic-residue table with the original
coset formula. Freeze selections before opening labels.
Require at least 2% lift, one-sided p below .025 and the lower
bootstrap endpoint above one in **both** fresh panels to
consider a larger replication. The original 5% decision stands.
Require lower CPU time per prime than the matched uniform policy
for practical interest.

### Large-index extension

For a different check, give away **all** the exclusions up to
$Z=2^{130+2b}$ when $k\le 2^b$ and $0\le b\le 2^{24}$. Test if
the sharp prime-ideal bound on the remaining interval alone
limits the chance at 18 full tests even for $b=2^{21}$. Count
any modeled survivor as a winner and waive screen, ranking,
verification and incident charges for this ceiling. Also report
the corresponding trial counts. This is an upper bound on a
specific modeled selector. It excludes no actual candidate.

## Results

The [reduced experiment](gfn_family_four_profile.py) initially
found about 6% more primes on each panel with $k=120$. After
the exact extension to the same primes, both lifts fell below
one. The fresh sign panels missed their threshold too. Across
524,083 eligible inputs the [independent check](gfn_family_four_profile_check.py)
matched both survivor lists and all **17,337 reduced primes**.

| N | Index | Cut | Selected | Primes | Expected | Lift | Recall |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 2 | 120 | X | 14,499 | 1,784 | 1,677.35 | 1.06358 | 53.14% |
| 4 | 120 | X | 23,557 | 1,514 | 1,426.86 | 1.06107 | 53.03% |
| 2 | 120 | 8X | 11,399 | 1,654 | 1,677.40 | 0.98605 | 49.27% |
| 4 | 120 | 8X | 18,562 | 1,393 | 1,426.80 | 0.97631 | 48.79% |
| 2 | 2, fresh | 8X | 22,721 | 3,050 | 3,029.74 | 1.00669 | 50.31% |
| 4 | 2, fresh | 8X | 36,940 | 2,554 | 2,531.06 | 1.00906 | 50.44% |

On the original panels the exact extension retained 22,813 of
29,018 and 37,142 of 47,135. Among the selected halves at X,
84.86% and 85.13% survived. The score identified exposure to
the very primes used to compute it. Direct screening cost
6.76 and 13.28 ms versus 19.55 and 39.87 ms for order 120
before ranking. All figures are single-thread M4 CPU times.

| Primary comparison | One-sided p | Bootstrap lift interval | Random ms/prime | Ranked ms/prime |
| --- | ---: | ---: | ---: | ---: |
| 120, N = 2 | .8141 | .9626–1.0108 | .07335 | .07682 |
| 120, N = 4 | .9047 | .9442–1.0068 | .29492 | .32164 |
| 2, fresh N = 2 | .2969 | .9791–1.0354 | .08147 | .08037 |
| 2, fresh N = 4 | .2617 | .9827–1.0350 | .34996 | .39704 |

These timings include constructing the input set, both exact
screens, selection and proof of all selected candidates. They
describe individual runs. The p-values assume exchangeable
outcomes inside each block under the null. The bootstrap treats
blocks as independent. For the original panels the ranked policies
used 0.127062 and 0.448045 CPU seconds versus 0.121692 and
0.406992 for uniform selection. The [full predecessor check](gfn_core_rank.py)
used a base-three Euler condition and witnesses for every prime
dividing $P-1$. The independent check enumerated perfect powers,
used prime products for both screens, checked Euler at two and
certified the odd part $z^{4N}>\sqrt P$ by Pocklington.
The two replication panels used 45,461 and 73,893 deep survivors.
The replicate sign tables agreed exactly with the coset calculation.

## Ceiling from choosing cheaper jobs

The [price calculation](gfn_family_four_choice.py) gives every
one of the 4,093,353 shallow candidates to the selector, including
those which would fail a deeper screen. Keep the same quota and
other prices. Even the cheapest available list has the following
limits on savings over the transferred order, in T4-years.

| Jobs | Funded primary seconds | Class ceiling | Length ceiling | All steps eligible |
| ---: | ---: | ---: | ---: | ---: |
| 1,539,276 | 2,721,320,528,801 | 95.142357 | 98.167403 | 112.334224 |
| 1,554,825 | 2,748,856,127,308 | 96.948271 | 99.997308 | 114.304578 |

For $f(z)=N\log_2(4z^4)$ on each valuation block of at most
4,096 rows, concavity bounds its floor below by the floored
chord between integer endpoint heights. Add
$1+\lceil N(\Delta z/z_{\min})^2\rceil$ above that chord
by the second derivative bound. Use the [length offsets](gfn_family_four_even.py)
−374 and −38. Within each full-span count, price increases
with length. Check both branches for 1,254 ambiguous rows.
Round unit prices outward at $10^{-9}$ ms, then each row
outward at integer ms. Sum the smallest prices before rounding
to seconds. The resulting brackets for the ideal saving are
[98.070664,98.167403] and [99.899640,99.997308] years.
Allowing ten fewer purchases on the stressed quota gives
100.557296 years, below 0.11% of the reference. Granting the
fast rate on all residuals too gives 114.864476 years. This
limits refinements of the current tariff at fixed delivery
charges. It leaves faster core arithmetic and higher prime
yield as separate opportunities.

## One field for all the observed powers

For the full-size candidates $N=2^{21}$, $D=4N$ and
$P=2^{D/2}z^D+1$. Write $\zeta$ for a primitive $2D$th root
and use
$$
 K=\mathbb Q(\zeta),\qquad A=\sqrt2 z/\zeta,\qquad
 F=K(\alpha),\qquad \alpha^k=A .
$$
Here $\sqrt2=\zeta^{D/4}+\zeta^{-D/4}$. For $m=[F:K]$,
$\operatorname{Norm}_{F/K}(\alpha)^k=A^m$. Odd primes are
unramified in K. Taking valuations shows $k\mid m v_p(z)$
for every odd prime dividing z. The [primitive odd part](gfn_family_four_even.md)
makes the gcd of those valuations one. Thus $m=k$ even
when different primes are needed for different factors of k.
The relative field discriminant divides the power basis
discriminant generated by $k^k A^{k-1}$. With
$d=[F:\mathbb Q]=kD$, $|N_{K/\mathbb Q}(A)|=(4z^4)^N$
and $4z^4<2^{159}$, use
$$
 \log|\Delta_F|\le J=d\log d+(k-1)159N\log2.
$$

At each $q\nmid 2kz$ let $m(q)$ count degree-one primes in F.
A prime of degree one in K requires $q=1\bmod 2D$. Its
reduction sends $\zeta$ to some primitive root r and $\sqrt2$
to $s=r^{D/4}+r^{-D/4}$. The values $r/s$ run exactly once
through the D strike residues of z. Indeed $s^2=2$ and
equal ratios require roots equal up to sign. Negating r leaves
s unchanged since $D/4$ is even. Reduction of the relative
equation gives $y^k=z/(r/s)$. Each strike residue in the
observed coset has $g=\gcd(k,q-1)$ such lifts. Therefore
$$
 \frac{m(q)}{q-1}=
 \frac{\#\{\text{strike residues in the observed coset}\}}{(q-1)/g}.
$$
This is the modeled strike probability. The equality of counts
is algebraic. Interpreting it as a conditional probability
requires the stated uniformity assumption. All observations of
orders dividing k are available from this single coset. If a
method chooses several fixed orders use their least common
multiple. A bound for one fixed k does not cover arbitrary
unrelated orders at different primes.

The [local test and bounds](gfn_family_four_profile_bound.py)
checked 310,272 unit cases on 624 field panels at powers
2, 4, 8 and 16, plus 645 empty cases. Dropping the twist
changed 97,984 unit counts. Dropping the lift multiplicity
changed 63,928. On 533 panels with finite scores every
integer table entry agreed.

## Product and selection bounds

Put $X=2^{85}$, $Y=\sqrt P$ and
$S=\prod_{X<q\le Y}(1-m(q)/(q-1))$. Under Dedekind GRH
for F bound $|\log S-\log(\log X/\log Y)|$ for $k\le10000$.
Apply the [ramp calculation](gfn_discovery_rational_density.md#two-bounds-on-the-band)
to this one totally complex field. Use the upper ramp from
$Xe^{-h}$ to X with a falling ramp starting at Y. Use the
lower ramp starting at X and falling from $Ye^{-h}$ to Y.
For each sign the two lost pole areas are triangles, $h/2$
each before dividing by the lower log endpoint.

Set $C=d$ times the [normalized zero kernel](gfn_lift_profile.py)
at $(J/2+1.5)/d$ and h. An endpoint with $Z$ a lower bound on
the base and L a lower bound on its log costs at most
$$
 T(Z,L)=\frac{C/\sqrt{Ze^{-h}}+d/(Ze^{-h}-1)+h/2}{L-h}.
$$
Use $(X,\log X)$ and $(2^{256},160000000\log2)$. For the
lower prime sum discard higher powers. Squares require
$p^2\equiv1\bmod 2D$, giving four progressions. Bound the
remaining powers by the [geometric tail](gfn_sign_tail.md#recovering-sharp-endpoints-and-rational-primes).
For replacing $m(q)/q$ by the log of survival use the
[quadratic remainder](gfn_family_square_sign.md). The total
error is at most the two endpoint charges plus
$$
 d(2/X+1/(D\sqrt X)+3/X^{2/3})+d/X+d^2/[2(X-1-d)].
$$
Call the minimum over the eleven h values $\epsilon$. If
the posterior weights are proportional to S, the ratio of
any two is at most
$R=(333192839/332192806)\exp(2\epsilon)$. For selected fraction
f the ratio of selected mean to population mean is at most
$R/(1+f(R-1))$, by giving all selected rows maximum weight
and all others minimum weight. For at least 1.5 million tests
take $f\ge1500000/4093353$ even if the full shallow list is
available. The last column uses this smaller fraction.

| k | Log error ppm | Pair premium | Selection premium |
| ---: | ---: | ---: | ---: |
| 2 | 9.888 | 0.30303% | 0.19177% |
| 120 | 637.847 | 0.42908% | 0.27142% |
| 420 | 2,067.561 | 0.71666% | 0.45285% |
| 840 | 3,960.696 | 1.09872% | 0.69331% |
| 1,260 | 5,814.462 | 1.47425% | 0.92900% |
| 2,520 | 11,240.890 | 2.58153% | 1.62021% |

For each fixed h the charge increases with k. The 1% ratio
bound holds through 730 for pairs and 1,390 for selection.
For ratio $100/99$ those limits are 742 and 1,408. Both sides
of every crossing were checked. Larger k weakens this bound.
The underlying density assumption remains unverified.

## What if the joint order has millions of bits?

Let $k\le2^b$, $0\le b\le2^{24}$, $Z=2^{130+2b}$ and
$L=\log Z$. Grant perfect survival up to Z, which absorbs
all primes dividing $2kz$. On the remaining interval use
$\log S\le-\sum_{Z<q\le Y}m(q)/q$ for the enlarged product.
The [sharp prime-ideal estimate](gfn_family_square_sign.md#conditional-bound-for-the-deterministic-product)
gives log error at most
$$
 [c+eL+2(1+1/L)(c+e(L+2))]/\sqrt Z,\quad
 c=(1/(2\pi)+2/L)J+d,\quad e=d(1/(8\pi)+2/L^2).
$$
The increasing error envelope absorbs the upper boundary by
integrating from Y to infinity, as in the [finite-band calculation](gfn_discovery_rational_density.md#two-bounds-on-the-band).
Now $J/(dL)\le(b+62.75)/(130+2b)<1/2$ and
$d/\sqrt Z\le2^{-42}$. Bound the bracket divided by $dL$
using $L\ge130\log2$ and restore L at its maximum. This gives
less than 2.276 log ppm uniformly. Use 4 ppm for the ceilings.

Count any modeled survivor as a prime. The per-position upper
probability is $2(130+2b)\exp(.000004)/332192806$. Assuming
this ceiling for selected positions, a union bound gives the
following necessary counts even without independence between
candidates. For adaptive selection it suffices to apply the
marginal bound to the all-miss list when the only feedback
is success or failure. Extra outcome information would need
a new conditional bound.

| b | Free through bit | Necessary tests for .5 | Upper probability in 18 tests |
| ---: | ---: | ---: | ---: |
| 32 | 194 | 428,082 | .00002103 |
| 256 | 642 | 129,359 | .00006958 |
| 4,096 | 8,322 | 9,980 | .00090187 |
| 65,536 | 131,202 | 633 | .014219 |
| 1,048,576 | 2,097,282 | 40 | .227286 |
| 2,097,152 | 4,194,434 | 20 | .454556 |

At 5.269 ms for every step and only 332,192,594 steps per job,
at most 18 full jobs fit one T4-year even with all other costs
waived. The independent arithmetic check at $b=2^{21}$ gave
.454555984574. The entire argument concerns fixed-order coset
models. Actual prime labels and a different, faster proof
mechanism are outside that guarantee.

## Reproduction

Use the [single-thread environment](gfn_family_four_step_margin.md#reproduction)
and the three [pinned census files](gfn_family_four_even_census.md#replay).
The reduced driver checks the original selection digests before
opening labels. Add the flag `--plan` for selection only.

~~~sh
census=../experiments/even-census
python -B gfn_family_four_choice.py "$census/live.bin" "$census/ranks.bin" "$census/check-ranks.bin"
python -B gfn_family_four_profile.py
python -B gfn_family_four_profile.py --replicate
python -B gfn_family_four_profile_bound.py
~~~

The final M4 runs used 2.09, 4.13, 7.62 and 1.72 CPU seconds,
respectively. Earlier development and independent controls are
additional. No GPU or cloud use. The estimate stays at 93,490.705158
conditional T4-years at .500089126765061 modeled delivery.
