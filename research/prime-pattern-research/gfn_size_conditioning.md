# Conditioning a prime-rate model on the full size of a candidate

## Protocol · December 21, 2026

The [existing marginal model](gfn_prime_dependence.md#replacing-one-progression-prime-at-a-time)
needs a terminal factor \(e^\gamma/2\) if local independent
strikes continue up to the square root. A prime-researcher
proposed a size-conditioned point process, supplied preliminary
stress estimates and found a weak retrospective contrast
between seven disjoint product ranges. Reconstruct the finite
law independently. This is a test of a model, with no new
prime labels or assumption that the model holds for fixed
generalized Fermat numbers.

* Derive the singleton probability and survival relation.
  Check intensities .99, 1 and 1.01, the physical 44, 79
  and 83-bit depths, both height endpoints and the full
  3,271,642-row 44-bit inventory. Find the critical intensity
  for 50% gross and for the nominal unadjusted 79-bit quota
  odds. Require all reported bounds to include finite-size
  error. Test an independent discrete limit using permutations
  without small cycles and direct enumeration at tiny sizes.
* Check the additional product constraints on progression
  residues, including the quadratic character of the odd
  part of B. Characterize when imposing the product changes
  a singleton rate. Verify the subgroup and biased alternatives
  on small finite examples by exhaustive multiplication.
* Reconstruct the seven historical 500,000-row chunks
  using the 40, 42 and 44-bit censuses. The three smallest
  estimated 40–42 intensities were already selected on
  inspection. Recheck the subsequent contrast against all
  35 subsets, the exact local survival products and sensitivity
  to leaving out a chunk. Treat this as exploratory. Do
  not transfer a shallow local perturbation to the unmeasured
  tail without a mechanism and independent replication.
* Keep the [sustained campaign costs](gfn_warp_soak.md#repricing-the-campaign)
  including proof and independent replay. A stress bound
  with free tests measures inventory risk only. Use one
  low-priority M4 thread and no new deep sieve or GPU work.

### Refinements before the parent replay

Compare the lattice versions starting at integer labels
b and b+1 and establish their finite-size error at
full height. For intensity one, require agreement with
the respective limiting constants to relative \(10^{-30}\).
Check a year's optimistic primary capacity with admissions
free, the shortest chain and the fastest phase, then solve
for the constant intensity needed even there. For the
reported high-intensity stress, also replay the agent's
one-sided test on the full 40–44 census. Use the historical
random-unit model, independent extra removals, and the
neighbor sum 34,912. This alternative uses fresh units
including parities. Keep it distinct from the campaign's
fixed quadratic characters. No new validation data.

### Further checks after the first pass

The first replay gives opposite shifts of about .63%
at depth 79 from the two integer endpoint conventions.
Use exact integrated bin masses and require their rate
within \(2\cdot10^{-8}\) relative to the continuous
model at all three depths. Also check the favorable
low-intensity scenarios .99 and .206 on the observed
40–44 census using independent thinning of strikes
and a one-sided variance bound. Large negative
increments preclude simply reversing the upper-tail
argument. Test the alternative mechanism with bounded
nonuniform marks against its direct product counts.

## Conditioning on total size

Let H denote the modeled log size in bits and b the
screening depth. Scale possible log sizes by b to give
\(u=H/b\). Consider a Poisson process of increments
on \([1,u]\) with intensity \(a\,dt/t\), conditional
by density on their sum being u. A singleton represents
a prime. This is a continuous prior for the remaining
factor sizes. It has no theorem of transfer to the
particular GFN candidates.

Write \(\mu(dt)=a\,1_{t\ge1}\,dt/t\) and
\[
 F_a(x)=\sum_{j\ge0}\frac{\mu^{*j}([0,x])}{j!}.
\]
Only finitely many terms contribute at any x. The
zero-fold term is a unit atom at zero. The Poisson
normalizer cancels on conditioning and any increment
above u is irrelevant. Mark one increment by its
contribution to the total. Summing over the j choices
cancels the j in \(j!\), and multiplication by the
increment cancels its denominator. Consequently
\[
 F_a(x)=1\quad(0\le x\le1),\qquad
 xF_a'(x)=aF_a(x-1)\quad(x>1),\qquad
 p_a(u)=\frac{a/u}{F_a'(u)}=\frac1{F_a(u-1)} .
\]
The probability of having no increments below
\(v=b'/b\), for \(1\le v<u\), is exactly
\[
 \frac{F_a(u/v-1)}{F_a(u-1)}
 =\frac{p_a(u)}{p_a(u/v)} .
\]
Scale the increments by v and account for the density
Jacobian. Thus screening to a deeper cutoff moves the
same expected prime count onto a smaller list. More
generally, under independent increments with any
locally integrable intensity below v, that part factors
out of the conditional law given **zero** such increments.
A shallow excess in one group of rows can predict
deeper yield only with some further link across scales.

### Finite error without integrating millions of intervals

Write \(r(x)=F_a(x-1)/F_a(x)\). Then
\((1-1/x)^a\le r(x)\le1\), by integrating
\(F'_a/F_a\le a/x\). Hence \(F_a(x)/x^a\) decreases
to a positive limit L, as its logarithmic derivative
\(a(r(x)-1)/x\) has integrable absolute value at infinity.
For \(s>0\),
\[
 \int_0^\infty e^{-sx}\,dF_a(x)
 =\exp\left(a\int_s^\infty e^{-v}\frac{dv}{v}\right)
 \sim e^{-a\gamma}s^{-a}.
\]
The integral plus \(\log s\) tends to \(-\gamma\)
by integration by parts and \(\Gamma'(1)=-\gamma\).
On the other hand integrating the transform by parts
including the atom at zero gives
\(\int_0^\infty e^{-t}F_a(t/s)\,dt\).
Multiplication by \(s^a\) and dominated convergence
give \(L\Gamma(1+a)\) since \(F_a(x)\le\max(1,x^a)\).
Thus \(L=e^{-a\gamma}/\Gamma(1+a)\).

For \(0<a\le1.1,\ x\ge4\) the [replay](gfn_size_conditioning.py)
uses the sharper finite bound
\[
 \left|\log\frac{F_a(x)}{Lx^a}-\frac{a^2}{x}\right|
 \le\frac2{x^2}.
\]
Indeed for \(t\ge4,\ c=\max(1,a)\), put
\(J=\int_{t-1}^t a r(s)\,ds/s\). Since
\(1-r(s)\le c/s\),
\[
 \frac at-\frac{ac}{t(t-1)}\le J\le
 \frac at+\frac{a}{2t(t-1)},\qquad J\le\frac a{t-1}.
\]
Use \(J-J^2/2\le1-r(t)\le J\). The error from
\(a/t\) is below \(2.69/t^2\). Integrating against
\(a\,dt/t\) proves the stated bound with room to spare.

For \(a=1\), \(\omega(u)=F_1(u-1)/u\) is the
Buchstab function. On \([1,2]\) it is \(1/u\).
On each \([i,i+1]\), \(i\ge2\),
\[
 u\omega(u)=i\omega(i)+\int_i^u\omega(t-1)\,dt .
\]
Every value is in the preceding range with at least
\(i/(i+1)\) common weight at \(\omega(i)\).
Starting at diameter \(1/2\), the range therefore
contracts to the limit \(e^{-\gamma}\) with error
at most \(1/(\lfloor u\rfloor+1)!\). The singleton
probability is \(1/(u\omega(u))\). Relative to a
naive independent continuation to half the bit length,
whose survival is \(2/u\), the correction is
\(1/(2\omega(u))\), asymptotic to \(e^\gamma/2\).
This explains the inherited terminal factor **within
this prior**. Applying it again to the conditional
probability would double count it.

## Arithmetic residue constraints

For \(N=B^n+1\), \(n=2^{23}\), write \(B=2^s d\)
with d odd. Every prime divisor q has
\(q=1+2nk\), and \(B^n\equiv-1\bmod q\) implies
\((B/q)=(-1)^k\). By [reciprocity](gfn_sign_prefix.md#conditional-law-and-variance),
this is \((q/d)=(-1)^k\).
Modulo \(4nd\), the permitted residue classes G
are the kernel of a character on the units congruent
to one modulo \(2n\). For each unit modulo d, exactly
one choice modulo \(4n\) has the prescribed parity.
Thus \(|G|=\varphi(d)\), and N itself is one modulo
\(4nd\) on the physical grid.

As a model, give each increment an independent uniform
mark in G. For **every** positive number of increments
the product is uniform on G. Conditioning that product
to equal N therefore gives exactly the same singleton
rate. The same holds for any joint subgroup of additional
marks sampled uniformly, with target in the subgroup.
An empirical bias or a dependency between marks
requires separate measurement.

More precisely, suppose the relative mass functions
on G are \(1+h_i\), where the \(h_i\) have zero mean
and \(\|h_i\|_\infty\le\delta<1\), allowing dependence
on the given sizes. Conditional independence of the
marks gives product density \(1+h_1*\cdots*h_j\)
under normalized group convolution. Every cross term
with a constant and a zero-mean factor vanishes. The
error is at most \(\delta^j\). With p the unmarked
singleton rate, conditioning on the product multiplies
the odds \(p/(1-p)\) by a factor between
\((1-\delta)/(1+\delta^2)\) and
\((1+\delta)/(1-\delta^2)\).
For 15 small groups the driver checked 24,474 tuples
of lengths one through four, 312 product counts,
uniformity and the error bound with \(\delta=1/4\).
These congruences are necessary for true factors.
Uniformly random marks are an added hypothesis.

## An independent discrete calculation

Use integer sizes j starting at h and weights \(a/j\).
The partition weights
\(Z_m=[z^m]\exp(\sum_{j\ge h}az^j/j)\) give singleton
probability \(a/(mZ_m)\) for \(m\ge h\). Equivalently
weight each permutation of m by \(a^{\#\text{cycles}}\)
and allow only cycle lengths at least h. A cycle on j
labels can be ordered in \((j-1)!\) ways, giving the
same exponential generating function. The check
enumerated all 46,233 permutations at lengths one
through eight and verified 108 mass identities.
At \(m=3h\), the denominator of the singleton
probability is \(1+a\sum_{j=h}^{2h}1/j\), within
\(a/h\) of the continuum \(1+a\log2\).

For \(a=1\), \(Z_0=1,\ Z_1=\cdots=Z_{h-1}=0\)
and \(mZ_m=(m-1)Z_{m-1}+Z_{m-h}\) from \(m=h\).
Every block \([ih,(i+1)h-1]\) for \(i\ge2\)
is within the previous range. Its common weight
at \(Z_{ih}\) is at least \(ih/((i+1)h-1)\), by
telescoping the recurrence. Starting with
\(Z_m=1/m\) on the first block, the diameter on
block i is at most \(1/(i+1)!\). The generating
function equals
\((1-z)^{-1}\exp(-\sum_{j<h,\ j\ge1}z^j/j)\).
The numerator is entire, so \(Z_m\to e^{-H_{h-1}}\)
where \(H_j\) here denotes a harmonic number.

This discretization changes the implied singleton
rate if the bin width is held fixed. Relative to the
continuous value at the same H and b, the limiting
ratios are as follows. The finite coefficient check
at the end of block 100 gave relative error below
\(10^{-30}\) in all six cases.

| b | First label b | First label b+1 |
| ---: | ---: | ---: |
| 44 | .988658131 | 1.011384915 |
| 79 | .993677605 | 1.006335748 |
| 83 | .993981988 | 1.006030108 |

### Integrating each bin

Use \(\log(1+1/j)\), the exact mass of \([j,j+1)\),
from j=b. Put \(c_j=1/j-\log(1+1/j)\),
\(0\le c_j\le1/(2j^2)\). Their sum is
\(C=\gamma+\log b-H_{b-1}\le1/(2(b-1))\).
Multiplying the original series by
\(A(z)=\exp(-\sum_{j\ge b}c_jz^j)=\sum a_rz^r\)
therefore gives limiting coefficient \(e^{-\gamma}/b\)
by absolute summability. The original shift disappears.

For \(M=\lfloor m/2\rfloor\), the tail sum of
\(|a_r|\) from M is bounded by \(e^C(1+C)/M\).
In the term of order l at least one index must be
at least \(M/l\). Sum over its l possible positions,
use \(\sum_{j\ge J}c_j\le1/J\) for integer J and
sum \(l^2 C^{l-1}/l!\). For a single coefficient
at m the other indices fix that large index, costing
at most \(l^2/(2m^2)\) instead, so
\(|a_m|\le e^C(1+3C+C^2)/(2m^2)\).
In the convolution, \(0\le Z_t\le1/b\) for \(t\ne0\)
with negative indices set to zero. Treat \(Z_0\)
separately. At physical sizes the absolute deviation
of the corrected coefficient from \(e^{-\gamma}/b\)
is at most
\[
 e^C\left(\frac1{101!}+\frac{1+C}{bM}
                   +\frac{1+3C+C^2}{2m^2}\right).
\]
Use \(1-1/(2m)\le m\log(1+1/m)\le1\) in the
numerator too. The resulting relative singleton
error is below \(1.25\cdot10^{-8}\) throughout the
physical height interval at all three cutoffs. The
raw .63% shift at b=79 is a binning artifact.

## Inventory and annual capacity

For this stress test only, use independent candidate
labels conditional on the 44-bit inventory. The
unadjusted chance from s rows at a common rate p is
\(1-(1-p)^s\). The [driver](gfn_size_conditioning.py)
uses directed balls with the finite error proved above.
It brackets each crossing by integer bisection since
\(F_a(u-1)\) increases strictly in a for \(u>2\).
Take heights 332,192,807 and 333,192,839 as the two
bit-length scenarios. These are common modeled sizes,
not the real logarithm of each individual candidate.
The wider case gives the following results.

| Intensity a | Relative prime rate at 79 | Gross on 1,653,856 at 79 | Gross on 3,271,642 at 44 | Required at 44 for 50% |
| ---: | ---: | ---: | ---: | ---: |
| .99 | 1.15324552 | .55310824 | .59041988 | 2,540,524 |
| 1 | 1 | .50262477 | .53675192 | 2,947,046 |
| 1.01 | .86717397 | .45427683 | .48489781 | 3,418,396 |

The unit-intensity continuous rate at 79 is
\(4.22292152027\cdot10^{-7}\) at the wider endpoint.
Under this law the measured 44-bit inventory supplies
an expected 1,822,180 rows through 79 and 1,734,364
through 83. These expectations do not replace the
[signed exposure and cap bounds](gfn_sign_pairs.md#repricing-after-the-44-bit-census).

The **entire** 44-bit inventory crosses .5 gross for
a between 1.0070420872 and 1.0070420873 at the wider
endpoint, or between 1.0072461698 and 1.0072461699 at
the shorter one. For the unadjusted quota target
.502624774497 the respective brackets are
[1.0065321838, 1.0065321839] and
[1.0067361585, 1.0067361586]. At 1.01 the deficit is
146,754 entrants at the wider endpoint even with free
testing. This a scales the **factor intensity** at all
remaining sizes. It is distinct from multiplying the
final prime probability by .99 in the campaign pricing.

The [existing chain bound](gfn_symmetric_carry.py)
allows a very generous annual comparison. Give each
initial test only 332,192,433 steps at the faster
6.313053088 ms phase. Grant free screening, preparation,
recovery, proof and verification. A 365.25-day T4 year
fits at most **15** tests of that chain. For 15
independent unranked 83-bit survivors the .5 crossing
occurs between .2058047810 and .2058047811 at the
wider endpoint or .2058462803 and .2058462804 at the
shorter one. Reaching this through a common scale
change would require eliminating about 79.4% of the
remaining intensity. This ceiling addresses this
chain and prior only.

## What the observed screens test

The [40–42 records](gfn_progression.md#exact-eliminations)
and [42–44 records](gfn_progression_holdout.md#holdout-results)
give two successive censoring intervals. For each
prime \(q=1+2^{24}k\) use \(r_q=1/(2k)\) from the
[random-unit law](gfn_survival_product.md#dependence-calculation).
Let \(h=-\sum\log(1-r_q)\) over a band and estimate
\(a=-\log(\text{fraction surviving})/h\). The replay
regenerated the progression primes. In order the
exposures are .048894036031108 and .046694975502178.
The entire 3,600,000-row census gives 1.00160677
and .99944904, or 1.00055272 across both.

Among seven disjoint consecutive 500,000-row groups
the three smallest early estimates are groups 5, 2
and 3, numbering from one. Exclude the final partial
group. On the later bands these three pooled give
.99830337 versus 1.00116336 for the other four. The
correlation over groups is .281127. Removing any one
group with the original partition fixed leaves a
contrast between .00091143 and .00421748. But six
of the 35 possible triples have at least this contrast.
The choice was retrospective and the products share
axes. The rank is a descriptive check. This supplies
no validated selection advantage.

### A one-sided test of persistent intensity changes

Use a separate hybrid hypothesis. On the measured
40–44 bands assign fresh random units, including
parities, at each q. Adjust the marginal strike
probability to \(p_q=1-(1-r_q)^a\) by independently
discarding strikes when \(a<1\), or independently
discarding extra survivors when \(a>1\). After 44
use the size-conditioned law with that same a.
Equality of the two parameters is a testable modeling
choice. It does not follow from the size calculation.

Write \(C_0=3,600,000,\ S=\exp(-ah)\) and
\(U_q=\prod_{q'>q}(1-p_{q'})\). Reveal q in order.
The Doob increment of the final survivor count is
\(U_q\sum_{\rm alive}(p_q-I_{iq})\), with \(I_{iq}\)
the adjusted strike. The two-row minor bound gives
positive covariance at most \((g_{ij}-1)r_q^2\)
before independent thinning, which cannot increase
this bound. The [neighbor counts](gfn_shift_four.md#supply-beyond-40-bits)
give \(\sum_{j\ne i}(g_{ij}-1)\le6937+373\cdot75=34912\).
Consequently the predictable variance is at most
\[
 V=C_0\left(\frac{1-S^2}2+34912\sum_q r_q^2\right).
\]
The diagonal telescopes by
\(p_q(1-p_q)\le(1-(1-p_q)^2)/2\). Drop the \(U_q^2\)
on off-diagonals. For positive excess t over \(C_0S\)
at \(a\ge1\), every increment is bounded above by
\(c=C_0a\max r_q\). Use Freedman's upper bound
\(\exp(-t^2/(2(V+ct/3)))\). For negative excess
use Cantelli's \(V/(V+t^2)\) since the predictable
variance bound also bounds the variance. The observed
count is 3,271,642. The calculations use four terms
of the log series and a geometric tail.

| a | Observed minus expected survivors | One-sided probability upper bound |
| ---: | ---: | ---: |
| .206 | −258,162.58 | .00000152 |
| .99 | −3,301.85 | .030407 |
| 1.006533 | +1,869.70 | .008196 |
| 1.007247 | +2,092.85 | .002524 |
| 1.01 | +2,953.14 | .00000888 |

These are individual model tails for the indicated
directions. A prime-researcher retaining the future
weights obtained slightly sharper upper tails .00761,
.002295 and .00000724 in the last three rows. The
simpler replay suffices to see the sensitivity.
Monotone coupling extends the last row to larger
intensities and the first to smaller ones. The census
weighs against large shifts **already present in both
measured bands** under this hypothesis. It cannot
exclude changes starting beyond 44 bits or establish
the prime probability under prescribed signs.

## Decision and reproduction

Keep the [sustained estimate](gfn_warp_soak.md#repricing-the-campaign)
of **112,541.954 T4-years** at .500087958319 modeled
success including 109,671.572 on initial jobs,
1,176.730 on retries, 119.126 fixed and 1,574.526 on
screening, with proof, independent replay and audit
included. At .99 times the final prime rate retain
113,663.747. Neither the discretization difference nor
the historical contrast earns a time saving. No full
target test, new label, accelerator work or prize claim.
The two local M4 runs used 1.82 CPU / 1.87 wall seconds,
peak RSS 93,519,872 bytes. The independent exploration
used .79 CPU seconds. The next check should account
for the observed signs before spending on additional
progression bands.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_size_conditioning.py
~~~
