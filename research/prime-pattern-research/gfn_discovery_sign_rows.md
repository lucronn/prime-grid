# Whole-key omissions by quadratic signs on the shift-four grid

## Protocol before the incidence and rank checks · December 21, 2026

Keep the [fixed 40-bit panel](gfn_shift_four.md#inventory-and-the-shared-calculation)
of 3,600,000 distinct \(D=xy\). For a proposed progression
position \(q=1+2^{24}k\), test the necessary condition
\((D/q)=(-1)^k\) on the unique presentations incident to
each of the 4,800 native axis keys. A compatible unique edge
forces that key for a native join if every retained candidate
needs either a sign rejection or a pair. Grant completely
free signs and choices of presentation for repeated products.

* Rebuild only the archived 40-bit census, verify its hashes,
  the [incidence totals](gfn_discovery_star_rectangles.md#rectangle-occupancy)
  and both axes. For every key report its private degree and
  the binary rank of differences of the opposite odd valuation
  vectors. Predict minimum difference rank above 100 and every
  star forcing the individual quadratic signs of the first
  20 primes from five to be positive before isolation is possible.
  Reject each prediction on any exception. Measure the two
  sides separately. Keep all unused outcomes and larger bands
  out of the study.
* For independent fair signs in one position derive the exact
  per-key probability at either parity and an upper bound for
  arbitrary partner losses from that star. Verify the affine
  conditions and the pinned coordinates on exhaustive small
  examples and via a separate elimination on physical examples.
  For a deterministic stress test extract four disjoint bases
  successively. Allow up to three adversarially deleted neighbors.
  Test if at least ten common odd primes still have to be squares.
* Bound the actual number of exceptional positions for
  \(1\le k<13\cdot2^{56}\) by an additive large sieve with
  the common pinned primes, with and without deletions. Use
  squarefree products, counting them by upward-rounded
  \(1/32\)-bit log weights and exact integer arithmetic. Also
  compare with direct one-period counting using just a prefix.
  Predict fewer than 1 in 10,000 raw positions even before
  factoring or verifying primality of q for the undeleted case.
  Require adversarial cases with weak ranks, and examples at
  composite q. Price only a clearly stated linear sensitivity.
  Compare with the [earlier sign experiment](gfn_aligned_octet_masks.md#whole-key-tests-using-the-signs)
  on a different grid. No new candidate labels, fit, target
  powers, new progression bands, cloud or GPU work.

## What a sign can certify

For the **whole fixed 40-bit panel**, even free quadratic signs
permit skipping at most **0.000032077% of all raw key visits**,
allowing any choice of alternative presentation. This deterministic
bound includes composite positions passing the small-prime mask.
It applies to a full native search for divisors of the panel.
Previous genuine strikes can thin the panel, and an adaptive
policy may offer to test just a subset of the survivors.

Let \(L=2^{23}\) and \(q=1+2^{24}k\), with
\(1\le k<13\cdot2^{56}\). For \(q\mid(16D)^L+1\), every prime
factor r of q satisfies \(\operatorname{ord}_r(16D)=2^{24}\),
so \(r=1+2^{24}j_r\) and \((D/r)=(-1)^{j_r}\). Multiplying
these congruences modulo \(2^{25}\), counting r with
multiplicity, gives \(k\equiv\sum j_r\bmod2\).
Consequently the Jacobi symbol satisfies
\[
                     (D/q)=(-1)^k .
\]
This sign is a necessary condition for q itself to divide
the candidate. Eliminating one divisor position never labels
a candidate prime or composite. All odd factors of both axes
are at most 2,017, so each is a unit for positions passing
the [8,192 mask](gfn_axis_pruning.md#scope-and-test--december-21-2026).
The bound below counts every k satisfying the resulting
restrictions, regardless of any further mask or primality test.

Fix one key x and its opposite neighbors y for which xy
is in the 40-bit panel with a **unique** representation.
Call those edges private. A sign-compatible private edge
requires both endpoint keys when using only signs to decide
which native joins can be omitted. Repeated products might
impose extra obligations. Give all such edges free coverage
to favor omissions. A fixed x with any compatible private
neighbor therefore cannot be omitted. The same statement
holds with the axes reversed.

Let \(v(z)\) record the parity of each odd prime valuation
on z. The two-part drops out because \(q\equiv1\bmod8\).
Write \(\sigma_p\) for the bit of the sign \((p/q)\), with
one denoting negative. A key can be omitted by signs only
if every private edge satisfies
\[
       \sigma\cdot(v(x)+v(y))=1+(k\bmod2)
             \quad\text{over }\mathbb F_2.
\]
Thus \(\sigma\) annihilates all differences \(v(y)+v(y')\).
Whenever the coordinate unit vector for p belongs to that
difference span, \(\sigma_p=0\). Call p pinned at that key.
By quadratic reciprocity \((p/q)=(q/p)\) even if q is
composite. Hence q must be a nonzero square modulo p.

## Binary ranks and deletion controls

The [driver](gfn_discovery_sign_rows.py) forms the matrix with
rows \((1,v(y))\). Let s be its rank. Its zero-first-coordinate
row subspace is exactly the embedded difference span,
of dimension \(s-1\). To obtain all pinned primes at once,
eliminate the bit-packed columns, retaining their relations.
A coordinate unit vector is in the row span exactly if that
coordinate is zero in every basis relation of the nullspace.
The same relations test membership of \(u=(1,v(x))\).
The map \((a,v)\mapsto v+a v(x)\) has kernel generated by
u. The rank r of the product vectors \(v(x)+v(y)\) is
\(s-{\bf1}_{u\text{ in row span}}\).

The physical rank ranges were as follows. Each row summarizes
2,400 keys, one for each value on the indicated side.

| Key side | Private neighbors | Difference rank | Product rank | Number of pinned primes | Key at minimum difference rank |
| --- | ---: | ---: | ---: | ---: | ---: |
| Left | 691–1,630 | 260–304 | 260–304 | 260–304 | 243100 |
| Right | 688–1,683 | 223–254 | 223–255 | 223–254 | 223300 |

At odd k the affine equations for isolation are homogeneous,
so under independent fair prime signs their probability is
\(2^{-r}\). At even k an odd relation among product vectors
prevents isolation. Such a relation exists exactly when u is in
the augmented span. Otherwise isolation again has probability
\(2^{-r}\). The expected isolated-key counts per position under
this auxiliary model are below these limits.

| Key side | Even k | Odd k |
| --- | ---: | ---: |
| Left | \(3.849\cdot10^{-86}\) | \(6.844\cdot10^{-79}\) |
| Right | \(1.144\cdot10^{-72}\) | \(2.179\cdot10^{-67}\) |

For any b adversarial deletions in a star, even after observing
the signs, a necessary condition for isolation is at most b
compatible edges in a fixed independent set of r rows. Their
signs are independent fair bits in this model. Sum
\(2^{-r}\sum_{j=0}^b\binom rj\) over all keys and multiply by
\(13\cdot2^{56}\), rounding the number of positions up. The
following upper bounds on the chance of **any** omission
require no independence between keys or positions. They do
assume the auxiliary fair signs, a stronger assumption than
the prescribed-sign campaign model.

| Deletions per star | Upper probability |
| ---: | ---: |
| 0 | \(2.041\cdot10^{-49}\) |
| 4 | \(2.109\cdot10^{-41}\) |
| 8 | \(2.901\cdot10^{-35}\) |
| 16 | \(2.401\cdot10^{-25}\) |
| 32 | \(1.426\cdot10^{-10}\) |

A deterministic deletion control uses four disjoint row bases.
Choose the independent pivot rows from the transposed
elimination, remove them and repeat on the remaining rows.
Each successive basis spans the residual list. For b losses
at least one of the first \(b+1\) bases is untouched, so
every coordinate pinned by all these bases remains pinned.
Intersect those certificates across all stars. With zero
losses the complete list of common pinned primes is

~~~text
5 7 11 13 17 19 29 31 37 41 43 47 61 67 107 127 191
~~~

Only the first six consecutive odd primes starting at five
occur, rejecting the first-20 prediction. For one, two and
three deletions the certificates contain respectively 11, 9
and 7 common primes, rejecting the proposed ten-prime
certificate at the last setting. These are lower bounds on
the robust pinned sets. A different basis choice could do
better. The seven certified through three losses are
5, 7, 11, 13, 17, 19 and 29.

## Counting physical positions

Take \(K=13\cdot2^{56}\). At a pinned prime p exactly
\((p-1)/2\) residues of k modulo p are allowed by the square
condition. For a set P of pinned primes and every \(Q\ge1\),
the [additive large sieve](gfn_discovery_rational_panel.md#one-arbitrary-rational-quadratic-map)
gives
\[
 \#\{1\le k<K:\text{all conditions hold}\}
 \le \frac{K-2+Q^2}{
    \displaystyle\sum_{\substack{m\le Q\\m\mid\prod_{p\in P}p}}
                    \prod_{p\mid m}\frac{p+1}{p-1}}.
\]
Here the sieve weight is \(p/((p-1)/2)-1\).
To count a subset of the denominator, give p cost
\(c_p=\lceil32\log_2 p\rceil\) and include terms with
total cost at most \(32\log_2 Q\) at \(Q=2^j\) for
\(0\le j\le44\). Compute the costs by integer bit lengths
of \(p^{32}\). The driver multiplies the truncated generating
polynomials, rounding each newly added weight down in units
of \(2^{-30}\). It retains the best integer cap. For comparison
at each prefix of P with product m the direct count is at most
\(\lceil(K-1)/m\rceil\prod_{p\mid m}(p-1)/2\) by the Chinese
remainder theorem. Both bounds hold on the same fixed inputs.

| Lost neighbors at each key | Common pins | Best sieve j | Sieve count at most | Best prefix count at most |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 17 | 28 | 47,996,065,258,011 | 56,787,816,960,000 |
| 1 | 11 | 28 | 344,791,103,487,472 | 207,095,253,120,000 |
| 2 | 9 | 27 | 1,003,153,806,288,623 | 865,421,542,137,600 |
| 3 | 7 | 26 | 3,642,793,022,481,121 | 3,625,363,388,868,480 |

Thus at most .005124% of raw positions permit even one key
omission on the undeleted panel. The sieve satisfies the
1-in-10,000 criterion. In the three-loss case the sharper
direct count gives less than .3871% of positions.

### Per-key refinement after the common-prime calculation

The observed minimum pinned counts of 260 and 223 give a
stronger bound on the total work. For a left key, all pinned
primes lie among the 304 primes from 5 through 2,017. For a
right key use the 254 primes from 5 through 1,619. In each
universe keep the 17 shared primes, then supplement with
the largest remaining primes up to the observed minimum count.
Sorted elements of this worst supplement dominate those from
every actual supplement of the same size. Corresponding
subsets of the actual primes have costs no higher and weights
no lower. This comparison applies term by term to the exact
denominator lower bound, regardless of the rounding used on
the worst list.

At \(Q=2^{29}\) the rounded scaled weights are
4,299,770,710,180,099 and 4,457,851,121,925,619 respectively.
This allows at most 305,902,658,629 and 295,055,006,496
omissions per key. A second calculation multiplied
\((p-1)+(p+1)X^{c_p}\) in reverse order with exact integers,
then divided by \(\prod(p-1)\). It tightened the two bounds
to 305,902,658,415 and 295,055,006,292. Use the weaker
rounded versions for pricing. With equal axis sizes the
fraction of omitted visits among all \(4800(K-1)\) key
positions is below \(3.207679\cdot10^{-7}\).

## Private graph moments

On the same 40-bit panel, 3,343,618 distinct products have
unique presentations. The other 256,382 products account for
531,601 presentations. Put \(A_{ij}=1\) for private cells
and zero otherwise. In the following table the Gram statistic
is the largest absolute row sum of \(BB^T\) for the left
orientation and \(B^TB\) for the right, with
\(B=2A-\mathbf1\mathbf1^T\). Compute each dot product as
2,400 minus twice the Hamming distance, then check the
maximizing row by an unpacked signed matrix-vector product.

| Side | Private squared degree sum | Gram statistic | Repeated degree range | Repeated squared degree sum |
| --- | ---: | ---: | ---: | ---: |
| Left | 4,711,584,274 | 440,156 | 59–990 | 152,331,467 |
| Right | 4,717,009,530 | 459,652 | 0–958 | 158,477,503 |

Consequently \(\|B\|_2\le\sqrt{440156}\). The counts for
the lowest-degree keys on each side, cumulative after sorting
the respective private degrees, are

~~~text
keys        50    100     200     300     400     500     600     800     1000    1200
left     47011  99899  212587  330918  453191  578834  707534  973223  1247982 1530764
right    46457  98506  210000  328260  450480  576085  704455  968495  1241925 1523886
~~~

## Prices and limitations

As a sensitivity, spread all [1,955.374023634318 T4-years of
screening](gfn_discovery_stop.md#a-lower-limit-for-the-same-guarantees)
uniformly over every raw k and key. Even giving the signs free,
the maximum reduction by this route is .000627222 T4-years,
or **5.499 GPU-hours** rounded up. Against the two matched
campaigns the percentages are below .000000558% /
.000000552%, speedup below 1.000000005575× / 1.000000005520×.
No independence or prime-distribution assumption enters that
count. Actual hardware can spend more on a mask survivor than
on an average raw position. No device speed conclusion follows
from a uniform tariff.

A standalone gate could precompute the first five mandatory
signs as a repeating 85,085-bit mask, or 10,636 bytes, with
1,440 positive positions per period. Only then would further
testing be worthwhile. The entire incremental feature,
dispatch and remaining sign budget for this sensitivity is
at most \(2.114\cdot10^{-14}\) seconds per raw k, or less
than \(1.250\cdot10^{-12}\) seconds per first-mask pass
even if the first mask is free. This is a break-even price.
No hardware time was measured or credited. Computing all
304 prime signs, assembling the axis signs and verifying
coverage could only reduce that budget. There is no fitting
or training cost.

The [older whole-key sign study](gfn_aligned_octet_masks.md#whole-key-tests-using-the-signs)
checked 678,400 visits on a different two-list menu, with
rank lower bounds 46 and 18. Its [adaptive extension](gfn_aligned_octet_adaptive.md#a-unit-minor-after-fixing-the-key)
used earlier random lifts. Here the pin and sieve analysis
is deterministic for the specified 40-bit panel, and the
fair-sign deletion calculation is a separate sensitivity.
The measured 46-bit set loses 470,197 products overall.
It does not supply a bound of three losses per star. A
substantial next test requires either the actual later
private graph or a proof controlling the dependence on
the shrinking panel. Under the current campaign, keep
[112,524.691365 / 113,642.000729 T4-years](gfn_discovery_survival.md#joint-support-and-revised-50-price)
for nominal / .99 density and a conditional 50% chance.
The 3,129,803 measured 46-bit survivors have a deeper mean
floor of 1,673,666.78 under the lift model. The prices
include generation, all screening and transfers, 1,562,267 /
1,578,064 primary jobs, retry caps 3,112,200 / 3,143,593,
recovery, proof, independent replay and audit. Savings
credited 0%, speedup 1×. No new prime labels or exclusions.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_rows.py
~~~

Append --degrees to recover the matrix statistics or --bounds
for just the per-key price from the archived minima. The
program uses the existing verified census, with the frozen
first-hit and survivor hashes. On nonempty subsets of the
eight possible binary triples it checked 4,080 key and
parity combinations by explicit signs, including direct
row-space tests of all pinned bits. Repeating one vector
100 times still has rank one. On every 97th key per axis
a separate sparse elimination checked the whole residual
row set and each of the four pivot subsets. The 58 positive
composite controls at toy exponents 4 and 8 covered both
parities, while the same range at 16 and 32 had no positive
composite. The five-prime CRT mask checked its full period.
No unseen exponent label sample entered this algebraic test.

Hashes of the five-field rank records (private degree,
difference rank, product rank, membership of u, number
pinned) as little-endian uint16 by ascending key, left
then right. The last two hashes are private degrees in
that same order and representation.

~~~text
9c2754cd62369e20b7b6ee92a7be6edd482fe54f3c6b329e0d183aa7232aa7c3
dedb49cd430989eb145bf85defff3bba6b64b113ad1c24bb4e361e25a36b5e2d
43c893332f29be27d68d9e3da9a0b244643d9c010a721cfa7d0ac58140b48590
77b5b7c29699dcda7e870e9ddbc4b51214465c8e31d20d1e31180b20a406b657
~~~

The original census and rank run used 5.81 CPU / 5.97
elapsed seconds, including 2.133 CPU seconds for both sets
of rank checks. The degree replay used 4.26 CPU / 4.35
elapsed seconds. The initial rounded per-key calculation
and exact comparison together took 1.40 CPU / 1.50 elapsed
seconds. Total 11.47 CPU / 11.82 elapsed seconds, peak
323,354,624 bytes. One low-priority M4 thread, offline,
with no GPU, cloud use or 46-bit reconstruction.
