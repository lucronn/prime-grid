# Quartic gates and reuse of the powered Gaussian axes

## Protocol before running · December 21, 2026

At a possible split prime \(q=1+4mk\), choose \(j^2=-1\).
The [Gaussian family](gfn_gaussian_norm.md) requires one of
the projections of \((1+i)^h(a+bi)\) to have m-th power
\(-\sigma j\) or \(+\sigma j\), respectively. Raising the
target to k gives a quartic character gate. Try computing
these tags from Gaussian reciprocity at small axis factors.
Allow the gate to skip entire projections when neither
target can occur. Reject on any lost divisor or bad tag.

Compare the quadratic and quartic filters against direct
Gaussian squaring on the fresh ranges \(a=49,\ldots,56\)
at m=256 and \(a=57,\ldots,64\) at m=512, all \(0<b<a\)
excluding common three. Use the least shift satisfying the
certificate inequality. Visit every split progression prime
through 65,536. Check zero projections explicitly. Also try
1,024 distinct physical coordinate pairs with seed
20261221590 against split positions \(128\le k<256\).
Count actual sign hits and scalar powers still needed on
the two projected inputs when testing both signs.

For the primary reuse test require both signs of every
admissible product of the [clipped axes](gfn_gaussian_conjugate.md)
at maximum norm R=17,952 and R=50,000. Deduplicate unit
rotations, keep the two orientations and exclude every
axis or diagonal product. Assume all other edges are
requested even if the same candidate has another
factorization. Check split primes in the k bands
\([2^{21},2^{22}),[2^{41},2^{42}),[2^{59},5\cdot2^{57})\).
Use Random(20261221591) to draw two distinct primes
per parity per band by direct rejection. Verify the
tags at every Gaussian prime and 512 other axis points
per position by ordinary modular powers. Compare the
optimized edge and vertex counts with explicit small
graphs. Require at least 10% fewer powered vertices in
every band before considering an implementation. Charge
the tag and matching work separately. No transfer of
raw edge savings into the full price. No prime labels,
parameter fitting, candidate exclusion or GPU work.

## Necessary test at a split prime

Use \(i\mapsto j\bmod q\) and write \(\chi(z)=z^{(q-1)/4}\).
Since \(q=1+4mk\) and \(8\mid m\), every Gaussian unit has
character one and m-th power one. The two orientations of
the input can therefore both use the factor \((1+i)^h\).
For \(\epsilon=\pm1\) put
\[
 z_\epsilon=(1+j)^h(a+\epsilon b j).
\]
A hit in orientation \(\epsilon\) at sign \(\sigma\)
requires \(z_\epsilon^m=-\epsilon\sigma j\), hence
\[
 \chi(z_\epsilon)=(-\epsilon\sigma j)^k .
\]
A zero projection cannot hit. When either sign is useful,
odd k permits both nonreal units and even k permits just
\((-1)^{k/2}\). Squaring the condition gives the weaker
quadratic tag \((-1)^k\). Only a confirmed proper divisor
can remove a candidate. If a probable split position is
composite, a failed character test at that position carries
no evidence of primality or compositeness of an input.

## Computing the tags

Represent \(q=s^2+t^2\) with s odd and \(s+t=1\bmod4\).
Use Cornacchia's descent from a root of minus one, rotate
and choose the primary associate \(\lambda=s+ti\).
Set \(j=-s/t\bmod q\). For a Gaussian prime factor
\(\rho\) of an axis, rotate to its primary associate when
odd. The quartic character at \(\lambda\) is unchanged by
rotation. The quartic reciprocity sign is one because
\((q-1)/4\) is even. Thus
\[
 (\rho/\lambda)_4=(\lambda/\rho)_4 .
\]
The right symbol is computed at the much smaller axis
prime. For \(\rho=a+bi\) of split norm p use
\(j_p=-a/b\bmod p\) and identify the exponent of the
unit among \(1,j_p,-1,-j_p\) for
\((s+t j_p)^{(p-1)/4}\). For an inert rational prime p
compute \((s+ti)^{(p^2-1)/4}\) in the quadratic field
modulo p. For the ramified factor, \((1+j)^2=2j\)
and \(4\mid(q-1)/8\) give
\(\chi(1+j)=2^{(q-1)/8}\). Exponents of the four units
add modulo four through the Gaussian factor table.
This construction assumes the small axis factors are
coprime to q. All physical grid positions exceed U.

Each composite orientation is assigned a prime parent
and a smaller cofactor by listing products of every prime
of norm at most \(\sqrt R\) with its possible cofactors.
This covers composites by unique factorization. Process
the resulting table by increasing norm. Direct powering
at q verified the tags for all generators and 512 composite
classes per position and per grid, 98,292 checks in total.

## Individual controls

The [replay](gfn_gaussian_gate.py) compared sign-specific
hits to a two-coordinate Gaussian recurrence. Counts
are projected scalar powers for both signs together.

| m | Primes | Point-prime pairs | Hits | All | Quadratic | Quartic |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 15 | 5,685 | 215 | 11,370 | 5,702 | 4,585 |
| 512 | 6 | 2,514 | 188 | 5,028 | 2,510 | 1,681 |
| 4,194,304 | 14 | 14,336 | 79 | 28,672 | 14,302 | 10,171 |

All 482 signed divisor hits agreed. For each of the
35 primes one more test forced a zero projection. The
physical individual inputs would avoid 64.5264% of the
m-power evaluations (2.8190× on this count) if tags
were already known. The individual checker evaluates
tags by direct reference powers. Obtaining a fresh
quartic tag that way needs a longer exponent than m
for \(k>1\). This count gives no timing credit.

## Reuse on clipped products

For a projected product of two axes with unit exponents
c and d, both signs allow
\(c+d=k-53e\bmod 2\) when k is odd and
\(c+d=k-53e\bmod 4\) when k is even, where e is
the unit exponent of \(1+j\). For each axis of norm r
the partner interval is \([\lceil L/r\rceil,
\min(R,\lfloor U/r\rfloor)]\). Count partners of the
required tag by prefix differences. The product is on
an axis or diagonal exactly when the partner direction
agrees with the conjugate direction modulo \(\pi/4\).
Normalize each direction into the first octant by exact
integer rotations and divide out its coordinate gcd.
Subtract matches from a separate prefix sorted by
direction and norm. All 63 explicit small graph cases
agreed, including the nonempty vertex counts.

The following counts include repeated factorizations
and ordered edges. There are four positions per band.
The active vertex count is per position and was identical
for all, quadratic and quartic joins in every case.

| R | First k bit | All edges | Quadratic | Quartic | Active vertices |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 17,952 | 21 | 36,316,200 | 18,154,244 | 13,609,663 | 9,521 |
| 17,952 | 41 | 36,316,200 | 18,161,166 | 13,620,037 | 9,521 |
| 17,952 | 59 | 36,316,200 | 18,155,400 | 13,614,926 | 9,521 |
| 50,000 | 21 | 91,676,472 | 45,843,422 | 34,379,263 | 33,831 |
| 50,000 | 41 | 91,676,472 | 45,842,484 | 34,379,699 | 33,831 |
| 50,000 | 59 | 91,676,472 | 45,834,380 | 34,372,964 | 33,831 |

The two grids shed 62.5102% and 62.5015% of edge
incidences. **Zero of 520,224 active vertex instances**
lost its last compatible partner, for 0% saved on this
powered-key count (1.0000×). The gate misses the 10%
test in all six panels even if its cost is waived.
This measures the requested full product graphs. A sparse
choice of representatives for duplicate products or a
selected surviving inventory may behave differently.
The 12 prime positions give no uniform guarantee over q.

For R=17,952 there are 2,026 split generators, 16 inert
ones and the factor above two. For R=50,000 the counts
are 5,098, 25 and one. A left-to-right binary power
starting with its leading bit needs
\(\operatorname{bitlength}(e)-1\) squares and
\(\operatorname{popcount}(e)-1\) further products.
Summing at the split generators gives 20,200 squares
and 9,750 further products for the smaller grid and
58,670 and 28,358 for the larger one. In the quadratic
fields the corresponding counts are 138 and 59, then
250 and 112. These are small-modulus operations. Also
charge the initial root and primary representation of q,
the ramified character if unavailable, reductions and
unit decoding, 10,484 or 29,782 composite-tag additions,
prefix construction, range queries and direct checks.
The Python checker uses right-to-left inert powering
with an extra last square and a multiply from one.
Tag setup outside these complete grids could be cheaper.

No target prime labels or improvement in the [full
campaign cost](gfn_joint_exposure.md#repricing-at-a-slower-measured-control)
of 112,353.623 / 125,907.976 T4-years at .500088250031
modeled delivery. The next test would need concentrated
tag neighborhoods in a smaller graph that still has
the required distinct supply and deep survival.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_gate.py
~~~

The M4 replay used 2.90 CPU / 10.27 wall seconds,
peak RSS 65,060,864 bytes. The separate small exponent
count used .23 CPU / .69 wall seconds, peak 28,786,688
bytes. No GPU or cloud use.
