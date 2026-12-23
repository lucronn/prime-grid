# Conjugate projections and the price of their ladders

## Protocol before counting, December 21, 2026

Use the [Gaussian norm](gfn_gaussian_norm.md) with the
[clipped axis](gfn_gaussian_clip.md) cutoff R=17,952.
Allow any repeated product grids with either axis norm at
most R, including overlapping axes. Count one representative
per rotation. Retain the original annulus and common-three
exclusion. Require both conjugate orientations of each
product for the direct split-prime join.

Compare the ordinary power 2m with the m-power folded
modulo sign. Check the norm identity and both joins against
direct Gaussian arithmetic at m=64 and 128, a=33 through
40 and 41 through 48 respectively, all eligible b in the
open octant, and every possible split prime through 8192.
Use the least h passing the certificate inequality in each
case. At the physical exponent and h use the first eight
possible split primes and the first 256 points of the
annulus in lexicographic order. Require no disagreement.
Count missed strikes if only the positive projection is used.
Include zero projections and explicit equal-norm controls.

For the circuit test give all oriented inputs and rational
norms through eighth powers for free. Project onto split
Gaussian primes of norm above the square root of R. Bound
the number of independent orientations affordable under
the earlier 13,246-product schedule, allowing products and
quotients, with no charge for the rest of the work. Then
bound distinct signed supply by counting products with
zero, one or two such prime factors, including repeated
factors. Drop clipping of the residual cofactor. Compare
the maximum modeled supply with 1,570,382 jobs at survival
1, .50, .45, .40 and .35. Use the full shell as a control
and verify the upper bound on tiny annuli by enumeration.
Test formal multiplication schedules only. No assumption
of a universal lower bound for modular arithmetic.

## Follow-up after the first bound

The unrestricted cofactor bound at R=17,952 already
missed the 50% survival gate. Count the exact distinct
signed inventory via the first representable divisor pair
of each norm G, excluding the axes and diagonals. Include
the earlier cuts 22,000 and 50,000. Seek the least maximum
axis norm that could meet the common quota at each
preselected survival rate. Check tiny annuli against
explicit Gaussian products. This count allows a single
shared set of keys containing every usable orientation.

## Folding the two target signs

For a split prime q and a chosen \(i^2=-1\bmod q\),
write \(x=a+bi,\ y=a-bi,\ G=a^2+b^2\). For sign
\(\sigma\) the two possible zeros are
\(Fx^m=-\sigma i\) and \(Fy^m=\sigma i\). Put
\(C(z)=\min(z\bmod q,(-z)\bmod q)\). For a projected
product \(x=uv\) with nonzero v, use

\[
 C(u^m)=C(i/(Fv^m)).
\]

This is equivalent to \((F x^m)^2=-1\). It saves one
square per ladder starting from a common eighth power,
20 down to 19 products, **5% or 1.05263×** on that part
alone. Negation and comparison are extra. The target
factor is common to the query side, so charge its setup
and multiplication as needed. Keep all indices with the
same folded key and determine the sign by direct modular
confirmation. A zero projection cannot match either
target. At physical split primes the smallest possible q
already exceeds both axis norms at this cut. Composite
progression positions and failed inversions require their
own handling. Only confirmed proper divisors allow removal.

The [check](gfn_gaussian_conjugate.py) used direct Gaussian
doublings, two independent scalar powers, both target
tests, and recovery of the second power from the first
and the rational norm wherever the first was invertible.
All agreed. The final column drops one projection and
counts missed sign-specific incidences, including a sign
only once when both projections hit.

| m | Split primes | Point-prime pairs | Strikes | Missed |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 5 | 1,255 | 315 | 130 |
| 128 | 1 | 306 | 22 | 12 |
| 4,194,304 | 8 | 2,048 | 52 | 31 |

Three small cases had a zero component. Modulo 257 the
projections can be prescribed independently since the
linear map has determinant \(-2i\). The same norm 65
also gave different 64th powers for \(1+8i\) and \(4+7i\)
under the selected projection. These are sieve checks,
without target primality labels or a survival estimate.

## Independent powers in a multiplicative schedule

Given \(x^m\), compute \(y^m=G^m/x^m\) when x is
invertible. If n pairs already have powered norms, batch
inverting the first coordinates takes one inversion and
\(3(n-1)\) products, then recovery takes n products. If
each norm needs a new ladder, it costs as many powering
steps as the second coordinate under the same free-start
convention. A repeated norm can amortize this cost. The
following bound allows all multiplicative interleavings.

Work with formal Gaussian monomials before projection.
Choose one fixed prime of each conjugate pair over each
split rational prime \(p>\sqrt R\), with \(p\le R\).
Use **both** Gaussian valuations as coordinates when
that rational prime occurs in a supported product.
The raw inputs are axes with norm at most R, conjugates,
their rational norms, and their integer powers through
absolute exponent eight. Also allow any free factor with
zero selected valuations, including units, powers of two
and rational primes above R. A q-dependent free value
must have such a representation. Each charged operation
multiplies or divides two computed values. Require the
individual powered axis keys, up to inversion and factors
with zero selected valuations. Modular additions, arbitrary
lookup values, exponent identities modulo q−1, and common
scales carrying nonzero selected valuations lie beyond
this model.

An axis has at most one selected prime factor, with
multiplicity one. Within each prime pair its projected
raw vector can be \(e_1,e_2\), or for a rational norm
\(e_1+e_2\), multiplied by a scalar of magnitude at most
eight. A nonzero full minor of d raw rows splits into
two-by-two blocks with unscaled determinant of magnitude
one, so its magnitude is at most \(8^d\). Each product
or quotient appends a sum or difference of two rows.
Multilinearity increases the largest absolute minor by
at most a factor two. Full support of both conjugate
products requires both orientations of every participating
prime. The output rows therefore contain a diagonal
minor of magnitude \(D^d\) for power D. This costs at
least \(d\log_2(D/8)\) operations. Separate squaring
ladders attain the bound for the individual generators.
The determinant argument gives no credit for reducing
the number of probes, storage or the rest of key assembly.

## Counting products once

At R=17,952 there are 9,523 eligible rotation classes in
the axis interval and 999 possible large split prime pairs.
Grant every other Gaussian prime of norm at most R except
three for free. Enumerate monomials in them by unique
factorization, keeping both distinct generators of every
smaller split prime, the ramified generator over two and
one generator of norm \(p^2\) per inert p. Let \(B(t)\)
count these monomials of norms in \([L/t,U/t]\).
Each product has at most two large prime factors. A set
S of large rational primes can supply at most

\[
 B(1)+\sum_{p\in S}\left(2B(p)+3B(p^2)
              +2\sum_{q\in S,\ q\ne p} B(pq)\right).
\]

In the repeated case there are three allocations of two
factors over p. A
distinct pair has four, shared across two summands. There
are 69,563 classes in the constant term. Bound each row
by taking its largest \(|S|-1\) interactions anywhere,
then take the \(|S|\) largest rows. This relaxes both
the shared choice of S and the splitting of free factors
across axes. Each conjugate pair away from the axes and
diagonals yields two signed labels, so counting oriented
classes is sufficient. The bound passed 24 exhaustive
small choices of S across three annuli.

| Power | Full-shell floor | Prime pairs at 13,246 products | Signed ceiling | Required survival |
| ---: | ---: | ---: | ---: | ---: |
| 2m | 39,960 | 331 | 1,884,348 | 83.3382% |
| m | 37,962 | 348 | 1,940,042 | 80.9458% |

The [comparison budget](gfn_balanced_warps.md) grants its
entire product count to these ladders. At 50% survival
the folded plan can supply at most 970,021 jobs, with
873,018, 776,016 and 679,014 at 45%, 40% and 35%.
The full shell with all primes gives an upper bound of
2,973,701 before clipping the free cofactor.

## Exact unrestricted full-shell inventory

For any representable divisor pair \(G=rs\) with
\(r,s\le R\), **every** Gaussian integer of norm G can
be allocated to those norms. At an inert prime the
rational valuation of each norm is even, so allocate
half that exponent of the Gaussian prime to each side.
At two allocate the indicated powers of \(1+i\). At
each split prime assign any required number of the
available prime factors to r, leaving the others for s.
The common-three exclusion on G automatically applies
on both sides. Thus the first representable divisor pair
in increasing maximum norm determines when all classes
of G become available.

Count the rotation classes of each axis norm by lattice
enumeration. Multiply the two counts, correcting a common
split prime with valuations e and f by the factor
\((e+f+1)/((e+1)(f+1))\) from unique factorization.
Drop one class for a square or twice a square, which
removes the axis or diagonal, respectively. A bitmap
ensures each G is counted once. Explicit Gaussian
products verified the three tiny full-shell counts.

| Maximum axis norm | Distinct signed labels | Required survival |
| ---: | ---: | ---: |
| 17,952 | 2,524,462 | 62.2066% |
| 22,000 | 2,888,592 | 54.3650% |
| 50,000 | 3,939,192 | 39.8656% |

The first cut able to supply 1,570,382 jobs at 100%,
50%, 45% and 40% survival is 12,244, 26,141, 33,889
and 49,369 respectively. At 35% the cut exceeds 50,000.
These are deterministic inventory limits conditional
on the stated survival fractions. A larger cut admits
additional products and changes the ladder bound.
An unrestricted-size circuit test must account for the
possible co-occurrence of large factors inside one key.

No campaign saving is established. Retain the
[paired prices](gfn_joint_exposure.md) of 112,353.623 /
125,907.976 T4-years including screening, retries and
independent verification at .500088250031 modeled odds.
No device, cloud or full primality test was used.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_conjugate.py
~~~

The M4 first pass and augmented census used .78 and
.89 CPU seconds, .79 and .92 wall seconds. Peak RSS
was 85,000,192 bytes.
