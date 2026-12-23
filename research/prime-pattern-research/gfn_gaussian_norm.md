# Gaussian norm candidates at a dyadic exponent

## Protocol frozen after a proof pilot · December 21, 2026

The [Gaussian Mersenne test](gfn_gaussian_pilot.md) used one
Gaussian base and varying odd prime indices. The
[cyclotomic companion](gfn_phi6.md) varied rational bases.
Here vary both coordinates of a Gaussian integer, fix a large
power-of-two index, and perturb by either imaginary unit. The
proposed saving comes from a longer final run of plain
squares and one conclusive Euler test. Challenge it with
split and inert divisors, supply and arithmetic costs.

A small pilot used 2 through 11 for the larger coordinate,
m=8,16,32 and the least half-bit shift meeting the condition
below. All 312 labels matched FLINT, 18 were prime and 183
prime-divisor occurrences through 2048 met the order rules.
A counting pilot chose m=2^22 and scale 2^(53/2) for supply.

* Take disjoint new intervals a=12 through 18 at m=16,
  then a=19 through 24 at m=32, every b from 1 to a−1
  excluding a and b both divisible by three. Use both signs.
  Set h to the least positive integer such that
  \(2^{hm/2}>G^m+1+2G^{m/2}\), where \(G=a^2+b^2\).
  Check all primality conclusions against FLINT's deterministic
  primality method. Check all divisor primes through 4096 by
  direct evaluation and independent order restrictions,
  including the necessary inert congruence and multiplicity.
  Exercise arbitrary signed rays, axes and diagonals as controls.
  Reject on any discrepancy.
* Try ranking by the negative Jacobi symbol of seven as
  a second small witness after identical sieving through 97.
  Restrict the test to pairs with both signs surviving and
  opposite rankings. Condition on the number of discordant
  labels and compare with independent fair assignment of
  which sign wins in each such pair. Require one-sided
  binomial upper tails below .025 at both lengths. This is
  an exploratory matched-pair diagnostic. No learning or
  unproved exclusion.
* Recount the full physical annulus in integer arithmetic,
  then take 4,096 distinct raw signed ranks with Python
  Random(20261221571), sorted by a, b and sign − then +.
  Enumerate every possible prime divisor through 36 bits,
  sample the first strikes and verify each with direct
  Gaussian arithmetic. Keep the 32-bit checkpoint. Require
  the one-sided 95% Hoeffding lower rate through 36 times
  raw count times .90 times \(36/(83+\log_2(5/4))\) to
  exceed 1,625,149. The extension beyond 36 is explicitly
  conditional. Report failure if any gate misses.
* At the prior paired rates, budget initial exponent work
  alone across the endpoint widths. Compare to the full
  prior prices and to a hypothetical replay. Count ordinary
  split-transform planes for Gaussian digit packing and
  charge the need for extra proof, memory, screening,
  retry and verification evidence before any calendar credit.

### Follow-up fixed after the shallow sample

The first sample never needed an inert-axis evaluation. Check
the necessary inert condition over the entire annulus without
enumerating the whole high progression. Remove the cofactor-one
case from this count and budget its direct test separately.
Check every other possible position by the two divisors on
either side of the square-root threshold. Retain only prime
positions and verify the full Gaussian congruence at each
matching raw pair. Check small actual inert hits against the
same enumeration. Extend the packing diagnostic to eight
and sixteen Gaussian digits. Include the cost of dense lift
rows alongside any reduction in transform words.

### Single-product-grid test before counting

The split-prime screen would benefit from writing the
Gaussian input as a product of two short independent axes.
Bound the raw distinct signed supply of every complete
rectangular product inside the norm annulus with each axis
at most 16,384 Gaussian integers modulo units. Use exact
small-axis lattice counts, a disk-area upper bound for
the large axis, and norm-ratio intervals of width 1/256.
Compare to the full 1,570,382 quota before any strike.
Report the ceiling even if it misses the rejection gate.

## Certificate and distinctness

Let \(m\ge8\) be a power of two and \(\gamma=a+bi\ne0\)
a Gaussian integer with \(3\nmid\gcd(a,b)\). Put
\[
 G=a^2+b^2,\quad \pi=(1+i)^h\gamma,\quad F=2^{hm/2},
 \qquad \gamma^m=A+iT.
\]
Then \(\pi^m=F\gamma^m\). For either \(\sigma=\pm1\) take
\[
 N_\sigma=\operatorname{Norm}(\pi^m+\sigma i)
 =F^2 G^m+2\sigma F T+1 .
\]
If \(F>G^m+1+2G^{m/2}\), a **necessary and sufficient**
test of primality is \(3^{(N_\sigma-1)/2}=-1\bmod N_\sigma\).

* Reduction modulo 3 takes place in the field of nine elements,
  where the nonzero image of \(\pi\) has eighth power one.
  Thus \(N_\sigma=2\bmod3\) and \(N_\sigma=1\bmod4\).
  Quadratic reciprocity and Euler's criterion give necessity.
* On a pass the order of 3 at every prime divisor contains
  the entire two-part of \(N_\sigma-1\), in particular F.
  A composite would split as \((1+Fu)(1+Fv)\) with positive
  integers u and v, also for repeated factors. Then
  \(F(uv-G^m)=2\sigma T-u-v\). The right side is less
  than F, so \(uv\le G^m\), hence
  \(u+v\le G^m+1\). Its absolute value is now strictly
  below F. Thus \(uv=G^m\) and \(u+v=2\sigma T\).
  This contradicts \(u+v\ge2G^{m/2}>2|T|\).
  Indeed A cannot vanish, since that would give
  \((\gamma/\bar\gamma)^m=-1\) in the Gaussian field.
  Its only roots of unity are the four units, whose
  m-th powers are all one.

This proof includes arbitrary signed rays. For counting, use
\(0<b<a\). An axis or diagonal would have \(T=0\) and duplicate
signs. For two points on the same circle, equality of labels
means their powers are equal up to conjugation and sign. The
quotient of the corresponding bases or conjugates is a root
of unity, so on this open octant the points agree. T is nonzero
there by the same root-of-unity argument. Different circles
have leading terms separated by at least \(F^2\), larger than
\(4F G_{\max}^{m/2}\) under the shift bound at the largest G.

At \(m=2^{22}\), \(h=53\), use
\(77137927\le G\le90999986\). The [replay](gfn_gaussian_norm.py)
checks the log endpoints with 144-bit interval arithmetic.
The leading term has log base two above 332192807.000001
and below 333192838. The relative correction has magnitude
at most \(2/\sqrt{F^2G^m}+1/(F^2G^m)\), below \(2^{-100}\).
This gives at least 100 million decimal digits, with 332,192,808
to 333,192,839 bits. The inequality
\(100G_{\max}^2<99\cdot2^{53}\) makes \(F/G_{\max}^m\)
larger than 4 by the binomial theorem, sufficient for the shift.
There are 10,886,008 signed entries, **9,676,776** after the
common-three exclusion. No prior search history or discovery
priority has been established for this inventory.

## Low-exponent checks and rejection of the ranking

All 172 new labels at m=16 (four primes) and 220 at m=32
(three primes) agreed with FLINT. There were 109 and 134
split divisor occurrences through 4096, and one inert
occurrence at m=16. All 144 signed-ray controls at m=8
matched with 24 primes and 80 split incidences. An initial
assertion treated the prime 257 as its own proper divisor
on an axis. The corrected sieve considers only \(q<N\).

The 97 screen left 171 and 220 labels. There were **zero**
pairs with different Jacobi-7 rankings, so both randomization
tails are one and the ranking is rejected. In \(\mathbb F_{49}\)
the eighth power is the norm to \(\mathbb F_7\), so
\(\pi^m\) is rational modulo seven and both signs give the
same residue. This argument covers every target pair.
There is no measured prime enrichment.

## Split and inert divisors

For odd \(q=1\bmod4\) prime, one projection onto a root
of minus one must give \(\pi^m=-\sigma i\) if q divides
the norm. That projected \(\pi\) has exact order \(4m\),
so \(q=1\bmod 4m\). Either orientation can be responsible.

For odd \(q=3\bmod4\) prime there is one quadratic field,
and a zero norm requires the whole element to vanish.
Consequently \(q^2\mid N_\sigma\). The order of \(\pi\)
is \(4m\) in that field. Since \(v_2(q-1)=1\),
\(q=2mk-1\). Frobenius is conjugation, giving
\[
 2^h G=\pi^{q+1}=(-1)^k\bmod q .
\]
This excludes skipping all inert primes on the basis of
a split-only argument.

Through \(2^{36}\) there are 313 candidate split primes
and 669 inert primes. Two root projections used 2,057,172
scalar modular powers on the live sample. The necessary
inert residue never matched a sampled G. All first strikes
passed direct Gaussian squaring. The sample retained
**3,505 of 4,096** through 32 bits and **3,151** through
36 bits. The 95% lower fraction .7501640873 would give
2,822,751 deep survivors under the stated extrapolation.
The check applies to a uniform sample without replacement
at 36 bits. It supplies neither a deep survival law nor a
prime-density floor.

The SHA-256 of ascending zero-based ranks, each a little-endian
uint32 followed by the little-endian uint64 first prime divisor
or zero, is

~~~text
90345f0ff8402d986a6f9f2d64877947e46e3f7f36bde23020db482651e6c066
~~~

### Bounding the entire inert screen

Let \(\epsilon=(-1)^k\). Write
\(2^{53}G-\epsilon=qc\); then \(c=\epsilon\bmod 2m\).
For \(c>1\) either q or c is at most
\(\lfloor\sqrt{2^{53}G_{\max}+1}\rfloor\).
Visit each possible small q or small c, including composite
integers. For either d solve \(G=\epsilon/2^{53}\bmod d\)
inside the annulus, recover the complementary divisor and
check the k parity and primality. This took 323,775
visits, 1,092 norm incidences and 43 distinct possible
prime and norm pairs. Across their 54 signed entries
direct Gaussian powers found zero actual hits.

If \(c=1\), necessarily \(\epsilon=1\) and
\(q=2^{53}G-1\). Compute the real part of \(\pi^m\)
by the recurrence \(r\mapsto2r^2-1\bmod q\), valid since
\(\pi\bar\pi=1\bmod q\). A nonzero result rules out the
inert hit. Otherwise confirm the whole congruence and
proper divisibility before removal. This costs at most
\(4838388\cdot22=106444536\) small modular squares
for the real-part filter, plus setup and confirmations.
The full cofactor-one scan has not been run.

## One complete product grid has insufficient supply

Suppose \(\gamma=\rho\tau\) for Gaussian integers on two
independent axes. Require every pair to lie in the annulus,
and each axis to have at most 16,384 elements modulo units.
A fixed integral multiplier can be absorbed into one axis.
Rotations duplicate labels. Count conjugate axis entries
separately even when their products collide, and allow both
signs on every pair. Drop entries divisible by three.

Let B be the smaller of the two maximum axis norms, and
A the minimum norm on this same axis. Then
\(B\le\lfloor\sqrt{G_{\max}}\rfloor\) and
\(A/B\ge G_{\min}/G_{\max}\). Cover \(A/B\) by
\([j/256,(j+1)/256]\), including one in the last interval.
Count all points \(x>0,y\ge0\) with norm between
\(\lceil Bj/256\rceil\) and B exactly. This includes one
representative per rotation class. All norms of the other
axis lie in
\[
 [L,U]=[\lceil256G_{\min}/(B(j+1))\rceil,\lfloor G_{\max}/B\rfloor].
\]
Unit-area squares around the integer points fit in an annulus
of radii \(\sqrt L-1/\sqrt2,\sqrt U+1/\sqrt2\).
Divide its area by four for the units. Using \(\pi<22/7\)
gives an upper count
\(\lfloor 11(U-L+\lfloor\sqrt{8U}\rfloor+1)/14\rfloor\),
also capped by the axis limit.

The largest product of the two upper counts times two is
**950,532**, at B=521, j=236, with 38 and 12,507 entries.
Even granting every entry survival and a marginal cap
\(p=1.781072417990198(83+\log_2(5/4))/332192807\), the
union bound is .424636584 and independence gives .345992643.
That cap is a sensitivity. The actual marginal density for
this family is unknown. A union of rectangles, a clipped
product grid, rational scalings and larger axes require new
analysis.

## Arithmetic and cost limits

The half exponent has at least \(53m/2=111149056\)
trailing zero bits. With ordinary binary powering the base
three can be folded into mixed steps as in the prior work,
provided a compatible implementation exists. Applying
the [earlier and slower tariffs](gfn_joint_exposure.md#repricing-at-a-slower-measured-control)
as a sensitivity gives 24.6230–24.6977 / 27.8155–27.8995
days per initial proof across the widths. For 1,570,382
jobs this is 105,865.998–106,186.977 / 119,592.137–119,953.065
T4-years. At maximum width only 5.8073% / 4.9644% additional
expense relative to initial work would exhaust the entire
prior total. A same-speed replay alone would take another
24.70 / 27.90 days. Supply, screening, exponent preparation,
faults, independent verification and actual hardware pricing
are still open. There is no supported equal-odds speedup.

For a prospective coupled Gaussian transform pack w digits
per coefficient, \(n=m/w\), radix \(\pi^w\) with squared
magnitude \((2^{53}G)^w\). A nearest Gaussian-digit division
would give radius \(|\pi^w|/\sqrt2\); folding by the unit
preserves radius. The nominal product threshold to recover
each real coordinate is \(n(2^{53}G_{\max})^w\) before
carry or guard allowances. Take the largest primes one
modulo \(4n\) below the existing signed arithmetic ceiling
\((2^{33}-8)/7\). Each splits i and supports a twist for
either sign. For f primes count \(2nf\) scalar plane words.
For comparison a dense quotient matrix with one three-real-
product complex operation per pair of fields costs
\(3nf^2\) real products relative to \(2^{21}11^2\) in
an ordinary dense real lift. These are operation models.
The underlying Gaussian carry still needs a construction.

| w | f | Plane words | Relative dense products |
| ---: | ---: | ---: | ---: |
| 1 | 4 | 33,554,432 | .793× |
| 2 | 7 | 29,360,128 | 1.215× |
| 4 | 12 | 25,165,824 | 1.785× |
| 8 | 22 | 23,068,672 | 3× |
| 16 | 44 | 23,068,672 | 6× |

The last two widths match the old scalar plane count while
increasing dense work. The lower widths move more data.
An affordable next test requires a clipped or multiple-axis
split sieve with a costed product schedule and a sparse
Gaussian carry that clears these limits. Retain the existing
campaign estimate. No GPU, cloud time, target primality test
or qualifying discovery.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with gmpy2==2.3.2 --python 3.12 python -B -u gfn_gaussian_norm.py
~~~

The M4 proof and count pilot used .63 CPU / 1.26 wall
seconds. The self-divisor control interrupted the first
saved run after 1.45 CPU / 3.17 wall seconds. The corrected
run and two extensions used 2.63, 3.44 and 3.46 CPU
seconds, or 5.32, 6.55 and 4.95 wall seconds. Combined
11.61 CPU / 21.25 wall seconds, peak RSS 51,118,080 bytes.
