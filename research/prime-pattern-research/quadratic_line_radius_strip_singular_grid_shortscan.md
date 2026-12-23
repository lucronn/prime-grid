# A bounded short scan for the sparse proof family

## Protocol · 2026-12-19

The [sparse family](quadratic_line_radius_strip_singular_grid_sparseproof.md)
has a global TF45 supply. Its modeled direct
search needs 2,872,907 screened candidates.
Test whether **one contiguous scan** of \(2^{26}\)
slots can supply that count with rigorous redraw
risk below .001 for a uniformly random start.
Use \(W=2048,\ k=166096402,\ d=k-W\), fix a
signed tag, and count \(b=b_0+18(u+i)\) over
one scan. Allow \(0\le u<2^{2040}\). The
candidate is \(N=2^{2k+3}-(1+b2^{d-1})^2\).
No prime labels will be computed.

* Bound the sieve density by measuring the
  split-prime product through \(2^{26}\) with
  conservative rounding and extending by the
  explicit modulo-16 progression estimate to
  \(2^{43}\), then an all-prime bound to \(2^{45}\).
  Cross-check the split count against the earlier
  census. Prove a second moment for the finite
  contiguous window by comparing it to a complete
  wheel period. Test exact short variances, arbitrary
  two-root orientations and finite CRT rounding
  on tiny data. Include a failure of independence
  between positions.
* Implement the full root calculation on the
  actual exponent, tag \(x=1\), including translation
  by the 2040-bit start, but apply it only in
  \(2^{21}\)-integer segments just below \(2^{25}\),
  \(2^{36}\), and fresh \(2^{45}\). Use the same
  8 MiB bitmap length as the real scan. Confirm
  both roots of every active modulus by ordinary
  modular powering. Use the first two segments
  to check the implementation, and compare a fresh
  45-bit segment with the .96444 microsecond
  per-prime allowance for the old ten-day scenario.
  Measure base sieve, segment setup, root and
  strike costs. Separate true measured operations
  from end-to-end extrapolation. Use a single
  nice-19 M4 core and no large candidate powers.
* Reprice the direct model with the new operation
  counts, independent replay, capacity, retry
  assumption and reserve. Test if the new price
  changes the one-year ranking requirement. Compare
  three schedules and include an optimistic
  10-day sieve only if supported by the pilot.

## Local supply without assuming independent slots

Set \(S=2^{26},\ B=2^{45}\) and take the fixed tag
\(x=1\), so \(b_0=9\). For every allowed start the
whole scan has \(0<b<2^{2048}\). The [sparse size and
proof bounds](quadratic_line_radius_strip_singular_grid_sparseproof.md)
therefore apply, with \(H=2k+3=332192807\).
For \(p\ge5\) there are two excluded residues precisely
at \(p=\pm1\bmod8\). At two and three there are none.
Write \(P=\prod_p(1-2/p)\) and \(M=\sum_p2/p\) over
these active primes through \(B\).

The [C census](quadratic_line_radius_strip_singular_grid_shortscan.c) found 1,978,665
active primes through \(2^{26}\), matching the earlier
[census](quadratic_line_radius_strip_singular_grid_squareloss.md).
Rounding the product down after every multiplication and
the mass up at every addition gives the following bounds
for this prefix, both pinned as integer assertions.
\[
 P_{26}\ge265801708855961769/2^{61}>.115273116,\qquad
 M_{26}\le602572685212723356/2^{58}<2.090594 .
\]
For the first extension use the [theta estimate and
partial summation](quadratic_line_cells.md) on the four
split classes modulo 16 through \(2^{43}<10^{13}\).
The extra mass is at most
\[
 \log(43/26)+\frac{8\cdot3\cdot2.072}{2^{13}\,26\log2}
 <.50345.
\]
For the last interval the Brun–Titchmarsh inequality on
the two classes modulo eight gives at most \(t/\log(t/8)\)
active primes up to \(t\). Partial summation with weight
\(2/t\), dropping the negative lower endpoint, gives extra
mass at most \(2/(42\log2)+2\log(42/40)<.16629\).
Thus \(M<2.77\). Using \(-\log(1-u)\le u/(1-u)\) above
the prefix gives \(P>.05900\). Use .0589 for the first test.

### Second moment

First take the starting point uniformly modulo the full
product of active primes. Put \(X=\#\) surviving slots.
At difference \(h\) the joint survival probability is
\[
 F(h)=\prod_p(1-4/p+r_p(h)/p),\qquad
 r_p(h)=|A_p\cap(A_p+h)|,
\]
where \(A_p\) is the two-element forbidden set. Its overlap
is the sum of four residue indicators for the four ordered
differences, counting zero twice. Each local factor thus
has a nonnegative constant weight \(1-4/p\) and four
weights \(1/p\). Their sum is one. Expanding the product
and applying CRT gives a mixture of indicators \(h=a\bmod d\)
with weights \(\lambda\) summing to one, and
\[
 \sum\lambda/d=\prod_p(1-4/p+4/p^2)=P^2.
\]
For any such indicator, each of the \(S\) first slots
has at most \(S/d+1\) partners. Hence
\(\mathbb E X^2\le S^2P^2+S\), while \(\mathbb E X=SP\).
This bound includes identical slots and every orientation
of the two roots.

For a uniform start in the actual interval of length
\(2^{2040}\), one slot has at most two forbidden residues
per active prime. A pair has at most four. Apply the
order-39 lower Bonferroni polynomial to single survival,
and the order-40 upper one to joint survival. Their complete
period errors are bounded by the next elementary symmetric
sums. In every intersection at order \(j\), at most \(4^j\)
residue classes need rounding per prime subset. The total
normalized discrepancy for either polynomial is below
\(\sum_{j=0}^{40}2^{47j-2040}<2^{-159}\). Thus with
\[
 a=2.77^{40}/40!+2^{-159},\qquad
 b=5.54^{41}/41!+2^{-159},
\]
we have
\[
 \mathbb E X\ge S(P-a),\qquad
 \operatorname{Var}X\le S+S^2(b+2a).
\]
Here \(a<6.14\cdot10^{-31}, b<9.11\cdot10^{-20}\).
The mean exceeds 3,952,712 and variance is below
67,108,864.000411. Chebyshev gives probability below
.000058 of fewer than 2,872,907 survivors. Independent
redraws increase expected cost by at most \(1/(1-.000058)\).
The bound concerns shortfall in **screened positions**.

The [exact controls](quadratic_line_radius_strip_singular_grid_shortscan.py) used primes
7, 17, 23 with every triple of spacings from 1, 2, 4.
All 108 complete-period moments matched. Independent-slot
variance was wrong in all 108. An independent review of the
moment proof prompted a separate partial-period control.
For 317 starts beginning at 13, take single slots and
pairs at displacements 1, 11, 35, 129. All 135 exact
enumerations checked the rounded intersections and both
Bonferroni directions. All 135 differed from substituting
the full-period proportion.

### Tighter interval after independent review

Use the [modulo-eight estimates](quadratic_line_triple_sum.md)
and [endpoint integral](quadratic_line_external.md), now
with \(s=43\log2,\ t=45\log2\). The main term for the
mass above the prefix is \(\log(45/26)\). Absolute errors
on the two pieces are bounded by
\[
 E_1=\frac{12\cdot2.072}{8192\cdot26\log2},\qquad
 E_2=\frac1{40}\left(\frac1s-\frac1t+
                 \frac3{2s^2}+\frac1{2t^2}\right).
\]
These follow from the respective per-class theta errors
\(2.072\sqrt x\) and \(x/(160\log x)\) with two split
classes and two roots each. The logarithmic terms beyond
the first have sum at most \(2/(2^{26}-2)\) by comparing
\(\sum 2/(p(p-2))\) with the full integer tail. The
prefix rounding width is at most \(1978665/2^{61}\)
since every subsequent multiplier is below one. Applying
these errors to \(P_{26}\cdot26/45\) yields
\[
                 .0665848<P<.0666197 .
\]
The mean now exceeds 4,468,430. Even for an expanded
target of 2,873,800, the same variance bound gives
redraw probability below **.000027**.

Under the quadratic prime-density heuristic the conditional
rate is \(C/(P\log N)\). The [singular constant derivation](quadratic_line_radius_strip_singular_grid_sparseproof.md)
gives \(3.6999<C<3.7003\) by a second decimal computation
through 65,536 and absolute log tail \(2/65534\). In
particular the local factors beyond \(B\) need not be set
to one. Using \(31/32<N/2^H<1\) gives rates between
\(2.41197\cdot10^{-7}\) and \(2.41350\cdot10^{-7}\).
The unrounded bounds give 2,871,970–2,873,779 independent
trials for 50% under that model. This range varies the
local factors only. Neither a uniform prime-density theorem
for the changing coefficients nor independence of actual
prime labels follows from the wheel calculation.

## Measured pilot and extrapolation

Dividing the two roots for \(w\) by \(2^{d-1}\) gives
\[
 i=\left(\pm2^{W+2}\sqrt2-2^{1-d}-9-18u\right)/18\bmod p .
\]
The [pilot](quadratic_line_radius_strip_singular_grid_shortscan.c) uses one fixed 2040-bit
start, odd segmented prime enumeration, Montgomery powering
and a modular square root, then strikes a bitmap of 8 MiB.
A separate base-256 reduction and plain modular powers check
both values against the original \(N\) at **every** active
prime. Each segment contains \(2^{21}\) integers.

| Upper power of two | Active primes | Strikes | Distinct slots removed | Segment seconds | Roots seconds | Strike seconds | Check seconds | µs per active prime for roots |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 60,678 | 250,549 | 250,067 | .001990 | .036632 | .001072 | .078828 | .60371 |
| 36 | 42,147 | 75 | 75 | .002083 | .033309 | .000033 | .060549 | .79031 |
| 45 | 33,758 | 0 | 0 | .003496 | .028730 | .000019 | .049242 | .85106 |

Initial setup and census took .007486 and .074991 CPU
seconds. The fresh 45-bit segment was below the .96444 µs
target. Recompiling with both fixed-point assertions and
repeating the three segments gave .77893, .83346 and .86060 µs
respectively and identical discrete counts. The last segment
has no actual strike cost beyond checking both root ranges.
The projected budget still charges all possible strikes.

Use the first pilot's .85106 µs across the modeled
\(5.83356\cdot10^{11}\) active primes. This gives 5.7462
M4 CPU-days for the roots. The earlier 10 ns per odd integer
for generation, 50 ns on up to \(6S+2\#\{p\}\) strikes and
1 ms per raw slot total another 3.4883 days. Extrapolating
the sampled segment time alone gives .679 generation days,
already covered. With the original redraw allowance the
serialized expectation is **9.235 days**. The repeat would
add .0645 day. Rechecking every production root at the first
45-bit check rate would add roughly 9.85 days before redraws.
The check is a pilot control. A final proof replay is charged
separately in every search scenario. No full scan or sustained
T4 rate was measured.

Take central \(p=e^\gamma45/H=2.4127030\cdot10^{-7}\)
and \(m=\lceil\log(.5)/\log(1-p)\rceil=2872907\).
At 6.6899224 ms per square equivalent and 0–1 ms per
linear operation, each proof path costs
\[
 D=((H+7W+4)\cdot.0066899224+(H+19W+17)\ell)/86400
             =25.7227\text{–}29.5680\text{ days},
\]
where \(\ell\) is in seconds. Charge one primary test per
candidate, one independent replay on success, and 75 days
for construction, retries, validation and overhead. The
serialized half-odds price in years is
\((75+\text{sieve days}+(m+1)D)/365.25\).
Use 290 days after reserve for the annual capacity and
subtract one path for replay.

| Root cost | Sieve days | Half-odds T4-years | Primary tests in one year | Per-test probability required |
| --- | ---: | ---: | ---: | ---: |
| .85106 µs | 9.235 | 202,324–232,570 | 9 or 8 | 7.4125% or 8.2996% |
| 10 µs | 71.010 | 202,325–232,570 | 7 or 6 | 9.4276% or 10.9101% |
| 100 µs | 678.708 | 202,326–232,572 | 0 | infeasible |

The pilot-based one-year chance is **.0001930%–.0002171%**
conditional on capacity and the central density model.
Half odds need about 307,229–343,996 times that per-test
rate at these capacities. Using the two-sided local-factor
trial counts instead gives 202,258–232,640 T4-years.
The [older 36-bit projection](quadratic_line_deep.md) used
a different family and timing assumptions. This improvement
comes from deeper screening and the shorter proof path.
No predictive enrichment has been measured.

~~~sh
scan_dir=$(mktemp -d)
rtk proxy /usr/bin/time -l nice -n 19 clang -O3 -std=c11 -Wall -Wextra -Werror quadratic_line_radius_strip_singular_grid_shortscan.c -o "$scan_dir/shortscan"
rtk proxy /usr/bin/time -l nice -n 19 "$scan_dir/shortscan"
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_shortscan.py
~~~

Two compilations, two C pilots and two Python runs used
.17, .17, .37, .40, .06 and .07 M4 CPU seconds respectively,
1.31 summed wall seconds and peak RSS 55,492,608 bytes.
Single low-priority thread, no target powers, accelerator,
cloud or training.
