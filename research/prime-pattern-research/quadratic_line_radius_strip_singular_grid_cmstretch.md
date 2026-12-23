# Wider starts and the surviving large-square cases

## Protocol · 2026-12-19

Use the [wide-start certificate](quadratic_line_radius_strip_singular_grid_cmfinite.md),
the [sharper false-mark debit](quadratic_line_radius_strip_singular_grid_cmdebris.md)
and the TF36 gap-four moment bound. Compare three widths.
Try 1,500,000 bits at 26 answers, seven times \(2^{20}\)
bits at 25 answers, and the largest multiple of four with
\(K-W\ge2W+7\) at both budgets. Preserve the equality
\(w=0\bmod5\) and check all endpoints and the proof
distance assumptions. Require at least half odds under
the stated moment model after a nonzero allowance for the
unknown square tail. Price setup, sieve, proof and replay
against the current 8.77995-day allowance at the slower
operation rate. Do not assume that the original prime
moments hold uniformly as the population changes.

First bound the number of giant prime factors of \(z\)
in a marked composite \(N=Pz^2\), counting multiplicity.
Use the pure-core uniqueness globally across all slots
of a group and small square-divisor classes on finite
starts. Test whether the two ranges can meet with this
certificate. Also try reducing the short-cofactor
hypothesis to \(z\le127\) using an explicit finite sum
for the medium range and the ideal coefficient tail.
Compare short cutoffs 127, 1023, 8191 and 262144.
Report remaining unsupported cases, conditional allowances
and the price of narrowing them. No new full samples,
production powers, accelerators or cloud.

## The exceptional square part has a small residual factor

Use \(K=166096422,\ H=2K+3\). For a width \(W=0\bmod4\)
put \(M=W-75,\ d=K-W,\ V=2^M\). The signed positions are
\[
 x_j=1+(27+90v)2^{d-1}+j2^{K-a-1},\quad
 0\le v<V,\qquad N_j=2^H-x_j^2
\]
with the original three admitted classes at five.
The width condition \(d\ge2W+7\) preserves the
[distance proof](quadratic_line_radius_strip_singular_grid_cmfinite.md),
including the signed coefficients near both endpoints.
The start offset divided by \(2^K\) is below \(2^{-60}\)
and the lower label bound \(2^{H-25}\) holds for every
lag used. The root count, group sizes and selected
parity coefficient are unchanged as formulas in the
new start. All moment hypotheses refer to the chosen
new populations.

Write a false mark \(N=Pz^2\) with \(P\) prime, \(z>1\)
and \(v_P(z)\) even. Fix a short cutoff \(y\le2^{18}\).
Charge the following exceptional sets in order, permitting
overcounts.

1. Remove every \(P<2^{M-64}\). Each such core appears
   in at most one position of the entire group population
   by the [pure-power uniqueness](quadratic_line_radius_strip_singular_grid_cmdebris.md).
   Dividing by \(V\) gives less than \(2^{-64}\) per group.
   Henceforth \(z<2^b,\ b=(H-M+64)/2\).
2. Remove every \(z\) having a divisor in
   \((2^{46},2^{M-128}]\). By the same two-root class
   sum and odd ideal coefficients, the mean charge per
   admitted slot is at most
   \(2^{-46}+2^{-93}+2^{-128}\).
3. Write \(z=sQ\) where \(Q\) collects all prime
   factors larger than \(2^{M-128}\), with multiplicity.
   The remaining factors are at most \(2^{46}\).
   Necessarily \(s\le2^{46}\), since otherwise their
   first partial product to pass \(2^{46}\) would be
   at most \(2^{92}\), already covered by step two.
   For \(s>y\) use the upper sieve below, including
   cases where \(Q>1\).
4. For \(s\le y,\ Q=1\) use the short-cofactor model.
   The only remaining events have
   \[
    z=sQ,\qquad s\le y,\qquad Q>1,\qquad
      2^{M-128}<q\le Q<2^b\quad(q\mid Q,\ q\text{ prime}).
   \]

The distinction in step three matters. For every such
\(s\), the quotient \(N/s^2=P Q^2\) avoids **all**
primes through \(2^{\lfloor M/2\rfloor-512}\), even
when it is composite. Both \(P\) and every prime
dividing \(Q\) are larger than the sieve limit. Thus
the same harmonic upper bound that previously priced
a *prime* quotient also bounds this entire set. It
suffices to sieve on paper at the residual divisor \(s\).
The lower cutoff for individual remaining prime factors
is \(2^{M-128}\), since each prime is itself a divisor.

| Width \(W\) | Start bits \(M\) | Lower log bound | Upper log bound | Log span | Maximum number of prime factors in \(Q\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,500,000 | 1,499,925 | 1,499,797 | 165,346,493 | 163,846,696 | 110 |
| 7,340,032 | 7,339,957 | 7,339,829 | 162,426,477 | 155,086,648 | 22 |
| 55,365,468 | 55,365,393 | 55,365,265 | 138,413,759 | 83,048,494 | 2 |

All logs in the table are base two. The count bound
uses \(Q<2^b\), stronger than bounding the factors
separately. In the last row a residual mark has only
\(z=sq\) or \(z=sq_1q_2\), allowing \(q_1=q_2\).
If \(P\mid z\), the even-valuation condition forces
\(q_1=q_2=P\), since \(P>s\). Then \(s^2P^5=-1\bmod2^d\).
Raising to the fifth power permutes the odd residues,
and \(P<2^{H/5}<2^d\). Each \(s\) therefore allows
at most one such core. By uniqueness again this case
costs at most \(y/V<2^{-100}\) per group. In particular
one can require \(Q\) coprime to \(P\) in the remaining
two-factor hypothesis at this width.

### Why the ranges do not meet

For this certificate \(3W\le K-7\), so the largest
aligned choice is 55,365,468. Even allowing the
direct-divisor endpoint at \(2^M\) and removing every
core below \(2^M\) would leave the interval of log
length \((H-3M)/2\), greater than \(H/4\). The direct
bound pays an endpoint error per congruence class.
The core count pays one occurrence per possible core.
Making those two bounds meet would require roughly
\(M\ge H/3\), whereas this distance certificate permits
roughly \(H/6\). This is a limit of this combination of
bounds. It gives no lower bound on the actual number
of exceptional square divisors.

## Pricing the medium residuals

For \(s\) composed of active primes put
\[
 a(s)=2^{\omega(s)},\qquad
 r(s)=\frac{a(s)}{s^2}\prod_{p\mid s}\frac{p-1}{p-2}.
\]
Set these to zero on other supports. Use the previous
[full weight](quadratic_line_radius_strip_singular_grid_wholeblock.md)
\(\sum_{s>1}r(s)<.06999124405\), and put
\(R_y=\sum_{1<s\le y}r(s)\).
The denominator for the Selberg square on \(N/s^2\)
is at least \(I/C(s)\), where
\[
 I=.6232\cdot.6931\cdot(\lfloor M/2\rfloor-512-20)/2,
 \qquad
 C(s)\le(4/\pi)\prod_{p\mid s}p/(p-1).
\]
The underlying one-root correction holds for each
prime dividing \(s\). Since \(p/(p-1)\le(p-1)/(p-2)\),
the entire medium residual charge per slot is at most
\[
 \frac{1.274}{I}\big(.06999124405-R_y\big)+2^{-920}.
\]
The error uses the same interval rounding as
[the original medium sieve](quadratic_line_radius_strip_singular_grid_cmdebris.md)
for \(s\le2^{46}\). Its bound is valid on all three
widths. For \(y=2^{18}\) use the earlier direct
\(1.861(y^{-1}+.5y^{-2})/I\) plus the error instead.
The replay enumerates the active prime-power products
through 8,191, rounding each prefix summand down to
a multiple of \(2^{-55}\) and adding a grid unit per
possible integer for the upper side.

| \(y\) | \(R_y\) upper | Numerator of medium upper |
| ---: | ---: | ---: |
| 127 | .068033296681 | .002494424950 |
| 1,023 | .069726574601 | .000337188880 |
| 8,191 | .069958346169 | .000041911902 |
| 262,144 | .069991244050 | .000007099166 |

For the short cases assume an aggregate upper expectation
of \(1.05 T\cdot3.7003R_y/((H-25-2l)\log2)\) per group,
where \(l\) is the bit length of \(y\). This is a separate
short-quotient primality hypothesis and uses the upper
endpoint for \(R_y\). It can be checked at small scale
on the earlier \(y=127\) census but remains unverified
for production. Also retain the previous 5% genuine
prime moment bounds and .002 total answer error.

## Schedules and remaining allowances

Use the TF36 gap-four moments at order 14. The
[wide-start transfer](quadratic_line_radius_strip_singular_grid_cmfinite.md)
uses \(W/2-512\) bits for the Selberg level with
32,768 bits assigned to the practical sieve. Substitute
the corresponding width in its denominator, keeping
the same complete-wheel moments. Even at the largest
width the per-subset rounding term stays below
\(2^{-740}\), hence \(2^{-640}\) per group suffices.
The 26-answer plan uses \(22,22,22,21,20,20\) and the
25-answer plan uses \(22,22,21,20,20\). The latter
drops the first unconditional four-slot action.
Both use the [continuation debit](quadratic_line_radius_strip_singular_grid_cmdebris.md)
for every remaining group.

The table shows the modeled floor before the remaining
\(Q>1,\ s\le y\) cases, then a **sufficient extra mean
per group** for those cases at half odds. The charge
is applied to every attempted group. A dash means
the stated assumptions already miss half odds.

| \(W\) | \(y\) | 26 floor | Extra cap | 25 floor | Extra cap |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,500,000 | 8,191 | .56712688 | .0216519 | .47647696 | — |
| 1,500,000 | 262,144 | .57925670 | .0258586 | .48738365 | — |
| 7,340,032 | 1,023 | .57845300 | .0251591 | .49301600 | — |
| 7,340,032 | 8,191 | .59788752 | .0323263 | .51139212 | .0040338 |
| 7,340,032 | 262,144 | .60012127 | .0331703 | .51352138 | .0047960 |
| 55,365,468 | 127 | .58472902 | .0273043 | .50017526 | .0000612 |
| 55,365,468 | 1,023 | .60181496 | .0337526 | .51662030 | .0058825 |
| 55,365,468 | 8,191 | .60415439 | .0346362 | .51884004 | .0066803 |

At \(W=1500000\) the original .04 fixed or scaled
false-count hypotheses, which need no decomposition
of the square parts, give 26-answer floors .53197229
and .54035360. At the largest width the corresponding
floors are .55684780 and .56612203.

## End-to-end projections

The [GMP batch pilot](quadratic_line_radius_strip_singular_grid_cmbatch.c)
tested widths through seven million. For longer inputs
split the start multiplier into chunks of at most seven
million bits. Reduce each by the same remainder tree
and combine the residues by Horner evaluation at
\(2^{7000000}\bmod p\). At TF36 allow 1.85 billion
active primes, two microseconds per prime per chunk,
one extra microsecond per prime for all recombination
if needed, two microseconds for both roots, 10 ns per
odd integer generated, 50 ns per strike and one second
of list operations. The recombination allowance and
large-width parity evaluations are unmeasured. Retain
the proof model of 6.6899224 ms per square equivalent
and 0–1 ms per linear operation, both paths, 75 reserve
days and a 365-day year.

| \(W\) | Chunks | Sieve M4-days | Proof pair T4-days | 26 days/answer | 25 days/answer |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,500,000 | 1 | .09178 | 53.0692–61.4186 | 8.7880–9.1091 | 9.1395–9.4735 |
| 7,340,032 | 2 | .15602 | 59.3999–70.3178 | 8.4433–8.8632 | 8.7810–9.2177 |
| 55,365,468 | 8 | .41296 | 111.4602–143.5004 | 5.6187–6.8510 | 5.8434–7.1250 |

The broadest interval narrows the exceptional range most
but misses the earlier slow-price target by a large margin.
The seven-mebibit width at 25 queries clears 8.77995 days
by only .0011 day per answer, conditional on the new
moment, small-cofactor and exceptional caps. No acquisition
method or prime-frequency theorem follows from the price.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmstretch.py
~~~

An initial ideal-coefficient pilot at 127 used a coarser
numerator .004448 before the sharper Euler-tail comparison.
Two runs of the [replay](quadratic_line_radius_strip_singular_grid_cmstretch.py)
and the two small pilots used .02, .04, .03 and .03 M4 CPU
seconds, total **.12 CPU seconds**, .22 summed wall,
peak RSS 18,399,232 bytes. No new label censuses, target
powers, accelerator or cloud. A separate calculation
using direct trial division for the short prefixes and
42-decimal arithmetic reproduced the floors and verified
the three extra caps .0216519, .0040338 and .0273043
at the respective widths and 26, 25 and 26 answers.
The initial audit priced one group instead of one answer.
Dividing by the answer counts reproduced slow allowances
8.788064, 8.781049 and 5.618718 days. The two checks
used .06 CPU seconds and .08 wall, peak RSS 16,236,544 bytes.
