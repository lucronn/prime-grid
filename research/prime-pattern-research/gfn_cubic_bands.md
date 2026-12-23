# Does a cubic residue bias persist past a GFN sieve?

## Frozen test · December 21, 2026

The [factor-count experiment](gfn_count_moments.md)
left open a test of whether a base feature predicts
the **number** of later strikes, including repeated
hits on the same candidate. Use \(L=2^j,\ D=c t^3\),
\(B=2^s D,\ N=B^L+1\). Columns have fixed prime c
and rows fixed t. Use two 96 by 96 panels.

| Panel | j | s | First c, then consecutive primes | t in steps of six from both starts |
| --- | ---: | ---: | ---: | --- |
| A | 2 | 41 | first prime ≥20,011 | 5,7 through 287,289 |
| B | 3 | 45 | first prime ≥80,021 | 293,295 through 575,577 |

All t are coprime to six and smaller than every c.
The valuation of c in D is one. Freeze both masks
before opening either holdout. Fit nothing. Reserve
the next panel at \(j=4,s=49,c\ge320021,t\ge581\)
for a different hypothesis or independent confirmation.

1. Test every \(q=1+2Lk\) prime for \(1\le k<128\)
   on each actual base. The score uses **only**
   \(12\le k<128\) with \(3\mid k\), restricting A
   additionally to odd k. Count the roots \(r_c(q)\)
   in t of \(B^L=-1\bmod q\) over the whole period.
   Take the 32 columns maximizing the exact product
   \(\prod_q(q-r_c(q))\). Random column priority breaks
   ties. An unusually low fraction of cubic residues
   for these q might persist in the next band. Ordinary
   local sieving predicts no such persistence.
2. In the held-out interval \(128\le k<2048\), keep
   **all** strikes and count the exponent \(v_q(N)\)
   of each, checking every reported strike by direct
   integer arithmetic. For the primary count X include
   \(3\mid k\) and again only odd k on A. This makes
   the two primary prime progressions disjoint. Also
   count all hits in the interval and all distinct
   discarded inputs. As a diagnostic, rank by the
   same root product on the *held-out* primary q.
   This control measures direct information about the
   actual band. No transfer credit from it.
3. For each t, let \(n_t\) be early survivors and
   \(h_t\) those in selected columns. Compare the sum
   of X selected to \(\sum_t (h_t/n_t)\sum_c X_{tc}\)
   over early survivors. Require a ratio ≤.90, a
   one-sided column permutation p below .025 and
   a two-axis bootstrap upper ratio below one on
   **each** panel. Also require at least 1.03× the
   row-matched expected number of later survivors,
   over all q. A single failure retires transfer.
   Report counts of double and higher strikes.
4. Use NumPy PCG64 seed \(202612210539+j\), first
   96 uniform column priorities, then a 96 by 96
   row-major array for random control priorities.
   Use 4,095 iid permutations of the columns, each
   taking the first 32 and recomputing the ratio.
   Include the observed trial in both numerator
   and denominator with ties. Resample rows and
   columns independently by 4,095 multinomial
   draws per axis, rows first. In each resample
   recompute the primary ratio including the quotas.
   Report central 95% intervals. These controls
   assume exchangeability or sampling of the
   named units. The two panels are both gates.
5. Label **all** early survivors deterministically
   by the base-three Proth criterion. Replay every
   positive with Python integers. Compare selected
   prime yield, missed primes and recall with
   random cells within each row after equal early
   screening and after the whole late sieve. Use
   the same \(h_t\) and random priorities, reporting
   any unfilled deeper slots. Prime labels are a
   secondary diagnostic. No prime-time credit
   without further independent confirmation. Record
   times and costs, including selection, screening,
   discarded rows and verification. No GPU work.

A second implementation should recompute the masks
and counts and challenge the scoring formula. Price
the supply and mathematical ceiling for this route
before considering larger experiments.

## Post-test supply protocol

The two masks gave held-out count ratios above .99.
Before obtaining any physical labels, measure the supply
of odd-power parameters in the existing shift-four grid.
An independent factor-signature join suggests only 342
distinct primitive D with odd part \(c t^3\) and c
prime, counting even t through a change in shift.
Verify by direct enumeration. Allow also all primitive
cores and exponents \(2\le m\le15\) with nontrivial odd
\(t\ge5\). Count each D once per m even if the axes or
the root parameter give several representations. For
each m, price the most favorable prime mass at both
the 44-bit rate and the deeper quarter-band rate
applied free to every eligible row. A ceiling below
.50 rules out that supply alone under the assumed
rate cap. No claim of a deterministic exclusion.

Use the cyclotomic field and the reciprocal polynomial
\(X^m-a/\zeta\) to bound the remaining Euler factor
of each fixed-core polynomial at the two cutoffs
\(2^{79},5\cdot2^{81}\). Use the discriminant of the
monic order over the cyclotomic integers. Compare
with the original linear-base polynomial under the
same GRH assumptions. Reject a factor of two from
this mechanism if the bound is below two uniformly.
Also check the abundant-supply alternative with t
fixed and c running over primes. Keep this comparison
separate from the finite grid's observed late hits.

### First-position check added after the supply calculation

The initial enumeration gave 2,143,582 distinct primitive
products with an odd square divisor. All higher powers are
nested inside this set. Its free 44-bit union bound .505690
is very close to .50. Use only the very first progression
prime after the forced power of two, \(q=167772161\).
Account for all actual strikes there, including axes with
repeated products. Check both a split-axis equality and
direct modular squares of the whole base. Then give every
remaining row free survival through 44 bits. Compare even
the union bound, permitting dependence, with .50 at the
favorable model rate. Check that the global upper-interval
count matches the earlier enumeration and report the
minimum additional enrichment needed. This branch uses
a known part of the historical census. It is a supply
calculation and contributes no new physical prime label.

## Root count and controls

Every prime divisor q of N has the order of B equal
to \(2L\), so the progression is necessary. Put
\(a=2^s c,\ g=\gcd(3,2k)\) and assume \(q\nmid a\).
The equation for the t parameter is
\(t^{3L}=-a^{-L}\). Its left side has kernel of
size \(Lg\) in the multiplicative group. The right
side raised to \(2k/g\) gives \(a^{-(q-1)/g}\)
because \(2k/g\) is even. Hence
\[
 r_c(q)=
 \begin{cases}
 L & 3\nmid k,\\
 3L & 3\mid k,\ a^{(q-1)/3}=1\bmod q,\\
 0 & \text{otherwise}.
 \end{cases}
\]
Every c exceeds all panel q. A low count forecasts
few direct opportunities for a strike over full
periods of t. The cross-band hypothesis requires
it to forecast different primes after exact
screening has already used the scored band.

Panel A uses c from 20,011 through 20,963, D from
2,501,375 through 505,995,858,947. Panel B uses
80,021 through 81,043 and 2,012,828,788,897 through
15,568,362,974,419. The factor c is uniquely the
largest prime divisor of D. There are no duplicates.
A has 38 early progression primes and five scored
positions, giving 27 distinct products with a tie
at the cutoff. B has 35 early and 16 scored positions,
giving 96 distinct products. Lower uniform wins ties
in every arm. The [driver](gfn_cubic_bands.py) froze
these SHA-256 digests of the two C-order Boolean
masks of shape (96,96) after exact screening.

~~~text
d6faf7656b941b1bae591f0f9d35d40a42f865a6847c517b79a21b7ddf0bf82e
6571fe866a05059f0ff4eabfa1a3728485228ea7e8e7c979ccff1de234d83d5a
~~~

For the later census, index every row by \(t^{3L}\)
and join all column keys \(-a^{-L}\) at each q.
Reconstruct each whole N for every match on an
eligible row and repeatedly divide by q to count
its multiplicity. All small N satisfy \(N=1+2^{sL}D^L\)
with odd \(D^L<2^{sL}\) and \(N=5\bmod12\).
By the Proth theorem, Euler's criterion and quadratic
reciprocity, \(3^{(N-1)/2}=-1\bmod N\) is necessary
and sufficient for primality here. This certifies
every early survivor, including the discarded rows.

### Held-out results

| Panel | Early survivors | Late q | Primary q | X histogram from zero | All-strike histogram from zero |
| --- | ---: | ---: | ---: | --- | --- |
| A | 3,914 | 426 | 99 | 3,619 / 286 / 9 | 2,833 / 902 / 163 / 14 / 2 |
| B | 2,786 | 395 | 190 | 2,436 / 320 / 28 / 2 | 2,078 / 601 / 97 / 10 |

A gave 304 primary hits and 1,278 total counted with
multiplicity from 1,277 distinct row–prime matches.
B gave 382 and 825 from 824 matches. Each included
one extra occurrence of a repeated prime. The ratios
below use the early-survivor row means throughout.

| Panel | Selected | X observed / expected | Ratio | Permutation p | Two-axis interval | Late survivors / expected | Lift |
| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| A | 1,348 | 118 / 104.764 | 1.12634 | .91577 | [.875, 1.392] | 949 / 975.097 | .97324 |
| B | 1,004 | 138 / 138.756 | .99455 | .47559 | [.763, 1.233] | 745 / 748.131 | .99582 |

The integer permutation comparison used a common
denominator \({\rm lcm}_t n_t\). Of 4,095 permutations
3,750 and 1,947 were at least as favorable as
the observations. Both panels failed every primary
gate. For all late q the selected counts were 474
and 305 versus expectations 442.241 and 298.583.
Random row-matched draws had 98 and 141 primary
hits, 441 and 300 total hits and 968 and 746 late
survivors. Computing the same score **on the late
positions themselves** gave ratios .75511 and
.82838 for X, with all-q survival lifts only
1.01379 and 1.02635. That control consumed direct
information about the subsequent screen.

| Panel | All primes | Selected primes / expected | Prime lift | Recall | Missed | Random | Deeper sieve then random |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 247 | 78 / 84.727 | .92060 | 31.58% | 169 | 80 | 116 |
| B | 89 | 38 / 32.828 | 1.15754 | 42.70% | 51 | 37 | 55 |

There were no deeper quota shortfalls. The favorable
secondary lift on B corresponds to one extra prime
over the realized random draw. Its direction reversed
on A. Retire this transfer rule.

An independent replay used trial division to construct
the prime lists, full-period histograms of \(t^{3L}\)
to obtain root counts and direct division of every
early survivor by every later q. It used the first
odd witness from five with Jacobi symbol different
from +1 for the Proth tests, taking zero as a proper
divisor. Both masks, both full count arrays, both
primary count arrays, all 6,700 labels, the exact
permutation counts and the bootstrap intervals agreed.
The driver checks the independent digests on every
run. Python integers also replayed all 336 positives
with base three. The bootstrap describes sampling
of the named rows and columns. It cannot establish
transfer to the much longer physical exponents.

## Supply in the target grid

For each of the [2,400 by 2,400 shift-four pairs](gfn_shift_four.md#inventory-and-the-shared-calculation)
write \(D=xy\). A nontrivial **odd** t in
\(16D=2^s c t^m\), c odd, exists exactly when some odd
prime has valuation at least m in D. This allows arbitrary
c. Every such t is at least five. The sets are nested
for increasing m, including exponents which do not
divide one another. No m beyond 15 fits. Moving factors
of two into s is free in this count.

The [supply calculation](gfn_monomial_supply.py) merges
the two sparse axis valuation lists, records the maximum
odd-prime exponent and sorts packed words by product.
Of 2,353,868 pairs with an odd square divisor, duplicates
and the same 200 excluded nonprimitive odd parts leave
2,143,582 distinct eligible D. The first progression
prime is 167,772,161, corresponding to k=10. A match
\(x^L=-(16y)^{-L}\) identified 106,784 composite rows.
Directly squaring all \(16D\) 23 times modulo that prime
agreed for every row. This step uses historical sieve
evidence. No surviving D is assigned a primality label.

The last two columns use the favorable low-height
[conditional rate](gfn_size_conditioning.md#finite-error-without-integrating-millions-of-intervals)
\(p_b\simeq b e^\gamma/332192807\). Give every **raw**
eligible row, including known discards, that rate for
free to see how large the supply could look before
charging the actual sieve. \(b_*=83+\log_2(5/4)\).
Union ceilings are rounded upward.

| m | Eligible D | After first q | Raw at 44 | Raw at \(b_*\) |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 2,143,582 | 2,036,798 | .505690 | .957615 |
| 3 | 523,583 | 497,395 | .123518 | .233904 |
| 4 | 131,050 | 124,492 | .030916 | .058545 |
| 5 | 33,017 | 31,348 | .007789 | .014750 |
| 6 | 6,964 | 6,599 | .001643 | .003112 |
| 7 | 1,421 | 1,350 | .000336 | .000635 |
| 8 | 281 | 266 | .000067 | .000126 |
| 9 | 42 | 39 | .000010 | .000019 |
| 10 | 6 | 6 | .000002 | .000003 |
| 11–15 | 0 | 0 | 0 | 0 |

After just the first q, giving the **whole union**
free survival through 44 bits now yields at most
**.480498448927** under that marginal cap. Reaching
.50 requires at least 1.040586× that rate even with
optimal dependence. Under independent labels the same
list has probability .381525, requiring 1.442558×
the rate. This is a model sensitivity, with no
assumption that a genuine predictor respects the cap.
The deeper raw rate cannot be assigned to all actual
44-bit rows without accounting for subsequent losses.

An independent census started from odd axis gcds in
80-row slabs, upgraded shared primes where one side
had a square, used direct products of separate powers
without inversions, and streamed sorted keys. It
matched both axis hashes, the counts in every row
and the SHA-256 of ascending little-endian uint64
values \(16D+\max_{p\ {\rm odd}}v_p(D)\) over the
eligible square-bearing products.

~~~text
fb2025bf13251b63d363dfd6c42fe9eb068a26f99c750561ff29b09b31de039b
~~~

### Restricting the cubic core to primes

For c prime the grid requires \(5\le c\le2017\).
Enumerate the possible odd t coprime to three in
\(52096655436\le2^{s-4}ct^3\le56584049025\).
The full enclosing strip supplies 1,333, 1,077, 857,
677, 545, 420, 325 rows for \(s=4,\ldots,10\).
Intersecting with the actual grid gives **36, 60,
60, 102, 50, 22, 12**. Their total is only 342,
from 151 primes c with at most seven rows per c.
An independent join on the axis exponents reduced
modulo three found 357 pairs and the same 342
distinct products. The sorted uint64 D digest is
~~~text
31de4c6929c6403cfb23d64e10ab46fa4a2ba6a4c37219fe67e21f0035b07048
~~~

Outside these axes, t=5,7,11 and s=4 alone give
1,804,745, 692,909, 192,440 prime choices of c in the
strip by [floor-quotient counting](mersenne.py).
These are 2,690,094 distinct raw bases, before any
screening. Varying c changes the local model. At an
odd prime \(q\nmid t,\ q=1\bmod 2L\), conditioning
the c parameter to be a unit gives local ratio
\[
 \frac{1-L/(q-1)}{1-L/q}
 =1-\frac{L}{(q-1)(q-L)}
\]
against the unrestricted full-period base. At all
other sufficiently large q the ratio is one. The
product above cutoff T is at most one, losing at
most \(L/(T-L)\) by summing over all integers.
Thus this supply expansion offers no favorable
Euler correction from requiring c prime. It also
loses the existing two small shared axes.

Finally, if \(m\ge5\), a fixed c and s cannot have
two different positive odd t in this strip. Since
\(5\cdot103^5>56584049025\), such t are at most 102.
They differ by at least two, and \((102/100)^5\)
already exceeds the ratio of the strip endpoints.

## The Euler tail of a fixed monomial

For \(F=(a X^m)^L+1\) with \(a=2^s c\) and a
primitive grid point, take a primitive \(2L\)-th root
of unity \(\zeta\), \(K=\mathbb Q(\zeta)\) and
\(E=K(\beta)\) with \(\beta^m=a/\zeta\). This is
the reciprocal-root construction. The element
\(\beta\) generates a field containing \(\zeta\).
Let \(e=[E:K]\). Taking norms gives
\(m\mid e\,v_p(c)\) at each odd prime p, since
these places are unramified in K. The gcd of m and
the odd valuations of c is one by primitivity of
the odd part of D. Hence \(m\mid e\), so \(e=m\)
and F is irreducible.

The relative order of the monic polynomial
\(X^m-a/\zeta\) has discriminant up to a unit
\(m^m a^{m-1}\). Thus the [conditional tail calculation](polynomial.md#conditional-bound)
can use
\[
 n=mL,\quad
 D_{\rm disc}=mL\log L+L(m\log m+(m-1)\log a),\quad J=0 .
\]
The only exceptional primes divide \(2ma\), below
the cutoffs. At the others, the reciprocal change
is invertible and degree-one primes count the roots.
For nontrivial odd t use \(a\le16\cdot56584049025/5^m\).
Compare to \(F_0=X^L+1\) by adding both absolute
log-error bounds. Under the specified Dedekind GRH,
the largest bounds on \(C_F/C_{F_0}\) for \(2\le m\le15\)
are **1.003920 at 79 bits** and **1.000884 at the
quarter band**. Among orders actually represented
the bounds are 1.003115 and 1.000701. This rejects
the factor-of-two hypothesis for that Euler term.
Translation to prime yield would require a calibrated
prime-count law on sparse inputs and the correction
for actual survival in the interval.

### A smaller bound specific to cubes

For m=3 absorb any rational cube into the variable,
leaving \(a'=2^{s\bmod3}c\) with c odd and cube-free.
This time allow even the t=1 representation of every
primitive row. Set \(A=2L=2^{24}\),
\(M=\mathbb Q(\zeta_{3A})\) of degree A.
Since \(3\nmid c\) and some odd valuation is one or
two, \(M(\sqrt[3]{a'})/M\) is cyclic cubic. Use either
nontrivial primitive Hecke character \(\xi\) for this
extension. At \(q>T\) there are degree-one primes
in M exactly for \(q=1\bmod 3A\). The A character
values there are all one when \(a'\) is a cube
modulo q. Otherwise conjugation pairs the two
nontrivial cube roots, giving sum \(-A/2\). These
two sums are precisely \(r_F(q)-r_{F_0}(q)\).
At other primes both the difference and the degree-one
coefficient vanish.

The root discriminant of M is \(L\sqrt3\). The
relative discriminant divides \(27(a')^2\), and
the two nontrivial characters have equal conductor.
The conductor-discriminant identity thus gives
\(\log(|\Delta_M|N\mathfrak f_\xi)/A\le\log(9La')\).
At real \(s\ge2\), the absolute Euler derivative per
degree is at most \(-\zeta'(2)/\zeta(2)\), bounded by
\[
 \left(\sum_{n=2}^{128}\frac{\log n}{n^2}
 +\frac{1+\log128}{128}\right)\frac6{\pi^2}
 <\frac{\log\pi}{2}.
\]
With the complex gamma factors this permits
\(D=\log(9La')/2\) at 2 for the normalized
completed derivative and \(D+\tfrac12\log(2u)\)
at \(s=1/2+\sqrt{1/4+u^2}\), \(u\ge\sqrt2\).
Use the [integrated zero bound](gfn_sign_tail.md#bounding-the-zeros-with-a-finite-integral)
and its [Hecke justification](gfn_lift_profile.md#grh-and-endpoint-accounting),
assuming GRH for these characters. Put
\(C=\text{kernel}(D,h)\) from [the earlier implementation](gfn_lift_profile.py)
and \(B_0=T^{1/3}\). The resulting bound on the absolute
log ratio is
\[
 \frac{AC}{\sqrt T\log T}
 +\frac{e^h-1}{3}+\frac AT
 +\frac{A}{2T\log T(1-1/T)}
 +\frac{2A}{T}+\frac2{\sqrt T}
 +A\left(\frac{2}{3B_0^2}+\frac{1}{3(B_0-1)^2}\right)
 +\frac{(3L)^2}{2(T-3L)} .
\]
The first ramp costs only the progression \(1\bmod3A\).
The far ramp tends to zero by the ordinary prime-count
bound. Trivial zeros have multiplicity \(A/2\).
For prime squares the four classes with \(p^2=1\bmod A\)
suffice, since every ramified p is below \(\sqrt T\).
For higher powers split the bases at \(B_0\) and use
the reciprocal-exponent weights. The last term covers
both logarithm remainders by the larger positive
remainder. All numerical bounds use 192-bit balls.

| T | h | \(c\le2017\) | \(c\le56584049025\) |
| --- | ---: | ---: | ---: |
| \(2^{79}\) | .000020 | 1.000085603 | 1.000126049 |
| \(5\cdot2^{81}\) | .000004 | 1.000019975 | 1.000029308 |

An independent 175-bit evaluation agreed. The stronger
cubic projection still concerns a full-period factor.
Its bound at the deeper cutoff cannot be used as a
44-bit ranking cap. The direct in-band cubic test
from scratch also takes far more binary squarings
at high q than evaluating \(B^L\bmod q\) in 23.
On cubic positions the symbol can already be
computed from that residue by raising to \(2k/3\).

## Reproduction and timing

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cubic_bands.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_monomial_supply.py
~~~

Measured M4 CPU seconds from the first full panel pass

| Panel | Generate | Early sieve | Score | Late census | In-band score | All labels incl. replay | Positive replay | Selected labels | Random labels | Deep labels |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | .02198 | .00186 | .00021 | .01884 | .00315 | .07305 | .02581 | .02371 | .02392 | .02781 |
| B | .00220 | .00216 | .00048 | .01859 | .00611 | .29201 | .08752 | .11027 | .10970 | .12707 |

The two random selections together used .00081 and
.00060 seconds. Selection cells overlap across arms.
There is no training. The census charges the complete
holdout, including verification and multiplicity.
The aggregate label timing includes all discarded
rows. The mask freeze and two full passes used 2.01
CPU / 2.12 wall seconds, peak RSS 68,173,824 bytes.
Three supply runs took 5.02 CPU / 5.30 wall seconds
including an initial peak of 302,940,160 bytes. The
final streaming pass peaked at 152,453,120 bytes.
Independent panels used .93 CPU / 1.01 wall seconds,
the independent nested inventory .58 / .60 and
the analytic and prime-core checks .87 / 1.04.
No new GPU work or full-size primality tests.

Credit **0% saving, 1.00×** to the [campaign](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check).
The next supply test should ask whether one can
reuse a common progression screen across many
prime c at fixed t without assuming a full-period
density gain. Charge the search over the prime
parameter itself and any loss of shared axes.
