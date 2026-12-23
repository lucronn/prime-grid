# Full-width transfer when the fixed coordinate is composite

## Frozen test · 2026-12-18

Use the [same exposure model](quadratic_line_radius_density.md)
on three fresh populations of 32 complete batches
of 8,192 slopes. Choose \((a,B)=(85,5),(97,17),
(139,47)\) by the bit length of the wheel and
the small divisors of \(A=2^a-1\), before testing
any labels. With \(B=5\) the split wheel is the
empty product one. Treat this as a stress case.
At 97 a prime of \(A\) is between the wheel
and the end of the slope list. At 139 the
fixed coordinate has no prime factor through
the additional sieve cutoff \(Z=32768\).
This last case is the closest structural match
to the target. Require composite \(A\) in all
three. Retain all input slots at every height.

* Keep \(\#\text{primes}/E_Z\) as primary
  statistic and \(.87/.89969000\) as the
  prespecified cutoff in each population.
  Compare the raw local prediction \(E_*\)
  incorporating the slopes, its counterpart
  ignoring the merged root and the measured
  survivor exposure. Report each result, even
  on a failure. No tuning, pooling across
  heights or inference of a production rate.
* For each split \(q\mid A,\ B<q\le Z\),
  strike all slopes if \(q\mid u\), else
  strike all \(q\mid t\). In the raw model
  \(S_t\) use zero when \(q\mid t\) and
  \(1-1/q\) otherwise. Compare with the old
  root count at a regular prime and with
  forgetting the entire exceptional mask.
  Test at least one all-composite seed. A
  seed with zero exposure has no defined
  individual ratio. Keep it in the totals.
* Check the fixed eight indices of every
  batch and the first multiple of each
  merged prime in the slope range by the
  original independent checks. Also test an
  all-composite seed's first and last label.
  Record hashes in the original order. Use
  the same deterministic test and no prime
  tables as labels. Execute once as a single
  low-priority thread with a projected cost
  under five M4 CPU seconds. Check the old
  89-bit dry-run hashes after the extension.
  No target powers, cloud or GPU.

## Merged roots and the control

For every prime \(q\mid A\) the order of two
is odd and \(2\) is a square modulo \(q\).
Here \((A,L)=1\). Since every label is much
greater than \(Z\), the congruence
\[
 N_t=(2^a-1)^2-2^a(Lut)^2=0\bmod q
                \quad\Longleftrightarrow\quad q\mid ut
\]
proves compositeness whenever it applies.
With \(t\) fixed and \(u\) uniform modulo
\(q\), survival is \(1-1/q\) if \(q\nmid t\)
and zero otherwise. The regular two-root model
would give \(1-2/q\) and one respectively.

At \(a=85\), \(31\mid A\) proves composite
status directly. At the two prime exponents
97 and 139 the Lucas–Lehmer remainders are
nonzero. The [shared replay](quadratic_line_radius_density.py)
enumerates the merged primes through 32,768
by reduction at every split prime. The
quarter-power proof still applies to the
labels, since it uses reciprocity at odd
\(A=7\bmod8\) and the size of any prime
divisor on a pass. For \(q>Z\) the fixed-line
correction to the projective product is
bounded below by \(1-2/Z\) as before and
above by
\(\exp(\lfloor\log A/\log(Z+1)\rfloor/(Z+1))\),
below 1.000275 here. This upper bound counts
every possible distinct prime divisor of
\(A\) above \(Z\). The exposure calculations
use the same uncorrected tail as the original
test. For the raw \(E_*\), already prohibited
slopes have weight zero.

Across heights there is no label reuse,
since \(v_2(N_t-1)=a\) exactly. The original
radius and seed-ratio checks verify supply at
each height, including \(L=1\). All three
heights have exactly 262,144 distinct labels.

| \(a\) | \(L\) | \(u_0\) | Merged primes | Extra strikes after regular sieve | Survivors | Primes |
| ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 85 | 1 | 379625063 | 31 | 3,623 | 56,039 | 8,695 |
| 97 | 119 | 204168101 | 11,447 | 10 | 84,315 | 11,683 |
| 139 | 163500169 | 311635235 | None | 0 | 106,840 | 10,256 |

At 85 the seed \(j=19\) gives \(u=379625101\),
a multiple of 31. All 8,192 labels in this
seed are composite. Each of the remaining
31 seeds loses 264 odd multiples of 31, so
31 alone strikes 16,376 distinct labels
before overlaps. At 97 only the slope 11,447
is struck by this rule and no seed is lost.

A prime-researcher independently checked
the rule and identified a cancellation in the
wrong model. Let \(h\) be the weighted share
of slopes divisible by \(q\), using all other
local factors and log-height weights. The
change in mean survival from correcting the
two-root model is \((1-(q+1)h)/q\), just
\(-1/q^2\) at \(h=1/q\). A small pooled change
can coexist with entire seeds being removed.

## Counts against the frozen benchmarks

The primary denominator \(E_Z\) uses the
actual survivor set. The pre-sieve prediction
\(E_*\) averages over all seed residues at
each prime and remains positive on the lost
seed. The last column replaces every merged
factor by the regular two-root factor.

| \(a\) | \(E_Z\) | Primes / \(E_Z\) | \(E_*\) | Primes / \(E_*\) | Incorrect \(E_*\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 85 | 8857.82384 | .98161808 | 8911.28310 | .97572930 | 8920.94664 |
| 97 | 11670.80561 | 1.00104486 | 11633.79083 | 1.00422985 | 11634.17875 |
| 139 | 10305.75765 | .99517186 | 10333.53371 | .99249688 | 10333.53371 |

All three pooled primary ratios exceed
.96699974. The 85, 97 and 139 populations
have 16 of 31, eight of 32 and ten of 32
defined seed ratios below the threshold.
At 85 the all-composite seed contributes
zero to the measured numerator and survivor
exposure and is excluded only from its
undefined ratio. The three ranges on deleting
any one seed are .97704–.98529, .99779–1.00379
and .99131–.99884. The closest case to the
production sieve has 278-bit labels at most.
These are exact counts with floating-point
exposures. No confidence level for transfer
to the actual search follows.

## Reproduction

Run the [density script](quadratic_line_radius_density.py)
with the [one-thread command](quadratic_line_supply.md),
first using argument **dry**, then **composite**.
Both old dry hashes matched. On the new test,
all 832 selected independent checks passed,
including 243 survivors and 25 primes. These
cover an extra slope at 85 and 97 on every
seed, as well as both ends on the lost seed.
The six SHA-256 rows below use the same byte
order as before, survival then prime flags.

~~~text
 85 8a5e8be23512d13ba3a6e36657257cbc1a6b3ce781beb567beeb29d098dde442
 85 cbd52ce57ae14bac620a6fd324b29f14dc869548b2f9fad121ab9e667194c520
 97 1c448a6441c0017fd3ab189824f3aa61d800dc793a1a2befc2f4bbbc54625fa6
 97 0eb838e38cc307c763927c6af1ea6cd72a8c3c5ab7c2a89701b4fcc97e6b9c87
139 4242f213215e029a27d4b0211c1b384b6bd626e7d4feeee85003087b1ebfbaba
139 287e838c467fcb8d08e9569e280c0d26f09a952d1c34678525f1901ced10d646
~~~

The M4 used .49 CPU seconds, .51 wall seconds
and 35,766,272 bytes peak RSS on the original
dry control. The new three-population pass
used 2.23 CPU seconds, 2.27 wall seconds
and 37,339,136 bytes. It includes .092 seconds
of generation and logarithms, .093 of sieving,
1.807 of proof tests and .095 of selected
checks, with the rest spent on setup, exposure
calculations and reporting. This test measures
the local model. It gives no ranking gain
or change to the [conditional acquisition
and proof budget](quadratic_line_radius_moments.md).
