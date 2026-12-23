# Shared-slope sieve updates from supplied residues

## Protocol · December 20, 2026

Measure only the prime-by-prime update of the hit bitmap for the
single-slope polynomial sampler. Use \(g=35,50,80\) panels of
\(\lfloor 2^{23}/g\rfloor\) ranks, with 4, 6 and 8 coefficients.
For each of \(b=34,36,38\) take the first 512 primes in each
of the disjoint windows of width \(2^{16}\) beginning at
\(2^{b-1}\) and \(2^b-2^{16}\). Use a segmented sieve and
three timed passes on one low-priority M4 thread. Report median
CPU per prime and per panel-prime, ranges and any single pass
exceeding one microsecond per panel-prime. Reject the allowance
if a pass exceeds it or an arithmetic check disagrees.

* Put \(V=2^{173058884}\), \(d=(V-1)\bmod\prod_{p<g}p\),
  \(U=V-d\). Check \(U=1\bmod p\) for each prime \(p<g\).
  Use synthetic coefficients with deterministic 64-bit high
  and low words, and middle zeros. Obtain the exact polynomial
  quotients by the [leading-word bound](prime_norm_window_sampler_cubic.md).
  Treat every ambiguous quotient as a failure. Supply the
  coefficient residues, offset \(A\), step \(Q\), shared slope
  \(w\) and precomputed quotients to the timed routine.
* Time initializing the mask, calculating \(U\bmod p\), one
  shared inverse per nonzero step, polynomial evaluations,
  quotient corrections, all root updates including misses,
  and counting occupied bits. Force one exact in-range hit
  on every eighth prime by choosing its offset. Include both
  endpoint ranks. Keep the remaining offsets pseudorandom.
  Exclude prime generation, large input draws and reduction
  trees, quotient setup, verification, subsequent packing,
  aggregate acquisition and proofs from this kernel time.
* Independently compute every residue from the low 64 bits
  of the high-word polynomial, the low-word polynomial and
  the quotient times \(d\). Use a separate inversion method
  and compare all roots and the complete bitmap. Test zero
  slope, zero step constant, all-hit and all-miss panels
  separately. Check selected panel roots by walking every
  rank. Require examples where omitting the quotient changes
  a result. Charge all local testing resources separately.
  No production labels, GPU, cloud or model training.

## Measured result

The slowest of 324 passes averaged **87.22 ns per panel and
prime** on one M4 thread. Every pass met the 1,000 ns allowance
from supplied residues. The two runs repeated the same synthetic
inputs. The second strengthened the zero-\(Q\) control by
requiring a nonzero slope and made the process timer fail fast.
These measurements cover the update portion only.

Each row gives the span of nine three-pass medians on the final
run. The last column takes the largest individual pass mean
over the nine configurations and three repetitions.

| Bits | Window | ns per prime across all panels | ns per panel-prime | Slowest ns per panel-prime |
|---:|:---|---:|---:|---:|
| 34 | Low | 1,681.64–3,445.31 | 38.16–52.51 | 53.01 |
| 34 | High | 1,333.98–2,968.75 | 32.47–56.29 | 71.29 |
| 36 | Low | 1,656.25–5,701.17 | 44.65–72.46 | 87.15 |
| 36 | High | 1,802.73–3,460.94 | 38.12–71.82 | 75.00 |
| 38 | Low | 1,986.33–3,921.88 | 43.58–78.44 | 85.55 |
| 38 | High | 1,501.95–3,232.42 | 34.84–67.52 | 87.22 |

The first run spanned 29.98–55.41 ns per panel-prime for cell
medians and peaked at 57.23 ns for a pass. This between-run
variation and the two narrow windows limit extrapolation to a
full sweep. The timing includes one initialization and population
count of the complete hit bitmap per 512 primes.

### Arithmetic and checks

Let \(T=2^{173058884-64}\) and write each synthetic coefficient
as \(a_k=T c_k+e_k\) with \(c_k,e_k\) unsigned 64-bit words.
Put \(C_j=\sum c_kj^k,\ E_j=\sum e_kj^k,\ s_j=\sum j^k\).
Since \(d<T,\ 0\le e_k<T\), the exact quotient \(q_j\) is
certified by agreeing floors at
\[
  \frac{C_j}{2^{64}} \quad\hbox{and}\quad
  \frac{C_j+s_j}{2^{64}-1}.
\]
The largest \(s_j\) is below \(2^{45}\). A 128-bit accumulator
therefore holds the two word polynomials, all raw Horner
evaluations on the prime residues and their quotient corrections.
The code computes the primorial and \(d\) once per draw with
128-bit modular arithmetic. It checks \(U\equiv1\) at all the
required prime divisors. Every synthetic quotient was certified.

For each supplied prime compute \(u=(2^{173058884}-d)\bmod p\)
by modular powering. Use one Euclidean inverse of \(Qw\bmod p\)
when nonzero. At panel \(j\) evaluate
\[
 v_j\bmod p=\left(\sum_k(a_k\bmod p)j^k+q_j(p-u)\right)\bmod p .
\]
The first struck rank is \(-(A+Qv_j)(Qw)^{-1}\bmod p\).
All primes in the pilot exceed the panel length. Each update
therefore sets at most one bit unless the step vanishes, in
which case it tests the constant and sets an entire panel or
leaves it alone.

The independent reference uses the integer identity
\[
 v_j=T(C_j\bmod2^{64})+E_j+q_jd
\]
and solves for the root with separate Fermat inverses of \(Q\)
and \(w\). Each run checked all 1,520,640 roots and compared
every bitmap, with 3,472 occupied positions over the 54 cells.
Of the 3,456 forced hits, 3,365 changed if the quotient was
omitted. The first and last ranks were forced, then checked
by direct walks over all positions on their panels. Additional
walks verified zero slope and zero step constant, including
completely struck and empty masks. These are arithmetic checks
on simulated supplied data. They do not estimate a production
hit distribution or prime yield.

### Replay and resource cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -O3 -Wall -Wextra -Werror prime_norm_window_wheel_rootpilot.c -o /tmp/prime_rootpilot_orbit
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_rootpilot_orbit
~~~

The [native replay](prime_norm_window_wheel_rootpilot.c) uses
the process CPU timer. Both executions including setup and
reference checks took .91 CPU and .96 wall seconds in total,
peak RSS 4,308,992 bytes. Two builds added .56 CPU and .67
wall seconds, peak RSS 60,227,584 bytes. Overall use was 1.47
CPU seconds. No full-width data were constructed. Producing
and reducing those inputs, generating the full prime list,
gathering survivors, evaluating the subsequent aggregate and
proof work all require separate charges.
