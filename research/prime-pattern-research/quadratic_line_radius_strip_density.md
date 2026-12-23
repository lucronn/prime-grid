# Complete positive cores and sparse progression controls

## Frozen design · 2026-12-18

Test the fresh population assumption in the
[single progression](quadratic_line_radius_strip.md).
Use \((a,B)=(67,31),(113,73),(193,127)\) in that
order. These were selected by wheel width, coprimality
and disjointness from earlier radius confirmations.
Freeze all three before collecting any primality data.
Use \(X=2^a,\ A=X-1\), the product \(L\) of split
primes through \(B\), and every positive odd integer
\(y<(1-2^{-27})A/(L\sqrt X)\). Keep survivors and
sieve failures. No tuning on any part of these sets.

* Main check on each whole core is the count of primes
  divided by \(C_Z\sum_{\rm survivors}1/\log N_y\)
  for the conventional matched sieve through
  \(Z=32768\), with the [same local constant](quadratic_line_proth_density.md).
  Reject the finite analogue of the proposed floor on
  each set below \(.87/.89969000\). Record each failure
  even when the other sets pass. Also report the raw
  wheel-only prediction, the height correction, and
  the prime ratios on the first and last halves.
  These are complete finite populations. No fitted
  model, extrapolated confidence level or pooled rescue.
* Use the deterministic quarter-power criterion on
  every survivor. Check every 1,024th input, both ends
  and merged-root examples by a different label formula,
  full primorial gcd, Python powering and FLINT primality.
  Retain hashes of the survival and prime bytes in order.
  Require agreement on every check.
* Diagnostic of the [three-array plan](quadratic_line_radius_strip_direct.md)
  on the true prime flags only. Take the first prime
  period strictly above \(Y=A/(L\sqrt X)\), with both
  signs in the tape. Use array lengths \(2,4,8\) at
  the first two heights and \(4,8,16\) at the last.
  Compare the pairwise floor, independent-count value
  and empirical probability of first reaching one or
  two flags, paying zero for every larger count.
  Report the chance of overload for the longest array.
  Include all intercepts at each of 256 strides drawn
  with replacement per height by Python Random seeded
  with \(20261218+a\). Compare to independently shuffling
  the positive odd survivor flags once before reflection,
  using the continuation of the same random stream.
  Use the empirical stride distribution independently
  for each array. Treat stride samples as clusters.
* Check the packed bit operations on every tiny binary
  tape through length seven, all strides, lengths
  1, 2, 4 and 8, including repeated visits. Check
  actual positions at the two ends, center and its
  neighbors on each production analogue. Use separate
  zero and reverse-stride controls. One low-priority
  M4 thread. Stop if a single census uses over five
  CPU seconds. No cloud, GPU or target integers.

## Population arithmetic

The [replay](quadratic_line_radius_strip_density.py)
uses \(\lfloor Y_c\rfloor=\operatorname{isqrt}(\lfloor
 (X-2)(2^{27}-1)^2/(2^{54}L^2)\rfloor)\) and checks
both endpoint inequalities before generating labels.
The respective wheels were 84,847, 847,421,375,927
and 854,294,550,608,948,405,101,817. The core and
full upper endpoints have the same integer parts
143,175, 120,252 and 131,155. Each population is
strictly decreasing in its ordered positive odd
arguments, and the three label ranges are disjoint.

Write \(k=(a-1)/2\). A split prime \(q>B\) through
\(Z\) strikes both residues
\(y=\pm A/(2^k L\sqrt2)\bmod q\), interpreted as
one zero class when \(q\mid A\). The latter occurs
only at 3,391 and 23,279 in the middle population.
Inert primes cannot divide a label, and \(\gcd(A,L)=1\).
Strikes use the corresponding classes of \((y-1)/2\).
Every label exceeds \(Z\). For each survivor, the
[deterministic criterion](quadratic_line_proth_fold.md)
applies since \(X-2-L^2y^2\) is positive, odd and
below \(X\). The second implementation uses
\(N_y=1+X(X-2-L^2y^2)\) and Python integer powering.
It also checks FLINT primality. The full pass uses
FLINT modular powering, so the checks share a library.

Let \(C_R=\pi^2/(4\ell)\prod_{q\le R,\ q=\pm1\bmod8}
 (q+1)/(q-1)\) over primes with
\(\ell=\log(1+\sqrt2)/\sqrt2\).
Define \(E_B=C_B\sum_{\rm all}1/\log N_y\),
\(E_Z=C_Z\sum_{\rm survivors}1/\log N_y\).
The height multiplier is \(E_B\) divided by the
prediction that assigns every label log height
\(2a\log2\). The denominator of the main ratio uses
the actual survivors. Above \(Z\) the omitted local
correction is at least \(1-2/Z\) by telescoping and
at most \(\exp(\lfloor a/15\rfloor/Z)\) by counting
the remaining possible prime divisors of \(A\).
These are bounds on the local product alone.

| \(a\) | Inputs | Survive | Prime | \(E_B\) | \(E_Z\) | Height multiplier | Prime / \(E_Z\) | Ratios on halves |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 67 | 71,588 | 26,606 | 5,317 | 5,362.0360 | 5,343.0472 | 1.006738 | .99512503 | .980854 / 1.009219 |
| 113 | 60,126 | 25,875 | 3,125 | 3,084.2915 | 3,072.4163 | 1.003962 | 1.01711476 | 1.018887 / 1.015346 |
| 193 | 65,578 | 32,002 | 2,188 | 2,219.8634 | 2,221.2145 | 1.002309 | .98504671 | .957392 / 1.012479 |

All three whole cores exceeded .96699974. The first
half at 193 fell below it. All 199 cross-checks agreed,
including six primes. These observations concern labels
of at most 386 bits. They leave the target density
assumption open.

## Exact counts for all intercepts on a sampled stride

On the signed cyclic tape a positive index \(j\) sets
both positions \(j\) and \(Q-1-j\). Store three bitsets
\(B_0,B_1,B_2\) of intercepts with exactly zero, one
or two hits in a prefix of length \(n\). All other
intercepts have at least three. For stride \(b\),
let \(S^t f(a)=f(a+t)\). The doubled prefix has
\[
 B'_j=\bigvee_{i=0}^j B_i\mathbin{\&}S^{nb}B_{j-i},
 \qquad 0\le j\le2 .
\]
The cases are disjoint. Counts exceeding two cannot
return to a lower category. This needs three rotations
per level and already requires the prime tape. It
prices the statistical diagnostic, with no credit
for obtaining any unknown coefficient.

For fractions \(p_0,p_1,p_2\) of the three classes,
the update before any lower-priority array of value
\(F\) is \(p_1+p_2+p_0F\). Apply it in reverse
order, starting at zero. The independent comparison
uses binomial counts at the actual signed density.
The pair floor uses the uniform-stride law and the
[priority bound](quadratic_line_radius_strip_direct.md).
The measured columns instead average all intercepts
on the frozen 256 strides for each length, then draw
independently from that empirical law for the three
arrays. The control permutes the prime bytes among
the positive odd survivors before forming both signs.
Each stride supplies one cluster. The millions of
starts on a given set of strides share their tape
and cannot be treated as independent trials.

| \(a\) | \(Q\) | Signed fraction | Pair floor | Independent | Measured | Shuffled | Last overload, independent / measured / shuffled |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 67 | 143,177 | .07427171 | .641378 | .648361 | .648336 | .648279 | .017267 / .017234 / .017351 |
| 113 | 120,277 | .05196338 | .518501 | .521081 | .521189 | .521213 | .006448 / .006460 / .006430 |
| 193 | 131,171 | .03336103 | .594887 | .601543 | .601816 | .601795 | .015009 / .014889 / .014847 |

These columns use genuine prime flags only. They
measure neither the composite debit nor the production
query rate. The packed results passed 38,888 exhaustive
tiny checks and 16,770 direct checks on the larger
tapes. The largest absolute reward gap to the one
shuffle was below .000057. There is no claim of
statistical enrichment.

### Reproduction

The hashes are SHA-256 of one byte per positive odd
argument in increasing order, survival first and
prime second.

~~~text
67
eba8b4928c2e2d36a5c33b1d0db3197a92137f14a860047af25c8542bdb265aa
5df68b239e1d970aa4cab4ede7aae50ee9f02d0eddaac08e949c999769b58f53
113
b2c6412c1f4724eda9b1a50b63ba269f6b0a0c98c34959b0dcfcbae67dd0eb6e
1dc8f69576ec6bb72eed5c274558a1a0ddac3d5d42f7aef9b1d5353486eec26c
193
043284a86378789a41a55919f15ea8a6440d122f56a5400e5afde5c633163d52
3cdf590ddeb31e05805f426c15541953e8e8fe2fca18980538299c2644a8caac
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_density.py
~~~

The M4 used 1.54 user and .03 system seconds, 1.62
wall seconds and 44,204,032 bytes peak RSS. The
individual censuses took .243, .343 and .883 CPU
seconds. The three combined spent .028 seconds on
setup and labels, .009 on sieving, .909 on proof
tests, .056 on checks and exposure calculations
and .467 on the progression diagnostics.
