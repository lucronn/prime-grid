# A finite prime-density census at the full slope count

## Frozen design · 2026-12-18

Use the [complete-radius law](quadratic_line_radius.md)
with \(n=8192\). Let \(a=2k+1\), \(X=2^a\), \(A=X-1\)
and \(L\) be the product of odd primes through \(B\)
in classes \(1,7\bmod8\). Begin with the dry run
\((a,B)=(89,7)\). Freeze \((107,23)\) and \((127,41)\)
as two separate confirmation populations. Their \(A\)
are known Mersenne primes, to be certified directly.
These heights were chosen to eliminate the small
divisors of \(A\) and give the same number of seeds.

* Use \(I=k-\operatorname{bitlength}(L)-36=5\)
  at all three heights. Take the first odd \(u_0\)
  above \(\sqrt X/(2nL)\), then every \(u=u_0+2i\)
  for \(0\le i<32\). Test every positive odd
  \(t<16384\). There are 262,144 labels per population.
  Keep the complete population including all sieve
  failures. No fit or label-dependent ranking.
* Sieve \(N=A^2-X(Lut)^2\) through \(Z=2^{15}\) by
  strides on the slope index. Test every survivor by
  the deterministic base-two quarter-power criterion.
  On **every** seed independently check slope indices
  \(0,1,1023,2047,4095,6143,8190,8191\) by a second
  formula for \(N\), a primorial gcd, built-in integer
  powers and FLINT primality. Stop on any disagreement.
  Record the ordered survival and prime bitsets by hash.
* For the [local constant](quadratic_line_proth_density.md)
  \(C_y\) define
  \[
   E_Z=C_Z\sum_{\rm survivors}\frac1{\log N},\qquad
   E_B=C_B\sum_{\rm all}\frac1{\log N},\qquad
   E_* = C_Z\sum_{\rm all}\frac{S_t}{\log N},
  \]
  \[
   S_t=\prod_{\substack{B<q\le Z,\ q=\pm1\bmod8\\
                         q\ \mathrm{prime},\ q\nmid t}}(1-2/q).
  \]
  The primary ratio is \(R_a=\#\mathrm{primes}/E_Z\).
  Reject a uniform finite-scale floor on a population
  if \(R_a<.87/.89969000\). Call the deficit replicated
  only if both confirmations fall below the threshold.
  Neither confirmation may alter the other test.
  These are complete finite censuses, with no sampling
  confidence interval for a different height.
* Report \(T_a=E_Z/E_B\), \(E_Z/E_*\) and
  \(\#\mathrm{primes}/E_*\) as diagnostics. The raw
  reference \(E_B\) ignores extra split factors of
  \(t\) above the miniature wheel. Report seed ranges
  and medians of prime counts and ratios, leave-one-seed-out
  ranges of \(R_a\), ratios for the first and last
  16 seeds, and the count of individual seeds under
  the threshold. These are sensitivity checks only.
* Use a single low-priority CPU thread. Stop if the
  dry-run timing projects total CPU above ten seconds.
  Use no GPU, cloud or target powers. No earlier
  arithmetic controls are used as predictive training
  or confirmation data.

## Arithmetic and control

The [census](quadratic_line_radius_density.py) verifies
each prime exponent by a small sieve and each \(A\) by
Lucas–Lehmer. The triples \((a,L,u_0)\) are
\((89,7,216928609)\), \((107,2737,284059967)\) and
\((127,3478727,228857125)\). Every seed satisfies
\[
 (4n-1)^2X(Lu)^2 < 4A^2 < (4n)^2 X(Lu)^2.
\]
Every label exceeds \(Z\). Within a height the ratio of
largest to smallest seed is below \(1+1/n\), while
distinct ordered positive odd slopes have ratio at least
\((2n-1)/(2n-3)>1+1/n\). Hence every product \(ut\)
is distinct. Across heights the smallest possible label
exceeds \(X^2/2^{15}\) by the radius inequalities and
the largest is below \(X^2\), giving disjoint ranges.

For inert odd \(q\le Z\), a zero of the norm would
force \(q\mid A\). For a split wheel prime the norm
reduces to \(A^2\). At every other split prime up
through \(Z\), strike exactly the two classes
\[
 ut=\pm A(2^k L\sqrt2)^{-1}\pmod q.
\]
If \(q\mid u\) there is no strike. Otherwise convert
the two slope residues into strides on \(j=(t-1)/2\).
This is the full conventional sieve on the same pool
used for the exposure calculation. A strike certifies
compositeness. On survivors use the
[quarter-power equivalence](quadratic_line_proth_fold.md)
with \(d=2^k Lut\). Its proof needs the positive odd
high word \(X-2-(Lut)^2<X\), the norm identity and
\(A=7\bmod8\). It applies also to slopes divisible
by three.

For an odd split prime above \(B\), treating the seed
as uniform modulo \(q\) gives a factor \(1-2/q\)
unless \(q\mid t\), in which case there is no root.
The product \(S_t\) models these factors jointly.
Actual survival on the 32 consecutive odd seeds is
measured separately. Since \(t<Z\), beyond \(Z\) the
[fixed-line to projective ratio](quadratic_line_proth_density.md)
is \(1-2/(q(q-1))\) at split \(q\ne A\), one at inert
primes and \(1+1/A\) at \(A\). Thus the omitted local
tail multiplier lies in \([1-2/Z,1+1/A]\) by telescoping
the sum of losses. This bounds the product correction
only. It supplies no bound on actual prime counts.

## Results

The dry run used .49 CPU seconds. Allowing three times
its cost per surviving test and 1.5 times its survivors
at each confirmation kept the projected total below
ten CPU seconds. Both confirmations then ran once in
the frozen order. Each population has 262,144 labels.
The common \(C_Z\) was 18.5276837732.

| \(a\) | Survivors | Primes | \(E_Z\) | \(E_B\) | \(E_*\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 89 | 74,990 | 11,424 | 11,318.2321 | 11,272.3432 | 11,280.6965 |
| 107 | 91,492 | 11,352 | 11,475.7414 | 11,497.1445 | 11,498.7213 |
| 127 | 102,754 | 10,881 | 10,851.4205 | 10,841.7614 | 10,842.1900 |

| \(a\) | \(R_a\) | \(T_a\) | \(E_Z/E_*\) | Primes / \(E_*\) |
| ---: | ---: | ---: | ---: | ---: |
| 89 | 1.009345 | 1.004071 | 1.003327 | 1.012703 |
| 107 | .989217 | .998138 | .998002 | .987240 |
| 127 | 1.002726 | 1.000891 | 1.000851 | 1.003580 |

Neither confirmation rejects the finite-population
floor of .9669997444. Individual seeds give direct
counterexamples to interpreting the floor seed by
seed. The middle entry of each triple is the median,
bracketed by the minimum and maximum.

| Statistic | \(a=89\) | \(a=107\) | \(a=127\) |
| --- | --- | --- | --- |
| Primes | 315 / 354.5 / 398 | 320 / 356.5 / 407 | 302 / 343 / 371 |
| \(R\) | .91938 / 1.00860 / 1.08939 | .89863 / .99180 / 1.09692 | .89286 / 1.00822 / 1.10344 |
| \(T\) | .97121 / .98855 / 1.13242 | .97266 / .99096 / 1.07733 | .98306 / .99805 / 1.04148 |
| \(E_Z/E_*\) | .97049 / .98782 / 1.13158 | .97252 / .99083 / 1.07718 | .98302 / .99801 / 1.04144 |
| Primes / \(E_*\) | .89356 / 1.00561 / 1.12901 | .89053 / .99211 / 1.13265 | .89133 / 1.01234 / 1.09498 |
| Seeds below floor | 5 | 10 | 5 |
| \(R\) deleting one seed | 1.00682–1.01215 | .98570–.99212 | .99951–1.00626 |
| \(R\) first / last half | 1.01504 / 1.00374 | .99114 / .98729 | 1.00007 / 1.00538 |

All 768 fixed cross-checks agreed. The three subsets
included 65, 87 and 106 survivors and 10, 10 and 12
primes respectively. Each check used the alternative
formula \(1+X(X-2-(Lut)^2)\), a gcd against the full
primorial through \(Z\), Python integer powering and
FLINT's separate primality routine. The full census
uses FLINT powering, so the implementation check is
partial. SHA-256 below takes one byte, zero or one,
per label, increasing seed first and increasing slope
within each seed. The two rows per height are
survival then primality, including zeros for strikes.

~~~text
 89 a1a951b04248f8d571f84dea3b07604c18ac4ebacafb4290ed4fe0601382484f
 89 d661f7d1d58ebcde23837333a11bb6e8ed99230e4300500ae8a18de407e0e6a4
107 1e9a4f43538fd889d3d6bcd008f1639308a7b0899b6f198b37df96ff02e9b439
107 ed8eb3f4d5152ba1477033e1c07ff3a54908e7bb466343fbb79adf10beeaa0e4
127 029c6a32d94b3bc49d8ff6a5b21e06b359a73728f68f9a11a60c73ddb089bd66
127 ad7461eb71ee49b8a84e4b8004593bfe35d9e6a6250c66da9964a174f4a59e90
~~~

## Reproduction and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_density.py dry
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_density.py confirm
~~~

On the M4 the two commands took .47 + .02 and
1.88 + .05 user plus system seconds, .51 and 2.03
wall seconds, and 35,733,504 and 36,388,864 bytes
peak RSS. The per-height CPU times include exposure
sums, hashes and reporting in the total.

| \(a\) | Setup | Generation + logs | Sieve | Proof tests | Checks | Total CPU s |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 89 | .004687 | .028057 | .028780 | .327265 | .020802 | .422443 |
| 107 | .005979 | .037512 | .037085 | .657848 | .038468 | .794503 |
| 127 | .006964 | .036853 | .035426 | .875000 | .046672 | 1.016526 |

These are exact finite counts with floating-point
exposures. There is one frozen primary comparison,
two disjoint confirmation heights, no fitted feature,
training, inference or selection step, and no claimed
ranking gain. Label shuffling would preserve the pooled
count on a fixed survivor pool. The three heights
condition on prime \(A\), change the wheel with height
and stop at 254-bit labels. The observed errors do
not bound the 100-million-digit extrapolation. A
[separate test of transfer](quadratic_line_radius_density_composite.md)
uses composite \(A\) at fresh heights and retains
the single-root and common-factor corrections.

The [target cost](quadratic_line_radius.md) still
projects 455,418–683,154 T4-years at half odds by
direct tests. The original conditional .50539735 alternative
needs a true mean of at least \(.87n/2^{23}\), the
stated composite budget, and exact acquisition in
17,950–20,120 seconds per batch over 1,024 draws.
That allowance includes the effect of reserving
75 days, 1 ms per slot and two full proof paths for
verification and independent replay. Neither the
target mean nor an affordable acquisition algorithm
has been established by this census. The
[joint sieve](quadratic_line_radius_moments.md)
subsequently raised the conditional floor for
this schedule to .55863246.
