# Prime exposure at the signed byte width

## Frozen protocol · 2026-12-18

Use the [previous census](quadratic_line_radius_density.md)
at two new heights of this line, \((a,B)=(109,23)\)
and \((119,31)\), selected by their wheel bit lengths.
Let \(X=2^a,\ A=X-1,\ k=(a-1)/2\), and \(L\) be the
product of split primes through \(B\). Both cases have
\(I=k-\operatorname{bitlength}(L)-40=2\). With
\(n=27962\), take the first odd \(u_0>\sqrt X/(2nL)\)
and all four \(u=u_0+2j,\ 0\le j<4\). Enumerate
\(N=A^2-X(Lut)^2\) for every \(t=|1+4i|\),
\(-13981\le i<13981\). Require the complete radius,
distinct labels and the correct signed permutation.

* Sieve through \(Z=65536>2n\) on the same pool for
  every comparison. Apply the [merged root rule](quadratic_line_radius_density_composite.md)
  at every prime dividing \(A\). Keep all sieve failures.
  Test every survivor by the deterministic quarter-power
  criterion. Check the first two and last two signed
  indices, \(-255,-1,0,255\), and the slope equal to
  each in-range merged prime against an independent
  label formula, primorial gcd, Python powers and FLINT
  primality. Reject on any mismatch.
* For each height separately reject the previous
  finite-scale floor if the exact prime count divided
  by \(E_Z=C_Z\sum_{\rm survivors}1/\log N\) is below
  \(.87/.89969000\). Require both failures to claim
  replication. Report each seed and the range on
  deleting one seed. Use no learned parameters.
* As a diagnostic count prime pairs in the same
  signed class \(i\bmod255\) within each seed. Compare
  to the exact mean under uniform label permutation
  among that seed's survivors conditional on its prime
  count. Check the signed classes have sizes 109 and
  110, with 167 larger classes. This secondary count
  makes no claim of independent labels or transfer.
* Hash one survival byte and one prime byte per slot
  in separate SHA-256 streams, increasing seed then
  **increasing signed index**. Use one low-priority M4
  thread. Previous per-label times project about .8
  CPU seconds for 223,696 slots. No target powers,
  accelerator or cloud.

## Matched controls

The ordinary slope index is \(j=(|1+4i|-1)/2\).
The negative signed indices run through the odd
\(j\)'s backwards, then the nonnegative indices
run through the even \(j\)'s forwards. This permutes
the conventional full sieve. The roots and the
[quarter-power proof](quadratic_line_proth_fold.md)
therefore apply to exactly the same integers. The
[replay](quadratic_line_radius_density_byte.py) uses
the original sieve at the new width and updates
merged primes separately. It checks
\((4n-1)^2 X(Lu)^2 < 4A^2 < (4n)^2 X(Lu)^2\)
for every seed. The seed ratio is below \(1+1/n\),
smaller than the ratio of any two distinct ordered
positive slopes. Also \(v_2(N-1)=a\), so the two
heights are disjoint from one another and the six
previous census heights.

An element of order 255 gives equal tags exactly
for indices in the same class modulo 255. For a
seed with \(m\) survivors, \(c\) primes and \(m_r\)
survivors in class \(r\), the conditional mean pair
count under a shuffle is
\[
       \binom c2\,\frac{\sum_r\binom{m_r}2}{\binom m2}.
\]
This follows by counting all possible unordered
pairs of survivors. It uses the actual sieve marks
and allows the class sizes to differ. The replay
adds these means as exact fractions. It does not
simulate the acquisition or test cancellation of
three or more tags.

## Measurements

The wheels are \(2737\) and \(84847\). At 109 there
are no merged primes through the sieve bound, and
at 119 they are \(127,239,20231\). Both \(A\)'s are
composite. The shared \(C_Z\) is 19.76777266860787.

| \(a\) | \(u\) | Survivors | Primes | \(E_Z\) | Primes / \(E_Z\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 109 | 166441547 | 9,077 | 1,200 | 1192.38867 | 1.00638326 |
| 109 | 166441549 | 9,086 | 1,155 | 1193.53383 | .96771451 |
| 109 | 166441551 | 9,095 | 1,209 | 1194.72363 | 1.01194952 |
| 109 | 166441553 | 9,092 | 1,233 | 1194.26096 | 1.03243767 |
| 119 | 171810629 | 9,734 | 1,214 | 1170.73101 | 1.03695895 |
| 119 | 171810631 | 9,924 | 1,173 | 1193.65757 | .98269389 |
| 119 | 171810633 | 9,897 | 1,207 | 1190.44885 | 1.01390328 |
| 119 | 171810635 | 9,922 | 1,213 | 1193.30716 | 1.01650274 |

| \(a\) | Survivors | Primes | \(E_Z\) | Ratio | Delete-one range | Same-tag pairs | Shuffle mean |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 109 | 36,350 | 4,797 | 4774.90708 | 1.00462688 | .99535–1.01693 | 11,162 | 11,125.26 |
| 119 | 39,477 | 4,807 | 4748.14459 | 1.01239545 | 1.00436–1.02237 | 11,193 | 11,180.62 |

Neither population rejects the finite floor .96699974.
Counts are exact and exposures use floating-point
logarithms. All 76 independent point checks agreed,
including 19 survivors and two primes. They reuse FLINT
for one of the checks. The populations contain up to
238-bit labels and more than a thousand primes per
seed. These observations give no confidence interval
for the production mean, where even two hits would be
rare. This experiment gives no ranking or cost credit.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_density_byte.py
~~~

The M4 used .69 user plus .04 system CPU seconds,
.79 wall seconds and 37,748,736 bytes peak RSS.
The two censuses included .033 seconds of setup,
.022 generation, .019 sieve, .518 proof tests and
.011 point checks, with the rest in exposure sums,
tag counts, hashes, reporting and startup. Feature
training and inference cost zero. The ordered hashes
at each height give survival followed by primality.

~~~text
109 4ff6f13e38c1c1656b1b1fe4eac9499661a4ed23993bfe5c5ccb82215185fd87
109 e783cdc8a471176f0e8767c63ace8f8e56145f66c1cf2e7f4524b1d23b5731ff
119 e624aaf06a7bb1a5e95cfd2cc72ebc1e2d318ccdf982e2d4defd539744f85169
119 4395efb29dd2d1f2208bb201afacc6725da1f4d3edbc456e5010687ba15f6b29
~~~
