# Can the quadratic sign product rank individual GFN candidates?

## Protocol · December 21, 2026

The [local sign law](gfn_sign_prefix.md) predicts that fewer
compatible signs at future factor positions should improve
survival. There are two competing explanations for any
apparent prime enrichment. The signs approximate an exact
sieve on the same primes, or their bias predicts primality
even after deleting all these strikes. Check the second
hypothesis on new, disjoint prime panels. Independently
bound the actual signed harmonic sum at physical scale,
conditional on the generalized Riemann hypothesis (GRH).

* Take \(N=(2^sD)^{2^j}+1\), odd squarefree D coprime to
  three in 128 consecutive blocks of width 384 starting
  at 1,048,577 for (s,j)=(22,3) and 1,572,865 for (23,4).
  Reserve 2,097,153 at (24,5) and the old (20,6) confirmation
  range. All odd cores in these panels are distinct. Fit
  nothing. Use NumPy PCG64 seed 20261221996+j. No target
  primality labels or accelerator work.
* For progression primes \(q=1+2^{j+1}k\) first screen
  all \(k<8\). In every block rank by increasing sum of
  \(\log(k/(k-1))\) rounded individually to multiples
  of \(2^{-40}\) on compatible signs for \(8\le k<128\).
  A zero symbol contributes zero since q divides the base.
  Use the same uniform priority to break ties, select random
  controls, and select the first 15 after the exact extended
  sieve through k=127. Also score the **first 32** by the
  ranking, discard exact hits there and take up to 15.
  Compare with the same random-32 policy. Keep any empty
  slots idle. For a further control screen through k=511
  and use the common random priority.
* Primary comparison is the top 15 by sign **among the
  exact k<128 survivors**, versus random choice on those
  same survivors. Compare total prime yield, fraction of
  blocks finding a prime, first-prime ranks, recall,
  missed primes and time. Require at least 1.10× expected
  random yield, one-sided p below .025 and a 95% block
  bootstrap lower bound above one on each panel. Require
  at least as many hits and successful blocks as the
  k<512 control on both. Use 9,999 conditional shuffles
  by hypergeometric sampling and 9,999 paired block draws.
  Secondary comparisons, including pre-extension lift,
  are diagnostic. One failure retires the predictor.
* Freeze all selections before labeling either panel.
  Check exact signs by independent Euler powers and
  verify every direct strike is compatible. Determine
  every first-stage survivor with a deterministic base-three
  Proth test. Verify every positive by a separate integer
  power. Charge candidate generation, scoring, screening,
  ranking, all selected tests and positive replays. Time
  the discarded labels separately. The small panels have
  much higher prime density than the physical grid.
* Separately, for all physical inputs bound the change in
  log survival due to **every** quadratic sign beyond 79
  bits relative to random signs, including the difference
  between harmonic weights and exact local factors. Use a
  primitive character projection and explicit formula
  conditional on GRH. Require absolute log change below
  .00008 uniformly, check the projection exhaustively on
  small conductors and check constants using ball arithmetic.
  Keep this conditional theorem distinct from any calibration
  connecting survival to true primality.

## Outcome on two unseen exponent ranges

Both panels failed the gate. The [driver](gfn_sign_ranking.py)
scored 24,576 odd inputs per panel for eligibility. At each
stage the row lists the numbers of inputs remaining. The
parentheses give the additional progression primes screened.

| \((s,j)\) | Eligible | \(k<8\) | \(k<128\) | \(k<512\) | Primes |
| --- | ---: | ---: | ---: | ---: | ---: |
| (22,3) | 14,943 | 6,714 (3) | 4,515 (32) | 3,842 (87) | 291 |
| (23,4) | 14,940 | 11,441 (2) | 7,442 (31) | 6,396 (90) | 234 |

For \(q=1+2^{j+1}k\) the strike condition forces
\((D/q)=(-1)^k\) by raising the defining congruence to k.
The two-power part of the base is a square modulo q.
Under uniform higher lifts the conditional hazard on a
match is \(1/k\). Integer Euler powers replicated the
entire score and direct powers confirmed every strike.
For the labels \(N\equiv5\bmod12\), so three is a
nonresidue if N is prime. The odd multiplier \(D^{2^j}\)
is smaller than the two-part \(2^{s2^j}\). Thus the
base-three Euler value −1 is necessary and sufficient by
Proth's theorem. Every positive passed a second Python
integer power. No test involved the reserved panels.

Each cell gives primes / successful blocks / charged CPU ms.
There are 128 blocks, 1,920 slots in each arm except 1,919
for the first panel's capped random choice. All costs include
positive replays for the selected inputs. The assessment
also labels the discarded inputs for recall.

| Selection | (22,3) | (23,4) |
| --- | ---: | ---: |
| Random after 8 | 95 / 70 / 53.095 | 35 / 31 / 190.896 |
| Sign after 8 | 88 / 65 / 52.879 | 44 / 36 / 201.862 |
| Random after 128 | 140 / 88 / 60.584 | 53 / 45 / 212.432 |
| Sign after 128 | 124 / 85 / 59.136 | 57 / 47 / 216.276 |
| First 32 random then screen | 140 / 88 / 60.171 | 53 / 45 / 211.027 |
| First 32 by sign then screen | 124 / 85 / 58.716 | 57 / 47 / 214.866 |
| Random after 512 | 160 / 94 / 65.520 | 59 / 49 / 223.019 |

The conditional random means sum \(15m_i/n_i\) over
blocks with \(m_i\) primes among \(n_i\) exact survivors
(all had at least 15). Sign ranking returned **124 against
124.2762** and **57 against 60.5018**, lifts .99778× and
.94212×. Paired block intervals were [.87957, 1.11702]
and [.74240, 1.13941]. Conditional shuffle central ranges
were [108,140] and [48,74] with right-tail p=.5350 and
.7254. These uncertainty calculations assume exchangeable
within-block labels for the null and representative blocks
for the bootstrap. Selection used none of the labels.

The selected fractions of all primes were 42.61% and
24.36%, missing 167 and 177 primes. Among 117 and 108
occupied blocks the first-prime ranks after the matched
screen had quartiles (4,10,18) and (8,19.5,32). Capping
at 32 preserved the primary hits in this sample. Exact
screening through 512 with random ties found more primes
and more successful blocks in both panels. The raw rise
from 35 to 44 in one panel fails to reproduce in the
other. Retire this score for selection. The [conditional
tail bound](gfn_sign_tail.md) tests the log-product
explanation at target size.

## Replay evidence

SHA-256 per panel in order of ascending primary D, ascending
selected prime D, and the full ascending first-screen (D,flag)
rows. Use little-endian unsigned 32-bit words throughout.

~~~text
ca191685c1e239d5f7d43be9d099e1ccb2ee5cf9278dcbc0f26b444e0177e965
461b6dbb4cea5d503816fb5b969ef8ffdf14c3692825b9cc3d7e37be5263490c
7ab1b1f5fab4657da5666096559ddc2fdd4a28b8239a795b0cffa9af7db7d163
8710ffd093e8131e3319b25efafa939f8dd219cf2eee4aed9843ae7b239e5789
3df704f0d0b86b4fc3552969d0183c573d9bbbdf8af2d9b7b906fe9546b1a417
9196456084e833586d05bae244771a8b6e022730f7d64b14b7a4e273e46ed20e
~~~

An independent researcher used decimal weights, Euler
tables and a different odd Jacobi nonresidue starting at
five for the Proth checks. The two selections, selected
prime digests, prime counts and successful block counts
agreed. That audit cost .43 CPU / .46 wall seconds,
peak RSS 54,738,944 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_sign_ranking.py
~~~

Low-priority M4 run 1.68 CPU / 1.77 wall seconds, peak
RSS 76,775,424 bytes. Full label times were 139.032
and 1,121.735 ms, including 40.811 and 245.708 ms for
positive replays. Primary discarded labels used 93.327
and 915.887 ms. Ordering by sign took 1.453 and 2.435 ms
against 1.139 and 2.247 ms for the exact middle screens.
The synthetic labels give no measured speedup or
prime-density estimate on the physical grid.
