# A smaller smooth axis under two T4 timing regimes

## Protocol · December 21, 2026

The [full symmetric grid](gfn_symmetric_budget.md) lost
about 274 years against the prior matched high-D peaks.
Its unchanged screen overhead is sensitive to the number
of keys. Try 3,264 members, selected ahead of any new sign
sample by smallest largest-prime factor, then increasing x.
Restore numeric order. Reuse the full census algorithm
and fixed proof limits. Check independently at 40 bits
and require at least 3,600,000 distinct primitive survivors.
Count all prime seeds, scaled inverses, products and
128-leaf batches after compaction. Keep a 32 KiB limit.
Compare all emitted high-position keys against direct
powers on the seven earlier controls.

* Use the eight ascending D prefixes of the previous
  protocol with the last cut reduced from 3,800,000
  to 3,600,000. Require mean survival ≥.466 at every
  prefix. Use 393,216 fresh proposals with Python seed
  20261222004, then 16 ranks per prefix per retained
  prime, PCG64 seed 20261222005. Set the matching
  threshold to .521, same log test at 26. Use the
  previously validated variance coefficient one since
  the [relative row bound](gfn_symmetric_budget.md)
  is below .884 for arbitrary subsets of this strip.
  Retain all risk allowances and retry caps.
* Use the same calibration unit for the modular operation
  count. Preserve the complete earlier 87.646-call
  confirmation allowance and the 6,626-key nonscalable
  charge even if either count falls. Also test proportional
  pricing of early bands and fixed overhead by the
  reduced number of keys. The primary gate uses the larger
  of the original and proportional charges. Compare both
  densities at the earlier protected rates and the recent
  matched high-D peaks. Use the maximum strip lengths on
  both sides for the latter. Require a positive gain in
  all four comparisons. Measure how much extra cost would
  remove any advantage. A hardware transfer still requires
  validation. No new device run.

## Supply and arithmetic

The [driver](gfn_symmetric_trim.py) chooses all axes through
the sorted pair (3,119, 670,585). The next pair is
(3,121, 652,289). It repeats the [full census algorithm](gfn_symmetric_grid.md)
on this subset. The 5,325,216 products yield 5,259,384
distinct D. Exclude the same eight squares from the modeled
population. Of 5,259,376 eligible D, the first 24 progression
primes leave 4,502,758. The next 4,858 leave **3,647,941**.
Pair hits before deduplication and filtering were 818,100
and 1,120,646 in the respective bands. Independent C++ using
a smooth sieve, Proth proofs for q, separate 23 squarings
per axis, batch inversion by \(q-2\) and reverse lookup
reproduced the counts and hashes. The final endpoints
are 416,795,486,393 and 452,658,494,365.

SHA-256 of axis, primitive D, 32-bit D, 40-bit D, each
ascending little-endian uint64, then the first k array
in primitive order, little-endian uint32, zero for no hit

~~~text
6ca3aaf0d389b9adeb929226bf6c8b54026e46cc87fa5f7aebacfb3db25cbc07
7f931c53f916309263845efabff97703dc741652719df58c14ca95217071f778
2f00e97c61fd755600b170dab4b2bd60395e4dc3be865980f20420169caf47c3
b21330f944cbb5ecb12e894fa99c301c548b42aa7104daf3800433b9c8cd4c0b
c12ede33d1c2272ec6b48a599d6853ec13e8cf7f609ff59806c370bd79a4915f
~~~

The common seed list, including two, drops from 668 to
443. There are 116 scaled inverse copies, 6,813 products
per side and four batches, the last of size 59. The high
workspace estimate is **25,908 bytes** using the original
scalar allowance. The new charge before tag confirmations is
\[
 18+22\cdot442+2\cdot6813+3(443-4)+8+116+h(k)+4h(2k-1)
 =24809+h(k)+4h(2k-1).
\]
All 45,696 arithmetic keys passed direct checks. Modular
product counts on the 73, 76, 77, 78, 79, 82-bit high
and 77-bit middle probes were 25,292, 25,318, 25,327,
25,343, 25,343, 25,368 and 25,097. The reduction from
the old joint cuts is 50.08% to 50.66% for these operations.
An implementation must still pay for collision chains and
confirmations. Counting both orientations and the diagonal
gives fewer pairs than the old rectangle, so retain the
full previous upper rates and sampling risks. Screening
through 79 bits costs **2,127.764170** projected T4-years,
or 2,100.655246 scaling the fixed charge by 6,528/6,626.

## Confirmation of the survival model

Of 393,216 proposals, 13,822 were accepted progression
primes. The [KL and weighted sign test](gfn_symmetric_budget.md)
gives \(u=.037212\), hence
\(\exp(-.521\cdot39u-1/(2\cdot65535))>.46948531\)
at joint sampling risk below \(9.088\cdot10^{-11}\).
The eight bounds below use the same positions, with
independent uniform rank draws by prefix. For sum S and
square sum T of the numbers of matches out of 16,
the log lower bound is
\((13822\cdot4168\cdot3832+168000S-250000T)/64000000\).
An independent implementation generated k with random-bit
rejection, checked base-two Euler passes and prime status,
and used reciprocity and binary Jacobi on its own
survivor list. It reproduced all moments, positions and ranks.

| Prefix | Last D | Width saving | S | T | Log lower |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 500,000 | 425965851821 | 735,972 | 110,400 | 937,010 | 79.009 |
| 1,000,000 | 429817112153 | 627,045 | 110,552 | 939,180 | 70.932 |
| 1,500,000 | 432797311219 | 543,422 | 110,342 | 935,894 | 83.216 |
| 2,000,000 | 435375432835 | 471,545 | 110,713 | 941,327 | 62.968 |
| 2,500,000 | 438235899779 | 392,292 | 110,631 | 940,531 | 65.862 |
| 3,000,000 | 441841632281 | 293,124 | 110,209 | 932,995 | 94.191 |
| 3,500,000 | 447513849037 | 138,749 | 110,329 | 935,261 | 85.655 |
| 3,600,000 | 449751180725 | 78,395 | 110,347 | 936,261 | 81.796 |

SHA-256 of k in draw order as little-endian uint64 and
ranks in prefix, position, draw order as little-endian uint32

~~~text
bd8943dbef80848fa3a8fb6f82bcc3682852aac6d953c8cbe57b81d68a595d1c
7aebea43518a9a3c01e3e8953955a29edd1d79dc78d9f7f9d8da81306563f127
~~~

The assumed independent higher lifts and fixed quadratic
characters give at least 1,677,600 expected survivors among
the 3.6 million considered. Each prefix variance is bounded
by its mean under this model, by the subset-uniform row
estimate. No guarantee of actual supply after 40 bits
or of the subsequent prime hazard follows from the
sampling test alone.

## Discovery and proof

Apply the [same hard budget, fill, height and incident
formulas](gfn_symmetric_budget.md), changing the prefix
counts, width guarantees and supply moments as specified.
Use the [complete shift-one certificate](gfn_symmetric_carry.md),
all three terminal copies, one hour each for generation
and ordering, 41 wide paths, 164 independent windowed
powers and 100 audit years. All screening and recovery
charges are included. The tested density changes only
the assumed prime hazard. Under either timing regime
the input selection is frozen by the original price rule.

| Result | Nominal | 99% density |
| --- | ---: | ---: |
| Jobs | 1,653,903 | 1,670,690 |
| Total / slow retry caps | 3,289,304 / 1,056,583 | 3,322,663 / 1,065,909 |
| Expected missing upper | 19.58128 | 62.06673 |
| Gross | .503099448060 | .503099625538 |
| Score one fewer | .500087455639 | .500087375166 |
| Net at quota | .500087665281 | .500087580352 |
| Archived initial years | 96,700.299052 | 97,682.872184 |
| Retries | 1,202.729548 | 1,214.919678 |
| Screen | 2,127.764170 | 2,127.764170 |
| Fixed | 119.087102 | 119.087102 |
| **Total archived T4-years** | **100,149.879871** | **101,144.643134** |
| Joint cut, archived | 101,044.622457 | 102,046.501290 |
| Saving in years | 894.742586 | 901.858156 |
| Percent saved and speedup | .885493%, 1.008934× | .883772%, 1.008917× |
| **Matched peak T4-years** | **114,793.766970** | **115,936.099952** |
| Joint cut, matched peaks | 114,829.67 | 115,966.32 |
| Approximate saving in years | 35.90 | 30.22 |
| Percent saved and speedup | .03127%, 1.000313× | .02606%, 1.000261× |

Both densities pass the two prespecified price comparisons.
A separate decimal reconstruction matched both adjacent
score pairs, retry caps, screen costs and all four totals.
At the recent peaks a 1.6874% / 1.4203% increase in the
screen estimate alone erases the saving. A uniform surcharge
of just 2.043 / 1.702 microseconds per primary and weighted
retry step, or 3.129 / 2.607 ms per charged export, has
the same effect.

### Additional challenge after the four primary comparisons

The [worst within-block price ratios](gfn_dither_columns_trial.md)
give a further stress case using 6.315582325 ms per mixed
step, rounded up, and 6.1468673 ms per plain step. This
replaces the 6.2248931 ms mixed price at all primary and
1.05-weighted retry steps. The measured ratio was
.9467497957180871 times the six-field peak of 6.6708040 ms.
At matched full widths the symmetric estimates rise to
**116,347.95 / 117,506.06** years, above 116,104.75 /
117,254.31 for the earlier grid. The main gains are sensitive
to the cost difference between the phases. They cannot
be treated as measured improvements on the new hardware
path. Neither grid has undergone a full 79-bit search
or a physical primality test in this work.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_symmetric_trim.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_symmetric_budget.py
~~~

The reduced run and original regression used 7.02 CPU /
7.72 wall seconds at low priority on the M4, peak RSS
358,301,696 bytes. The ratio audit and separate extra
price check used 1.36 CPU / 1.63 wall seconds. Independent
reduced censuses, arithmetic and sign checks used 3.12 CPU /
3.33 wall seconds, peak RSS 111,296,512 bytes. No new
accelerator work. Next test a higher two-adic shift
with the same shared-seed technique, to limit sensitivity
to either ordering of the mixed and plain step prices.
