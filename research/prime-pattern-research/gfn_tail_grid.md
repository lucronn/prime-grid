# Predicting which generalized Fermat tests to skip

## Protocol · December 21, 2026

Can visible row, column and diagonal overlaps pick a low-yield
eighth of an actual generalized Fermat search? The
[signed quartic study](prime_norm_window_wheel_quarticgridpredict.md)
found no reliable benefit on a different family. The
[largest-component ranking](gfn_core_rank.md) also failed on
the shift-one rectangle. Freeze the following test of joint
features on the [shift-four rectangle](gfn_shift_four.md).

* Before evaluating the ranker, price omitting a bottom eighth
  on each of the two 79-bit search plans. Take at most m
  survivors uniformly without replacement before ranking,
  with m set to the corresponding conditional mean floor.
  Keep the best seven eighths rounded up and test them in
  uniform random order. Account for supply uncertainty, both
  densities, full-width jobs, all protected fees, recovery,
  proof and independent replay. Report the total allowance
  for generation of scores, training and inference before
  break-even with the tighter earlier plans. Use the full
  screen and unchanged error provisions. Treat every omitted
  candidate as unresolved.
* Under the independent uniform prime prior before ranking,
  bound the expected fraction of all prime flags that may be
  missed, allowing arbitrary dependence between omissions and
  labels. Include a counterexample where all omitted primes are
  on singleton lists. Seek a sharp moment bound on the clipped
  prefix calculation for integer supply. Check a small example
  by exhaustive enumeration and the physical case independently.
  This is a conditional target for a predictor. It gives no
  evidence the prediction can be achieved.
* Use the two 2,400-entry axes x,y from the shift-four study.
  For each axis sort by SHA-256 of ASCII "tail-grid-" followed
  by the decimal value. Use ranks [0,320) for training with
  \(j=2\), [320,832) for the first test at \(j=3\), and
  [832,1344) for replication at \(j=4\). Sort each slice back
  into numeric order. Keep the remaining axes and j=5 unused.
  Put \(D=xy,\ N=(16D)^{2^j}+1\). Remove all D occurring
  more than once in the union of the three panels and every
  D whose odd part is a perfect power. Set those pixels to
  zero at all stages. Check disjointness of the odd cores.
  No axes or prime labels from the previous odd panels are
  used for learning.
* Use masks for survival below 512 and 2,048, checking every
  eligible small prime. All features use only these masks.
  Take the earlier 48 grid features per mask, including the
  directed gaps, mirrored pairs and parallel band overlaps
  with zero padding. Add the row and column count of other
  live cells divided by 32 rounded down in each mask. Train
  eight steps of the existing depth-two least squares booster,
  .15 learning rate and minimum 48 per leaf. Center training
  labels within matched groups. Use one model to score both
  future panels before labeling either.
* Match by \(v_2(D)\), exact bit length of N and quotient of D
  by \(2^{27}\). Omit the lowest eighth in each group, rounding
  omissions down, with common PCG64 random priority in ascending
  D, seed 20261222600+j. Compare with random selection, the
  same trained model evaluated on permuted axes, a model trained
  on shuffled labels within groups, raw final-mask radius-eight
  crosshair density preferring higher values, and random selection
  after screening below 4,096. Keep the same caps for every arm.
  Use PCG64 seeds 20261222610+j for the two axis permutations,
  row then column, and 20261222620 for the training shuffle.
  Check that the model recovers a planted horizontal reflected
  pair within radius two with at least 99% binary accuracy at
  the midpoint of the two training prediction means.
* Prove all common survivors by the earlier Euler failure or
  full predecessor certificate with independent integer replay.
  The primary statistic is prime losses divided by the conditional
  random mean losses within matched groups. Require at most .50
  on each test, one-sided p below .025 and a 95% paired group
  bootstrap upper endpoint below one. Use 4,095 conditional
  hypergeometric shuffles then 4,095 group draws with PCG64
  seed 20261222630+j. Also require at least as many prime hits
  as deeper screening on both. Compare to the stronger physical
  omission requirements separately. Any primary failure retires
  this model without opening the reserved panel. Report costs,
  recall, job counts, enrichment and limits of extrapolation.
  No target labels, accelerator work or cloud use.

## A sufficient loss target when ranking can depend on all labels

The [budget driver](gfn_tail_budget.py) starts with the same
conditional supply floors and variance limits. For the two
rectangles use \(m=1748000,1677600\) and \(v=2,1\)
respectively. Assume integer supply \(S\) satisfies
\(\mu=ES\ge m,\ \operatorname{Var}S\le v\mu\).
Take \(M=\min(S,m)\) uniformly sampled deep survivors.
Before ranking use a binomial prior for the number of
prime flags conditional on S, with
\(p=1.781072417990198\cdot79r/333192839\),
\(r=1,.99\). This is a calibration assumption. Uniform
sampling gives \(T\mid S\sim\operatorname{Bin}(M,p)\)
for the number of sampled prime flags even if locations are
nonuniform given the count. The formula follows by mixing
hypergeometric sampling over the binomial counts.

Let X count positives among the lowest \(\lfloor M/8\rfloor\)
ranks. Use the count-weighted omission rate
\(\epsilon=EX/(p\,EM)\). Shuffle the retained list independently.
Its length is at most \(n=7m/8\). For a checkpoint k put \(t=k/n\).
Conditional on the retained flags, the probability of missing
all \(T-X\) prime flags by k is at most \((1-t)^{T-X}\)
by sampling without replacement. This includes a short list
which ends before k. The chance of a hit is therefore at least
\[
 1-(1-t)^T-tX
\]
by telescoping. Let \(w_i\) be the nonnegative differences
between consecutive [incident risk bounds](gfn_prefix_recovery.md)
in descending checkpoint order, initially subtracting from one.
Use the actual capacities, exposures and both incident laws,
with the same requirement that incident bounds hold conditional
on the selected order and all prime flags. Write
\[
 F(s)=\sum_i w_i[1-(1-pt_i)^s],\qquad
 W=\sum_i w_i t_i.
\]
A lower bound on success before the remaining debits is
\(E[F(M)-W\epsilon p M]\). Require at least
.503091791861007106 approximately, covering the common
.500087571661 target, the recovery residual, the existing
post-screen replacement charge and the additional tiny allowance.
This uses no independence of the predictor's errors. The binomial
prior on the total count is additional to the earlier screen model.
An estimate of average recall on lists containing primes would
weight lists differently.

Recall alone does not determine discovery. Exhaust all 256
equiprobable lists of eight flags, omitting one item. Both
policies must lose a prime on the all-positive list. On the
remaining lists one hides the only prime whenever there is
exactly one. The other hides a prime on eight selected lists
containing exactly two. Otherwise both hide a negative. Both
lose nine primes overall, with **247 and 255** successful
lists. The prefix lower bound passed all 3,584 comparisons.

## Sharp minimization of this moment bound

Write \(h(s)=F(\min(s,m))-W\epsilon p\min(s,m)\).
Its successive differences up to m are at least
\(Wp[(1-p)^m-\epsilon]\), positive at every reported
threshold. For the expectation bound couple S with
\(S'\mid S\sim\operatorname{Bin}(S,m/\mu)\). Then \(S'\le S\),
\(ES'=m\) and
\[
 \operatorname{Var}S'\le m[1+(v-1)m/\mu]\le vm.
\]
The coupling is used only to lower-bound \(E h(S)\) after
substituting the aggregate omission rate. The actual ranker
does not need to be applied twice.

For centered support points \(x,y,z\), the mass assigned to x
by a mean-zero variance-\(vm\) distribution is
\((vm+yz)/((x-y)(x-z))\). Evaluate the threshold \(\epsilon\)
giving equality for each candidate triple near
\(\pm\sqrt{vm}\). Interpolate
\(Q(x)=Ax^2+Bx+C\) through \(h(m+x)\) at these offsets.
Require nonnegative masses, \(2A<-p^2\) and nonnegative
gaps on every neighboring integer. The second difference
of F is at least \(-p^2\), since its terms contribute
\(-w_i(pt_i)^2(1-pt_i)^s\). On either side of the cap
\(h(m+x)-Q(x)\) is therefore convex on the integers.
Each side contains a contact. The neighbor checks certify
that its minimum on that side is zero. Consequently
\[
 E h(S)\ge E Q(S'-m)\ge C+A vm.
\]
The three-point distribution attains this last value.
This establishes sharpness of the stated moment calculation.
The prefix and loss inequalities preceding it may be slack.
A 16-slot example agreed with an exhaustive rational check
of 1,629 feasible supports including repeated representations.

| Inventory | Density | Max missed share of expected primes | Sufficient recall | Misses relative to an ideal random eighth |
| --- | ---: | ---: | ---: | ---: |
| Shift one | Nominal | 2.537829% | 97.462171% | .20303 |
| Shift one | 99% | 2.078669% | 97.921331% | .16629 |
| Shift four | Nominal | .614815% | 99.385185% | .04919 |
| Shift four | 99% | .121736% | 99.878264% | .00974 |

Shift one's minimizing support is 1,746,129, 1,746,130
and 1,749,869. Shift four's is 1,676,304, 1,676,305 and
1,678,895. At the stricter shift-four density the masses
are .221922037823, .277992277992 and .500085684184,
\(EM=1676952.389039\), \(EF(M)=.5039452508531\) and
\(W=.9999867686870\). An independent 70-digit calculation
reproduced the masses, minimum outer gap
\(2.36994\cdot10^{-11}\) and threshold
\(\epsilon=.00121736123224\).

## Value of meeting the target

The [full-size repricing](gfn_core_depth.py) charges the
entire deep screen, setup, full strip widths, worst available
phase counts, recovery, disputes, audit, winner and independent
verification. Compare to the [earlier tighter schedules](gfn_phase_transfer.md)
at the same modeled success threshold. The saving is the
maximum budget available for model construction, training,
ranking and any other changes in costs. The new prices assume
the predictor meets the corresponding omission threshold.

| Schedule | Jobs | T4-years before prediction | Nominal allowance | Nominal potential saving | 99% density allowance |
| --- | ---: | ---: | ---: | ---: | ---: |
| One, archived | 1,529,500 | 92,759.69 | 7,236.27 | 7.24%, 1.0780× | 8,227.76 |
| One, peaks | 1,529,500 | 106,183.90 | 8,307.63 | 7.26%, 1.0782× | 9,445.95 |
| One, adverse | 1,529,500 | 107,621.18 | 8,422.35 | 7.26%, 1.0783× | 9,576.38 |
| Four, archived | 1,467,900 | 89,516.99 | 10,932.13 | 10.88%, 1.1221× | 11,930.33 |
| Four, peaks | 1,467,900 | 101,909.55 | 12,488.87 | 10.92%, 1.1225× | 13,629.29 |
| Four, adverse | 1,467,900 | 103,168.59 | 12,643.82 | 10.92%, 1.1226× | 13,798.39 |

Shift one reserves 3,042,082 retries including 987,468 slow.
Shift four reserves 2,919,663 including 953,245 slow. The
nominal allowance for shift four is larger because it drops
more jobs. The required recall is correspondingly higher.

## Two held-out tests on the physical bases at reduced powers

The [driver](gfn_tail_grid.py) uses the
[earlier feature and decision-tree routines](prime_norm_window_wheel_quarticgridpredict.py)
with the two frozen masks and the four added degree counts.
The 626,688 cells yielded 621,358 distinct D. Removing all
10,592 cells representing the 5,262 repeated values, plus 22
singletons with perfect-power odd cores, left 616,074 inputs.
The strip ratio is below two. Two different products cannot
have the same odd part since their ratio would then be at
least two in one direction. All 305 prime seeds including two
are below the common cutoff. The 2,048 mask is the only
source of candidates in every comparison.

| Stage | Training, power 4 | Test, power 8 | Replication, power 16 |
| --- | ---: | ---: | ---: |
| Eligible | 100,699 | 257,867 | 257,508 |
| Below 512 | 50,916 | 104,956 | 171,792 |
| Below 2,048 | 42,377 | 87,841 | 140,316 |
| Below 4,096 | 38,879 | 80,615 | 129,048 |
| Bit lengths | 159 | 317–318 | 634–636 |
| Groups | 235 | 244 | 251 |
| Proven primes | 5,235 | 5,507 | 4,399 |

The [full predecessor proof](gfn_core_rank.md#reduced-powers-with-exact-labels)
applies because \(N\equiv5\bmod12\) and the full list of prime
components of 16xy is available. Every common survivor received
either a composite witness or a certificate. All positives
passed independent integer replay. A second implementation
rebuilt the axes, used gcd with the primorial through 2,047,
then checked every evaluation survivor by BPSW and each
positive by an Euler test at five. Both survivor and positive
sets agreed with the certificate run.

The model recovered the planted pattern at **100% accuracy**
on both unseen panels. This verifies the model could recover
the simulated local effect. At the registered real-label
cutoffs, the number of missed primes was slightly above its
random expectation on both. No held-out label was used to fit
or choose among models.

| Power, method | Jobs | Hits | Missed | Recall | Yield per job vs full panel | CPU seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8, learned | 76,962 | 4,804 | 703 | 87.23% | .99565× | 5.657 |
| 8, shuffled labels | 76,962 | 4,797 | 710 | 87.11% | .99420× | 5.656 |
| 8, permuted axes | 76,962 | 4,796 | 711 | 87.09% | .99400× | 5.620 |
| 8, density | 76,962 | 4,763 | 744 | 86.49% | .98716× | 3.520 |
| 8, random | 76,962 | 4,773 | 734 | 86.67% | .98923× | 3.177 |
| 8, deeper | 76,934 | 5,229 | 278 | 94.95% | 1.08413× | 3.355 |
| 16, learned | 122,896 | 3,846 | 553 | 87.43% | .99822× | 17.125 |
| 16, shuffled labels | 122,896 | 3,861 | 538 | 87.77% | 1.00211× | 17.145 |
| 16, permuted axes | 122,896 | 3,811 | 588 | 86.63% | .98913× | 16.995 |
| 16, density | 122,896 | 3,827 | 572 | 87.00% | .99329× | 14.955 |
| 16, random | 122,896 | 3,870 | 529 | 87.97% | 1.00445× | 14.492 |
| 16, deeper | 122,881 | 4,207 | 192 | 95.64% | 1.09205× | 15.098 |

In a group of size s containing h positives, the uniform
expected omission count is \(h\lfloor s/8\rfloor/s\).
The observed totals were **703 against 682.11183** and
**553 against 546.05881**. The loss ratios were 1.03062
and 1.01271. Conditional lower-tail shuffle p-values were
.81104 and .64136. Group bootstrap intervals were
[.96176,1.10063] and [.93839,1.08311]. These calculations
assume exchangeable labels under the conditional random null
and representative groups in the resampling analysis. Shared
axes could induce dependence across groups.

The deeper control had 28 and 15 idle slots from short groups.
The learned model missed 12.77% and 12.57% of positives.
The nominal physical shift-four calculation would require
a credible upper bound of .61481% on count-weighted misses
to use this guarantee. Neither test passed even the weaker
experimental gate. Retire this model. Power 32 and the last
1,056 entries of each axis remain in reserve. The physical
budgets receive no credit from the hypothetical omission plan.

## Reproduction

SHA-256 over ascending little-endian uint64 D. Rows in each
triple are the common survivors, frozen learned selection,
and all common primes, in evaluation order.

~~~text
958c2e49ab6ffbda12d8021b5d49fadc235c4c82bb7d1eb89e949fdc9f8ba4d4
ffb95ea3c7abb9d8185907e4ddd1f27776046d3c353a0152213135cb14d1b821
6c5d22654063f108873d503e762930e2795dcf3148ea6269783cad59ef27a4a3
77da0e675a6003b6d124e5e21a7a12eadb9b5dc53a06dcdbead1a931010be01a
e9729d7fa6aa8ade58b3634cdcc4bfc7b7d5bcf8ed15e5a903cedf9407ea31fe
331d31bd6b390fba0ba0ba71f802e90e50fb161942811d7f399367aaa540fec1
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_tail_budget.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_tail_grid.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_core_rank.py
~~~

All timing used a single low-priority M4 thread. The table
includes common preparation, test and integer replay charges.
Each learned arm pays the same 2.131 seconds for training,
including the training labels and the joint array setup, fit
and prediction pass. This charges common construction to both
training and evaluation conservatively. The ordinary learned
arm used 2.844 / 3.076 seconds for setup including training,
1.504 / 8.546 for tests and 1.310 / 5.503 for verification.
The additional .408 / 1.999 seconds for discarded labels
were for assessment. These are small-panel timings.

The budget and full ranking runs used .73 and 25.74 CPU
seconds respectively. The latter took 26.45 wall seconds,
peak RSS 829,603,840 bytes. Batching features by 8,192 focal
cells then reproduced both frozen selection hashes and both
planted checks in 5.13 CPU seconds including training, peak
RSS 454,410,240 bytes for the selection replay. The earlier
shift-one regression took 14.56 CPU seconds. Both certified
counts, selection digests and shuffle results matched the
previous run. Independent checks took 1.23 and 15.76 CPU
seconds. No accelerator or cloud work.
