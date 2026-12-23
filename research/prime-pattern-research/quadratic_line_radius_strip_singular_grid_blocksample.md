# Finite whole-cell counts at the target mean scale

## Protocol · 2026-12-19

Test the [whole-block model](quadratic_line_radius_strip_singular_grid_wholeblock.md)
on disjoint finite populations. Use lag one, \(d=4\), odd prime
heights \(n=2k+1\), \(W=k-d\), \(H=n+2\). Take all \(0\le u<U\)
where \(U=\min(2^{W-5},8192)\), except use the full \(2^{W-5}\)
at height 47. Initial heights 37, 41, 43. Freeze the same checks on
fresh 47, 53. Each start has three complete signed positions
\[
 x_j=73+144u+9j2^{k-2},\qquad -1\le j\le1,\qquad N_j=2^H-x_j^2.
\]
The lag keeps the later predicted means near .34 with labels
small enough for full factorization. The small \(d\) does not
test the target proof path. Use all raw positions, no sieve.

* Count actual primes \(Z\) and composite ordinary marks \(F\)
  per start. Check every prime and every false mark against its
  factorization. Test the transferred lower mean
  \(.99(3)(3.6999)/(H\log2)\), the conservative factorial upper
  bound with the actual minimum log and the published additive
  wheel term, and \(\mathbb E F\le.03\). One violation on either
  fresh population rejects literal transfer of that inequality.
  Separately report the stronger diagnostic of 1% tolerance on a
  size-adjusted prediction with the actual local pair product.
* Use \(3.7001/\log N_j\) at each position. Compare the second
  factorial moment to independence and to the entire product of
  local pair corrections. Compute the mean of a shuffle control
  that permutes the three columns independently within each
  group of 512 consecutive starts. Report variance, odd and
  clean odd probabilities, and the range of rates across eight
  contiguous equal parts of each fresh population.
* Compare the limiting false count using the stated Euler product
  to the actual count. For all \(1<z\le127\) separately enumerate
  the exact root progressions where \(z^2\mid N_j\). Compare the
  unadjusted and locally corrected prime predictions with
  denominator \(\log(N_j/z^2)\), and count all larger impostors.
  Keep the case seven separate. Reject a deterministic identity
  at any mismatch. These are censuses of specified windows, with
  no statistical claim across exponents or inference at the
  target. No fitting, target powers or cloud work.

### Fresh extension after the three-position census

The first two fresh populations satisfy each target inequality,
but their factorial ceilings exceed six, the maximum possible
with three positions. For a change of local factors take lag two
at unused heights 59 and 61 with the first 4,096 starts each,
still \(d=4\). Use the full five positions. At distance one
\(7\mid 2^{11}-81\), changing a local pair factor from
\(21/25\) to \(28/25\). Predict an increase in the adjacent
pair product and repeat the stronger one-sided checks on the
size-adjusted mean and local factorial prediction. Record the
literal .03 test and a rate scaled to the larger predicted mean
by multiplying .03 by the ratio to the target leading mean
\(21090281\cdot3.7001/(332192847\log2)\). Retain the same
grouping, cutoff and controls. No reuse of labels.

### Diagnostic after the five-position totals

The aggregate second moment is below the shuffled control in
all four fresh windows. Recount only adjacent pairs using direct
primality tests on every label, with no factorization. Require
the complete prime and factorial totals to agree. For adjacent
pairs compare actual totals to the size-adjusted product before
the local multiplier. This reuses the same windows and supplies
no additional independent observation.

## Geometry and model

For lag \(a=1,2\) the increment is \(D=9\cdot2^{k-a-1}\).
Write \(m=2^{a-1}\). At the largest start \(w=73+144(U-1)\)
the replay checks \(w<D,\ (w+mD)^2<2^H<((m+1)D-w)^2\).
Hence every start has precisely \(T=2m+1\) positions. All signed
representatives are one modulo 36. Negating them cannot duplicate
another representative. Starts in one window occupy disjoint
classes modulo \(D\). The heights are distinct primes. A repeated
squarefree core across heights would have order one by the
[trace argument](quadratic_line_radius_strip_singular_grid_order.md).
The height-one lift has square nine modulo 16 and all these squares
are one. No shared label or core straddles populations.

For position \(i\) use \(a_i=3.7001/\log N_i\), summing over
the exact labels in each window. For \(h=|i-j|>0\) every split
prime exceeds \(h\). The two pairs of forbidden roots have
one common member precisely when \(p\mid81h^2-2^{2a+7}\).
Indeed the displacement squared must equal \(4\cdot2^H\bmod p\).
The pair prediction for each ordered pair is
\[
 a_i a_j\,S_a(h),\qquad
 S_a(h)=\prod_{p=\pm1\bmod8}
 \frac{p(p-4+[p\mid81h^2-2^{2a+7}])}{(p-2)^2}
\]
over primes. Every overlap occurs below 65,536. The omitted
product is between \(1-4/65534\) and one by the integral bound
on \(\sum_{p>65536}4/(p-2)^2\). Using the upper product,
the factors at lag one are .806493, .823320. At lag two they
are 1.076684, .806493, .805220, .823320. Rounding of these
displayed factors is below .000001. Moving the one-position
constant anywhere in the prior interval 3.6999–3.7003 changes
the pair estimates by less than .011% relative. Neither numerical
choice changes a recorded pass or failure.

For \(Z\) primes per start, let \(Q=Z(Z-1)\). The variance
equals \(\mathbb E Q+\mathbb E Z-(\mathbb E Z)^2\).
The grouped shuffle takes the mean over independent permutations
of whole columns within each 512-start group. Its expected sum
of \(Q\) in one group is \(\sum_{i\ne j}c_i c_j/512\) using the
column prime counts \(c_i\). This retains group-specific rates.

## Counts and correlation

All entries except the last column are totals. A clean odd
start has an odd prime count and zero composite ordinary marks.
The last column shows the variance of \(Z\), observed and
predicted using the local factors.

| Height | Starts | Primes | Predicted | \(Q\) | Local \(Q\) | Shuffle \(Q\) | Odd | Clean odd | Variance |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 37 | 512 | 223 | 215.90 | 58 | 49.29 | 64.63 | 173 | 167 | .3591 / .3401 |
| 41 | 2,048 | 774 | 781.28 | 180 | 161.36 | 193.63 | 602 | 590 | .3230 / .3147 |
| 43 | 4,096 | 1,502 | 1,491.48 | 284 | 294.03 | 367.79 | 1,226 | 1,197 | .3016 / .3033 |
| 47 | 16,384 | 5,453 | 5,468.41 | 954 | 988.16 | 1,208.82 | 4,539 | 4,439 | .2803 / .2827 |
| 53 | 8,192 | 2,421 | 2,428.19 | 388 | 389.69 | 477.72 | 2,041 | 2,003 | .2556 / .2561 |
| 59 | 4,096 | 1,828 | 1,812.54 | 584 | 587.33 | 655.09 | 1,312 | 1,265 | .3897 / .3901 |
| 61 | 4,096 | 1,732 | 1,754.36 | 514 | 550.24 | 588.33 | 1,278 | 1,242 | .3695 / .3792 |

The published one-sided mean inequality with \(H\log2\) in
the denominator passes on all seven populations. Its factorial
bound with the additive wheel term gives ceilings 9.06 and 6.89
at 47 and 53, above the maximum six. At 59 and 61 they are
9.36 and 8.76, compared to actual means .1426 and .1255.
The same expression counts only as a formal transfer here.
The small labels have no common TF45 screen in this calculation.

The stricter upper test \(Q\le1.01\) times its local prediction
on totals fails at 37 and 41 and passes on all four fresh
populations. The lower test for primes at .99 times the exact-log
prediction fails at 61. The observed deficit is **1.2745%**.
The direct primality replay gives 304 and 126 unordered adjacent
prime pairs at 47 and 53, or .758 and .795 times their independent
predictions. At 59 and 61 there are 138 and 124, or 1.082 and
1.038 times the predictions. These changes have the expected
direction when the forbidden roots coincide at seven.

## Composite ordinary marks

Compute \(F\) by factorization and \(\tau(N)/2\bmod2\), removing
the primes. For \(1<z\le127\) composed only of split primes,
enumerate the roots \(y^2=8\bmod z^2\) and take precisely
\[
        144u=2^k y-73-jD\bmod z^2.
\]
At each occurrence the plain estimate is \(3.7001/\log(N_j/z^2)\).
The corrected estimate multiplies this by
\(\prod_{p\mid z}(p-1)/(p-2)\), since the divided polynomial
has one root at each such prime. Here \(N_j/z^2>z\),
so a prime quotient automatically avoids \(z\). The limiting
column is .069991244 times the predicted prime total, including
all square parts in that limit.

| Height | \(F\) | Mean | Limit | \(z\le127\) actual | Plain | Corrected | \(z>127\) actual |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 37 | 17 | .03320 | 15.11 | 16 | 15.51 | 17.95 | 1 |
| 41 | 59 | .02881 | 54.68 | 57 | 54.06 | 62.38 | 2 |
| 43 | 128 | .03125 | 104.39 | 124 | 103.50 | 119.35 | 4 |
| 47 | 438 | .02673 | 382.74 | 425 | 376.82 | 434.48 | 13 |
| 53 | 207 | .02527 | 169.95 | 200 | 165.07 | 190.32 | 7 |
| 59 | 146 | .03564 | 126.86 | 143 | 120.55 | 139.16 | 3 |
| 61 | 138 | .03369 | 122.79 | 135 | 115.97 | 133.82 | 3 |

The 32,768 fresh starts give 929 composite marks against a
leading estimate of 802.34. The finite calculation through 127
gives 903 observed against 778.41 plain and 897.78 corrected.
At seven alone the totals are 644, 524.13 and 628.95. All
26 larger impostors are charged in the schedule comparisons.
The literal .03 cap fails at 37, 43, 59 and 61. The larger
predicted prime means at 59 and 61 bring the rescaled caps to
160.45 and 155.30 total false marks. Both pass. Rescaling
changes the hypothesis. The original 47 and 53 windows pass the
unmodified cap.

### Window dependence and scope

Each entry below gives the minimum and maximum rate across
eight disjoint consecutive eighths. These are exact subgroup
ranges with possible arithmetic dependence between groups.

| Height | Starts per eighth | \(\mathbb E Z\) | \(\mathbb E Q\) | \(\mathbb E F\) |
| ---: | ---: | ---: | ---: | ---: |
| 47 | 2,048 | .3203–.3433 | .0459–.0664 | .0220–.0332 |
| 53 | 1,024 | .2744–.3135 | .0371–.0566 | .0195–.0303 |
| 59 | 512 | .4023–.5098 | .1133–.1875 | .0195–.0508 |
| 61 | 512 | .3691–.4570 | .0938–.1523 | .0273–.0469 |

Every test concerns a specified finite population. No p-values
or independence of these windows are used. The directional
adjacency check followed the aggregate results. Extrapolating
a 1% tolerance or the .03 cap to the full-height family still
requires control over prime density and varying large squares.
The next test should hold the predicted mean fixed as the lag
grows and obtain a bound for the unmodeled square tail.

## Reproduction and cost

Run the [census and direct check](quadratic_line_radius_strip_singular_grid_blocksample.py).
The initial census and five-position extension were timed in
separate invocations. The default now runs both.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_blocksample.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_blocksample.py --adjacent
~~~

The 134,656 factored labels cost .40 and .60 M4 CPU seconds,
.41 and .61 wall seconds, peak RSS 28,672,000 and 28,901,376
bytes. The direct FLINT primality pass on all 114,688 fresh
labels reproduced both prime moments using the same library,
in .10 CPU and .12 wall seconds with peak RSS 28,213,248 bytes.
Total 1.10 CPU and 1.14 wall seconds. No training, inference,
target powers or accelerator work. These finite checks establish
no acquisition speedup. The conditional target still needs at
most 28 raw answers at 8.24–8.52 days each, plus 51.45–59.14
projected T4-days for proof and independent replay and 75 reserve
days. The direct TF45 model remains 202,324–232,570 T4-years
for half odds.
