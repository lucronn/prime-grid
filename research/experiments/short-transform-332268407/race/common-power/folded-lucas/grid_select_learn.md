# Fitting separate Fourier numerator weights on disjoint grids

Fitting all 621 coefficients to the actual primes raised the training
prime mass to **38.37%**, then fell to **28.04%** on 131,072 unseen
labels. Complete groups gave **31.14%** there. Classical screening
through 63 retained 36,927 labels including all 14,368 primes, a rate
of **38.91%**. [Replay](grid_select_learn.py)

Changing the denominator list and the choice of tag in each Fourier
bin improved the finite simulation from **29.37% to 31.09%** joint
success on those eight blocks. The small lookup tables in this
experiment would require a different implementation at prize size.

## Separation of fitting and evaluation

Use the [original grid](grid_select_fourier.md) with labels
\(33,556,075+1,798k\), split into consecutive 16,384-label blocks
starting at block zero. Fit on zero, choose the blend on one and
evaluate the frozen fits on blocks 2–5 and 16–19. These splits were
chosen before fitting. Every label was checked with FLINT and with
an independent progression sieve through the square root of each
block's largest value.

For each squarefree \(d\le63\) coprime to 1,798 include all reduced
numerators. Let A have columns \(e(an/d)\) evaluated at the labels n.
Conjugate pairs become real cosine and sine columns scaled by
\(\sqrt2\). This change of coordinates preserves the full optimization.
A complex combination of real columns has squared magnitude equal
to the sum of the squares of its real and imaginary components, so
at least one component attains the complex ratio or better.

For hit indicator H on the diagonal and eligible mask E, maximize
\[
 \frac{c^\top A^\top H A c}{c^\top A^\top E A c}.
\]
The replay whitens the positive eigenspace of the denominator,
then uses the top eigenvector of the transformed numerator. The
unscreened fit uses all rows for E. The conditional fit uses the
survivors, giving rank 512. Two controls fit the screen itself or
shuffle prime status among survivors in each 1,024-label training
chunk, preserving the number of hits within the chunk. The shuffled
objective reached 38.36% on its artificial targets.

The complete reference has coefficient \(\mu(d)/\varphi(d)\) for
each numerator, up to overall normalization. For a regularization
check, align its sign with the unscreened fit and interpolate the
two unit coefficient vectors in sixteenths. Block one chose a learned
share of zero. The following probabilities use sums of squared
amplitudes over all labels in each indicated sample, before erasure.

| Coefficients | Training | Blocks 2–5 | Blocks 16–19 | Combined evaluation |
|---|---:|---:|---:|---:|
| Uniform | 12.128% | 11.409% | 10.515% | 10.962% |
| Original signed | 34.454% | 32.404% | 29.868% | 31.136% |
| Complete | 34.455% | 32.404% | 29.869% | 31.137% |
| Prime fit | 38.370% | 29.218% | 26.857% | 28.037% |
| Shuffled fit, scored on true primes | 31.733% | 29.040% | 26.743% | 27.892% |
| Screen fit | 34.816% | 32.217% | 29.707% | 30.962% |
| Repacked complete | 34.588% | 32.532% | 29.988% | 31.260% |

## Controlling for the screen

Restrict both the observed prime mass and its reference to the
surviving labels. In a block with h primes among s survivors, let
\(w_i=|(Ac)_i|^2\) there. Assigning the h indicators uniformly without
replacement gives weighted prime mass of mean
\(h\sum_i w_i/s\) and variance
\[
 \frac{h(s-h)}{s(s-1)}\sum_i(w_i-\bar w)^2.
\]
Add means and variances across independent block permutations.
The final column uses the observed excess divided by that reference
standard deviation. Complete groups are constant on survivors.

| Method after screening | Training | Evaluation | Evaluation excess |
|---|---:|---:|---:|
| Uniform or complete | 43.102% | 38.909% | Constant |
| Prime fit | 52.253% | 39.016% | +0.53 |
| Shuffled fit | 43.605% | 38.770% | −0.72 |
| Screen fit | 43.308% | 38.926% | +0.44 |
| Conditional prime fit | 75.274% | 39.021% | +0.28 |

The conditional prime fit gave 40.072% on adjacent survivors and
37.966% on distant ones. The corresponding uniform rates were 40.508%
and 37.311%. The signs of the differences reversed.

## Independent spectrum checks

Under the uniform distribution on units of the full periodic grid,
the Gram entry of two reduced frequencies is \(\mu(k)/\varphi(k)\),
where k is the reduced denominator of their difference. The replay
constructs that dense matrix using integer cross-products and gcds.
For cutoffs 7 and 15 it also enumerates every allowed unit through
the common period and forms the full complex Gram matrix directly.

For each supported t, compare the numerical spectrum to
\[
 t\sum_{d:\ t\mid d}\frac1{\varphi(d)}
 \quad\text{with multiplicity}\quad \prod_{p\mid t}(p-2),
\]
padding the remaining dimensions with zero. The maximum absolute
error over all eigenvalues was below \(1.25\cdot10^{-14}\).
The support in each row is closed under divisors.

| Cutoff | Columns | Rank | Largest eigenvalue |
|---:|---:|---:|---:|
| 7 | 13 | 10 | 1.916667 |
| 15 | 43 | 33 | 2.225000 |
| 31 | 111 | 91 | 2.471843 |
| 63 | 621 | 512 | 2.840670 |

## Two small improvements and an exploratory bin rule

At a fixed tag budget each complete denominator costs \(\varphi(d)\)
and adds \(1/\varphi(d)\) to the complete-group gain. Taking the
smallest costs maximizes this sum. With 621 tags the first 24 groups
use 591, leaving 30, and the next cost is 52. Searching through 3,600
suffices because \(\varphi(d)^2\ge d\) for odd squarefree d. The
largest chosen denominator is 105 and the ideal gain is 2.851925.
The wider frequency range matters to finite erasure.

For every bin j the original radius test retained at most one tag.
A second rule retains its nearest supported tag on the circle. A
third rule, explored after looking at those results, selects the tag
maximizing \(|C_{j,\beta}|/\varphi(d)\), with C the transform kernel
in the original simulation. For complete coefficients this maximizes
retained energy among assignments accepting one tag per bin. Prime
mass after interference is a separate measurement. The code compares
the analytic kernel to an explicit FFT at every assigned nearest bin
on both supports.

| Coefficients and assignment | Prime and returned | Prime among returned |
|---|---:|---:|
| Original, fixed radius | 29.368% | 30.539% |
| Original, nearest | 30.884% | 31.032% |
| Prime fit, nearest | 27.753% | 27.940% |
| Repacked, fixed radius | 27.365% | 29.821% |
| Repacked, nearest | 31.036% | 31.180% |
| Repacked, maximum retained energy | 31.092% | 31.192% |

These finite rates choose one of the eight evaluation blocks uniformly
after state preparation. The last rule is a retrospective sensitivity
check on the same blocks. The run used 2.048 CPU seconds on one
low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_select_learn.py
~~~
