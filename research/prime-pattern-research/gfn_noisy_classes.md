# Error tolerance of a GFN class predictor

## Protocol · December 21, 2026

A hypothetical exact hint identifies a class worth screening.
The [window budget](gfn_window_replay.md) can afford the
remaining work conditionally. Quantify how well a predictor
must discriminate prime-bearing classes on **all** 262,142
nonempty residue classes after the [40-bit census](gfn_class_screen.md).
Use the previously measured size frequencies and require
their digest. Class zero has 460 members. Use 14 full jobs
there, 15 in any other chosen class. Use the measured
progression-prime lists' local products through 45 and 46,
conserving the expected prime count at nominal and 99%
density. Require .504091771761 gross.

* Give one bit per class, independently conditional on
  occupancy, with sensitivity r for a class containing
  at least one prime and false-positive probability f
  otherwise. Conditional on occupancy, assume no additional
  information in that bit about count, location or
  subsequent screening. Choose one class before its final
  screening. Derive the Bayes-optimal decision and evaluate
  it analytically over the possible indicator patterns.
* Find the lowest sensitivity with zero false positives
  and the highest false-positive probability with r=1
  and .99. Compare at one false positive per million
  empty classes, and test the uninformative and perfect
  endpoints. Check a false-positive model with correlated
  errors to test transfer of the thresholds. Require
  agreement with exhaustive finite calculations, an
  independent implementation and the exact oracle when
  r=1, f=0. Any failure rejects the calculation.
* Give the optimistic single-class CPU or T4 allowance if
  the whole remaining time is spent on prediction. Give
  necessary validation counts for one-sided 95% marginal
  bounds with no observed errors on independent examples.
  Preserve all unclassified cases. These do not create
  training labels or validate a proxy at target size.

## An optimal decision under this error model

Let a group be occupied when it contains a prime. At
initial size h put \(P=1.781072417990198\cdot32\cdot
6413294/(332192807\cdot5197025)\) times the assumed density
factor. Use survival t equal to the [local product](gfn_window_replay.md)
from 40 bits through 45 or 46. The remaining conditional
prime probability is \(P/t\). Assume independent input
states and a fixed order within each group, with k equal
to 14 in the zero residue and 15 elsewhere. Define
\[
 C_h=1-(1-P)^h,\quad
 A_h=E[1-(1-P/t)^{\min(k,M)}],\quad M\sim{\rm Bin}(h,t).
\]
Here \(A_h\) is the unconditional hit probability if we
screen that group and test its first k survivors. A hit
implies occupancy. The probability of a positive report
is \(u_h=f+(r-f)C_h\). By conditional independence the
posterior hit probabilities upon observing each bit are
\[
 V_h^+=r A_h/u_h,\qquad
 V_h^-=(1-r)A_h/(1-u_h).
\]
Only use expressions with positive denominators. When
\(r=f\) every report is uninformative and the optimum is
\(\max_h A_h\). Complement the reports if \(r<f\).

For \(r>f\), \(V_h^+\ge V_h^-\). Thus \(B=\max_h V_h^-\)
is always attainable or exceeded, even if the maximizing
group reports positive. Choose the greatest positive score
exceeding B if any, otherwise take the best fallback. Sort
sizes by decreasing positive score, using a separate entry
if quotas differ at any size. With \(n_h\) groups at each
entry, the optimal expected success is
\[
 B+\sum_h(V_h^+-B)_+
    [1-(1-u_h)^{n_h}]\prod_{i\ {\rm before}\ h}(1-u_i)^{n_i}.
\]
This integrates over every report vector, including vectors
with no positive report. The control \(P=1/4,t=3/4,k=3\),
sizes 1 and 3, \(r=.6,f=.5\), reports positive and negative
illustrates the fallback. The two scores are \(2/7\) and
\(148/283\). Taking the negative report wins.

Reducing sensitivity at fixed f can be simulated by randomly
replacing some reports by independent Bernoulli(f) draws.
Increasing f at fixed r uses Bernoulli(r) replacements.
Neither change can improve the optimum. This justifies
bisection for the passing region. The [driver](gfn_noisy_classes.py)
uses the actual census histogram with its verified digest,
no sampled substitute. It compared the formula with exact
rational joint probabilities over 112 report vectors on
small populations, including groups of equal size and
unequal quota. The first check exposed a duplicate-size
input to the binomial table. Computing the unique rows and
mapping them back fixed it. Independent enumeration covered
630 designs and 4,320 report vectors. It found 84 vectors
where all positive reports lost to a negative. Independent
binomial recursions matched the four physical boundaries,
including opposite decisions at \(10^{-9}\) on either side
in r and \(10^{-14}\) on either side in f.

## Accuracy requirement for one selected class

All probabilities are conditional projections for the
[shortlist cost policy](gfn_window_replay.md#a-smaller-conditional-experiment).
The threshold for gross success is .504091771761, before
two execution charges and the fixed-three inconclusive
allowance. The first two accuracy columns vary one error
at a time. They cannot be used together as sufficient
conditions.

| Depth, density | Perfect gross | Min r at f=0 | Max f at r=1 | Max f at r=.99 |
| --- | ---: | ---: | ---: | ---: |
| 45, nominal | .50781235 | .98875437 | 6.03631e−8 | 6.68729e−9 |
| 45, 99% | .50450550 | .99874181 | 6.68716e−9 | Fails even at zero |
| 46, nominal | .51274728 | .97414726 | 1.40573e−7 | 8.61558e−8 |
| 46, 99% | .50942030 | .98398716 | 8.61556e−8 | **3.22797e−8** |

At 46 bits and 99% density, an uninformative bit permits at
most .00000361646 gross. At 99% sensitivity, zero false
positives gives .50610051, while one false positive per
million empty groups gives **.45170552**. The critical
f corresponds to one false positive per 30.98 million
empty groups and at most .00847 expected false positives
on this inventory. A predictor scoring every group has at
most .17024 seconds per class or 8.587 ms per initial
survivor if it consumes all 44,627.76 seconds left on the
worst annual path. This includes any new data preparation
and predictor training charged to that path. Spending this
time also on extra verification work would double count it.

### How many independent labels would the check need?

For a fixed predictor with identically distributed independent
conditional errors, observing zero mistakes among n positive
groups gives a one-sided 95% lower sensitivity bound of
\(.05^{1/n}\). With n known negative groups the corresponding
upper bound on f is \(1-.05^{1/n}\). These are separate
marginal intervals. The validation counts below invert
the one-error-at-a-time thresholds using natural logarithms.

| Depth, density | Positive examples at f=0 | Negative examples at r=1 |
| --- | ---: | ---: |
| 45, nominal | 265 | 49,628,570 |
| 45, 99% | 2,380 | 447,982,619 |
| 46, nominal | 115 | 21,310,886 |
| 46, 99% | 186 | 34,771,175 |

At 46 bits, 99% density and r=.99 the negative count rises
to approximately 92.81 million. This exceeds the entire
known physical panel by more than 350 times. The 40-bit
survivors are unresolved. Treating them as confirmed
negatives would invalidate the test. Transfer from smaller
instances and a source of trustworthy class labels remain
open.

### Dependence changes the answer

At r=1, suppose one common coin of probability \(10^{-6}\)
causes **every** class to report positive. Otherwise reports
are exact. Each empty class has the same marginal false
positive rate as before. Follow the ideal policy with ties
favoring the first singleton. On the common event this
chooses a singleton with probability P of success. The
unconditional score at 46 bits and 99% density is at least
.50941979, versus .45473811 with independent errors at
the same r and f. Independent-error thresholds do not
constrain an arbitrary jointly trained ranking.

Dependence on later survival matters even for exchangeable
locations. For \(h=2,k=1,P=1/4,t=3/4\), let the bit indicate
occupancy and exactly one final survivor. This gives
\(r=2/7,f=0\) and conditional success one on a positive.
With the same rates and occupancy-only errors the positive
score is \(5/7\). Any actual selector must specify how it
acquires its information. No measured discovery speedup
arises from these oracle comparisons.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_noisy_classes.py
~~~

To regenerate the embedded size frequencies, take
\(D\bmod 2^{18}\) on the ascending output of
[census](gfn_class_screen.py), then apply NumPy bincount
with minlength 262,144 followed by another bincount on the
counts. The zero residue has 460 inputs, the only group
of that size. The census replay and both control runs
used 5.31 CPU / 5.40 wall seconds on one low-priority M4
thread, peak RSS 320,913,408 bytes. With the checked size
frequencies one complete evaluation took .57 CPU seconds.
The independent boundary and enumeration checks used .31
CPU seconds. No device run, target test or cloud cost.
Next evaluate a direct ranked choice with correlated
scores and explicit rejection evidence, before investing
in a large labeled model.
