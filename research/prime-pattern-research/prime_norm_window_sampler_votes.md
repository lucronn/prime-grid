# How much fresh evidence would a TF32 survivor need?

On the [300 cubic lines](prime_norm_window_sampler_cubic.md), a
fresh vote with **60% conditional correctness** at **168.26 ms**
per call would give a conditional one-year discovery floor above
**.51615952**, including one proof and an independent replay.
The requirement applies even after an arbitrarily misleading
string of earlier votes on the same candidate. In a control with
the same first-vote accuracy, repeating the initial prediction
gives success below **.000000295** in random order. Finding a
source of fresh evidence at this cost remains open.

## Rule and assumptions

Keep the [prime supply and Dirichlet GRH assumption](prime_norm_window_sampler_order.md).
Run the ordinary screen through \(2^{32}\) on all 9,830,100
positions. Abort if any line has more than 20,963 survivors.
The [occupancy estimate](prime_norm_window_sampler_occupancy.md)
charges .000300 for this event and gives a cap \(M=6,288,900\).

Visit survivors in fixed order. Start each score at zero. Add
one for a prime prediction and subtract one for a composite
prediction. Move on at \(-a\). At \(+b\), send the candidate for
proof and stop. Stop after \(N\) total votes if neither the proof
nor exhaustion of all slots has occurred. A rejection can miss
a prime. Only the proof and its independent replay certify a win.

Condition on the entire population, including all labels, the
screen, the order and every prior answer. **At each call** require
the probability of a correct answer on the current slot to be at
least \(q>1/2\), over the remaining randomness. This is a
per-input condition on both primes and composites. Accuracy on
ordinary test data leaves this requirement unverified.

## Error and time bounds

Put \(r=(1-q)/q\). Sign the current score so that a correct vote
adds one, obtaining \(S\). Then \(r^S\) is a supermartingale
because \(qr+(1-q)/r=1\). Stop at a boundary or at the remaining
vote limit. The chance of a prime being rejected is at most
\(r^a\), and a composite being promoted costs at most \(r^b\).
Charge \(M r^b\) for any false promotion.

For analysis only, count the \(K\) favorable blocks from the
[singleton estimate](prime_norm_window_sampler_order.md). Each
contains a prime with no other mark at level 72 million. All
these primes pass TF32. The algorithm only uses the TF32 bitmap
and votes. Given the population, finishing every slot without a
promotion requires reaching and rejecting each of those \(K\)
primes. Applying the conditional rejection bound successively
gives probability at most \(r^{aK}\).

Thus \(1-\mathbb E[r^{aK}]\) is the chance that at least one
favorable block remains after an auxiliary independent thinning
with retention \(1-r^a\). Thin further to equal marginal
\(x=.0034732713928624(1-r^a)\). Four-wise independence of
the ideal block starts and the auxiliary coins gives the
Bonferroni lower bound
\[
 G(x)=\sum_{j=1}^{4}(-1)^{j+1}\binom{300}{j}x^j .
\]
The auxiliary thinning only evaluates a bound. The calculation
does not require independent vote sequences between slots.

For a run still unfinished at vote \(N\), the sum of the
signed increments across the whole scan is at most \(Ma+b\).
Every finished composite contributes \(a\), each finished prime
contributes \(-a\), and at most one unfinished slot remains.
Extend any shorter run by correct votes for the tail calculation.
Each increment is in \([-1,1]\) with conditional mean at least
\(2q-1\). The conditional Hoeffding bound charges at most
\(e^{-49/2}<2.3\cdot10^{-11}\) for an unfinished run when
\[
       N(2q-1)\ \ge\ Ma+b+7\sqrt N .
\]
This prices a fixed cap across the entire scan, including
adverse paths where one candidate consumes many votes.

Subtract the two error charges, the occupancy charge, the
[cubic tape and quotient allowance](prime_norm_window_sampler_cubic.md)
of \(10^{-9}\) and execution losses \(.002102+2^{-60}\)
from \(G(x)\). Choose the smallest \(b\) with \(Mr^b\le10^{-7}\),
then the smallest \(a\) clearing .50 and the smallest \(N\)
meeting the time inequality. Discrete changes in \(a\) account
for the nonmonotone floors.

## Prices on the one-year calendar

The [calendar](prime_norm_window_sampler_spacing.py) includes
75 reserve days, setup, input, .001 second per raw slot, .25
second per transition and one independent replay. Charge the
full 294,903 seconds for TF32. One primary proof leaves
15,930,314.63 seconds. Reserving three primaries instead leaves
7,199,776.88 seconds. Both columns credit only the first
promotion. Divide each budget by \(N\), including the cost of
generating fresh randomness, moving state, scoring and handoff.
All reported floors and per-vote prices round down.

| Correctness | \(a\) | \(b\) | Total vote cap \(N\) | Net floor | ms, one primary | ms, three reserved |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| .51 | 28 | 795 | 8,837,402,361 | .50120885 | 1.802 | .814 |
| .55 | 6 | 159 | 378,697,802 | .51434567 | 42.066 | 19.011 |
| .60 | 3 | 79 | 94,674,448 | .51615952 | 168.264 | 76.047 |
| .70 | 2 | 38 | 31,542,881 | .56781189 | 505.036 | 228.253 |
| .80 | 1 | 23 | 10,519,378 | .53826095 | 1514.378 | 684.429 |
| .90 | 1 | 15 | 7,885,716 | .59735521 | 2020.148 | 913.014 |

## Fixed predictions as a control

Draw one prediction independently per survivor with correctness
.60 conditional on that label, then always return the same
prediction. Grant the scan a free independent uniform order and
unlimited voting time. Its first promotion is the first positive
prediction. With \(m\) survivors, the probability a given prime
is that selection is at most
\[
 .6\,\mathbb E\left[\frac{1}{1+\operatorname{Bin}(m-1,.4)}\right]
 =\frac{.6[1-.6^m]}{.4m}\le\frac{1.5}{m}.
\]
Every other position is positive with probability at least .4.
The equality follows by integrating \((.6+.4t)^{m-1}\) on
\([0,1]\). The bound concerns this rule and control law.

For the ideal population write \(\mu=\mathbb E m\). By the
[early line moments](prime_norm_window_sampler_occupancy.md),
\(\mu\ge9,830,100\cdot.62440060\), a centered line count has
absolute value at most 20,502 and variance at most \(v=87.76^2\).
Four-wise independence gives
\[
 \mathbb E(m-\mu)^4
 \le300\cdot20502^2v+6\binom{300}{2}v^2 .
\]
Markov gives \(\Pr(m<5,500,000)<5.962\cdot10^{-9}\).
The [per-position prime upper bound](prime_norm_window_sampler_spacing.md)
is \(1.073\cdot10^{-7}\). Adding the small-population tail,
\(1.5\cdot9,830,100\cdot1.073\cdot10^{-7}/5,500,000\)
and the \(10^{-9}\) tape allowance gives the stated upper
bound, even granting perfect execution and proof.

## Reproduction

The [offline replay](prime_norm_window_sampler_votes.py) checks
the input estimates with 180-bit intervals. It solves the two
boundary recurrences independently for each iid benchmark and
checks the cap and the preceding integer by rational arithmetic.
A finite scan with correctness .80 at zero and .90 at positive
scores covers all eight truth vectors of length three and 824
continuing transitions. It checks the rejection, false promotion
and unfinished-run bounds. Further checks cover 301 Bonferroni
counts and 21,844 pairs of label and persistent vote vectors.
Two final low-priority M4 runs used .91 CPU seconds, .95 summed
wall seconds and 72,663,040 bytes peak RSS. An earlier replay
and two scalar probes added .49 CPU and .56 wall seconds.
All runs used synthetic data or scalar bounds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_votes.py
~~~
