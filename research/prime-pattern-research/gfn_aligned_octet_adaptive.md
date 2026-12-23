# Can earlier strikes make a whole powered key unnecessary?

## Protocol before new signs · December 21, 2026

The [shallow mask test](gfn_aligned_octet_masks.md#whole-key-tests-using-the-signs)
used known signs at the current progression prime. Now allow
all earlier prime strikes to remove candidates, using the
same fixed-sign higher-lift law. Require a surviving
sign-compatible neighbor with **only one** decomposition
to force an axis key. Earlier legitimate strikes may have
been fully revealed before deciding whether to power a key.
This test assumes we still screen all survivors of the
original grid. Dropping whole candidates, computing a key
more cheaply, and alternative representations outside
this grid change the question.

For each current key order the opposite axis' field primes
by decreasing occurrence count, breaking ties by increasing
prime. Group compatible sole-owner neighbors by their
last field in that order. Take one per group. Predict a
triangular unit minor over every possible earlier lift
modulus and use it to bound the probability that an entire
key is unnecessary. Derive a conservative survival floor
from the previously recorded 154,527 all-sign passes in
\(2^{22}\) proposals. Require a Chernoff exponent of 30.
Test the unit argument independently on small examples
including nonprime moduli and a dependent rectangle.

Use 256 fresh uniform prime positions with replacement
in the final factor-of-two interval of k, matching the
[earlier bounds](gfn_aligned_octet_masks.py), Python 3.12
Random(20261222049) with FLINT primality. Score both
directions on all 5,300 keys. Predict at least 30 distinct
pivots at every key-position and a mean upper bound below
.001 on the fraction of keys saved on the sampled positions.
Reject either prediction on a miss. Report an additional
one-sided 95% binomial limit for the population fraction
of positions with any key below 30. Keep the sampling
bound separate from the conditional-lift assumption and
from any device-time estimate. No new candidate labels.

## A unit minor after fixing the key

Fix a progression prime \(q=1+2^{22}k\) and one key.
A candidate incident to this key contains its factors
and either two or three other fields. Its sign at q is
known. Take only shallow survivors with compatible signs
and a unique representation. For each last field among
the other fields, choose one incident candidate and order
these candidates by increasing last field. Their columns
at the chosen last fields form a lower triangular matrix
with diagonal one. No selected column belongs to the
fixed key because all five factors are distinct within
each candidate.

At any earlier progression prime above the 32-bit census,
condition on all higher lifts except the selected columns.
Under the [assumed law](gfn_aligned_octet_supply.md#conditional-deep-supply)
the chosen candidate coordinates are independent uniform
residues modulo that earlier k. The determinant is one
even when k is composite. A sign mismatch at that earlier
prime makes a strike impossible. The independent lifts
at different primes give independent survival indicators
for the selected candidates. Their signs at the present
prime are fixed, and the selection of pivots uses no
earlier higher-lift values. Other candidates may be
dependent.

For an upper bound on the chance of skipping this key
we can expose **all** earlier strikes. If even one
selected candidate still survives, this key is needed.
The probability of skipping is bounded before exposing
those earlier lifts. A policy may use the reveals to
decide whether to skip. A realized history on which
all selected candidates were struck will naturally have
a different conditional probability. The bound concerns
the average over histories with the fixed signs.

## Uniform survival floor

The [earlier all-sign proposal count](gfn_aligned_octet_axes.md#conditional-means-and-uncertainty)
uses 51 dyadic bands. A specific k below the sampling
cut passes the position gate with probability \(1/(51k)\).
Every true progression prime passes the probable-prime
gate. Thus the all-sign harmonic mass divided by 51
is at most the pass probability. Taking the observed
\(c=154527\), \(M=2^{22}\) and \(u=157600\), the
one-sided count bound has exponent
\(u-c-c\log(u/c)=30.1564471\ldots>30\).
Equivalently use the monotone upper endpoint at exponent
30 for every possible observation and round it up here.
This adds at most \(e^{-30}\) sampling risk under the
same independent proposal assumption, with no need for
independence from the earlier matched-sign calculation.

Every earlier strike probability is at most \(1/k\).
The sampling cut exceeds the proof depth. Since
\(-\log(1-1/k)\le(1024/1023)/k\) for \(k\ge1024\),
each candidate's survival probability to the current
position is at least
\[
 \exp\left(-\frac{51u\cdot1024}{M\cdot1023}\right)
 =.1468730897\ldots > p_* = .14687 .
\]
A key having r pivots is therefore skippable with
probability at most \((1-p_*)^r\). This is deliberately
pessimistic because the floor assumes eligibility for
every earlier strike. Summing the probabilities needs
no independence between keys.

## Fresh results

The [driver](gfn_aligned_octet_adaptive.py) took 7,073
proposals for 256 primes. It reconstructs the 3,773,997
sole-owner cells, unions compatible adjacency masks within
each pivot group and counts the groups at each key by
bit slices. At the first four positions in each direction
it rechecked the complete incident list of a minimum-rank
key using Euler powers. Small cyclic groups of orders 3,
4, 6 and 8 gave uniform triples in the toy triangular
system. A fourth equation closing the rectangle was
determined by the first three. SHA-256 of the ordered
unsigned little-endian 64-bit k values was

~~~text
50473bd0c618cf58ead579adbd5ea353bf1bfbad69700ffcbb05f60c11565d6f
~~~

| Key | Visits per prime | Pivots min / mean / max | Mean skip fraction upper on the panel |
| --- | ---: | ---: | ---: |
| Triple | 3,350 | 58 / 78.394 / 94 | .000004661 |
| Pair | 1,950 | 36 / 48.538 / 52 | .000475664 |

Across 1,356,800 key visits the sum of the individual
bounds gives at most .943157 skipped keys per prime on
average, **.017796%** of the keys. Both predictions passed.
This tests a route to reduced screening work. It gives
no saving in the number of full tests at fixed odds.

None of the 256 sampled positions had a key below
30 pivots. The one-sided 95% binomial upper endpoint
for such positions is \(b=1-.05^{1/256}=.01163388\ldots\).
Charging all keys on an exceptional position as skippable
gives a population mean skip fraction of at most
\(b+(1-b)(1-p_*)^{30}<.020056\) at this confidence, in
addition to the harmonic sampling risk and conditional
model assumptions. The population is uniform among
progression primes in the final factor-of-two interval.
This bound gives no guarantee per position or for the
rest of the screen. The earlier-lift histories for two
sampled positions may overlap. The binomial test samples
the fixed pivot-count predicate, which needs no earlier
random history. Additional current higher characters
would change the available information.

An independent check also tested 10,980 translated images
at moduli 2, 4, 6, 9 and 12 with the common key and
nonpivots fixed. The unit-minor conclusion and the
all-sign survival floor agreed. This cost .03 M4 CPU /
.04 wall seconds, peak RSS 17,465,344 bytes.

Under an intentionally generous sensitivity applying
the panel mean fraction to all of the nominal .62 late
charge and assuming proportional pricing, the savings
ceiling would be .286 T4-years. Applying the population
upper endpoint to that entire bill instead gives 32.215
T4-years. Neither is an observed saving. Real charging
also includes seed generation, controls and partially
occupied issues. Retire this particular mask optimization
on the panel. Changing the candidate pool or avoiding a
whole class of powered operations calls for a new test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_adaptive.py
~~~

The single-thread M4 run used 2.01 CPU / 2.22 wall seconds,
peak RSS 91,439,104 bytes. No GPU, cloud, target primality
or change to the proof budget.
