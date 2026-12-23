# Can the previous square root predict its missing quotient?

There is a fast-to-describe iteration whose **fixed points are exactly
verified modular square roots**. On two unseen 25-bit primes it found
six roots in 16,384 starting trials. All six were already present in
the first lift. Sixteen feedback updates found no additional prime
roots. A learned classifier on the intermediate values also had little
signal. The construction below has separate analytical limits for
uniform random starts and for the first update from a short list.
[Experiment](root_feedback.py) · [Counts](root_feedback.json)

## Constructing the iteration

For \(n\equiv7\bmod8\), write \(b\) for the bit length, \(R=2^b\),
\(H=4R\), and \(0\le z<n\). An odd modular root solves
\(r^2=z+nq\) for some quotient \(q\equiv z-1\bmod8\).
Start from any such state \(q\bmod H\). There are \(R/2\) choices.

1. Find the unique odd \(0<r<R\) with \(r^2=z+nq\bmod H\).
2. Round \((r^2-z)/n\) to the nearest integer \(v\equiv z-1\bmod8\),
   breaking ties upwards. Take the next state to be \(v\bmod H\).

For the lift, solve \(w+2w^2=(z+nq-1)/8\bmod 2^{b-1}\) for \(w\).
The odd derivative gives a unique lift of a unique bit, doubling
precision with Newton's method. Fold \(1+4w\bmod 2R\) with its negative
to get \(r\). For every odd \(r<R\), exactly one of the two signs is
1 modulo four, proving uniqueness. The map from states to odd \(r\)'s
is bijective because \(n\) is a unit modulo \(H\).

If a state is fixed, \(r^2-z-nv\) is divisible by \(H\), while its
absolute value is at most \(4n<H\). It vanishes. Conversely, a modular
root gives the exact quotient and is fixed. On a prime every nonzero
square has an odd root below \(n\). Checking zero separately is immediate.
One update includes a full-width [binary lift](root_quotient.md),
a square and a quotient calculation. Its fixed-point property alone
gives no guarantee of convergence.

## How many random starts can work?

Fix any \(z\) and a prime \(n\). At most two odd representatives in
\((0,R)\) are roots, since \(R<2n\) and representatives differing by
\(n\) have opposite parity. A set of \(A\) states has at most
\[
                            A+\sqrt{2nA}
\]
predecessors. Indeed \(-5<v<2R+4\), an interval shorter than \(H\)
for \(R\ge8\), so each output state uses at most one integer \(v\).
The permitted \(r^2\)'s then occupy at most \(A\) intervals of combined
length at most \(8nA\). Their preimages under squaring on the positive
axis have total length at most \(\sqrt{8nA}\), by sliding the intervals
towards zero without overlap. Counting odd integers costs half that
length plus at most \(A\).

A fraction \(a\) of states therefore has predecessor fraction at most
\(a+2\sqrt{a n/R}\le3\sqrt a\). Since fixed points persist, a uniform
start conditional on \(z\) reaches one by update \(l\) with probability
at most
\[
              \min\big(1,9(4/R)^{1/2^l}\big).
\]
At \(b=332192839\), even 20 updates give less than \(2^{-312}\).
This is a per-target bound for a uniform start. For a selected initial
state use the following different argument.

For the specific initial seed \(q=(z-1)\bmod8\), an exact first lift
on a prime \(p>32\) amounts to an odd \(r<\sqrt{8p}\). Indeed the exact
quotient is in \([0,7]\), and each such \(r\) yields the required seed.
These representatives are below \(p/2\), hence give distinct nonzero
labels. Their exact success probability under uniform sampled roots is
\(2\lfloor(\lfloor\sqrt{8p-1}\rfloor+1)/2\rfloor/p\). This predicts
4.50 and 4.38 initial hits in the two small prime samples.

## One update from any small list

Take a prime from the [Riesel list](paired_band.md), \(p=kQ-1\),
\(Q=2^{332192808}\), \(2^{30}<k<2^{31}\). The initial state may be
chosen after seeing \(z=t^2\bmod p\) for uniform \(t\), provided its
residue modulo \(Q\) is in a fixed list of at most \(2^{128}\) values.
The probability that the first lift or its first update is an exact root
is **below \(2^{-166096254}\)**.

Let \(u\) be the fixed root after that update, \(r=u+\Delta\) the
initial lift and \(v=\lfloor u^2/p\rfloor\). The rounded representative
is exactly \(v\), by the interval above. Thus
\(\Delta^2\le |r^2-u^2|\le4p\). The lifts imply
\(r^2-u^2\equiv v-q\bmod Q\) since \(p\equiv-1\bmod Q\).
Consequently
\[
  -4p\le g_\Delta(u)=\lfloor u^2/p\rfloor-2u\Delta-\Delta^2<8p,
  \qquad g_\Delta(u)\equiv q\pmod Q .
\]

There are at most \(2\sqrt p\) nonzero even \(\Delta\)'s. For each,
the function \(g_\Delta\) is strictly monotone on eligible integers.
Negative shifts give strict increase. For \(\Delta\ge4\) the floor
can increase by at most four per unit \(u\) on \(0<u<2p\), while the
linear term drops by at least eight. For \(\Delta=2\), the proximity
condition gives \(4u+4\le4p\), so the floor increases by at most two.
At most \(12k+1\) integers in the displayed range have the required
residue. For \(\Delta=0\), there are at most \(4k+1\) eligible floors
and each costs at most \(1+\sqrt p/2\) odd integers. In total this is
below \(32k\sqrt p\) possible \(u\)'s per listed residue. Each \(u\)
comes from at most two sampled roots, so the total probability is below
\(2^{128}64k/\sqrt p<2^{-166096254}\).
This includes the tested seed \(q=(z-1)\bmod8\). The argument leaves
open later updates from specially selected initial states and sign
prediction from imperfect lifts.

## Self-supervised tests

The scorer drew uniform roots and kept their cosine signs. Candidate
predictors received only the square and modulus at evaluation time.
Training labels came from independently generated square/root pairs.
Transfer training used 8,192 pairs each at \(75\cdot2^{18}-1\) and
\(83\cdot2^{18}-1\). Separate local training used 8,192 pairs at each
target modulus, excluding every test square, including all projected
squares and all aliases of a label on a composite.

The pair classifier uses all 25 signed input bits and all 300 distinct
pair products. The path classifier uses the sign of the lifted root,
its 24 varying bits and the 24 variable bits of the new quotient at
updates 0, 1, 2, 4, 8 and 16. Every bit uses signs \(+1,-1\). A weight
is the sum of the feature times the correct sign on the training set.
Threshold the dot product at zero. The [degree bound](root_cube.md)
applies directly to the transfer pair classifier. At prize size couple
the local fit to the first 8,192 unfiltered training draws. On a prime,
the chance that removing test labels changes any of those draws is at
most \(2\cdot8192(8192+128\cdot320)/p<2^{30}/p\). The iterative path
uses arithmetic before classification, beyond that particular argument.

The prime controls were 26,476,543 and 28,049,407. The two composite
controls were \(1307\cdot13037\) and \(1607\cdot15497\). Each accuracy
column uses 16,384 individual draws. The decode columns use 256 other
draws each, with the [320-probe nearest template](root_word.md) and
distance tolerance \(1/640\). Trials use uniform random tie breaking.

| Predictor | Correct signs, primes | Correct signs, composites | Prime decodes | Composite decodes |
|---|---:|---:|---:|---:|
| First binary lift | 8,145 | 8,087 | 0 | 2 |
| Lift after 16 updates | 8,220 | 8,140 | 3 | 2 |
| Transfer, all bit pairs | 8,189 | 8,277 | 0 | 1 |
| Transfer, path | 8,161 | 8,310 | 0 | 1 |
| Local, all bit pairs | 8,205 | 8,198 | 1 | 0 |
| Local, path | 8,199 | 8,172 | 1 | 3 |

On the same prime trials exact signs decoded 256 times, synthetic
independent 65% signs decoded 252 times and the fifth-harmonic adversary
decoded three times despite 49,188 correct signs out of 81,920.
The latter answers the sign at five times the requested root frequency.
These controls use known roots. None of the six actual rules earned a
full-size timing run.

The independent inverse enumeration checks 8,188 binary lifts and
65,844 transitions, including 492 stationary states. It checks all
1,608 prime transitions landing in a fixed point against the one-step
congruence and 3,174 backward counts against the predecessor inequality.
The complete M4 replay used 1.14 CPU seconds at low priority.

    rtk proxy nice -n 19 python3 -B root_feedback.py
