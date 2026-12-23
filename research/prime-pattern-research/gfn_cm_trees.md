# Adaptive signs beside the base-three midpoint

## Protocol · December 21, 2026

The [power-fiber bounds](gfn_cm_equal.md) apply to random
seeds. Test the literal seed three on new reduced shift-four
panels. A rule can ask up to three questions on any path,
choosing the next question from all earlier answers. It
may use a different tree at each exponent and each value
of \(B\bmod3\). Allow every choice after seeing the labels.
Reject this family for these panels if no tree beats
ordinary testing in either panel even at the discounted
nominal split price. This measures the **maximum on the
observations**. Any apparent win needs a frozen rule,
matched shuffled-label controls, transfer at a new
exponent and independent reproduction before use.

* Set \(B=16d,\ M=B^{E/2},\ N=M^2+1\).
  Take all odd d coprime to 3 that are not perfect powers
  in [220001,260001) at E=8 and [260001,320001) at
  E=16. Leave the [prior confirmation range](gfn_cm_yield.md)
  unopened. Trial divide every arm through 65,535 by
  the product of primes \(q=1\bmod 2E\). Check the
  sampled direct divisions at every 251st eligible d,
  starting with the first. Prove negatives by failure
  of the necessary Euler condition at three, positives
  by full predecessor order witnesses, with deterministic
  FLINT fallback. Keep unresolved rows out of any claim.
* For \(z=3^{M/2}\bmod N\), take the Jacobi signs
  at \(w\pm u3^j,\ w=z,z^2,\ u=1,M,\ j=0,\ldots,5\).
  Use that nesting order with minus then plus. On any
  zero force continuation for the whole candidate.
  Cross-check the six factorization identities on every
  regular row and compare the two sets of 24 signs by
  FLINT on sampled rows. Record class counts and the
  digest of every survivor with its features and label.
* At prices \(C,D\) maximize prime recall divided by
  \(C+Dq\) over both strata jointly. Initially take q
  as the continued fraction on all survivors. Also use
  just the composites for a rare-prime sensitivity.
  Maximize each separately by exact integer arithmetic.
  Use \(C=.49999,\ D=.65100\) nominal and .73510
  stress, rounded in the screen's favor from the
  [split estimates](gfn_cm_base_three.md#price-sensitivities).
  Also try \(D=.60\) and the ideal \(C=D=.50\).
  Grant all signs, the extra square and incident
  protection for free. At near-zero prime frequency
  and perfect recall with half the composites rejected,
  nominal arithmetic saving would be 17.451%.
* Check the optimizer against direct recursion on
  smaller feature sets. Also compute the largest
  relative entropy between a prime's transcript and
  the corresponding comparison law over all allowed
  trees. Compare to the minimum information required
  to beat each price by a single acceptance bit.
  Count the free stratum and zero decision in the
  transcript. If a supported prime cell has no composite
  the rare-prime information may be infinite. Check
  coverage of every triple as a separate exact support
  test. A separate shift-one prime-only coverage check
  by the prime-researcher agent preceded this protocol.
  No forecasting from reduced-panel frequencies.

### Transfer protocol after the first two panels

All nominal and stress ceilings were below one. The
hypothetical equal-halves price gave finite-panel
ceilings 1.019226180 and 1.008063857. Freeze the
**E=16 finite-panel equal-halves optimizer** using the
first feature in the stated order at each tie. Use the
first optimal tree reached by fractional optimization
from continuing all. Reject zero-gain regular leaves.
Use only this single selection for transfer. Apply it
at \(E=32,\ 500001\le d<524001\), with the same base
shift, eligibility, sieve, checks, zeros and labels.
No refitting. Compute the exact random-label distribution
conditional on each stratum's size, accepted count and
positive count. Treat the two strata as independent
uniform permutations. Report the upper tail including
ties and central 95% null range. To advance, require a
positive finite saving under equal halves and the nominal
split and a one-sided probability at most .01. Report
the rare sensitivity separately. Transfer cannot establish
the actual hardware price. The untouched E=64 panel stays
reserved.

On the two already exposed training panels also ask
whether all four-coordinate assignments compatible with
the six parity equations are represented at a prime.
Test every four-subset per stratum. Report holes exactly,
including their occurrence at composites. No rejection
on physical candidates from a finite training hole.

### Check of the sole missing four-sign assignment

The two E=16 strata and one E=8 stratum had full
support. The E=8, \(B=1\bmod3\) stratum lacked one
assignment also seen on 81 regular composites. Search
for the first disproof at the same exponent, shift and
stratum in [524001,526001), same primitive-base rules,
by ascending d. Require a deterministic FLINT prime
and verify all four signs by direct Euler powers. Stop
at the first counterexample. A miss grants no credit.

## Exact search on the observed rows

For threshold prices c and d in units of \(10^{-5}\),
write P for the number of primes and Q for the number
of charged rows, either all or just composites. A tree
keeps r primes and continues q charged rows. To improve
on a feasible choice \((r_0,q_0)\), it must have
\[
     (cQ+dq_0)r-dr_0q > cQr_0 .
\]
Maximize the left side separately at each leaf by
keeping the positive contributions. At each pair of
answers take the best sum over the last question's
two outcomes. Then choose the best second question
per first answer, then the best root, separately by
stratum. Repeated questions permit early stopping.
Add the mandatory zero rows. Equality certifies global
optimality. Otherwise update to the new choice, which
strictly increases the ratio on a finite set. The
[main replay](gfn_cm_trees.py) used two or three
iterations from full continuation. It checked small
five-feature cases by direct recursion. No assumptions
about independence of signs enter this maximum.

### An information requirement

Write P and Q now for probability laws of the full
transcript on prime and charged rows, including free
stratum and zero information. If the tree achieves
recall r and continued fraction q, grouping transcripts
by the decision gives
\[
 D_{\rm KL}(P\Vert Q)\ \ge\
 r\log_2(r/q)+(1-r)\log_2((1-r)/(1-q)).
\]
At \(C+D>1\), beating the baseline requires \(r>C+Dq>q\).
The right side increases with r here. Substitute
\(r=C+Dq\) and minimize over \(0<q<(1-C)/D\) by
bisecting the derivative. Joint convexity makes this
a global minimum. At the nominal, stress and cheaper
continuations the requirements are respectively
**.299062, .433930 and .207513 bits**. Maximize the
left side numerically with the same recursion by summing
the information contributions of both children. Its
maximum need not come from a ratio-optimal tree.

| E | Maximum bits, all | Maximum bits, composites |
| ---: | ---: | ---: |
| 8 | .149444 | .214852 |
| 16 | .119908 | .142367 |

At nominal and stress prices even the best full
transcript on either panel carries too little information.
The integer optimization also settles the .60 case,
where the information comparison alone misses one arm.

## Results at three exponents

| E | Eligible | Sieve primes | Survivors | Euler failures | Proofs | Zero rows |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 13,320 | 814 | 2,795 | 2,323 | 472 | 3 |
| 16 | 19,979 | 411 | 7,389 | 6,774 | 615 | 4 |
| 32 | 7,995 | 209 | 2,913 | 2,793 | 120 | 8 |

Each divisor prime has B of order \(2E\), so the
trial progression is complete. All negatives failed
\(3^{(N-1)/2}=-1\bmod N\) and all positives passed
the complete predecessor proof. No fallback. All
zeros occurred at composites. Direct division and
FLINT checks covered 166 eligible and 54 regular rows
respectively. The two smaller exponents give these
maxima in discoveries per unit arithmetic relative
to the original schedule. The E=32 columns below
use only the frozen rule.

| Price | E=8 | E=8 rare | E=16 | E=16 rare | E=32 | E=32 rare |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Nominal | .899127 | .919460 | .888713 | .896942 | .830315 | .830534 |
| Stress | .846712 | .868004 | .837078 | .845327 | .776694 | .776910 |
| .60 | .935806 | .953747 | .924376 | .931431 | .866597 | .866816 |
| Equal halves | 1.019226 | 1.032622 | 1.008064 | 1.012655 | .947792 | .948011 |

The nominal choices continued 2,072 and 5,186 rows,
keeping 417 and 523 primes. At equal halves they
continued 2,248 and 6,508 and kept 434 and 583.
The [independent implementation](gfn_cm_trees_check.py)
sieved the E=16 panel by all sixteen roots per trial
prime, checked primality by forcing an order greater
than M at every divisor or found Fermat failures,
and reproduced the digest. By direct intersections
and enumerating both orders of each first pair,
the independent fixed-ratio maxima were exactly
193,218,485,553 and 215,389,350,000 at nominal and
equal-halves prices. These equal \(cQr_0\) above.

### The frozen decision fails to transfer

Every zero continues. Otherwise reject only these
conjunctions, with indices starting at zero.

* \(B=1\bmod3\) and signs 3, 33, 37 equal to −, −, +.
* \(B=2\bmod3\) and signs 0, 18, 19 all positive.

Of 1,455 and 1,458 survivors the two strata continued
1,276 and 1,292, keeping 58/63 and 49/57 primes.
This gives recall .891667, continued fraction .881565
and enrichment 1.011458. The apparent .7999% saving
at equal halves on E=16 became a **5.5083% increase**
in cost per hit on transfer. At nominal rates the
increase was **20.4362%**. The exact convolution of
the two hypergeometric null distributions gave median
106 kept primes, central 95% range 99 to 112 and
upper tail .428350 for the observed 107. These are
conditional randomization results for one frozen
choice. They give no interval for target-scale yield.

## What can be rejected with certainty on these panels?

For \(a=0,1,\ j=0,1,2\) the product of signs
\(12a+2j,\ 12a+2j+1\) equals sign \(24+4j+a\).
Indeed \((z-v)(z+v)=z^2-v^2\) with
\(v=3^j M^a,\ M^2=-1\bmod N\). These six disjoint
relations hold also at composites. With a constant
column the binary rank was 43 in each E=8,16 stratum.
The 241, 231, 324 and 291 prime rows covered all
\(8\binom{48}3-24=138344\) feasible three-sign cells
each. Minimum multiplicities were 11, 10, 18 and 13.

The shift-one check took the first 160 FLINT primes
per stratum with \(B=2d\) and the same primitive-base
rules, starting at d=320001 for E=4 and 370001 for
E=8. The last d values by exponent and residue 1,2
were 328979, 329605, 393365 and 393325. Each stratum
also had rank 43 and full triple coverage. Minimum
multiplicities were 5, 6, 5 and 3.

A four-set can contain at most one full relation.
Each stratum has \(16\binom{48}4-8(6)(45)=3111120\)
feasible four-sign cells. In three shift-four strata
every cell had a prime. In the fourth, the only
missing assignment was \(+,-,-,+\) at indices
0, 4, 7, 45. It would have rejected 81 composites.
The next range supplied a prime with precisely that
assignment at **\(d=524221,\ E=8,\ B=16d\)**.
Direct Euler signs and FLINT both passed. Thus even
an arbitrary union of rejections justified by at most
four of these signs each would discard a known prime
if it rejected a regular feasible pattern at either
reduced shift-four exponent and stratum. A condition
special to much larger exponents remains possible.

## Reproduction and scope

SHA-256 over ASCII d, prime bit and negative-sign bit
mask in decimal separated by single spaces and LF
per survivor in increasing d order. For a zero the
mask field is the word None.

~~~text
8   fbdeb57533fad92b43fe7e9a04ac91d3af7169372551d4c3a58d44b577bbe920
16  82a67a0230381a2c567d84edbe1fc21a70591b4b2ad065dab6e56535f5decd2a
32  fb9e295be610f668811bc5a83fa869d6bf590dab4a165088b74a7e34ee501e36
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_trees.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --python 3.12 python -B -u gfn_cm_trees_check.py
~~~

The last M4 replay used 2.50 CPU / 2.64 wall seconds
on one thread and peak RSS 113,082,368 bytes. All
three main runs used 6.28 CPU / 6.61 wall seconds.
The independent replay used 1.81 CPU / 1.92 wall and
peak RSS 39,567,360 bytes. The first shift-one check
used 1.52 CPU / 3.76 wall. No GPU, cloud or target
powers. Retain the [pooled budget](gfn_sign_pairs.md#pooling-proof)
and its full screening, proof and replay charges.
A more general readout could use the six parity
relations to extract several signs within one question.
