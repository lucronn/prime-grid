# Screening by short, checkable roots

A first-stage witness can be checked in **8.60 ms** in a short
prize-width experiment. The witness was supplied by construction on
a known composite. Finding such witnesses on unknown primes within
the budget is the main open step. [Verification and cost replay](proth_root_budget.py)

The proposed search uses three checks on \(n=1+5^{24}(1+6j)2^{332192752}\).
Accept a proposed value \(x\) at stage \(h=1,3,7\) if
\[
                         x^{2^h}\equiv-1\pmod n.
\]
This takes one, three and seven modular squarings respectively. At
the first stage an alternative is a pair of integers \(A,B\) with
\(A^2+B^2=n\). A candidate advances on its first successful attempt
within a stage. Failure to find a witness within the cap discards it
from that campaign, including any primes missed by the generator.

For an odd prime divisor \(q\) of \(n\), the congruence gives order
exactly \(2^{h+1}\) modulo \(q\). Thus \(q\equiv1\bmod 2^{h+1}\)
at **every** prime divisor. Conversely each such local group modulo
a prime power is cyclic and admits the required order. CRT combines
the roots. In the sum-of-squares version every prime \(3\bmod4\)
occurs to even multiplicity, by dividing both coordinates by that
prime whenever it divides the norm. This weaker condition still
suffices for the [exception model](proth_rough.md). At a prime the
ordinary base-three power \(3^{(n-1)/2^{h+1}}\) provides a witness.
Computing that power by repeated squaring retains almost the entire
classical test cost.

The [auxiliary symbol reduction](proth_oriented.md) gives one route
to finding the roots. An eligible predictor with 60% alignment on
every coset at a given depth would yield a root on a random evaluation
with probability above 19.999%. The extraction overhead counts against
the same time budget. A direct root generator can also use the schedule.
The screening argument here uses elementary order conditions and
requires no character-mixing hypothesis.

## Time available to find and verify one witness

Each row assumes the listed lower bound on success per fresh attempt
on **every prime at each stage**, conditional on reaching that attempt.
A failed attempt, data transfer and verification all consume the
allowance. All times are seconds per attempt rounded down. The final
column is a conditional probability under the assumptions below.

| Per attempt | Positions | Attempts at the three stages | Order 4 or norm | Order 16 | Order 256 | Modeled success floor |
|---:|---:|---|---:|---:|---:|---:|
| 100% | 4,450,000 | 1, 1, 1 | 4.494 | 598.08 | 33,961 | 50.57% |
| 49.999% | 6,350,000 | 2, 12, 12 | 1.574 | 49.84 | 2,830 | 52.95% |
| 29.999% | 7,300,000 | 3, 24, 24 | 0.913 | 24.92 | 1,415 | 53.21% |
| 19.999% | 7,500,000 | 4, 32, 32 | 0.666 | 18.69 | 1,061 | 50.34% |
| 1% | 7,825,962 | 90, 512, 512 | 0.028395 | 1.168 | 66.33 | 51.77% |

The screened population omits 597 square multipliers and may lose
primes there. Assume independent candidate categories with prime rate
at least \(160846800/10^{15}\) and the earlier rough-factor model's
upper means on the full list. In a year of 365 days allocate 20,000,000,
3,000,000 and 1,766,000 seconds to the stages, then 1,000 seconds to
setup and three [proof slots](shift_budget.md) of 2,256,001 seconds
each. This leaves 997 seconds. The slot cost extrapolates from the
earlier GPU benchmark. Sustained rates and the proof cost on Proth
inputs need measurement.

Stage two admits 5,016 positions and stage three admits 52. Charge
failure if the full list has more than 16 primes, 4,992 depth-one
exceptional composites or 36 depth-three exceptional composites.
For respective means bounded by 1.3, 3,600 and 9, each tail starting
at \(k=17,4993,37\) is at most
\((e^{1-\mu/k}\mu/k)^k\). The eight spare middle-stage positions
cover errors from the modular norm check below.

Shuffle all finalists independently of earlier choices. Use at most
two base-three Proth tests, stopping at the first prime, and one
independent verification. If a prime has been retained, designate
one before shuffling. A pair of composite finalists precedes it with
probability \(1/3\). The final exceptional count has mean at most
0.18 under the model. Independence across positions bounds the
expected number of unordered pairs by \(0.18^2/2\). Charging every
pair of possible exceptions gives a failure allowance
\(0.18^2/6=0.0054\). This argument allows arbitrary dependence
between stages for the same position.

For fresh success rate \(s\) and trial caps \(t_i\), the retention
floor is \(r=\prod_i(1-(1-s)^{t_i})\). The model uses independent
positions and fresh generator randomness. With rate floor \(d\)
and \(N\) positions the chance of a retained prime is at least
\(1-\exp(-Ndr)\) before charging the stated risks. The replay uses
interval arithmetic for the probabilities given these model inputs.
Only a successful Proth test and independent verification qualify
the result as prime in this plan.

## Checking a supplied norm in one pass

Take \(|A|,|B|<2^{166096420}\), fixed **before** the verifier draws
its prime. Choose a uniform prime \(q\) in \([2^{55},2^{63})\) by
rejection. Reduce the two supplied integers modulo \(q\) and compare
their squared sum with \(1+5^{24}(1+6j)2^{332192752}\bmod q\).
The sparse right side uses short modular arithmetic. A true equality
always passes. A false one has nonzero difference of magnitude less
than \(2^{332192841}\), hence at most 6,039,869 distinct prime divisors
in this range.

For \(X=2^{63}\), the central binomial coefficient is at least
\(2^X/(X+1)\). The contribution of any prime is at most \(X\) by
the factorial valuation formula, with at most one carry per power.
Thus at least \((X-64)/63-2^{55}>2^{56}\) primes are eligible.
A false proposal passes with probability below \(2^{-33}\). Each
verifier stops after 8,192 integer proposals, charging exhaustion as
failure with probability at most \(e^{-64}\).

There are fewer than \(2^{30}\) first-stage attempts in every row.
With fresh primes, even adaptive false proposals produce nine or more
false passes with probability at most
\((2^{30}2^{-33})^9/9!<2^{-45}\) by a union bound over ordered-in-time
subsets. Including exhaustion gives a total below \(2^{-44}\).
Any extra positions still face the two exact root checks.

## Experimental scope

Enumeration at all 85 integers \(n\equiv1\bmod256,\ n\equiv2\bmod3\)
below 65,536 found 25 primes. The norm and order-four checks passed
50 and 48 inputs respectively. Two had even powers of primes
\(3\bmod4\), including \(47873=7^2\cdot977\). The order-16 and
order-256 checks passed 29 and 25. All root counts agreed with
factorization and the known-prime construction. Larger composites
can pass all stages.

For a dense full-width test let \(t=41\cdot5^{12}2^{332192752/2}\).
The position \(j=280\) has \(n=t^2+1\) and \(t\equiv5\bmod13\).
It is an excluded composite. Rotating \(t+i\) by \((5+12i)/13\)
gives the exact integer coordinates \((5t-12)/13,(12t+5)/13\) with
166,096,408 and 166,096,410 bits. With these coordinates already
in memory, eight valid checks including prime draws averaged 8.595 ms
wall and 8.448 ms CPU in one low-priority local run. The neighboring
target failed as expected. The recorded time measures only this
alternative first-stage verifier.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_root_budget.py --full
