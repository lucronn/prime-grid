# Quantum divisor screening with classical final tests

An ideal processor that checks **one billion possible divisors per
second in superposition** can still fall far short. In the model below,
a year of those queries plus 13 classical full tests gives at most
**0.001388%** chance of finding a prime. The estimate grants the
processor a free list screened through 182 bits and a free final guess.
The calculation concerns the information supplied by individual
divisibility flags. A different prediction method that exposes more
information needs its own analysis.

## What a small circuit can check

For a prime exponent \(p\ge5\) every prime factor \(q\) of \(2^p-1\)
has order of 2 equal to \(p\). Thus \(q=2kp+1\), and 2 is a square
modulo \(q\), so \(q\equiv\pm1\bmod8\). The same congruences hold
for products of such factors. It suffices to take
\(k\equiv0,-p\bmod4\) and mark the addresses where \(2^p\bmod q=1\).
A measured factor can be independently checked by ordinary modular
exponentiation. Missed factors cost further tests.

[Exact simulations](hybrid.py) used 64 possible divisors for each
of ten exponents. They computed the residue, flipped the phase on a
hit, cleared the residue and applied two Walsh transforms around a
reflection. Among the first 64 addresses at \(p=23\) only \(q=47\)
divides the candidate. Six iterations increased the measurement
probability from 1.5625% to **99.6586%**. All 70 probabilities matched
the Grover formula, including searches with zero and multiple factors.
Direct division verified every marked set. These were CPU simulations
with exact rational amplitudes. [Recorded results](hybrid.json)

The [benchmark](../../broad-screen/ranking.json) uses \(p=337223773\)
with 84 bits of trial factoring already complete. The number of addresses
below \(2^B\) is
\[
 K=\lfloor(2^B-2)/(2p)\rfloor,\quad
 F(B)=\lfloor K/4\rfloor+\lfloor(K+(p\bmod4))/4\rfloor .
\]
Use \(D=F(B)-F(84)\). In the single-hit scenario the familiar
near-certain Grover cost is about \(\pi\sqrt D/4\) phase queries.
Unknown or absent hits change the schedule. The address size omits
all arithmetic and error correction.

| Through bits | Address qubits | Single-hit query scale per exponent | Median full tests if screening were free | T4-years |
| ---: | ---: | ---: | ---: | ---: |
| 96 | 66 | 6.02 billion | 1,351,527 | 96,685 |
| 128 | 98 | \(3.94\cdot10^{14}\) | 1,010,985 | 72,323 |
| 167 | 137 | \(2.92\cdot10^{20}\) | 773,464 | 55,331 |

The last columns use independent trials at the density below and
[26.1111 days per full test](../../broad-screen/cuda/summary.json).
They assume an unlimited supply of candidates as favorable as the
reference. At 167 bits the modeled prime density has only doubled.

## Allowing shared search across exponents

Consider a hidden set of primes and a hidden table of individual
divisor flags. Grant all screening through \(B\) bits for free and give
the algorithm only survivors as possible answers. Condition on the
information supplied for free. Assume the following marginal caps
before any further queries.

* Each remaining index has prime probability at most
  \(u=(B-1)/(83\cdot2231746.1413538274)\). This extrapolates the
  reference odds linearly in \(B-1\) while retaining the entire
  historical P−1 credit.
* Each addressed deeper divisor flag has probability at most
  \(v=2^{40-B}\). For prime \(q>2^B\) the heuristic treating 2 as a
  random nonidentity square gives probability \((p-1)/((q-3)/2)\)
  of order \(p\) when \(p\mid(q-1)/2\). For \(p<2^{30}\) this is
  about \(2^{31-B}\) or smaller. The cap allows roughly 500 times
  this scale. A composite divisor would also require a prime divisor
  above the cutoff.

Both caps are modeling assumptions about hidden locations. Actual
Mersenne divisibilities are deterministic. The bound allows arbitrary
correlations subject to the caps. All information about the hidden
outcomes after free screening must come through the counted bits.
The model excludes queries returning an aggregate over a band, exact
arithmetic residues that reveal additional structure, and timing
information. It permits superposition across *both* exponent and
divisor, adaptive measurements and arbitrary processing of the answers.

Let \(R\) count coherent calls to one deep divisor bit, \(T\) count
classical yes/no primality tests, and grant a final free guess. Write
\(S(a)=\sin^2(\min(\pi/2,a))\). Then
\[
 \Pr(\text{success})\le
 S\left(\arcsin\sqrt{\min(1,(T+1)u)}+2R\arcsin\sqrt v\right).
\]
When the \(T\) full tests are themselves coherent bit or phase queries,
the corresponding upper bound is
\[
 S\left((2T+1)\arcsin\sqrt u+2R\arcsin\sqrt v\right).
\]

**Classical decisions.** Record the measured indices and supply a
negative answer to every classical test. This reproduces the history up
to the first success on each path. A success in the real run therefore
occurs only if the list of at most \(T+1\) indices in this simulation
contains a prime. A list independent of the hidden table has probability
at most \((T+1)u\) by the union bound.

**Quantum queries.** Purify the prior over hidden tables in an
inaccessible register. Let \(U\) be the subspace in which this register
is still in its initial state and independent of the work registers.
On any unit vector in \(U\), a query with marginal cap \(a\) has overlap
at least \(1-2a\) with its input. For a phase query the weight of
flipped entries is at most \(a\). A bit query acts as a phase query on
just the minus component of its answer qubit. By unitarity and the
triangle inequality applied to the nearest vector in \(U\), a query
increases the angle to \(U\) by at most \(2\arcsin\sqrt a\). The
success subspace projects vectors of \(U\) to norm at most the square
root of the list bound, or \(\sqrt u\) for one coherent output. The
triangle inequality gives both displayed bounds.
[Related query argument](quantum.md#a-tight-query-count-for-this-probability-model)

For adaptive classical choices of query type, take
\(z=\|(I-\Pi_U)\psi\|^2\). A free measurement on the work registers
preserves its conditional mean. With remaining angle allowance \(c\)
including the final guess, \(S(\arcsin\sqrt z+c)\) is increasing and
concave in \(z\). Before clipping it equals
\(\sin^2 c+z\cos(2c)+\sin(2c)\sqrt{z(1-z)}\) for \(0\le c\le\pi/2\).
It is constant after clipping. Jensen's inequality handles each branch,
and each oracle operation consumes its stated angle allowance. This
uses fixed caps on the number of each type of query on every path.

## Annual budget

One T4 at the measured reference rate fits 13 complete tests in
365 days. Grant a simultaneous, ideal quantum screening processor
for the entire year. The coherent column also replaces the 13
classical tests with 13 hypothetical coherent calls. Each column
uses the best upper bound in an integer sweep of \(84\le B\le320\).
The different cutoffs represent separate grants of free screening.

| Divisor flags per second | Classical full tests | Free bits | Coherent full tests | Free bits |
| ---: | ---: | ---: | ---: | ---: |
| \(10^6\) | ≤0.001237% | 162 | ≤0.062074% | 156 |
| \(10^9\) | ≤0.001388% | 182 | ≤0.069982% | 176 |
| \(10^{12}\) | ≤0.001540% | 202 | ≤0.077884% | 196 |

At \(10^9\) flags per second, choosing \(B=165\) and solving for
50% gives a necessary **553,818 classical tests** or **412 coherent
full queries**. These lower bounds need no assumption of independent
trials. For the original 84-bit reference odds with only a coherent
primality oracle, reaching 50% requires **at least 587 queries**.
That allows about **14.92 hours** per query on average. The
[1,127-query Riesel calculation](quantum.md) concerns a separate
finite population and density.

The [interval calculation](hybrid.py) rounds probability bounds
outward and rechecks the historical median before evaluating the
hypothetical processors. Run from this directory.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B hybrid.py
