# Amplifying a selective bin prediction

Take the [65,536-bin campaign](bin_budget.md) with 1% coverage and
95% precision on primes. Keeping its 7.1 million candidates and two
proof slots, the quantum schedule allows **411.6 million coherent
sampler uses**. The classical plan allows **1.9221 billion raw
draws**. The 4.67-fold difference compares caps in different units.
Classical draws share a large square across candidates. The quantum
plan has to prepare, process and reverse a superposition of inputs.

| Conditional campaign | Classical | Quantum |
| --- | ---: | ---: |
| Work cap | 1,922,100,000 draws | 19,600,000 trials |
| Sampler calls per quantum trial | — | 11 forward, 10 inverse |
| Time allowance | 13.415 ms per draw | 65.655 ms per sampler use |
| Modeled success floor | 50.49% | 53.42% |

The quantum price includes the trial's share of all arithmetic,
reflections, measurement and overhead. It assumes an ideal logical
machine. Storing an explicit uniform root alone takes 332,192,839
logical qubits. A cheap predictor at the required precision and
coverage remains open. [Code](bin_amplify.py) · [Results](bin_amplify.json)

## What if a GPU fills a small quantum register?

Suppose a GPU first scores \(M\) independent uniform draws and loads
their predictions for a quantum circuit to select one entry. Consider
the boundary case of 1% coverage and 95% precision on a prime. With
21 draws even the probability of **any** answer is only 19.03%.
With 64 draws, even a circuit that always picks a correct entry
when available succeeds with probability at most
\(1-(1-0.0095)^{64}<45.715\%\).

To match the 89.5439153% pass guarantee, even perfect selection from
the table requires at least 237 independent draws. A circuit that
only amplifies the answered entries uniformly can pass with probability
at most \(0.95(1-0.99^M)\). This requires at least **285** draws.
These figures count predictions to prepare one fixed table. They
assume a pass must come from a correct entry and draws are independent
within each table. Sharing a seed across candidates respects that
assumption when fresh seeds are used across draws.

The specific answer-flag circuit below can also be sampled classically
once the table exists. Count the answered fraction, apply \(S\) to that
fraction, and on success draw one of the answered entries uniformly.
This gives the same answer distribution because each phase rotation
preserves the relative amplitudes inside the answer subspace. A saving
from the 21 coherent uses depends on implementing the sampler itself.

## Amplify any answer, then score it

For fixed \(n\), a reversible sampler \(A\) prepares uniform
\(t\bmod n\), computes \(t^2\bmod n\), and applies the predictor
to the square and modulus. A randomized predictor needs its coins
prepared coherently too. Let \(q\) be the answer probability and
\(r\) the precision given an answer, setting \(r=0\) if \(q=0\).
The starting state is
\[
 |s\rangle=A|0\rangle=\sqrt q\,|G\rangle+\sqrt{1-q}\,|B\rangle,
\]
where \(G\) contains all answers, including errors, and \(B\)
contains abstentions. Phase rotations preserve the direction within
each subspace. Measure the result and check the bin against the
sampled root. A wrong answer or abstention fails the trial.

Use [fixed-point amplitude amplification](https://arxiv.org/abs/1409.3305)
with \(L=21\), threshold \(q_0=0.01\) and
\(T_L(\cos x)=\cos(Lx)\). The amplified answer probability is
\[
 S(q)=1-\left[
 \frac{T_L(\sqrt{(1-q)/(1-q_0)})}
      {T_L(1/\sqrt{1-q_0})}\right]^2.
\]
In step \(j=1,\ldots,10\) put \(v_j=\sqrt{q_0}\tan(2\pi j/L)\)
and \(w_j=(v_j-i)/(v_j+i)\). First phase the answer subspace by
\(w_{11-j}\), then phase \(|s\rangle\) by \(w_j\). The latter uses
\(A^\dagger\), a phase on zero and \(A\). The initial preparation
adds one forward use. The replay applies these complex rotations
directly in two dimensions and compares with a Chebyshev recurrence.
At 224-bit precision the probability and normalization errors were
below \(2^{-115}\) on 231 rates, including 0, \(2^{-64}\), \(1/65536\),
0.01 and 1.

For \(q\ge q_0\) the numerator has magnitude at most one. Hence
\(S(q)\ge0.942567529\), so the prime pass rate \(rS(q)\) exceeds
89.54%. On composites, conditioning on an answer alone can give
perfect precision if answers are rare enough. Retaining abstentions
as failures controls that case.

In fact \(S(q)\le L^2q\). Write \(\theta=\arcsin\sqrt q\).
Each answer phase preserves the angle to the bad direction. A phase
about the starting state moves the bad direction by at most
\(2\theta\), by the triangle inequality through \(|s\rangle\).
Thus the final angle is at most \(L\theta\). For \(L\theta\le\pi/2\)
use \(\sin(L\theta)\le L\sin\theta\), and otherwise
\(L\sin\theta\ge1\). Zero answer probability stays zero.

The [composite score bound](bin_signal.md#composite-ceiling) gives
\(q(2r-1)\le\eta=1/65536+2^{-43}\). For \(q>0\),
\[
 r S(q)\le \tfrac12 S(q)+\tfrac{\eta}{2q} S(q)
 \le (1+L^2\eta)/2 < 0.503365 .
\]
This procedure uses a fixed number of calls even if a predictor
always abstains. A successful measurement verifies one guess.
Primality still requires the deterministic proof.

## Budget and seeds

Use fresh independent measurements and new coherent preparations
for each trial, with exact uniform sampling. Every sampler invocation
pays for its own state preparation or inverse, including the square.
The classical comparison instead reserves ten seconds for each of
123,840 shared seeds and squares before pricing individual draws.

Start at zero, gain one per pass and lose two per failure. Reject
at or below zero after an update, advance at 224 and reject any
undecided candidate after 512 trials. Use conservative pass rates
0.504 and 0.895 in the [directed recurrence](shift_budget.md).
The [same campaign calculation](bin_budget.md#pairwise-control-of-the-campaign)
credits the first two primes, charges all primes through 16 and
deducts the tail, false advances and workload overruns. Independent
trials give zero pairwise sampling error. The modeled overrun risk
is at most 0.040601% and the false-advance risk is below \(2^{-125}\).
The 27,023,977 screening seconds divided by the coherent use cap
give the stated allowance. A practical timing comparison would
require both the predictor and its reversible cost.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B bin_amplify.py
