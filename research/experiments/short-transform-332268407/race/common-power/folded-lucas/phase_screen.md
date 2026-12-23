# Two quantum screens using a sign of the square

The six-qubit calculation puts **64 choices of input** into one
superposition and tests for a specific interference pattern. On two
small primes the pattern appeared with probability 96.31% and 96.29%
in a classical simulation. On 27,263 the probability was 1.67%.
A second control deliberately used that number's known split to
push the probability up to 34.37%.

The six qubits hold only the **index**. The calculation needs a clean
phase on those 64 branches. Computing a modular root on a 332,192,839-bit
residue to supply that phase still takes essentially a full test per
evaluation. Precomputing a table for an index-only circuit costs up to
64 classical sign evaluations for every new draw. The classical
[shift comparison](shift_budget.md) needs two. Neither construction
supplies a cheap phase.

| One trial at prize size | Six index qubits | Full Fourier register |
|---|---:|---:|
| Clean phase queries | 1 | 1 |
| Prime hit, conditional on the sign assumption | >86.6% | >89.998% |
| Composite hit | <34.6% | ≤50%, with at least as much chance of finding a divisor |
| Conditional allowance per trial including overhead | 2.111 seconds | 2.434 seconds |
| Modeled campaign probability, lower bound | 50.609% | 50.229% |

These are conditional screening calculations. The assumed sign is a
fixed function \(g(t)=f_n(t^2\bmod n)\) taking values \(\pm1\).
On each prime it must change on at least 95% of the
[original shifted pairs](shift_test.md). The small controls use the
expensive two-cosine formula. A screen can discard a prime. Every
advancement requires a deterministic proof and independent verification.

## Six-qubit index

For the [Riesel block](sieve.json), let \(L=(n+1)/2^{20}\), \(W=L/4\).
Draw uniform \(t\bmod n\) and six independent shifts \(s_j\) from the
central \(W\) consecutive integers about \(n/2\). Put Hadamards on
six zero qubits. For each branch \(u\in\{0,1\}^6\), multiply its
amplitude by \(g(t+\sum_j u_j s_j)\), leaving the workspace clean.
Apply Hadamards again. The all-ones amplitude is
\[
              2^{-6}\sum_u(-1)^{|u|}g(t+\textstyle\sum_j u_j s_j).
\]
Let \(\widehat g(k)\) denote the normalized Fourier coefficients modulo
\(n\), with \(k\) centered. The characteristic function of the central
\(J\) shifts is
\[
 K_J(k)=(-1)^k\frac{\sin(\pi Jk/n)}{J\sin(\pi k/n)},\qquad K_J(0)=1.
\]
For one frequency the amplitude gains a factor
\((1-\exp(2\pi i k s_j/n))/2\) per index bit. Averaging the squared
amplitude over \(t\) removes unequal frequencies. Independence of the
six shifts gives the exact hit probability
\[
      \sum_k|\widehat g(k)|^2 B(k)^6,\qquad B(k)=(1-K_W(k))/2.
\]
A query counts a reversible phase operation including erasure.
A conventional circuit may have to evaluate the function forward
and backward to implement it.

### Prime lower bound

Use \(X(k)=(1+K_L(k))/2\). The sign assumption gives
\(\sum_k|\widehat g(k)|^2 X(k)\le0.05\).
Write \(y=\pi|k|/n\), \(z=Jy\), \(A_J=\sin z/(J\sin y)\).
For \(0\le z\le\pi\) and \(J\ge128\),
\[
              z^2/12\le 1-A_J\le z^2/6.
\]
Indeed the upper bound follows from \(\sin z/z\ge1-z^2/6\).
For the lower bound use \(\sin z/z\le1-z^2/6+z^4/120\)
and \(\sin y/y\ge1-y^2/6\). The coefficient
\(1/6-\pi^2/120-1/(6J^2)\) exceeds \(1/12\).

For \(z=Ly\le\pi\) and odd \(k\), \(X\ge z^2/24\) and
\(1-B^6\le6(1-B)\le6z^2/192\). Even \(k\) here have \(X\ge1/2\).
For \(z\ge\pi\), \(|A_L|\le0.251\). On \([\pi,4]\) use
\(|\sin z|\le z-\pi\), on \([4,2\pi]\) use \(|\sin z|\le1\),
and in both ranges \(\sin y/y>0.999\). Above \(2\pi\) use
\(\sin y\ge 2y/\pi\) for \(y\le\pi/2\).
Thus \(1-B^6\le2X/0.749\) everywhere. The prime hit probability
is at least \(1-0.1/0.749>0.866\).

### Composite upper bound

Use the [CRT rounding construction](erased_bits.md#composite-inputs)
on any coprime split \(n=ab\), \(2^{27}<a<b\). Write \(R(k)\) for the
characteristic function of its independent rounding noise \(e+d\)
on centered grids of widths \(b,a\). The smoothed profile has Fourier
coefficients \(\widehat g(k)R(k)\) up to conjugation of \(R\).
The exchangeability argument there applies to every symmetric shift
law, including the width \(W\). In Fourier form it gives
\[
       \sum_k|\widehat g(k)|^2 |R(k)|^2 B(k)\le1/3.
\]
For \(|k|\le a/2\), both sinc ratios in \(|R|\) are at least \(2/\pi\),
since \(ay,by\le\pi/2\). Put \(x=Wy\).
If \(x\ge\pi\), then \(|K_W|\le1/3\) from
\(\sin y\ge3y/\pi\) through \(\pi/6\) and \(\sin y\ge1/2\)
thereafter. Thus \(B^5\le(2/3)^5<(2/\pi)^4\le |R|^2\).
For \(x\le\pi\), \(1-B\ge x^2/24\) by the sine bounds for odd
frequencies and \(B\le1/2\) for even ones. Applying
\(1-\cos u\le u^2/2\) to the difference of two independent noises gives
\[
 1-|R|^2\le (a^2+b^2-2)y^2/3 \le x^2/24,
\]
since \(a,b<W/32\).
Again \(B^5\le |R|^2\).

For \(|k|>a/2\), \(|K_W|\le n/(2W|k|)<1/32\) and
\(B^6\le\beta=(33/64)^6\). Everywhere,
\(B^6\le\beta+(1-\beta)|R|^2B\) by the two cases and \(|R|^2B\le1\).
The composite hit probability is at most
\[
             (1+2\beta)/3=0.34586222\ldots <0.346 .
\]

## Full Fourier measurement with a divisor check

Apply the sign phase to the uniform superposition modulo \(n\),
Fourier transform and measure \(k\). This samples
\(|\widehat g(k)|^2\). Use \(D=2^{32}\) and three outcomes.

* For \(0<|k|\le D\), compute \(\gcd(k,n)\). A unit gives a hit.
  Otherwise report the divisor.
* For larger \(|k|\), compute the canonical residue \(k^2\bmod n\).
  If it is an ordinary integer square \(d^2\) with \(0<d\le D\),
  report \(\gcd(k-d,n)\) when it is a proper divisor.
* All remaining outcomes are neutral.

On primes the [band estimate](readout_root.md) gives hit probability
at least \(36859/40955\). On composites let \(h=1\bmod a,-1\bmod b\)
for the coprime split above. Invariance \(g(ht)=g(t)\) makes the
frequency map \(k\mapsto hk\) preserve probability. The image of a
hit must lie outside the band. Otherwise \(b>2D\) gives \(hk=-k\)
as centered integers, contradicting \(a\mid 2k\) for a unit \(k\).
Its square residue is exactly the integer \(k^2\).
Subtracting \(|k|\) from the image gives gcd \(a\) or \(b\).
Thus every hit has a distinct equally likely divisor outcome.
This needs a full 332,192,839-qubit index in the direct implementation.

Require a hit on **call one**. Then allow neutral outcomes, rejecting
on a divisor and advancing on 128 hits total within 256 calls.
If the composite hit and divisor probabilities are \(u,v\), then
\(u\le v\). For \(v>0\), the expected calls are at most \(1+u/v\le2\)
by the geometric waiting time after call one. For \(v=0\) the first call
ends the test. Ignoring timeouts, the chance of 128 hits before a divisor
is at most \(2^{-128}\). On primes the conditional failure after a
first hit needs at least 129 misses among 255 calls. Its probability is
at most \(2^{255}(1-36859/40955)^{129}\). Retention exceeds 0.89998.

## Time and independent checks

The [campaign calculation](shift_budget.md) supplies the independent
density model, the four-prime retention formula, the fourth-moment
overrun bound and 27,023,998 seconds of screening time after two
estimated proof slots. The six-index-bit version uses seven independent
draws per trial, one start and six shifts. The cubic generator there
can supply each draw with independent coefficients. The total reduction
error per trial is below \(7\cdot2^{-160}\). Use independent
measurements, and enough fresh randomness for all ranks or the
four-wise independent tapes.

* For six index bits, add 3 for a hit and subtract 5 for a miss.
  Start at zero, check after each trial, reject at or below zero,
  advance at or above 420 and stop after 1,024 trials. Directed integer
  recurrences at rates 0.346 and 0.865999999 give prime retention
  at least 0.696186969 and at most 1.802427 trials per composite in
  expectation. Use 7 million ranks and 12.8 million trials. The
  overrun probability is below 0.000006462 and a false advance
  anywhere has probability below \(2^{-150}\).
* For the full register, use 5.4 million ranks and 11.1 million calls.
  The mean bound of two with a 256-call cap gives second and fourth
  raw moments at most \(512,2\cdot256^3\). The overrun probability is
  below 0.002871 and the probability of any false advance is below
  \(2^{-105}\).

The [CPU replay](phase_screen.py) computes the six-qubit probability
twice, by six exact integer shift averages and by a 160-bit interval
Fourier transform. At 127 and 255 it also enumerates every input,
shift tuple and branch amplitude. It checks all 336 small hit-frequency
partners in the composite examples, and every eight-call tape for
five reduced three-outcome walks. Small cases use reduced shift
widths and \(D=\lfloor\sqrt{n-1}/2\rfloor\). The 27,263 controls both
use width 212. The [record](phase_screen.json) took 1.13 seconds
on a low-priority CPU thread. These probabilities describe ideal
circuits. The simulation computes the sign tables classically.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B phase_screen.py
