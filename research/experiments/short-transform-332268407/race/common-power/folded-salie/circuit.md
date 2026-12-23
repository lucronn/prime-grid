# Can a quantum Fourier transform compute the screen in one shot?

One transform puts all the [Salié sums](proof.md) into quantum amplitudes.
To read the useful square roots in the circuit below we need a particular
measurement. Its probability is below **\(2^{-319889400}\)** per trial
for every one of the 12,082,520 [sieved inputs](../folded-lucas/sieve.json).
Checking the other outcomes for divisors adds very little to ordinary
random gcd tests. These results concern this circuit and these readouts.

## Preparing the state

Let \(n\equiv3\bmod4\), \(e_n(y)=\exp(2\pi i y/n)\),
\(\phi=\varphi(n)\), \(\chi\) the Jacobi character, and \(r=\omega(n)\).
Grant perfect preparation of a uniform superposition over units \(a\).
Apply the phase \(\chi(a)e_n(a^{-1})\) and a positive-sign unitary Fourier
transform to \(b\). Add an independent uniform register \(t\bmod n\).
Replace \(b\) by \(d=b-t^2/4\) and apply a negative-sign Fourier transform
from \(t\) to \(k\). Completing the square gives
\[
 \sum_t e_n(at^2/4-kt)=i\sqrt n\,\chi(a)e_n(-k^2/a).
\]
The resulting amplitude is
\[
 A(d,k)=\frac{i}{n\sqrt{\phi}}\sum_{a\ {\rm unit}} e_n(ad+(1-k^2)/a).
\]
The sum is a Kloosterman sum. Orthogonality in \(d\) gives
\(\sum_d |A(d,k)|^2=1/n\) for every \(k\). Reading only \(k\) gives
exactly a uniform random integer. At \(d=0\) the sum is the Ramanujan
sum \(c_n(1-k^2)\), since inversion permutes units.

## Exact chance of a useful measurement

For a prime power \(Q=q^e\), \(c_Q(u)\) equals \(\varphi(Q)\) when
\(Q\mid u\), equals \(-Q/q\) when \(Q/q\mid u\) but \(Q\nmid u\),
and vanishes otherwise. This follows by subtracting the multiples of
\(q\) from the unrestricted sum. There are two square roots of 1 modulo
every odd prime power. Summing the squares of the three values over \(k\)
gives \(q(2q-3)\) at \(e=1\) and \(2Q\varphi(Q)\) at \(e\ge2\).
The Chinese remainder theorem multiplies the local sums. Hence
\[
 \Pr(d=0)=\frac{2^r}{n}\prod_{q\parallel n}
       \left(1-\frac1{2(q-1)}\right),\qquad
 \Pr(d=0,\ k^2=1\bmod n)=\frac{2^r\phi}{n^2}.
\]
Only roots other than \(1,-1\) give proper divisors by gcd. At 35 the
zero shift occurs with probability \(11/120\). Conditional on that
shift, \(2304/2695\) of the probability lies on roots and half of that
lies on nontrivial roots.

For our survivors \(2^{332192838}<n<2^{332192839}\) and every prime
factor exceeds \(2^{27}\), so \(r\le12303438\). Even the entire
zero-shift event has probability below \(2^{-319889400}\).
Ordinary amplitude amplification of this event would still take
on the order of the inverse square root of that probability.

## Changing the weights in both registers

Suppose the state immediately before subtraction is any product
\(\beta_b\gamma_t\) of normalized amplitude vectors. For a specified
\(k\), Cauchy–Schwarz gives
\[
 |A(0,k)|^2=\frac1n\left|\sum_t\gamma_t\beta_{t^2/4}e_n(-kt)\right|^2
 \le \frac1n\sum_t|\beta_{t^2/4}|^2
 \le\frac1n\max_b\#\{t:t^2=4b\bmod n\}.
\]
Modulo \(q^e\), a zero right hand side has \(q^{\lfloor e/2\rfloor}\)
roots. A nonzero one with valuation \(2s<e\) has at most \(2q^s\)
by dividing by \(q^{2s}\) and lifting the two possible unit roots.
Odd valuation gives none. As \(q\ge5\), each bound is at most
\(\sqrt{q^e}\). Multiplying and summing over the \(2^r\) target values
of \(k\) bounds the joint probability of zero shift and a root by
**\(2^r/\sqrt n<2^{-153792981}\)** even with arbitrary independent
weights. With support restricted to units in either register there are
at most \(2^r\) preimages, giving the sharper **\(4^r/n<2^{-307585962}\)**.
Correlations between the input registers or a different final measurement
need separate analysis.

## Could the other shifts give factors?

Given \(k\), the conditional distribution of \(d\) factors by the
Chinese remainder theorem. The local Fourier phases acquire unit
multipliers which preserve divisibility. Write \(u=1-k^2\).

* At \(q\parallel n\), the probability that \(q\mid d\) is
  \(|c_q(u)|^2/(q\varphi(q))\). For a uniform \(k\) it averages
  to \((2q-3)/(q(q-1))\).
* At \(Q=q^e\) with \(e\ge2\), \(q\mid d\) forces \(q\mid u\).
  Group the units \(a\) by reduction modulo \(Q/q\). Inside each
  fiber the \(ad\) phase is fixed and the inverses run through
  a whole lift fiber, giving cancellation if \(q\nmid u\).
  Symmetry under \(a\mapsto a^{-1}\) gives the converse on the
  support. Thus the marginal probability of \(q\mid d\) is \(2/q\).
  The probability of \(Q\mid d\) is \(2/Q\) from the zero-shift formula.

For each \(q^e\parallel n\) write \(z_q=\Pr(q^e\mid d)\) and
\(v_q=\Pr(q\mid d)\). The proper gcd probability is
\(1-\prod_q(1-v_q)-\prod_q z_q\). Replacing \(d\) by \(u\) leaves the
higher-power endpoints unchanged and increases both endpoints at
\(q\parallel n\) by the same amount. Each increase changes the proper
gcd probability by that amount times
\(\prod_{p\ne q}(1-v_p)-\prod_{p\ne q}z_p\), which is nonnegative
since \(p\ge5\). Thus **a classical random gcd with \(1-k^2\) matches
or beats the gcd with \(d\)** on every survivor.

Even when we inspect both outputs, first test the gcds of \(n\) with
\(1-k^2,k-1,k+1\). If these fail, \(u\) is a unit or \(k=\pm1\)
globally. In the unit case only \(q\parallel n\) can divide \(d\),
with conditional probability \(1/(q(q-1))\). The other case has
probability \(2/n\). Since the survivors are pairwise coprime, each
prime enters at most once. One shot per survivor gives
\[
 \Pr(\text{any extra split from }d)\le
 \sum_{j>2^{27}}\frac1{j(j-1)}+\sum_n\frac2n
 \le 2^{-27}+12082520\cdot 2^{-332192837}<7.451\cdot10^{-9}.
\]
This compares gcds on the same measured \(k\) and requires no
independence between the different shots.

## Checks

The [interval simulator](circuit.py) used the two explicit Fourier
transforms on 11 odd inputs through 231, covering 129,083 output
probabilities. It checked the uniform marginal, zero-shift and root
probabilities, proper gcd rates and conditional unit bounds against
the formulas above. This is a CPU simulation. [Record](circuit.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B circuit.py
