# Screening a whole Riesel block using a single random frequency

There is a classical Fourier test with a constant absolute error allowance.
If one specific normalized sum can be evaluated to absolute error
\(2^{-44}\) per candidate, a single shared frequency would leave **any
composite anywhere in the 12,082,520 survivors with probability below
0.001729%**. The test keeps every prime. This bound uses the observed
sieve conditions and has no prime-density assumption. Computing the sum
quickly is the unresolved step. The direct evaluator is exponential.

The [block](../folded-lucas/proof.md) has \(n=k2^m-1\),
\(m=332192808,\ 2^{30}<k<2^{31},\ k\equiv5\bmod6\). All inputs
are 7 modulo 24 and no input is a proper power. The
[trial sieve](../folded-lucas/sieve.json) makes the survivors pairwise
coprime with every prime divisor above \(2^{27}\). In particular every
composite survivor has at least two distinct prime factors.

## The interference formula

Write \(e_n(v)=\exp(2\pi i v/n)\), \(\chi_n(a)=(a/n)\) for the Jacobi
symbol, and define
\[
 R_n(t)=\sum_{x^2=1\bmod n}e_n(tx),\qquad
 D_n(t)=R_n(t)-2\cos(2\pi t/n).
\]
The second term cancels the roots \(1,-1\) exactly. A prime gives zero.
The remaining roots on composites occur in opposite pairs. For a unit
\(t\) and \(n\equiv3\bmod4\), set \(b=t^2/4\bmod n\). Then
\[
 \boxed{\displaystyle R_n(t)=
 \frac{-i}{\sqrt n}\sum_{a\bmod n,\ (a,n)=1}
 \chi_n(a)e_n(a^{-1}+ba).}
\]
This is an evaluation of a Salié sum, including nonsquarefree moduli.

To see it, substitute \(y=tx/2\), then impose \(y^2=b\) by additive
orthogonality. The inner sum over \(y\) has phase \(2y-ay^2\). For
\(d=(a,n)>1\), translation by \(n/d\) multiplies it by \(e_d(2)\ne1\).
For a unit complete the square, obtaining \(e_n(a^{-1})\) times the
ordinary quadratic Gauss sum with coefficient \(-a\). The odd-modulus
Gauss formula gives \(i\sqrt n\,\chi_n(-a)\), proving the identity.
Pairing \(a,-a\) gives the real sine form in [filter.py](filter.py).

Draw one integer \(t\) uniformly below \(2^{m+90}\) and reuse it
across the entire block. A proper gcd with \(n\) rejects the input.
Treat \(n\mid t\) conservatively as a pass for this round. Otherwise,
with an estimate \(\widehat D\) having absolute error at most \(h\),
keep the candidate if \(|\widehat D|\le h\). This guarantees a pass
for every prime, and a pass at a unit frequency implies \(|D|\le2h\).
A selected survivor still requires a [Lucas proof](../folded-square/batch.md).

## Why accidental cancellation is rare

For a composite write \(n=\prod_{i=1}^r d_i\) as a product of its
distinct maximal prime powers. Take \(d_1\) largest. First suppose
\(t\) is uniform modulo \(n\), including nonunits for the analysis of
the root sum. Put
\[
 \theta_i=2\pi\frac{t(n/d_i)^{-1}\bmod d_i}{d_i}.
\]
The Chinese remainder theorem makes these independent uniform angles
on grids of size \(d_i\). The roots are precisely the independent
sign choices, so
\[
 D=2^r\prod_i\cos\theta_i -2\cos\left(\sum_i\theta_i\right).
\]
Condition on all angles except \(\theta_1\) and put \(S=\sum_{i>1}\theta_i\).
Then \(D=A\cos\theta_1+2\sin S\sin\theta_1\) for a real \(A\).
The amplitude is at least \(2|\sin S|\). Modulo \(\pi\), a uniform
angle on an odd grid stays uniform on the grid of the same size.
The absolute cosine sublevel set is a single arc there. The probability
it occupies differs from its length fraction by at most \(1/d_1\).
Using \(2\arcsin(x)/\pi\le x\) on \([0,1]\), the conditional pass
probability for the root statistic is at most
\(\min(1,h/|\sin S|)+1/d_1\), with the minimum taken as 1 at zero.

Modulo \(\pi\), \(S\) is uniform on a grid of size \(n/d_1\).
Each superlevel set of the minimum is a single arc, so integration
of the level sets adds at most \(d_1/n\) to the continuous average.
Integrating on the two sides of \(\arcsin h\) gives
\[
 \Pr(|D|\le2h)\le \frac1{d_1}+\frac{d_1}n+
 \frac2\pi\left(\arcsin h+h\log\frac{1+\sqrt{1-h^2}}h\right).
\]
When \(r=2\), \(D=2\cos(\theta_1-\theta_2)\) directly and the grid
has \(n\) points, giving \(2\arcsin(h)/\pi+1/n\). Also
\(D(2t)=D(t)^2-2\), so at least one of those two residuals has
absolute value at least 1.

## One error bound over all survivors

Put \(C=12082520\). Over inputs with \(r\ge3\), the sum of \(d_1/n\)
is at most \(C/2^{54}\). Those with \(d_1>2^{55}\) contribute at most
\(C/2^{55}\) to the sum of \(1/d_1\). Otherwise at least
\((m+30)/55\) prime powers occur in the input, each contributing
at least \(1/d_1\) to its reciprocal sum. None can occur in another
survivor. Thus the remaining sum of \(1/d_1\) is at most
\[
 \frac{55}{m+30}\sum_{2^{27}<j\le2^{55}}\frac1j
 \le \frac{55\cdot28\log2}{m+30}.
\]
The \(r=2\) case fits within the same continuous allowance and the
\(C/2^{54}\) allowance. The exceptional \(t=0\bmod n\) adds at most
\(2^{-m-30}\) per input. Reducing the single random integer modulo any
given \(n\) adds at most \(n/2^{m+90}<2^{-59}\) by total variation.
The union bound needs no independence across candidates. At
\(h=2^{-44}\) the resulting probability of at least one composite
surviving is below **0.00001729**. This bounds false passes of a
hypothetical accurate evaluator, irrespective of how many primes exist.

A less accurate implementation can repeat with fresh independent
frequencies across rounds, stopping at the first rejection per input.
Use \(2/2^{27}\) for the two grid terms on each individual input.
If \(p_*\) is that per-input upper bound including the continuous term,
bias and zero frequency, then \(C p_*^j\) bounds any false pass after
\(j\) rounds. The expected number of probes on a composite is at most
\((1-p_*^j)/(1-p_*)\).

| Absolute error and threshold | Maximum rounds | Mean probes per composite, upper bound | Any false pass, upper bound |
| ---: | ---: | ---: | ---: |
| 1/4 | 39 | 1.968 | 0.00116% |
| 1/16 | 16 | 1.217 | 0.00120% |
| 1/256 | 7 | 1.019 | 0.00074% |
| \(2^{-16}\) | 4 | 1.001 | 0.000000288% |
| \(2^{-44}\) | 1 | 1 | 0.001729% |

The [interval calculation](filter.json) rounds the continuous bound
up by replacing \(1+\sqrt{1-h^2}\) with 2.

## What a coarse evaluator would enable

For a product of two coprime odd prime powers, the nontrivial roots of
unity are \(x,-x\). Thus \(D(t)=2\cos(2\pi tx/n)\). Even an oracle for
\(D\) with worst-case error \(1/4\) at arbitrary frequencies permits
**deterministic factor recovery in \(O(\log n)\) calls**.

Choose an anchor \(a=2^i\) where the reported magnitude is at most
\(5/4\). Such an anchor occurs within the bit length of \(n\) plus one
tries. Double the distance to the nearest integer of \(x/n\) until it
lies in \([1/6,1/3]\). A starting distance above \(1/3\) folds below
\(1/3\) at the first step. Every positive distance is at least \(1/n\).
For the chosen anchor the true absolute cosine is at most \(3/4\).
Orient the unknown root so \(\sin(2\pi ax/n)\ge\sqrt7/4\).

At \(t=2^j\) estimate the signs of cosine and sine by \(D(t)\) and
\(D(t-a)-D(t+a)\). The latter equals
\(4\sin(2\pi tx/n)\sin(2\pi ax/n)\). A wrong cosine sign requires
absolute cosine at most \(1/8\), a wrong sine sign requires absolute
sine at most \(1/(2\sqrt7)\). Both are below \(\sin(\pi/12)\).
The center of the indicated quadrant therefore has circular error
strictly below \(1/6\) of a turn. A nonunit frequency can instead
supply a proper factor by gcd, and \(D(0)=2\) is known.

Start at \(j=\operatorname{bitlength}(n)\). At each lower index
take the half-angle lift closer to the new quadrant center. The true
lift has error below \(1/12\), so it lies within \(1/4\) of a turn
of the new center and the opposite lift is farther. Each step halves
the accumulated error. At index zero rounding the estimate times \(n\)
recovers the root. The gcd of \(x-1\) and \(n\) splits the input.

The [one-bit decoder](onebit.md) also works with errors at one percent
of the frequencies, given queries at correlated random arguments.
An aggregate calculation that conceals the individual signals could
avoid these reductions. The [quantum circuit](circuit.md) tests a way
to extract factors directly from the amplitudes.

## Cost and experimental scope

The one-year budget allows **2.61 seconds per survivor** for the full
block before proof and retries. The direct sine calculation loops over
more than \(2^{332192837}\) indices per survivor. Independently sampling
the complex terms is also costly. For uniform \(a\bmod n\) use zero
on nonunits and the summand scaled by \(-i\sqrt n\) otherwise. Its
mean is \(R_n(t)\) and its mean squared magnitude is \(\varphi(n)\).
For survivors \(r<(m+31)/27\), giving
\(\varphi(n)/n\ge1-r/2^{27}>0.9\). Also
\(|R_n(t)|^2\le4^r<n^{2/27}\). Thus the mean squared error of this
complex sample mean after \(J\) independent terms is greater than
\(0.89n/J\). A fast method would have to exploit additional structure.

The [direct calculator](filter.py) matched literal root enumeration
and an independent CRT evaluation on 711 checks across 255 moduli,
including 46 with repeated factors. In four small Riesel blocks it
kept all 10 primes, rejected 21 composites by phase and one by gcd.
These 32 decisions took 0.144 seconds on one low-priority Mac CPU
thread. The prime labels were checked afterwards by trial division.

The [coarse decoder](decode.py) split 42 small two-prime inputs.
Three were recovered through phase reconstruction and 39 through
a nonunit frequency. A further 360 decodes used supplied phases
computed from known roots with deliberately perturbed values on
inputs up to 518 bits. These test recovery given the readings.
[Decoder record](decode.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B filter.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B decode.py
