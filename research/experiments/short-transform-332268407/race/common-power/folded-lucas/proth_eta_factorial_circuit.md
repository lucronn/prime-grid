# Pricing the genus-two factorial circuits

The two October 2026 preprints by Liang Zhang give much smaller
asymptotic upper bounds for the circuit size of a positive multiple
of \(k!\) than the [explicit convolution](proth_eta_gates.md).
At the first [harmonic cutoff](proth_eta_harmonic.md), \(k=2^{34}\),
even an optimistic extension of the second scalar schedule needs
**5,460,844 group additions for one sample**. At the square-root
cutoff one scalar needs **more than \(2^{96,074}\)**. These are
lower bounds on the prescribed group arithmetic. The cost of an
arbitrary circuit for roughness remains open. [Replay](proth_eta_factorial_circuit.py)

## Which computation carries the cost?

Write \(k=2^b\), \(M=16k^2=2^{2b+4}\), \(A=\ln M\). Both papers
use a sample defining a genus-two Jacobian with a marked rational
class \(D\) of infinite order. They compute \([N]D\) over the
rationals and encode the arithmetic and its branch tests in a
nonzero integer certificate. If the Jacobian order at a prime
\(p\le k\) is smooth through \(B\), it divides the scalar
\[
 N=\prod_{\ell\le B,\ \ell\ {\rm prime}}\ell^{\lfloor A/\ln\ell\rfloor}.
\]
The certificate then vanishes modulo \(p\). A family of samples
can supply simultaneous coverage. [First preprint, Proposition 5.1
and equations (16)–(24)](https://arxiv.org/pdf/2610.28338v2#page=7)

Starting from \(D\) and the identity, \(g\) group additions or
subtractions produce only integer multiples of \(D\) with coefficient
of magnitude at most \(2^g\). Infinite order forces at least
\(\lceil\log_2 N\rceil\) group operations to obtain \([N]D\).
This bound allows arbitrary addition chains, including the paper's
binary schedule. It is prior to expanding each group operation into
ordinary arithmetic. The preprints bound the size of an existing
integer circuit. Finding the sample list and its rational branch
paths is a separate computational task.

## First construction

The first paper gives the unconditional asymptotic upper bound
\(\exp(O((\ln k)^{2/3}(\ln\ln k)^{1/3}))\). Its equation (17)
uses \(B=\lceil\exp(1000 A^{2/3}(\ln A)^{1/3})\rceil\).
Throughout \(31\le b\le166096420\), the cube of the ratio of
the exponent to \(A\) is \(10^9\ln A/A>83\). This decreases
with \(A>e\), so checking the right endpoint suffices.

Thus \(B>M\) throughout this application. Equation (19) gives
exactly \(N=\operatorname{lcm}(1,\ldots,M)\), since primes above
\(M\) have exponent zero. Each prime power contributes at most
one to its prime's valuation in the central binomial coefficient.
Consequently
\[
 N\ \ge\ \binom{M}{M/2}\ \ge\ \frac{2^M}{M+1},
 \qquad \log_2 N > M/2=2^{2b+3}.
\]
At \(b=34\) this exceeds \(2^{71}\) additions for one scalar.
The estimate applies whenever one uses the displayed scalar,
independently of the paper's unspecified large-input threshold.
[First preprint, Sections 6–8](https://arxiv.org/pdf/2610.28338v2#page=9)

## Second construction

The successor gives \(\exp(O_\delta(\sqrt{\ln k\ln\ln k}))\)
assuming a fixed zero-free half-plane \(\Re s>1-\delta\) for the
Riemann zeta function. The recent OpenAI manuscript reports such a
result with \(\delta=1/8\) and lists a Lean formalization. The
numerics here use only the displayed scalar formulas. The replay
does not verify the analytic theorem or the formalization.
[Zhang, Theorems A and 4.5](https://arxiv.org/pdf/2610.36588v1#page=17)
· [Zero-free half-plane manuscript](https://github.com/openai/math/blob/main/preprints/The-Quasi-Riemann-Hypothesis-September-30-2026/paper.pdf)
· [Formalization catalogue](https://github.com/openai/math/blob/main/lean/formalization.yaml)

With \(S=\sqrt{A\ln A}\), equations (4.3), (4.5) and Section 4.3
use \(B=\lceil e^S\rceil\) and the same scalar product. Let
\(T=S+e^{-S}\), so \(\ln B\le T<A\). Each prime through \(B\)
contributes more than \(A-T\) to \(\ln N\). Using
\(\pi(B)\ge B/\ln B\) gives
\[
 \log_2 N>\frac{(A-T)e^S}{T\ln 2}=:L_b .
\]
The prime-count estimate applies since \(e^S>599\).
[Dusart, Theorem 6.9, equation (6.5)](https://arxiv.org/pdf/1002.0442#page=9)

| Depth \(b\) | \(\lfloor\log_2(e^S)\rfloor\) | \(\lfloor\log_2 L_b\rfloor\) |
|---:|---:|---:|
| 34 | 20 | 22 |
| 48 | 24 | 26 |
| 196 | 56 | 59 |
| 1,400 | 175 | 179 |
| 10,037,461 | 21,826 | 21,836 |
| 67,108,864 | 59,606 | 59,617 |
| 166,096,418 | 96,061 | 96,074 |
| 166,096,420 | 96,061 | 96,074 |

The replay also sieves the first two scalar supports and sums
the log of each maximal prime power with interval arithmetic.

| \(b\) | \(B\) | Primes | \(\log_2 N\) |
|---:|---:|---:|---:|
| 31 | 554,032 | 45,630 | 2,545,971.517058 |
| 34 | 1,166,292 | 90,502 | 5,460,843.530893 |

Even granting every multiple up to the depth-31 scalar for free,
reaching the next scalar on that same rational class costs at least
2,914,873 more group additions, by the ratio of the coefficients.
A fresh single sample at depth 34 would have to average below
16.49 nanoseconds per group addition to fit a 90 ms comparison.
At even one [projected modular square](proth_eta_gates.md) per group
addition the cost projection is about 37,077 seconds.

These early scalar costs grant use of the formula below its proved
range. The theorem itself uses a direct factorial for \(k<p_0\).
The chosen \(p_0\) must satisfy
\[
 \tfrac12\ln p\ge\ln2+4\sqrt{\ln x_p\ln\ln x_p},\qquad
 x_p=p^2-p^{3/2}/2,
\]
for every prime \(p\ge p_0\). By Bertrand's postulate a prime lies
between \(2^{1399}\) and \(2^{1400}\). There \(\ln x_p>2797\ln2\),
and the right side exceeds \(700\ln2\), contradicting the inequality.
Thus \(p_0>2^{1399}\). Above that forced minimum the actual theorem
threshold is still unspecified. [Second preprint, Sections 4.2–4.3](https://arxiv.org/pdf/2610.36588v1#page=17)

## Targeting just one input

In the range of the second paper's sampling guarantee, the
single-sample probability lower bound for a fixed target prime is
\(\delta_k=e^{-4S}/(192000A^4)\). The paper uses
\(\lceil(\ln k+1)/\delta_k\rceil\) samples for simultaneous coverage.
If a candidate has a factor in the covered range, fix one such
prime conceptually. Independent samples miss it with probability
at most \(2^{-80}\) after \(\lceil80\ln2/\delta_k\rceil\) draws.
The ratio of these two sufficient counts is at most
\((b\ln 2+2)/(80\ln2)<2,076,206\) over our range. Protecting the
whole original search by a union bound costs 126 bits of confidence
per call for the same 80-bit total target, since
\(5,262,516\cdot6,841,307<2^{46}\).

At depth 166,096,418 the respective formulas prescribe more than
\(2^{384402}\) and \(2^{384381}\) samples. These are the costs of
using the stated probability guarantee. Better sampling could
require fewer draws. Even a single successful draw retains the
scalar cost above.

Finally a certificate can contain additional prime factors above
the target cutoff. A proper gcd proves compositeness. A gcd equal
to the input can occur on a prime and needs separate handling.
Thus the construction supplies a divisibility implication, while
the harmonic comparison requires an exact roughness decision.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_factorial_circuit.py
~~~
