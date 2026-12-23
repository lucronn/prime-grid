# Prime fractions after adaptive Jacobi observations

## Scope and conclusion

Use the [frozen comparison](orbit_binomial.md) on
\(N=k2^m-1,\ m=166096404\), with independent uniform odd
\(m\)-bit multipliers, screened for factors through \(Y=2^{26}\).
There are \(K=2^{m-2}\) raw positions, an arithmetic progression
of \(N\) with step \(2^{m+1}\). Hide the numerical inputs.
Allow adaptive Jacobi queries with nonzero integer arguments
of magnitude less than the candidate, fixed given prior answers
and any independent randomness. Count the odd radical \(W\) of
all arguments on a path, including primes of even multiplicity.
Let \(r\) be the rank of the resulting character constraints.
Every path with a zero response rules out a prime. Otherwise
the following are upper bounds for the **best** path.

| Per-input observation budget | Prime fraction | Success in 15 attempts |
| --- | ---: | ---: |
| Up to a million queries, \(\log_2 W\le m\) | \(1.28355\cdot10^{-6}\) | 0.001926% |
| Up to a million queries, \(\log_2 W\le1.9m\) | \(1.85677\cdot10^{-5}\) | 0.027852% |
| Eight signs, 14 factors each below \(2^{83048230}\) | \(3.20603\cdot10^{-5}\) | 0.04810% |
| 24 orbit signs at \(1\le s\le m/4\) | \(1.87362\cdot10^{-4}\) | 0.28105% |

The third row includes the midpoint \(t=2^{m/2}\). The fourth
has \(r\le23\) since the initial sign is \((2^s/N)=1\).
The factored cases allow powers of two and signs for free.
The raw progression, lack of numerical side information and
independence matter. The theorem leaves the small TF28 block,
correlated starts, and a full 24-sign midpoint word open.

Condition on the coins and a fixed complete transcript. Each
input satisfies just the constraints along its path, even when
other replies helped determine its queries. For independent
inputs the resulting cells form a Cartesian product. Before the
first success, binary proof feedback can only follow the failure
branch. On that branch previous failures on distinct inputs
preserve the conditional law of each untested input. Repeating a
failure gives zero chance. A union bound thus charges each attempt
at the largest single-cell prime fraction. This grants all
observations and selection for free.

## Character cells and the sieve

Write \(P\) for the product of odd primes through \(Y\),
\(D=\operatorname{lcm}(P,W)\) and
\(V=\prod_{p\mid D}(1-1/p)\). For \(N=7\bmod8\), signs,
powers of two and reciprocity corrections are fixed. On
\((N,D)=1\) the replies are linear equations in the bits
of \((N/p)\) for \(p\mid W\). Inconsistent replies give an
empty cell. Choose a basis for a consistent system and expand
the \(r\) sign requirements. The indicator is
\[
 2^{-r}\sum_f c_f\chi_f(N)1_{(N,D/f)=1},
 \qquad c_f=\pm1,\quad c_1=1 .
\]
Here the \(2^r\) squarefree conductors \(f\mid W\) are distinct,
and \(\chi_f\) is the product of their Legendre symbols. It
already vanishes on nonunits at primes of \(f\). The nominal
density is \(V2^{-r}\).

For \(w\ge\log_2 W\) there are at most \(u=w/26\) extra
primes. The \(i\)-th is at least \(Y+2i-1\). Sum
\(\log(1+1/(p-1))\le1/(p-1)\), isolating the first term
and integrating the decreasing bound for the rest. With the
[verified TF26 product](cf_sieve.md) this gives
\[
 V\ge \frac{0.062(1-1/Y)}{\sqrt{1+2u/Y}},\qquad
 \sum_{p\mid D}\frac1p < 2.79+\frac{u}{Y}.
\]
The TF26 reciprocal sum is bounded by \(-\log(0.062)<2.79\).

For every squarefree \(d\le z^2\) coprime to \(2D\), we prove
a raw cell count with \(d\mid N\) of
\[
 \frac{K}{d}V2^{-r}(1+\theta_d),\qquad
 |\theta_d|\le2^{-b}.
\]
Divide by the result for \(d=1\) to get conditional frequencies
within \(2^{2-b}/d\) of \(1/d\). Use the [Selberg square](cf_sieve.md)
over squarefree indices through \(z\) coprime to \(2D\).
Its divisor weights have absolute value at most one, the
square is 1 on primes larger than \(z\), and at exact
frequencies its mean is
\(1/G\) for \(G=\sum_{q\le z,(q,2D)=1}\mu^2(q)/\varphi(q)
\ge V\log(z)/2\). Expanding the square costs at most the
frequency error times \(\sum_{a,b'\le z}1/[a,b']\), bounded
by three harmonic sums after extracting the gcd. Thus
\[
 \Pr(\text{prime}\mid\text{cell})
 \le \frac{2}{V\log z}+2^{2-b}(1+\log z)^3 .
\]
The logarithms without subscripts are natural.

## Direct completion for a million queries

First apply the degree 63 and 64 Bonferroni bounds for the
TF primes **outside** \(W\) to the nonnegative path indicator
with the units at \(W\) already imposed. Only then expand the
Walsh sum. The principal main term retains its factor
\(2^{-r}\) in both polynomials. The gap in the two product
approximations is at most \(2.79^{64}/64!<2^{-200}\).
There are at most \(2^{1664}\) distinct truncation divisors
since each is at most \(Y^{64}\).

For each such divisor impose its divisibility and \(d\mid N\).
In each Walsh term remove units at \(W/f\) by inclusion-exclusion.
Every further divisor is coprime to \(f\), so for \(f>1\)
the [interval character bound](overlap.md) on each progression
is \(\sqrt f(1+\log f)\). For \(f=1\) count the main term and
allow one unit of rounding error instead. Since
\(\tau(W/f)\sqrt f\le2\sqrt W\) by multiplying \(2/\sqrt p\)
over odd primes, the error per truncation divisor is at most
\(2\sqrt W(1+\log W)\) after averaging the Walsh expansion.

Use \((w,\log_2 z)=(m,40000000)\) or
\((\lceil1.9m\rceil,3000000)\). Even at rank one million,
\(K2^{-r}/z^2\) exceeds the accumulated error by over a
million bits in both cases. With \(V>0.0562,0.0518\)
respectively, truncation and rounding give \(b=194\).

## Longer products from small factors

For the remaining cases \(w\le1911000000\) and \(r\le23\).
Work term by term. For each \(f\) remove unit exclusions
in \(D/f\) above \(2^{1000}\) at absolute density cost below
\(2^{-950}\), including rounding. There are fewer than
\(2^{31}\) such primes and \(K/d\) exceeds \(2^{160000000}\).
Use the degree 63 inclusion-exclusion polynomial for the rest.
If \(h\) forbidden primes hit, the pointwise error is bounded
by \(\binom{h}{64}\), even on multiplying by a character of
absolute value at most 1. Every divisor \(e\) here and in
the error has \(e\le2^{64000}\) and \((de,f)=1\). The mass
\(L=\sum_{p\mid D}1/p<3.89\) gives
\[
 \sum_e 1/e\le\sum_{j=0}^{64}L^j/j!<50,\qquad
 L^{64}/64!<2^{-165}.
\]
All progression lengths \(H\) are at least
\(2^{m-2-2\log_2 z-64000}-1\), allowing a relative
rounding charge below \(2^{-900}\) per progression.
The principal term has the Euler product as main term.
For \(1<f\le2^{300000000}\), direct completion already
gives the required savings below. Larger conductors use
the following differencing argument.

### Removing groups of primes

Assign each prime of \(f\) to one original integer factor
containing it. Group the assigned primes to give a coprime
factorization \(f=q_1\cdots q_l R\), with \(Tq_i\le H\).
At depth \(i\), choose independently uniform \(h_j\) in
\(1,\ldots,T\) for \(j\le i\). Put
\(s_\epsilon=\sum_{j\le i}\epsilon_j q_jh_j\) for binary
corners. Write \(a_i\) for the expected absolute sum of
\[
 \prod_\epsilon
 \chi_{f/(q_1\cdots q_i)}(A+B(t+s_\epsilon))
\]
over \(t\) with all translated indices in the starting
length-\(H\) interval, divided by \(H\). The progression
slope \(B\) is coprime to \(f\).

At fixed earlier shifts, average the sum over translations
\(q_{i+1}h\), \(1\le h\le T\), extending the summand by
zero using the interval indicator. Periodicity puts the
entire \(q_{i+1}\) character factor **outside** the average.
Apply Cauchy there using magnitude at most one and support
of size at most \(H+Tq_{i+1}\le2H\). In the square the
diagonal contributes at most \(2/T\). Group the other
terms by absolute shift difference, each with at most
\(2T\) ordered pairs. The remaining correlations have
precisely the next corner set with its translated interval.
Averaging earlier shifts and using Jensen gives
\[
 a_i^2\le 2/T+4a_{i+1}.
\]
If \(a_l\le2^{-A_0}\) with \(A_0\le\log_2 T\), reverse
induction gives \(a_0\le6\cdot2^{-A_0/2^l}\).

Completing the final interval modulo \(R\) costs \(R/H\)
plus the expected product of absolute complete local averages.
At \(p\mid R\), distinct corners give at most \(2^l/\sqrt p\)
by the Weil bound on a product of distinct linear factors.
A collision requires a nonzero ternary relation on \(q_jh_j\)
modulo \(p\), with at most \(3^l/2\) relations up to sign.
Each costs at most \(1/p+1/T\) by solving for one coordinate.
If \(R\) contains one sufficiently large prime, use that
prime alone, bounding other local averages by 1.

For smaller \(R\), replace the shifts by independent uniforms
modulo \(R\) at total variation cost at most \(lR/T\).
CRT makes the local averages independent. Each expected
local bound is now
\[
 2^l/\sqrt p+3^l/(2p).
\]
If this is at most \(p^{-\alpha}\) on the chosen primes,
then \(a_l\le R/H+lR/T+R^{-\alpha}\). All constants below
are checked with rational arithmetic in [the calculator](orbit_transcript.py).

### Explicit group choices

Here M denotes a million **bits**. A group bound refers
to the base-two logarithm of its modulus. Greedy packing
with maximum input size \(a\) and capacity \(c\) fills
every group except the last beyond \(c-a\). Primes through
\(2^b\) have at most \(2\cdot2^b+b\) bits in their product,
by iterating the central binomial estimate in [the probe analysis](probe.md).

* **Eight signs.** Use \(\log_2 z=3\text{M}\),
  \(\log_2 H\ge160\text{M}\), \(\log_2 T=28\text{M}\)
  and capacity 130M. The seven rows after row zero
  supply 14 factors of at most 83,048,230 bits each.
  If a prime has at least 16M log bits, keep its assigned
  group as \(R\), with at most 13 removals. Otherwise
  collect primes above \(2^{26}\) to reach 8M for \(R\),
  stopping below 24M. There are enough since
  \(\log_2 f>300\text{M}\). At most 11 groups remain.
  Use \(\alpha=1/14\). Either case gives
  \(a_0<2^{-276}\).
* **24 signs, \(s\le m/4\).** Use \(\log_2 z=500000\),
  \(\log_2 H\ge165032401\), \(\log_2 T=19\text{M}\)
  and capacity 146M. There are 46 factors each under
  \(m/4+24\) bits in log size, totaling below 1911M.
  Assign primes in triples of factors to make at most
  16 groups below 125M each. For a prime of at least
  8M log bits keep its group and remove at most 15.
  Otherwise if primes above \(2^{1000}\) total at least
  8M, choose \(R\) from those primes between 8M and 16M,
  repack the rest into at most 14 groups and use
  \(\alpha=12/25\).
* **Remaining 24-sign case.** Place the less than 8M
  bits of primes above \(2^{1000}\) at the beginning
  of the first removal group. For \(\log_2 f\le1750\text{M}\)
  take \(R\) from primes above \(2^{26}\) and at most
  \(2^{1000}\), reaching 18M with an overshoot below
  1,000 bits. Otherwise raise the lower threshold to
  \(2^{29}\). The primorial bound ensures sufficient
  supply in both cases. Fill the removal groups using
  the remaining primes of at most 1,000 bits each.
  At most 12 or 13 groups suffice respectively.
  Use \(\alpha=1/30\) or \(1/20\). All 24-sign cases give
  \(a_0<2^{-107}\). In the tightest case the complete
  average saves 900,000 bits before adding the two
  errors and reversing 13 Cauchy steps.

For saving \(S=276,107\) respectively, the absolute error
in units of \(K/d\), before division by the nominal cell
density, is bounded by
\[
 50(2^{-S}+2^{-900})+3L^{64}/64!+2^{-950}.
\]
The three tails cover the pointwise truncation, rounding
there and the principal Euler product. With \(V>0.030,0.034\)
and \(r\le8,23\) this gives \(b=150,73\). The latter
Selberg discrepancy contribution is below \(1.764\cdot10^{-5}\)
per attempt and is included in the table.

## Checks

Run the following on Python 3.14 with the existing project modules.

~~~sh
/usr/bin/time -l nice -n 15 python3 -B orbit_transcript.py
~~~

Direct small progressions and full-period controls matched
264 principal and 2,808 nonprincipal Walsh coefficients over
1,248 zero-free entries. Literal correlations checked 792
distinct and 216 collided corner systems and 80 Cauchy
inequalities. These check the identities and constants.
The large-range conclusions follow from the estimates above.

