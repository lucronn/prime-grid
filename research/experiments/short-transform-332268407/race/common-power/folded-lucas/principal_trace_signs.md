# Skipping Lucas steps with shifted Jacobi signs

For each of \(p=332268407,337223773\) and \(N=2^p-1\), choose a
random legal Lucas seed. Inspect any fixed catalogue of up to 3,000
shifted traces through depth 3,000. The probability of **any nonunit
is below 12.5%**. This bound uses the actual exponents and requires
no assumptions about the sizes or distribution of the unknown factors.

If N has a prime factor of odd multiplicity at least \(2^{10000}\),
the nonunit bound tightens to **3.13%**. After conditioning on unit
outputs and legal seeds, the Jacobi signs lie within \(2^{-485}\) total
variation of an explicit simulation from fair bits and algebraic
relations. The simulation covers deliberately dependent shifts. A
proper gcd in the preprocessing itself gives a factor immediately.

[Replay](principal_trace_signs.py) · [Earlier power observations](principal_power_signs.md)

## Seed and observations

Set \(F(X)=X^2-2\). Draw X uniformly modulo N subject to
\[
 (X+2\mid N)=-1,\qquad (X-2\mid N)=1
\]
in Jacobi notation. At a prime N these are valid Lucas–Lehmer seeds.
Indeed \(z+z^{-1}=X\) defines conjugates over the quadratic extension,
so \(z^N=z^{-1}\). Then
\[
 (X+2)^{(N-1)/2}=(z+1)^{N-1} z^{-(N-1)/2}
 =z^{-(N+1)/2}=-1 .
\]
Thus z has order \(2^p\), and \(F^{p-2}(X)=0\), with superscripts on
F denoting iteration. The conventional seed 4 satisfies the signs.
The statistical results below need random X. The fixed seed, the raw
seed as a predictor input, and offsets constructed from X require
separate arguments.

A probe \((i,a)\) observes the Jacobi sign of \(F^i(X)-a\).
Include both seed probes. A nonunit gives a gcd, possibly N. Count
every such case as potentially useful. Offsets may depend on N.
Any subset or adaptive reading order within a fixed catalogue is
allowed. The distributional statement describes the full catalogue
conditional on all its entries being units.

## All sign relations by index descent

For each target test \(\gcd(N,a\pm2)\). For each pair \(i\ge j\) test
\[
 \gcd\bigl(N,F^{i-j}(b)-a\bigr)
\]
for \((i,a),(j,b)\). Stop upon finding any proper factor. Otherwise
every prime divisor of N has the same critical targets and the same
pairwise containment tests. Merge duplicate nodes.

At depth i positive, \(F^i+2\) is a square, and \(F^i-2\) is
\((X-2)(X+2)\) times a square, by induction. Replace these probes
by their known signs on units. Over the algebraic closure of each
odd prime field, every remaining depth-i polynomial has \(2^i\)
distinct roots. A repeated root would have encountered zero before
step i, then passed to −2 and 2. The two seed polynomials are linear.

Two remaining root sets are either disjoint or nested. For \(i\ge j\),
the roots at \((j,b)\) lie inside those at \((i,a)\) exactly when
\(F^{i-j}(b)=a\). For each node sum the root counts of its maximal
strict subnodes. If the sum equals its size, the monic polynomial is
exactly their product in every local field, so its sign is determined
by their signs. Retain every other node. Every retained node has a
root outside its proper subnodes. In a nonempty product of retained
polynomials, choose a maximal selected node. Its private root occurs
once. This proves independence modulo squares for every local field.

The simulation sets the two seed signs as prescribed, chooses all
other retained signs independently and uniformly, and obtains every
discarded sign by the product rule. It uses the offset orbits, with
no dependence on X. Knowing the simulation law does not predict the
actual signs for an individual X.

## Accuracy of the simulation

Suppose a prime \(q\ge 2^{10000}\) divides N to odd multiplicity. At
q, take an unrestricted uniform seed and replace each zero of a retained
probe by an independent fair sign. For every nonempty product of the
retained signs, averaging the coins gives the normalized character sum
of the corresponding polynomial. Its degree is at most
\(D=3002\cdot 2^{3000}\) and the private root precludes a square.
The quadratic Weil bound gives absolute bias at most
\((D-1)/\sqrt q\). By Parseval and Cauchy–Schwarz, total variation
from fair bits is at most \(2^{1500}(D-1)/\sqrt q\).

Conditioning on units at q increases the bound by at most \(D/q\),
by the root count for all probes. Other prime-power components are
independent by CRT, even when conditioned on all their local probes
being units. Their contribution merely multiplies the retained signs
by an independent sign vector. The fair law is invariant under this
operation. Finally condition on the two seed signs, which have ideal
probability \(1/4\). The triangle inequality allows a factor of eight.
The resulting bound is below \(2^{-485}\). A prime and a composite
with this large-factor property thus share a simple sign model after
accounting for their respective public offset relations.

## Nonunit bound at the two target exponents

For \(q\mid N\) prime, the order of 2 modulo q is p. Hence
\(q=1\bmod 2p\) and 2 is a square modulo q. Write \(q=2^s h+\delta\)
with \(\delta\in\{1,-1\}\), h odd and \(s\ge3\). For any target a,
the number of roots of \(F^i(X)=a\) in the prime field is at most
\[
 \gcd(2^i,q-1)+\gcd(2^i,q+1)\le 2^{\min(s,3000)}+2 .
\]
Indeed every X is the trace of a unit z from the group of order
\(q-1\) or the norm-one group of order \(q+1\). In each group fix
one root w of \(w+w^{-1}=a\) if it exists. Inverting z if necessary
makes \(z^{2^i}=w\), giving the stated upper bound for distinct X.

At each s and sign, \(h=h_0+2pk\) for \(k\ge0\), where \(h_0=p\) for
the positive sign and the least positive odd representative of
\(2^{1-s}\bmod p\) for the negative sign. For \(3\le s\le3060\)
enumerate \(k<\lceil300000/(s+26)\rceil\). Strike q divisible by
any odd prime below 1,024. All candidate q here exceed 1,024 by
their progression. For every surviving \(k=0\), direct modular
powering rules out \(2^p=1\bmod q\). Charge every other surviving
position the root bound divided by q, rounded up in units of
\(2^{-64}\), even if the position is composite or fails divisibility.

| p | Positions | Sieve survivors | Direct exclusions at k = 0 | Sum in units of \(2^{-64}\) |
|---:|---:|---:|---:|---:|
| 332,268,407 | 2,813,936 | 454,748 | 671 | 153,137,503,493,614 |
| 337,223,773 | 2,813,936 | 453,908 | 827 | 150,661,046,077,572 |

In each unenumerated tail at these s, the contribution of a prime
divisor is bounded by
\[
 \frac{2^s+2}{q}\le\frac5{8pk}\le
 \frac{5(s+26)}{8p\cdot300000}.
\]
Here \(q\ge2^s 2pk>2^{s+26}\). Since the sum of \(\log_2 q\)
over distinct prime divisors is below p, the **combined** tails
cost at most \(5/(8\cdot300000)\) per probe. For \(s>3060\) there
are fewer than \(p/3060\) prime divisors, each contributing at most
\((2^{3000}+2)/2^{3060}\). A union bound over 3,002 probes gives
unconditional probabilities 0.031176 and 0.030773 rounded upward.

For seed conditioning, some q occurs to odd multiplicity because
\(N=7\bmod8\). Fix all other components avoiding the two seed zeros.
Any prescribed local pair of signs at q has probability within
\(5/(4q)\) of \(1/4\), by expanding the two indicators, using
\(\sum_x (x^2-4\mid q)=-1\), and removing \(x=\pm2\).
The sum of reciprocal prime divisors is below
\((1+\log p)/(2p)<11/p\), by the progression \(1\bmod 2p\).
Thus the probability of valid seed signs exceeds
\((1-22/p)(1-5/(2p))/4\). Dividing the unconditional bounds by this
lower bound gives 0.124703 and 0.123091 rounded upward.

If the chosen q is at least \(2^{10000}\), charge at most \(D/q\)
for any local zero there. A zero elsewhere is independent of the
component at q, where matching the seed signs contributes at most
\((1+5/q)/4\). The same denominator gives the tighter 3.13% bound.

## Replay

FLINT polynomial factorization checked 2,759 nodes with total rank
2,102 across small fields. An explicit two-factor example reproduced
the same rank at both primes and a perturbed offset exposed a proper
factor. Direct enumeration verified 2,796 local root counts and
34,858 complete prime-seed Lucas evaluations. The full replay used
about one low-priority CPU second.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B principal_trace_signs.py
~~~
