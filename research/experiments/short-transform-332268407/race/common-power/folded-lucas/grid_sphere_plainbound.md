# A uniform error bound for the ordinary mark

For a fresh uniform draw in the [ternary wheel](grid_sphere_plain.md),
the probability that any of its **8,388,608** labels is a prime
times a nontrivial square is below **\(3.1\cdot10^{-8}\)**.
This bounds every discrepancy between ordinary mark parity and
primality on the grid, including all adaptively chosen queries.
The proof uses no assumption on prime density among the labels.
[Finite checks](grid_sphere_plain.py)

## Counts and ranges

Use \(Q,W,L,R,Y,c,T,H,A\) from the
[construction](grid_sphere_plain.md#geometry-and-common-residues).
The \(HA\) pairs \((c,T)\) are equally likely. Put
\[
       X=Q^3,\qquad B=2^{59000000},\qquad
       Z=2^{30000000},\qquad U=2^{80}.
\]
The bounds used below are
\[
 2^{110730964}<Q<2^{110730965},\quad W>2^{48402917},
 \quad A>2^{62000000},\quad H>2^{55000000},\quad X/2^{28}<N_i<X .
\]
For fixed c and i, the A consecutive choices of the free index v
give an arithmetic progression of candidate values with step
\(72WQ^2\), a unit at every prime beyond Y. Thus for any modulus d
supported on primes beyond Y the probability of divisibility is
\(1/d\) with absolute error at most \(1/A\).

## Large square multipliers across all positions

Suppose \(N_i=p u^2,\ u>B\), with p prime. The pair \((p,u)\)
determines j because \(N_i=-1-4Qj\bmod Q^2\), and all allowed j
lie in \((-Q/2,Q/2)\). It then determines c by reduction modulo L,
since c is in one fixed interval shorter than L. This fixes i and
T uniquely. One count covers every i at once.

For \(B<u\le Q\), the multiplier u is coprime to QW.
The candidate has a fixed residue modulo QW by (1) and
\(N_i=-1\bmod Q\). Thus p lies in one residue class modulo QW,
giving at most \(1+X/(QWu^2)\) choices. Their sum is bounded by
\(Q+X/(QWB)\).

For \(u>Q\) we have \(p<Q\), and \(pu^2=-1\bmod Q\) has
at most two solutions modulo Q since p and u are units at three.
There are at most
\[
         \sum_{n\le Q} 2\big(1+\sqrt{X/n}/Q\big)\le6Q
\]
pairs in this case, allowing all integers in place of primes.
The combined probability is at most
\[
        \frac{7Q+X/(QWB)}{HA}<2^{-2000000}.                     \tag{1}
\]

## Shorter multipliers at one position

Fix c and i. For \(1<u\le B\) the distinguished prime
\(p=N_i/u^2\) exceeds Z by the size bounds. Each prime divisor
\(\ell\mid u\) exceeds Y. If \(U<\ell\le B\), summing the simple
probabilities of \(\ell^2\mid N_i\) costs at most
\(1/U+B/A\) by comparison with the sum of all inverse squares
above U.

Write \(S_2=\sum_{\ell>Y,\ \ell\ {\rm prime}}1/\ell^2\).
By partial summation, the
[Rosser–Schoenfeld upper bound for the prime count](https://doi.org/10.1215/ijm/1255631807)
and the exact \(\pi(Y)=2063689\),
\[
 S_2\le\frac{2\cdot1.25506}{Y\log Y}-\frac{\pi(Y)}{Y^2}
           <2.485\cdot10^{-9}.                                  \tag{2}
\]
The replay checks the prime count with an odd sieve and a separate
quotient sieve.

Now suppose \(Y<\ell\le U\) divides u. If a distinct prime
\(Y<r\le Z\) divides the label then \(r^2\) divides it since
\(p>Z\). Summing \(\ell^2r^2\) divisibility over these pairs costs
at most \(S_2^2+UZ/A\). It remains to bound \(\ell^2\mid N_i\)
with every such other prime absent.

### An upper sieve with explicit error

For this one \(\ell\), let \(\mathcal D\) consist of the squarefree
integers \(d\le Z\) coprime to \(6W\ell\), including 1. Put
\[
 G=\sum_{d\in\mathcal D}\frac1{\varphi(d)},\qquad
 \lambda_d=\frac{\mu(d)d}{\varphi(d)G}
    \sum_{\substack{h\in\mathcal D,\ h\le Z/d\\(h,d)=1}}
       \frac1{\varphi(h)} .
\]
Here \(\mu(d)\) is the Möbius function. We have \(\lambda_1=1\)
and \(|\lambda_d|\le1\), since multiplying each h in the inner sum
by all divisors of d gives distinct elements of \(\mathcal D\)
and multiplies that sum by \(d/\varphi(d)\).

When no other prime in the indicated range divides the label, the
divisor sum of the weights is one. Its square is nonnegative on all
other labels. Multiplying by the \(\ell^2\) indicator and expanding
therefore bounds the probability by
\[
 \frac1{\ell^2}\sum_{d,e\in\mathcal D}
        \frac{\lambda_d\lambda_e}{\operatorname{lcm}(d,e)}
       +\frac{Z^2}{A}
     = \frac1{\ell^2 G}+\frac{Z^2}{A}.
\]
Indeed \(\gcd(d,e)=\sum_{r\mid d,e}\varphi(r)\) diagonalizes the sum.
Möbius inversion gives
\(\sum_{d\in\mathcal D,\ r\mid d}\lambda_d/d
   =\mu(r)/(\varphi(r)G)\) for \(r\in\mathcal D\).

Group the integers through Z by the product d of their distinct
prime factors outside \(6W\ell\). For each d extend its harmonic
sum to all numbers with this same outside support. Summing the
geometric series of reciprocal powers gives
\[
 \log Z \le \sum_{n\le Z}1/n
    \le \left(\prod_{r\le Y,\ r\ {\rm prime}}\frac r{r-1}\right)
       \frac{\ell}{\ell-1}G .
\]
Using the finite product bound from the main note yields
\[
  1/G \le \rho=
  \frac{30.86403531\,Y}{(Y-1)\log Z}<1.485\cdot10^{-6}.
\]

## Combined bound

Summing over the primes through U and including the preceding cases
bounds the probability at this position for \(1<u\le B\) by
\[
 S_2\rho+S_2^2+\frac1U+\frac{B+UZ+UZ^2}{A}
            < S_2\rho+S_2^2+2^{-79}.
\]
This bound holds for every c. A union bound over positions, then
adding (1), gives
\[
 2^{23}(S_2\rho+S_2^2+2^{-79})+2^{-2000000}
                 <3.1\cdot10^{-8}.
\]
The replay uses the unrounded right side of (2) and the directed
upper estimate for the wheel product. The result permits composite
labels and even representation counts. Only a composite with odd
ordinary parity could misdirect a query.
