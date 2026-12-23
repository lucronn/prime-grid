# Eleven shared binomial tests for roughness

Let \(Y=2^B\) with \(10,000,000\le B\le166,096,418\). An integer is
\(Y\)-rough here if all its prime factors exceed \(Y\). For the
[5,262,516 eligible labels](proth_eta_band31.md), ten random lower
indices and one random upper multiplier suffice to test roughness
simultaneously. Every rough label passes. The probability of admitting
**any** other label is below \(2^{-44}\), over the test randomness
alone. At the largest cutoff every rough label is prime.

The [replay](proth_eta_binomial.py) checks the identities and the
probability bound. Evaluating these binomial coefficients modulo the
batch product at prize size remains open. Direct computation takes
exponential space for even one coefficient. The result reduces the
number of indices one needs to query.

## A common modulus

Use \(m=332192807\), \(n_t=1+2^m(2+3t)\), \(0\le t<2^{26}\).
The eligible labels have no prime factor through \(2^{31}\).
A common prime of two inputs would divide their difference, forcing
it to divide the nonzero label difference. Thus they are pairwise
coprime. Let \(P\) be the product of any nonempty batch of them. Define
\[
 A_N(k)=(-1)^k\binom{N-1}{k},\qquad
 G=\gcd\big(P,\ (A_{rP}(k)-1)_{(r,k)\ {\rm queried}}\big).
\]
Keep \(t\) precisely when \(n_t\mid G\). The two choices of \(N\)
used below are \(P\) and an integer multiple \(rP\). We have \(Y<P\).

For any prime power \(p^e\parallel P\), set \(j=\lfloor k/p\rfloor\).
Then
\[
 A_{rP}(k)=\prod_{i=1}^k(1-rP/i)
       \equiv A_{rP/p}(j)\pmod{p^e}.                         \tag{1}
\]
The factors at multiples of \(p\) combine to the integer on the
right. Every remaining denominator is invertible modulo \(p^e\)
and each such factor equals one there. In particular, a prime \(p>k\)
always passes at its full multiplicity.

An exact deterministic version uses \(r=1\) and \(k=2^i\) for
\(32\le i\le B\). For any \(p\le Y\) dividing \(P\), take the first
index with \(p\le k\). Then \(k<2p\), and (1) gives \(1-P/p\),
which differs from 1 modulo \(p^e\). Even if the gcd keeps part of
that prime power, the corresponding \(n_t\) fails the divisibility
test. This proves the deterministic criterion.

## Skipping the intermediate indices

Set \(L=2^{22}\). Draw ten independent uniform \(k\) from
\(\{0,\ldots,Y-1\}\), each with \(r=1\). Also query \(k=Y\) with
one uniform \(r\in\{1,\ldots,2^{96}\}\). The same draws work across
batches chosen beforehand. Fix a nonrough label and one of its
prime divisors \(p\le Y\).

### When \(p\le Y/L\)

Write \(M=P/p\) and call \(j\) successful if \(A_M(j)=1\bmod p^e\).
Two successes \(j,j+h\) with \(1\le h<p\) force
\[
 \frac{\prod_{i=1}^h(j+i-M)-\prod_{i=1}^h(j+i)}{M}
                =0\pmod p .                                  \tag{2}
\]
Indeed, cross-multiply the binomial recurrence before substituting
the two successes. The numerator vanishes modulo \(p^e\), and
\(v_p(M)=e-1\). As a polynomial in \(j\) the quotient has integer
coefficients, degree \(h-1\) and leading coefficient \(-h\).
Thus in any interval of at most \(p\) consecutive indices there
are at most \(h-1\) such pairs for that shift.

There are \(D_0=\lfloor Y/p\rfloor\ge L\) full blocks of \(p\)
consecutive choices of \(k\) and possibly one partial block. Partition
the full block indices into intervals of lengths \(L\le D<2L\)
by absorbing any remainder into the final interval. Each length
is below \(p\). Divide one such interval into \(b=\lceil D/H\rceil\)
pieces of length at most \(H=200\). If \(R\) indices succeed, the
number of pairs in the same piece is at least
\((R^2/b-R)/2\) by Cauchy–Schwarz. Summing (2) for \(1\le h<H\)
therefore gives
\[
 R(R-b)\le b(H-1)(H-2).
\]
In fact \(R+1<D/100\). Otherwise \(R/D\ge a=1/100-1/L\) and
\(b/D\le c=1/H+1/L\). This contradicts
\(a(a-c)>c(H-1)(H-2)/L\), checked with rationals.
The extra one pays for the partial block even if it succeeds.
Thus a uniform \(k\) passes with probability below \(1/100\).
Ten draws give a bound of \(10^{-20}\).

### When \(Y/L<p\le Y\)

At the top index, \(1\le j=\lfloor Y/p\rfloor<L\) and
\(p>2^{B-22}>2^{96}\). If \(e=1\), the condition
\(A_{rP/p}(j)-1=0\bmod p\) is a polynomial equation of degree
\(j\) in \(r\), with nonzero leading coefficient
\((-P/p)^j/j!\). The multipliers have distinct residues, so at most
\(j\) pass. The probability is below \(2^{-74}\).

If \(e\ge2\), use \(2(e-1)\ge e\) in (1) to obtain
\[
 A_{rP/p}(j)-1\equiv -r(P/p)\sum_{i=1}^j 1/i\pmod{p^e}.
\]
The harmonic sum has denominator dividing \(D_j=\mathrm{lcm}(1,\ldots,j)\)
and positive numerator at most \(jD_j\le j4^j<p\) since
\(22+2L<B-22\). To see \(D_j\le4^j\), use
\(D_j/D_{\lceil j/2\rceil}\mid\binom{j}{\lfloor j/2\rfloor}\).
Each prime power crossing the halfway point supplies a carry in
the factorial valuation formula. The central coefficient is at most
\(2^j\) for even \(j\) and \(2^{j-1}\) for odd \(j\), when there
are two equal largest coefficients. Induction gives the bound.
Thus every multiplier rejects the label. The size restriction matters,
as \(A_{49}(42)=1\bmod49\) from the vanishing of \(H_6\bmod7\).

By a union bound the probability of any mistaken retention is below
\[
 5,262,516\,(10^{-20}+2^{-74})<5.291\cdot10^{-14}<2^{-44}.
\]
This calculation permits arbitrary dependence between labels. At
\(B=166096418\), \(Y^2>2^{m+28}>n_t\). A retained candidate would
still go through the [Proth proof and independent check](proth_eta.md).
For the smaller thresholds, composites with all factors above \(Y\)
pass by design.

## Cost and the denominator obstruction

The full product \(P\) occupies about 218.52 TB before workspace.
Splitting the list trades memory for more evaluations. Even using
one label per batch, direct integer evaluation at the top index needs
\[
 \log_2\binom{rP-1}{Y}
 \ge Y\log_2((rP-1)/Y)\ge(m+1-B)2^B .
\]
This exceeds \(2^{B+28}\) bits for \(B\le20,000,000\) and
\(2^{B+27}\) over the stated range. Computing the numerator and
inverting \(Y!\) modulo \(P\) works only when the entire batch is
rough. If \(Y!\bmod P\) were available, its gcd with \(P\) would
already identify every nonrough label by intersection with \(n_t\).
The earlier [dyadic product](proth_dyadic.md) covers primes by
central binomials with a similar evaluation problem. The
[inverse-pair moments](proth_eta_moments.md) instead separate
contributions by the size of a divisor.

There is a limitation on replacing these tests by low-degree
integer-valued polynomials. Consider a fixed finite family of
rational polynomials \(f(X)\), integral at all nonnegative integers,
using only comparisons \(f(N)=f(0)\bmod N\). Suppose this separates
rough and nonrough integers \(N>Y\) universally after sieving
through \(Z=2^{31}\). The least common multiple \(D\) of the reduced
coefficient denominators must include every prime \(Z<p\le Y\).
Otherwise choose a prime \(q>Y\) avoiding \(D\). At both \(N=q\)
and \(N=pq\), every comparison passes by invertibility of \(D\bmod N\).
Only the first input is rough. On the
other hand finite differences express each degree-\(d\) polynomial
as an integer combination of \(\binom Xj\) for \(0\le j\le d\).
Its coefficient denominators divide \(d!\). By Bertrand's postulate
the maximum degree must exceed \(Y/2\).

Even the explicit common denominator needs more than \(Y/2\) bits.
Each prime-power term in the valuation of \(\binom{Y}{Y/2}\) is at
most one, so the coefficient divides \(D_Y\). Its logarithm is at
least \(Y-\log_2(Y+1)\) in base two. Removing repeated prime powers
from \(D_Y\) costs at most \(B\sqrt Y\) bits, and removing all
primes through \(Z\) costs at most \(31Z\) more. Thus
\[
 \log_2 D\ge Y-\log_2(Y+1)-B\sqrt Y-31Z>Y/2 .
\]
These bounds concern degree and explicit representation for universal
tests of this form. A faster modular computation using the actual
progression or implicit denominators remains open.

## Checks

The replay checks 67,982 local reductions including 8,043 with
repeated prime factors, 5,950 shift bounds and 4,344 multiplier
cases. On five small Proth batches, the deterministic version and
one seeded run both kept exactly the 26 rough inputs among 48.
The small examples exercise the arithmetic outside the range of
the probability bound.

At the actual exponent, 1,025 evenly spaced records from the
[31-bit archive](proth_eta_band31.md) gave 1,025 predicted local
rejections at each of \(k=2^{31},\ldots,2^{35}\) in powers of two.
These use \(n_t\bmod p^2\) and (1) for the individual input.
The known factors make the local checks possible.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_binomial.py
~~~
