# A one-bit cyclotomic test and the cost of isolating its roots

## Protocol · 2026-12-16

Use the minus sign in [the short-input study](overlap.md),
\(N=2^m k-1\) with odd \(m\)-bit \(k\) and \(m=166096404\).
Test whether the coefficient of \(T\) in \(\Phi_N(1+T)\)
over the field with two elements is exactly the primality bit.
Check odd prime powers carefully. Also ask which roots to keep
for the preceding overlap test. For a nonidentity \(N\)-th
root of unity in characteristic zero, test whether \(1-\zeta\)
being a nonunit selects precisely the prime-power orders.

The desired operation is a single bit. A potential implementation
first obtains \(\Phi_N\), or an indicator of the desired roots
in the binary group algebra. Allow products and quotients of up
to \(2^{40}\) sparse polynomials with arbitrary exponents and
multiplicities. Test whether a factor must already reveal a
proper gcd through two of its exponents, even after cancellation
on all \(N\)-th roots. Reject this general construction as a
factor-free route if this holds for at least one million terms
per polynomial for the primitive factor. For prime-power
selection, try for at least 100,000 terms except on fewer than
\(2^{-64}\) of raw inputs. Bound the exceptional set by counting
smooth divisors in the original progression.

* Exhaust both signs for \(4\le m\le9\). Check the derivative
  against independent trial labels. Compute cyclotomic values
  and derivatives by division at one. Also build explicit
  polynomials for every odd index 3 through 511, compare
  with modular roots and classify the prime-power exceptions.
* In the binary field, test the candidate primitive projector
  \(\prod_{j=1}^{N-1}(1+X^j)\) for every odd \(N\) through 255.
  Compare to a Ramanujan sum formula and the half product.
  Test the root-count argument on all supports of up to four
  terms modulo odd \(d\) through 25, restricted to pairwise
  unit differences. Check cases where a simultaneous dilation
  has a nonunit multiplier and where the original numerator
  and denominator vanish identically on the roots.
* Price the one-bit operation with the same \(10^8\) raw block,
  trial division through \(2^{26}\), setup and retry allowances,
  full deterministic test and replay. A practical positive
  result requires the bit from the input alone. Use no empirical
  fit or earlier holdout.

## A scalar criterion

**Proved.** On the whole minus-sign interval the bit
\[
 [T]\Phi_N(1+T)\bmod2
\]
is one exactly when \(N\) is prime. A direct computation of this
bit in **2.98 seconds** per survivor would suffice for the
conditional model below. The experiment establishes a criterion
and an obstruction to constructing the full polynomial. Fast
extraction of the single bit remains open.

For every odd \(n>1\), reciprocity of \(\Phi_n\) gives
\(2\Phi_n'(1)=\varphi(n)\Phi_n(1)\). Also
\[
 \Phi_n(1)=
 \begin{cases}
 p & n=p^e,\\
 1 & n\text{ has at least two distinct prime divisors}.
 \end{cases}
\]
This follows by induction from
\(n=\prod_{d\mid n,\ d>1}\Phi_d(1)\).
Thus the requested bit is \(\varphi(n)/2\bmod2\), one exactly
for powers of a prime \(p\equiv3\bmod4\). For \(N=2^m k-1\),
even powers fail modulo eight. If \(N=u^j\) with odd \(j\ge3\),
then \((u^j+1)/(u+1)\) is odd, so \(u\ge2^m-1\) and
\(u^j>2^{2m}>N\). This proves the criterion. The same value
formula shows that for a nonidentity root of unity \(\zeta\)
of order \(d\) in characteristic zero, \(1-\zeta\) is a
nonunit precisely for prime-power \(d\). Its norm to the
rationals is \(\Phi_d(1)\).

### A product with the same bit

Work in \(\mathbb F_2[X]/(X^n-1)\) and take the unique
representative of degree below \(n\). The product
\[
 E_n(X)=\prod_{i=1}^{n-1}(1+X^i)
\]
evaluates to one on every primitive \(n\)-th root and zero on
the others. At a primitive root the product runs through all
nonidentity roots, giving \(n=1\bmod2\). Elsewhere an individual
factor vanishes. Fourier inversion on this odd-order group gives
the coefficient of \(X^j\) as a Ramanujan sum reduced modulo two,
\[
 \sum_{d\mid\gcd(j,n)} d\mu(n/d)
       \equiv 1_{\gcd(j,n)=n/\operatorname{rad} n}\pmod2 .
\]
Indeed for each \(p^e\parallel n\), the exponent in \(d\) may
be \(e-1\) or \(e\). An odd number of choices requires
\(v_p(j)=e-1\). Pairing \(j,n-j\), exactly one index in
each pair is odd. Thus \(E_n'(1)\) after reduction is
\(\varphi(\operatorname{rad}n)/2\bmod2=\varphi(n)/2\bmod2\).
Differentiating before reduction would lose this information.

There is a shorter identity. Put
\(H_n=\prod_{i=1}^{(n-1)/2}(1+X^i)\). Pair the factors at
\(i,n-i\) in \(E_n\) to get
\(H_n^2=X^{(n^2-1)/8} E_n\). Since \(E_n^2=E_n\) and
squaring permutes the exponent residues,
\[
 H_n=X^{-1/16}E_n
\]
where the exponent uses the inverse modulo \(n\). Both
literal products are still exponential in the input length.

## When can sparse products distinguish the roots?

Consider any product or quotient of at most \(2^{40}\)
nonzero Laurent polynomials over a field of characteristic
two, raised to arbitrary integer powers. Count a repeated
factor once if its multiplicity is specified. A factor
**exposes a divisor** if two of its exponents \(i,j\) have
\(1<\gcd(i-j,N)<N\). The following are necessary conditions
on composite inputs, regardless of how the factors are selected.

* If each polynomial has at most **4,051,132 terms**, representing
  \(\Phi_N\) or the primitive indicator forces some factor to
  expose a divisor.
* With at most **200,000 terms** each, separating the roots of
  nontrivial prime-power order from the other nonidentity roots
  also forces such a pair except on a set of raw inputs of
  fraction below \(2^{-65}\). This includes selecting the strata
  needed for the [permutation commutator](overlap.md).

Here representation of a zero set means the rational product
has positive vanishing order at its zeros and order zero at its
other required points. Either orientation of the separation
works. These statements allow cancellations between poles and
zeros. Computing residues of implicitly given exponents and
identifying the pair may itself be expensive. Expressions with
additions between products and direct extraction of a scalar
need other arguments.

### Many roots see the same order

Let \(\mu_d\) be the \(d\)-th roots of unity for odd \(d>1\).
For a polynomial with \(s\) terms whose exponent differences
are units modulo \(d\), choose an integer \(H\) with
\(H^{s-1}<d\). The fraction of these roots where the polynomial
vanishes is strictly below \(2/H\).

To see this, shift one exponent to zero and take the vectors of
the other exponents multiplied by \(0,1,\ldots,H^{s-1}\)
modulo \(d\). Partition each coordinate into \(H\) equal
intervals. The difference of two vectors in the same box gives
\(0<u<d\) for which all dilated exponents have representatives
of absolute value below \(d/H\). These are distinct since every
pairwise difference before dilation was a unit. For fixed
\(\eta\in\mu_d\), evaluate at \(\eta X^u\). On \(\mu_d\)
the expression is a monomial times a nonzero polynomial of
degree below \(2d/H\). For independent uniform
\(\eta,X\in\mu_d\), the element \(\eta X^u\) is uniform,
even for nonunit \(u\). Averaging proves the bound.

For each original factor \(P\) first clear negative powers by
a monomial, then let \(h\) be its minimum multiplicity across
\(\mu_N\). Use the Hasse derivative
\[
 [T^h]P(X+T)=\sum_i p_i\binom{i}{h}X^{i-h}.
\]
It vanishes exactly at the roots with multiplicity above this
minimum. Group its terms by exponent modulo \(N\). At least one
survives, and if the original exponents expose no divisor, all
distinct surviving exponent differences are units modulo \(N\).
They remain distinct units in the difference calculation for
every \(d\mid N,\ d>1\). Thus the exceptional fraction in
\(\mu_d\) for the entire product is below \(2^{41}/H\).
Off this set the vanishing order of the rational product equals
one constant, namely the signed sum of all the minima with
their multiplicities.

For \(d=N\) take \(H=2^{72}\).
Here \(72\cdot4051131<2m-1\). The exceptional fraction is
below \(2^{-31}\). The fraction \(\varphi(N)/N\) of primitive
roots exceeds \(2^{-29}\) since the \(i\)-th distinct prime is
at least \(i+1\), giving \(\varphi(N)/N\ge1/(1+\omega(N))\).
Some primitive root therefore has the constant order. For
composite \(N\), take \(d=N/p_{\min}\ge\sqrt N\) and
\(H=2^{41}\). Now \(41\cdot4051131<m-1\) and the strict
exceptional fraction is below one. Some nonprimitive root
has that same order, contradicting separation.

### Size of a prime-power stratum

For the second claim it suffices to have one prime factor
\(q>2^b,\ b=8200000\). On \(\mu_q\) choose
\(H=2^{41}+1\). Since
\((41+2^{-41}/\log2)199999<b\), the number of roots left
outside all exceptional sets exceeds \(q/(2^{41}+1)>1\).
One is a nonidentity root of prime order. Every composite in
this interval has at least two distinct prime divisors as
proved above. Its primitive roots are on the other side of
the separation, giving the contradiction.

For the supply argument write \(K=2^{m-2}\) and \(B=2^b\).
If every prime factor is at most \(B\), take successive factors
with multiplicity until the product \(u\) first exceeds \(K/B\).
Then \(u\le K\). The fraction of the whole interval divisible
by any fixed odd \(u\) is at most \(1/u+1/K\). For
\(0<\theta<1\) and \(K/B<u\le K\) this is at most
\((B^\theta+1)K^{-\theta}u^{-1+\theta}\).
Summing over all allowed divisors gives a raw fraction at most
\[
 (B^\theta+1)K^{-\theta}
     \prod_{3\le p\le B}(1-p^{-1+\theta})^{-1}.
\]
With \(\theta=6.5/b\), the [elementary Euler estimate](order.md)
through \(B\), using endpoint 0.41, bounds the product including
two by \(1.913\cdot10^{18}\). Omitting two saves at least
half. The result is below \(2.032\cdot10^{-20}<2^{-65}\).
For comparison, at \(b=6000000\) with \(4/b\) and the simpler
\(2/u\) bound one obtains \(1.861\cdot10^{-22}\), supporting
142,858 terms per factor at \(H=2^{42}\). Independent review
verified the dilation argument and suggested the stronger
cutoff. The supply bound is unconditional on the raw population.

## Controls and price

Run [python3 -B primitive.py](primitive.py). Integer division
at one agreed with the 255 explicit binary cyclotomic polynomials.
The only composite odd indices \(3\bmod4\) through 511 with
derivative bit one were 27, 243 and 343. On the minus intervals
all 53 primes and 199 composites gave the correct bit. On the
plus intervals it was always zero, including all 47 primes
among 252 inputs.

The 127 projector and half-product checks passed. All 310
normalizations with common vanishing factors passed, including
orders 2, 3, 5 and 8 for which ordinary differentiation can
fail. The root-count argument held for all 25,975 admissible
supports, including 76 where the first working dilation shared
a divisor with the root order. Apple M4, Python 3.14.6, 0.19 s
wall, 0.18 s CPU and 17.9 MiB peak RSS.

Use the same [priced block and supply bound](overlap.md).
For 5.6–6.9 million TF26 survivors, a correct bit for each
plus one independent Lucas test and another replay would
fit 365.25 days at **2.98054 seconds** per input, reserving
75 days for generation, sieving, I/O, retries and downtime.
The modeled success floor exceeds 54.09% under the stated
ordinary independent odds and unsearched-block assumption.
Recovering the complete polynomial or projector by the tested
methods cannot presently supply this operation. Retain the
355,449 T4-year TF26 model with proof and replay.
