# One linear list of inverse coefficients for the total Mersenne screen

For odd \(p\ge3\), put \(r=(p-3)/2,\ N=4^r,\ M=2^p-1\)
and \(k_j=(4^j-1)/3\). Use the [shared inverse table](grid_inspector_mersenne_bins.md#sharing-one-inverse-across-all-exponents-and-levels)
defined by \(Q(X)=X B(X)^8,\ \Delta(Q(X))=X\) over the binary field.
Either \(e=1\) or \(e=2\) gives the complete parity in one sum.
\[
 \boxed{\displaystyle
 \frac{\tau(M)}2\bmod2=\bigoplus_{j=0}^r B_{N-1-e k_j}.}
\]
At \(p=332192831\) each list has 166,096,415 positions. The
first tap vanishes for \(p\ge5\). This avoids building the
individual trace polynomials and touching every intermediate
coefficient to sum the levels. Computing the selected entries of B
cheaply remains open. A dense B table would require \(2^{332192828}\)
bits at this p. A zero rejects the candidate. A one can include
composites with a square divisor.

The same two filters cover a whole progression before the inverse
lookup. Any sum of powers of \(\Delta\) agreeing throughout that
progression up to the displayed M needs at least **92,662,847**
terms. This lower bound allows different methods to exploit just
the Mersenne endpoints. [Replay](grid_inspector_mersenne_cubic.py)

## From the merged product to level three

Define
\[
 E(q)=\prod_{n\ge1}(1+q^n),\qquad \Delta=qE(q)^{24},\qquad
 Z=\frac{E(q)^3}{E(q^3)},\quad Y=Z+1.
\]
For a primitive cube root \(\omega\), the Jacobi triple product gives
\[
 \sum_{a\in\mathbf Z}\omega^a q^{a^2}
 =E(q^2)\prod_{i>0,\ i\ {\rm odd}}
                 \frac{1+q^{3i}}{1+q^i}
 =Z .
\]
Indeed \((1+\omega x)(1+\omega^2 x)=(1+x^3)/(1+x)\)
and \(E(q^2)=E(q)^2\). Joining the terms with indices a and
\(-a\) gives \(Y=\sum_{a>0,\ 3\nmid a}q^{a^2}\), supported
at one modulo three. Hence
\[
 A=Z+Z^4=\sum_{\substack{a>0\\ \gcd(a,6)=1}}q^{a^2}
       =qE(q^3)^8,\qquad
 \Delta=A Z^8,\qquad \Delta(q^3)=A^3 .
\]
The expression for A follows from Euler's pentagonal series,
since \((6i-1)^2=1+24i(3i-1)/2\).

The [merged product](grid_inspector_mersenne_total.md) is
\(F=E(q)^3 E(q^3)^5=Z E(q^3)^6\). Its odd part is precisely
\(A E(q^3)^6=q E(q^6)^7\). This recovers the
[earlier seventh-power test](principal_eta_seven.md) and gives
\[
       [q^{6l+1}]F=[q^l]E(q)^7=[q^{24l+7}]A^7 .
\]
These identities hold for every \(l\ge0\). In particular
\(l=k_r\) gives the requested parity.

## Keeping only the desired residue

Let \(U(X)=\sum_{j\ge0}X^{k_j}\). This is the unique power series
with \(U=1+XU^4\), since \(k_{j+1}=4k_j+1\).
The equation \(\Delta=Z^9(1+Z^3)\) proves \(U(\Delta)=Z^{-3}\).
Consequently
\[
 \Delta^7 U(\Delta)^{8e}=A^7 Z^{56-24e}
 =
 \begin{cases}
      A^7(1+Y^{32}) & e=1,\\
      A^7(1+Y^8) & e=2 .
 \end{cases}
\]
The two extra summands are supported entirely at 15 modulo 24,
because A is supported at one modulo 24 and Y at one modulo three.
Thus both series have exactly the required coefficients at seven
modulo 24. The identity uses this projection, and the full series
are different.

Now \(q=\Delta B(\Delta)^8\), so multiplying the last display
by q gives \((\Delta B(\Delta)U(\Delta)^e)^8\).
Taking the coefficient at \(2^p\) leaves index N after Frobenius.
For every power series G,
\([q^{2^m}]G(\Delta)=[X^{2^m}]G(X)\).
Indeed the even section commutes with substitution of \(\Delta\),
since odd powers have only odd exponents and even powers are squares.
At the linear term \(\Delta\) starts with q.
This gives \([X^{N-1}]B(X)U(X)^e\), exactly the stated taps.

The term at \(j=0\) is \([q^M]\Delta^7\).
For \(p\ge5\), the [second-level formula](grid_inspector_mersenne_modular.md)
counts pairs with one divisor five modulo eight. To see the pair
condition, the even half-cost calculation in the
[split identity](grid_inspector_mersenne_total.md#independent-check-of-the-individual-levels)
applies also at \(T=4\). Its positive odd inputs give
\(d=4a+1,\ e'=4b-1\). At every prime divisor of M, the order of
two divides p and is odd. Thus two is a quadratic residue and each
prime divisor is one or minus one modulo eight. Products preserve
these two classes, excluding d.

## How sparse can an entire progression be?

Suppose a binary polynomial in \(\Delta\) agrees with the desired
parity at all \(24l+7\le8N-1\). Since \(\Delta\) has exponents
one modulo eight, keep just the powers \(7+8i,\ 0\le i<N\).
Let their index set be S. The following bound applies even when
choosing a new polynomial at each length.
\[
                             12^{|S|}>(11N-5)/6 .
\]

For a single such term factor out \(A^7\) and take the eighth
root of what remains. In the variable Y this is
\[
            (1+Y)^7\Delta^i=Y^i(1+Y^3)^i(1+Y)^{7+8i}.
\]
Let \(H_i\) be this polynomial with only the multiples of three
retained as exponents. This projection keeps exactly the needed
class after the eighth power and multiplication by \(A^7\).
The unprojected degree is \(12i+7\) and its next coefficient is
one since \(7+8i\) is odd. Thus \(H_i\) has degree \(12i+6\)
and order at least i.

The residual \(1+\sum_{i\in S}H_i\) must vanish through degree
\(N-1\) in Y. Otherwise its first nonzero power d gives a wrong
coefficient at \(7+8d\), since Y and A have order one.
The first selected i must be zero. A prefix ending at i has a
nonzero residual of exact degree \(12i+6\), by strict increase
of the degrees. Each next selected index is therefore at most
\(12i+6\) if \(12i+6<N\), and otherwise is already below N.
After s terms the largest index is at most
\(6(12^{s-1}-1)/11\), while its degree \(12i+6\) must be at
least N. Rearranging gives the bound.

## Verification

The replay checked the two projected sums on 4,096 consecutive
indices, with 1,397 ones. The excluded class at 15 modulo 24
contained 835 and 850 extra terms, respectively. Both lookup
formulas matched direct pair counts at all 11 odd exponents from
3 through 23. Restoring the final substitution of \(\Delta\)
also matched 595 dilated indices \(h2^p-1=7\bmod24\), with
237 ones. Exhaustive checks of smaller supports confirmed the
following minima for the entire progression.

| N | Required coefficients | Minimum powers |
|---:|---:|---:|
| 4 | 2 | 2 |
| 16 | 6 | 3 |
| 64 | 22 | 4 |
| 256 | 86 | 5 |

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_inspector_mersenne_cubic.py
~~~
