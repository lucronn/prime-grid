# An exact cyclic projection with 25 fewer bits of modulus

For **every prime exponent \(p=2k+1\ge332{,}192{,}831\)**, there
exists a positive integer \(m<2^{k-26}\) such that the zero residue
of the [signed sphere polynomial](grid_inspector_mersenne_sphere.md)
modulo \(w^m-1\) is exactly its constant term. Each additional
coordinate in the residue has coefficient zero. This improves the
size-only choice \(2^{k-1}\) by a factor exceeding **33,554,432**.

The proof bounds the size of a Chinese remainder construction.
The replay instantiates a small version at \(p=1279\), computes the
first sieve at prize size, and verifies several explicit prize-size
moduli separately. It leaves the full 166-million-bit construction
implicit. The resulting cyclic projection still has exponentially
many positions. The modulus saving gives no measured speedup for
evaluating the desired parity.

[Replay](grid_inspector_mersenne_support.py) · [Sphere](grid_inspector_mersenne_sphere.md) · [Screening budget](grid_inspector_mersenne_budget.md)

## Local certificates of zero

Write \(M=2^p-1\). The desired bit is \(\tau(M)/2\bmod 2\), where
\(\tau\) counts positive divisors. A zero rules out primality.
For the other terms in residue zero, write
\[
          \xi=1+4mt,\qquad N=2^p-\xi^2,\qquad t\ne0.
\]
The coefficient vanishes for \(N\le0\) or \(3\mid\xi\).
Otherwise \(N=7\bmod24\) and its bit is \(\tau(N)/2\bmod2\)
by the sphere identity.

Suppose \(q\) is prime and \(q\parallel N\). If the bit is one,
then all other prime exponents are even by the divisor count.
Thus \(N=qy^2\), which requires \(q=7\bmod24\) and makes \(qN\)
a square. For every other class, exact valuation one suffices.
For the remaining class a single prime \(r\) with
\((qN/r)=-1\) in Legendre notation also forces the bit to zero.

## Explicit moduli

The replay checks every additional coordinate directly by reducing
powers of two modulo \(q^2\) and the witness primes. Put
\(m=f\,2^{k-1-d}\). The radius column is the largest possible
\(|t|\). In these examples it equals \(\lfloor 2^{d-1}\sqrt2/f\rfloor\).
To see why the shift by one in \(\xi\) cannot cross the boundary,
square the adjacent integer multiples of \(f\). Both squares differ
from \(2^{2d-1}\) by at least one, and \(k+1-d>2d+2\).

| p | d | f | Radius | Cleared by exact valuation | Largest q | Factor \(2^d/f\) |
|---:|---:|---:|---:|---:|---:|---:|
| 332,192,831 | 2 | 1 | 2 | 2 | 383 | 4 |
| 332,237,683 | 1 | 1 | 1 | 1 | 1,327 | 2 |
| 332,239,423 | 4 | 1 | 11 | 14 | 431 | 16 |
| 334,424,399 | 2 | 1 | 2 | 2 | 137 | 4 |
| 332,192,831 | 20 | 27,763 | 26 | 34 | 81,727 | 37.77 |
| 332,237,683 | 20 | 26,191 | 28 | 37 | 44,633 | 40.04 |
| 334,424,399 | 20 | 37,251 | 19 | 38 | 103,769 | 28.15 |

Every other nonzero t in the radius has \(3\mid\xi\).
For example at \(p=334{,}424{,}399,\ d=2,\ f=1\), the values
\(t=-1,2\) disappear modulo three. The other two, \(t=-2,1\),
have exact valuations one at 137 and 17 respectively.

For \(f=1\), the relation \(w^m-1=(w+1)^m\) over the binary field
gives a Taylor truncation of length m. For odd \(f>1\), the
projection also uses roots of \(w^f-1\) other than one.

## Uniform construction

Choose \(m\) in the interval
\[
       [(1-2^{-10})2^{k-26},\,2^{k-26}).
\]
It suffices to cover \(0<|t|\le A=23{,}800{,}000\), since
\((1023(A+1)-1)^2>2^{69}\) implies
\(4m(A+1)-1>2^k\sqrt2\).

Let \(Q\) consist of the primes through 600,000 that are 1 or 7
modulo eight. Each admits two square roots of \(2^p\) modulo q,
and each root lifts uniquely modulo \(q^2\). Let \(W\) consist of
the 39 primes \(3<r\le380\) that are 3 or 5 modulo eight.
Require \(m=0\bmod r\) on W, so \(N=M\bmod r\).
Every prime in \(Q\cup W\) is smaller than p. None divides M,
since the order of two would have to be p.

For the 6,132 primes \(q\in Q\) with \(q=7\bmod24\), the vectors
\(((q/r))_{r\in W}\) of Legendre symbols are pairwise distinct
by exhaustive comparison. At most one can match the vector of M.
Every other q in this class has a witness for all t. Further, for
each of \(q=7,31,79,103\) and every unit j modulo 1,620, the replay
finds some \(r\in W\) with \(r-1\mid1620\) and
\((q(2^j-1)/r)=-1\). Taking \(j=p\bmod1620\) excludes these four
exceptions. Thus at worst we lose one prime \(q\ge127\).
Write \(Q'\) for the usable primes.

Choose m uniformly and independently among units modulo 3 and
each \(q^2,\ q\in Q'\). These choices coexist by the Chinese
remainder theorem. For \(3\nmid t\), half the choices modulo 3
eliminate t. For \(q\nmid t\), both roots of \(2^p\) give unit
solutions for m modulo q, since \(q\nmid M\). Exactly \(q-1\)
of the q lifts of each give valuation one. The elimination
probability among the \(q(q-1)\) units is \(2/q\).
For \(q\mid t\), this prime eliminates nothing.

Set \(a_3=1/2\) and \(a_q=1-2/q\) on \(Q'\).
The expected number of survivors is bounded by
\[
  2\sum_{t=1}^A\prod_{\ell\nmid t}a_\ell
  \ \le\ 2A\prod_\ell\bigl(a_\ell+(1-a_\ell)/\ell\bigr)
  \ =\ \frac{4A}{3}\prod_{q\in Q'}(1-2/q+2/q^2).
\]
Indeed, expand the product of
\(a_\ell+(1-a_\ell)[\ell\mid t]\) and use
\(\lfloor A/e\rfloor\le A/e\) for each squarefree divisor e
in the expansion. All terms are nonnegative. Omitting 127
maximizes the bound under the possible exception above.
Rounding the product upwards to multiples of \(2^{-80}\)
after every multiplication and taking the final integer floor
gives a choice with **at most 5,425,994 survivors**.

## Completing the congruences

Use distinct primes \(q=17,23\bmod24\) in \((2^{25},2^{29}]\),
one for each survivor. Exact counts are

| Upper bound | 17 modulo 24 | 23 modulo 24 |
|---:|---:|---:|
| \(2^{25}\) | 258,058 | 258,041 |
| \(2^{29}\) | 3,524,561 | 3,524,309 |

This gives 6,532,771 available primes. The replay counts integers
above one in each reduced residue class through every distinct
floor quotient of the bound. For each prime q from 5 through the
square root, it removes integers of least prime factor q from
counts through \(x\ge q^2\). The subtraction for residue b uses
the old counts in class \(bq\bmod24\) through
\(\lfloor x/q\rfloor\) minus those through \(q-1\), since
\(q^{-1}=q\bmod24\). Direct prime lists check three smaller limits.

For each assigned t and q take a square root x of \(2^p\bmod q\)
and impose \(m=(x-1)/(4t)\bmod q\). The denominator is a unit
because \(0<|t|\le A<q\). The combined period B satisfies
\[
       \log_2 B < 887{,}471 + 29R
                    \le 158{,}241{,}297,
\]
where R counts survivors and the first bound sums the bit lengths
of 3, the witness primes and two copies of every prime in Q.

Write the solutions as \(m=m_*+Bz\). At each assigned prime q,
the derivative \(-8t(1+4mt)\) of N in m is nonzero modulo q,
and B contains q exactly once. Hence just one class of z modulo q
would make \(q^2\mid N\). Among \(R+1\) consecutive z each prime
excludes at most one, since \(R<q\). The interval for m has width
\(2^{k-36}\ge2^{166096379}>(R+2)B\), so a valid m exists.

## Checks

At \(p=332{,}192{,}831\), setting m to one modulo 3 and every
\(q^2\) in the small sieve, and zero on W, leaves **5,339,957**
of the 47,600,000 nonzero indices. This explicit first stage
uses all the primes in Q. The full period bound becomes
155,746,224 bits. The replay records the exact survivor mask digest.

At \(p=1279\), a smaller construction starts with \(|t|\le12\),
uses the primes in Q through 31, and assigns ten additional primes.
The replay builds the actual modulus and checks exact valuations
from the full integers. Separately the signed sphere walk through
\(k=14\) agrees at all 40 certified projections in the tested
panel. In 192 unprotected cases the projected bit differs from
the constant term.
