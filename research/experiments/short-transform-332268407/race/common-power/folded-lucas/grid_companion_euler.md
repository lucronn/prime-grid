# Euler tests on shifted grid candidates

The one-label version of the [Proth interval](proth_binary_interval.md)
has \(A=L=5\). With \(m=13\), the original \(40,961\) is prime.
Replacing the final 1 by \(3^4\) gives
\[
  41,041=7\cdot11\cdot13\cdot41,\qquad
  3^{20520}=3^{102600}=1\bmod41041 .
\]
Both Euler tests pass this composite, even with every factor above the
scaled sieve limit 5. [Standalone replay](grid_companion_euler.py)

Let \(Y=2^m L^2,\ A=6j+5\mid L,\ (L,6)=1\), with odd \(m\ge3\) and
\(L^2/A<2^m\). Set \(N=Y/A+u\), where \(u=\pm3^t,\ 1\le t\le16\)
and \(|u|<2^m\). Write \(s=(3/N)\) for the Jacobi symbol. Since
\(N=1\bmod3\) and \(N=u\bmod4\), \(s=(-1)^{(u-1)/2}\).
The ordinary test compares \(R=3^{(N-1)/2}\bmod N\) with \(s\).
The common exponent variant compares
\[
   3^{Y/2+A(u-1)/2}=R^A\bmod N
\]
with the same sign. Put \(w=sR\bmod N\). Every prime has \(w=1\).
The second test accepts exactly when the multiplicative order of \(w\)
divides \(A\). It therefore accepts every ordinary pass and can accept
additional composites.

| \(m\) | \(A\) | \(L\) | \(u\) | Composite \(N\) | \(s\) | \(R\) | Order of \(w\) |
|---:|---:|---:|---:|---|---:|---:|---:|
| 13 | 5 | 5 | 81 | \(7\cdot11\cdot13\cdot41\) | 1 | 1 | 1 |
| 9 | 5 | 25 | −27 | \(7\cdot13\cdot19\cdot37\) | 1 | 1 | 1 |
| 9 | 287 | 287 | 243 | \(103\cdot1429\) | −1 | 7,209 | 7 |
| 13 | 17 | 221 | 6,561 | \(577\cdot40801\) | 1 | 13,469,489 | 17 |
| 17 | 1,469 | 1,469 | −2,187 | \(7\cdot11^2\cdot31\cdot7333\) | 1 | 187,264,925 | 13 |

The last row also has a prime original, \(192,544,769\).
The replay verifies each displayed factor by trial division. It also
enumerates all tuples satisfying these conditions through \(m=15\),
writing \(L=Az\). Among 136,460 tuples, FLINT identified 21,976 prime
instances. Six composite instances passed the ordinary test, and 19
more passed the common exponent variant. Different tuples can produce
the same \(N\). These checks concern scaled parameters.

## Restrictions on a pass

When \(s=-1\), the common exponent is odd. For each prime \(q\mid N\),
the congruence \(3^{A(N-1)/2}=-1\bmod q\) makes \(-3\) a square by
multiplying by 3. Thus \(q=1\bmod3\). Also \(u\) has square class
\(\operatorname{sgn}(u)(-1)^t=-1\) modulo \(q\). As
\(-Au=Y=2(2^{(m-1)/2}L)^2\bmod q\) and \(q\nmid L\), this forces
\((2A/q)=1\).

For an additional composite pass let \(d>1\) be the order of \(w\).
For every prime \(\ell\mid d\) with \(\ell\nmid u-1\),
\[
                 1<\gcd(w^{d/\ell}-1,N)<N .
\]
Indeed \(\ell\mid A\) and \(N=u\bmod\ell\). Some prime divisor \(q\)
of \(N\) must differ from 1 modulo \(\ell\). The order modulo \(q\)
divides both \(d\) and \(q-1\), hence divides \(d/\ell\).
The upper bound follows from the definition of \(d\). The replay checks
these restrictions for every composite pass in the enumeration.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_companion_euler.py
~~~
