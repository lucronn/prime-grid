# Two signed coordinates and a ternary screen

For \(n=24k+17\), all the integer coefficients from the
[rotations](proth_eta_rotation.md), including their divisibility
corrections, reduce to two integers \(A,B\). Modulo 3 these give
one test computable from the product of two Euler series. The test
kept all 2,657 primes and 1,009 of 7,343 composites in the first
10,000 inputs. Computing the coefficient cheaply at prize size
remains open. [Replay](proth_eta_signed.py)

## Exact signed rotation formula

For each positive representation \(n=x^2+v^2\) with \(x\) odd, choose
the signs making \(x=v=1\bmod3\). Both coordinates are units modulo
3, and \(4\mid v\). Put
\[
 (A,B)=\sum (-1)^{v/4}(x,v),\qquad
 \Theta(n)=2\sum (-1)^{v/4}.
\]
At a prime, \(A^2+B^2=n\). At every input \(2A=2B=\Theta(n)\bmod3\).

As in the [original series](proth_eta.md), write
\(E_j=\prod_{d\ge1}(1-q^{jd})\). Set
\(g(N)=[q^{(N-37)/24}]E_1 E_{12}^3\), zero at nonintegral or
negative indices. For a prime \(\ell=5\bmod24\), write
\(\ell=c^2+e^2\) with \(c\) odd and \(c=e=1\bmod3\). Then
\[
 H_\ell=g(\ell n)-\ell g(n/\ell),\qquad
 6H_\ell=(-1)^{(2c-e)/4-1}(cB-eA).
\]
In particular \((c,e)=(1,-2),(-5,-2)\) give
\[
 B=H_5+H_{29},\qquad 2A=5H_5-H_{29}.
\]

Indeed take \(U=cx+ev,\ W=cv-ex\), so \(U=-1\bmod3\) and
\(b=W/6\) is an odd integer. The corresponding term of \(g\) is
\((-1)^{j+(b-1)/2}b\) with \(j=(1+U)/6\), invariant under negating
\(b\). Its sign exponent is \((2U+W-4)/12\). Modulo 2 this is
\((2c-e)/4-1+v/4\) since \(2c-e\) is divisible by four.
The [rotation bijection](proth_eta_rotation.md) counts every such
term once, with one extra copy for \(\ell\mid U,W\). In that case
write \(U=\ell U',\ b=\ell b'\). The smaller term at \(n/\ell\)
uses \(j'=(1-U')/6\), and the sign exponents differ by
\((\ell+1)U'/6+(\ell-1)b'/2\), odd. Thus the extra copy contributes
\(-\ell\) times the smaller term.

The three directly indexed series over the integers are
\[
\begin{aligned}
 \sum_{k\ge0} A q^k&=-E_1^5 E_{12}^2/(E_2E_4E_6),\\
 \sum_{k\ge0} (B/4)q^k&=-E_3^2 E_4^5/(E_1E_2E_6),\\
 \sum_{k\ge0} \tfrac12\Theta(24k+17)q^k
 &=-E_2^2 E_3^2 E_{12}^2/(E_1 E_4 E_6^2).
\end{aligned}
\]
For the derivation, use \(x=1-6j,\ v=4(3i+1)\). The extra sign
is \(-(-1)^i\), so the even-coordinate factors from the original
series undergo \(z\mapsto-q^2\) and an overall negation.
The triple product gives
\(\sum_i(-1)^i q^{6i^2+4i}=E_2 E_{12}^2/(E_4E_6)\).
For the weighted factor use \(E(-q^2)=E_4^3/(E_2E_8)\) in
\(E(z)^2E(z^4)^2/E(z^2)\), where \(E(z)=\prod_{d\ge1}(1-z^d)\).

## One coefficient and its exact support

For every \(n=8r+1\), extend \(\Theta\) by summing \(i^{b/2}\) over
\(a+ib\) of norm \(n\) with \(a=1\bmod4\). Here \(i^2=-1\) and
\(4\mid b\). At \(17\bmod24\) this agrees with the earlier definition
since \(b\) can take both signs. With \(a^2=1+8j(j+1)/2\) for a unique
\(j\ge0\) and \(b=4u\) for \(u\in\mathbb Z\), the triple product gives
\[
 \sum_{r\ge0}\Theta(8r+1)q^r
 =\left(\sum_{j\ge0}q^{j(j+1)/2}\right)
  \left(\sum_{u\in\mathbb Z}(-1)^u q^{2u^2}\right)
 =\frac{E_2^4}{E_1 E_4}=E(-q)E(q^2).
\]
Thus \(\Theta(n)=(-1)^r[q^r]E_1 E_2\). At prize size
\(r=2^{332192804}(2+3t)\) is even.

The Gaussian sum definition extends multiplicatively to every
odd norm, since the generator with real part \(1\bmod4\) and
even imaginary part is unique up to the ideal, and \(i^{b/2}\)
multiplies under this choice. In fact the imaginary part of a
product is congruent to the sum of the imaginary parts modulo 8.
At split primes the contributions at exponent \(e\) sum over all
\(e+1\) distributions between conjugate factors. At inert primes
only even exponents occur. For each \(p^e\parallel n\) this gives

| \(p\bmod8\) | Local factor |
|---|---|
| 1 | \((e+1)(-1)^{eb/4}\) with \(p=a^2+b^2,\ a\) odd |
| 5 | Zero at odd \(e\), otherwise \((-1)^{e/2}\) |
| 3 or 7 | Zero at odd \(e\), otherwise 1 |

Consequently \(\Theta(n)\ne0\bmod3\) precisely when every prime
outside \(1\bmod8\) occurs to even exponent and each remaining
exponent avoids \(2\bmod3\). On squarefree inputs the condition
reduces to **every prime divisor equals 1 modulo 8**.

The replay compared all three series with integer points, checked
the two-Euler-product formula and factored all 10,000 numbers.
It also checked 25,120 signed rotations using seven auxiliary
primes, including 1,035 nonzero corrections. It took about
0.13 CPU seconds on a low-priority Mac process.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_signed.py
~~~
