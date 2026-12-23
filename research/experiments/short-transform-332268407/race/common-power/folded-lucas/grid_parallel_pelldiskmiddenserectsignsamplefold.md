# A parity count and a failed compression by ternary bands

I tested whether a single parity calculation could replace the long
power on the [paired grid](grid_parallel_pelldiskmiddenserectsignsample.md). The exact expression below
matched all **60 small controls**, including nine primes. Compressing
its input by splitting into equal bands and overlaying positions modulo
powers of three loses information. On the full grid, every such table
in the range below is determined by one of just **261 small residue
classes** for the specified choice of character. The largest holds
586,098 open labels.

Two small examples show the failure directly. The prime 530,713
and the composite 387,440,173 give identical input tables for all
15 tested combinations of band and period. The result rules out using
those tables alone as a general prime test. It leaves open evaluation
that tracks the size of intermediate products.

[Replay](grid_parallel_pelldiskmiddenserectsignsamplefold.py) ·
[Earlier square dilations](proth_divisor_dilation.md) ·
[Three-position count on another family](grid_parallel_pelldiskmiddenserectsignlocate.md)

## Exact count by parity

Write \(D=3^{14}, M=6D=2\cdot3^{15}, B=3sq,\ U=\pm B^D\) and
\(N=U^2+U+1\). Every prime divisor of a surviving N is one modulo M
and exceeds \(L=2^{44}\). For each N choose the first prime
\(\ell\ge5\) such that N is a nonsquare modulo \(\ell\).
The [mask](grid_parallel_pelldiskmiddenserectsignsample.bits) required 22 choices, all at most 97.
The replay checks the condition by using the signed B modulo
\(4\ell\), since D is odd.

Use binary coefficients with basis elements \([d]\) multiplying by
\([a][b]=[ab]\). Put \(w(d)=1\) for a nonsquare modulo \(\ell\),
zero otherwise. Let \(\mathcal D\) contain 1 and all
\(L<d\le N,\ d=1\bmod M\). Define
\[
 Z=\sum_{d\in\mathcal D}[d],\qquad
 W=\sum_{d\in\mathcal D} w(d)[d],\qquad
 H=W\prod_{j=0}^{22} Z^{2^j}.
\]
The exponent sum is \(2^{23}-1\). In characteristic two, raising
to \(2^j\) simply replaces each \([d]\) by \([d^{2^j}]\).
Since \(B<2^{36}\) and \(N<2^{72D+1}<L^{2^{23}}\),
\(Z^{2^{23}}\) agrees with \([1]\) through index N. Thus H gives
the quotient \(W/Z\) up to N.

On the divisors of N, Z contains every divisor and the binary
weight w is completely additive by multiplicativity of the Legendre
symbol. Hence H has coefficient \(w(p)\) at prime powers \(p^a\)
and zero elsewhere on these divisors. Indeed multiplying this
proposed answer by Z gives coefficient
\(\sum_{p^a\mid d,\ a\ge1}w(p)=w(d)\) at every \(d\mid N\).
This argument does not require the set of all integers one modulo M
to have unique factorization within that set.

If \(N=p^e\), then \(e\) is odd since \(w(N)=1\).
We have \(e<2^{29}\), so \(\nu_3(e)\le18\).
By lifting the exponent,
\[
 \nu_3(p-1)=\nu_3(N-1)-\nu_3(e)\ge D-18.
\]
Consequently \(e\le45\) since
\(46(D-18)\log_2(3)>72D+1\), using \(3^{12}>2^{19}\).
For a series F write \(F^{[a]}\) for the substitution
\([d]\mapsto[d^a]\). The desired bit is the coefficient at N of
\[
             \sum_{\substack{1\le a\le45\\
                     a\text{ odd and squarefree}}} H^{[a]}.
\]
These 19 terms count squarefree divisors of e modulo two at a prime
power, giving one just for \(e=1\). For multiple distinct prime
divisors every term is zero. The replay includes the prime 7 and
the control \(7^3\) for this correction. Using H without correction
would accept both.

## What survives an overlay

Index \(d=1+Mk\) by \(0\le k\le K=(N-1)/M\). Multiplication becomes
\(k\mathbin\circ j=k+j+Mkj\), so projection modulo \(Q=3^r\)
preserves multiplication. Divide \(1,\ldots,K\) into \(3^b\)
consecutive equally long bands, keeping \(k=0\) separately. In
each band retain the two parity counts from W and Z for each
position modulo Q.

For **all** \(r,b\ge0,\ r+b\le4782954=D-15\), K is divisible by
\(3^{r+b}\) since \(3^D\mid U\). Every band length is a multiple
of Q. The uncut input pattern, including both its projected index
and character, repeats with period \(\ell Q\). Two such periods
cancel in binary arithmetic. Therefore the starting offset and length
of every band modulo \(2\ell Q\) determine all its counts. Removing
\(1\le k\le\lfloor(L-1)/M\rfloor\) is a fixed correction to the
first band. Even at the largest b, its length exceeds this cutoff
because \(K/3^b\ge |U|(|U|-1)/(2\cdot 3^D)\) and \(B>3^{10}\).

Now \(K/3^b\) is zero modulo Q and its residue modulo \(2\ell\)
is determined by N modulo \(4\ell\). Indeed \(M=2\cdot3^{15}\)
and all the powers of three are invertible modulo \(2\ell\).
The Chinese remainder theorem supplies the band length modulo
\(2\ell Q\). The projected target is always zero. Hence for the
chosen character, **all** these input tables can be reconstructed
from just \((\ell,N\bmod 4\ell)\). The 3,566,711 open labels occupy
261 such classes. Using further characters, different cuts or
truncation after intermediate multiplications can reveal other
information. The period argument does not evaluate the exact
coefficient efficiently.

## Small-grid experiment

Use \(D=3,\ M=18,\ B=9,27,\ldots,891\) and both signs. Keep
the 60 labels that are nonsquares modulo five. Here \(\nu_3(K)\ge4\).
With \(L=1\), the smallest permitted nonidentity index is 19, and
five powers of Z suffice since \(19^{32}\) exceeds every N tested.
Known small divisor lists let the replay check the exact coefficient
by discarding every partial product that cannot contribute to N.
FLINT independently checks primality. The overlay test uses the
whole input range, with a direct enumeration on 530,713 to check
the period implementation.

| N modulo 20 | Primes | Composites |
|---:|---:|---:|
| 3 | 2 | 18 |
| 7 | 2 | 8 |
| 13 | 4 | 16 |
| 17 | 1 | 9 |

Every class mixes both outcomes. For every pair \(r+b\le4\), the
stored band counts agree throughout each class.
