# How many parity terms can a small factor settle?

Of the **126,541,688** labels in the [power-of-two family](grid_translate_family.md),
**101,200,319** have zero representation parity by the result below
and the sieve through 65,535. They were already known to be composite.
A further **1,656,664** known composites have a nontrivial square
small-prime part and still need a parity determination. Together with
the **23,684,705** trial survivors they give **25,341,369** unresolved
terms before using [paired factors](grid_sphere_mirror.md).
[Replay](grid_sphere_order.py)

| Class of \(j\) modulo 4 | Trial survivors | Nonunit square small part | Proven parity zero |
|---|---:|---:|---:|
| 1 | 11,842,922 | 827,857 | 50,600,065 |
| 3 | 11,841,783 | 828,807 | 50,600,254 |

## Order of a prime above two

Set \(r=166096393,\ e=332192841,\ D=e-2=332192839\),
\(z=1+2^rj\), and \(n=2^e-z^2\). We use the eligible classes with
\(n=7\bmod24\). Odd parity of the [tree count](grid_sphere_tree.md)
requires \(n=p s^2\) for a prime \(p\), possibly dividing \(s\).
In fact **every** such representation has \(p>2^{53}\).

First \(p=7\bmod24\) since \(s\) is a unit modulo 24. In the ring of
integers of \(\mathbf Q(\sqrt{-p})\), two splits. The element
\[
              \alpha=(z+s\sqrt{-p})/2
\]
has norm \(2^D\) and is indivisible by two since its coordinates are
odd. Consequently \((\alpha)=\mathfrak p^D\) for one of the two
primes above two. Its ideal class has order \(d\mid D\).

Suppose \(d<D\). Since \(D=11\cdot2389\cdot12641\) is a product
of primes, \(d\le D/11<r\). Write
\(\mathfrak p^d=(\beta)\) with \(\beta=(x+y\sqrt{-p})/2\).
Here \(x,y\) must both be odd. Otherwise the integral coordinates
\(x/2,y/2\) have the same parity by even norm, making \(\beta\)
divisible by two. The only units are \(\pm1\). Absorb the sign in
\(\beta\) since \(k=D/d\) is odd, giving \(\alpha=\beta^k\).

Let \(V_i\) be the trace of \(\beta^i\). From \(V_0=2,\ V_1=x\) and
\(V_i=xV_{i-1}-2^d V_{i-2}\) we have
\(1\equiv z=V_k\equiv x^k\bmod 2^d\). Raising to an odd power is
invertible on the group of units modulo \(2^d\). Therefore
\(x=1\bmod 2^d\).

For \(d\ge3\), the norm bounds
\(|x|<2^{d/2+1}<2^d-1\), forcing \(x=1\). Starting at \(V_2\),
induction gives
\[
                  V_k=1-k2^d\bmod 2^{2d}.
\]
Thus \(z-1\) has valuation exactly \(d<r\), a contradiction. For
\(d=1\) the norm gives \(p=7,\ x=\pm1\). The trace at \(x=1\)
is 3 modulo 8 for every odd index from 3 onward, by the recurrence
(the even terms from index 4 are 1 modulo 8). At \(x=-1\) it is
\(-3\bmod8\). Neither agrees with \(z=1\bmod8\). This proves \(d=D\).

## A finite class-number bound

The class number \(h(-p)\) is divisible by \(D\). If \(p\le2^{53}\),
each reduced positive form \((a,b,c)\) of discriminant \(-p\)
satisfies \(a\le X=\lfloor\sqrt{2^{53}/3}\rfloor=54794158\).
Three cannot divide \(a\), since \(-p=2\bmod3\). There are at most
\(2^{\omega(a)}\) possible middle coefficients for a fixed \(a\).
Indeed \(b^2=-p\bmod4a\) and \(-a<b\le a\) under the boundary
convention. Each odd prime power dividing \(a\) gives at most two
roots, since \(a<p\). When \(2^v\parallel a,\ v\ge1\), the four
roots modulo \(2^{v+2}\) project to two classes modulo \(2^{v+1}\).
The coefficient \(c\) is determined. Hence
\[
         h(-p)\le\sum_{a\le X,\,3\nmid a}2^{\omega(a)}
                  =332066199=D-126640.
\]
This contradicts divisibility. Any prime at most \(2^{53}\) occurring
to an odd exponent in \(n\) therefore certifies even parity.

## Independent checks

The replay evaluated the bound by counting squarefree divisors in
blocks and independently by
\(2^{\omega(a)}=\sum_{t^2\mid a}\mu(t)\tau(a/t^2)\).
It enumerated reduced forms and checked all proper norm exponents
on 37 scaled prime-times-square cases, including two with \(s>1\).

For each eligible class modulo 12 it lifted the roots of
\((1+2^r(a+12i))^2-2^e\) in the index \(i\), toggling the valuation
parity separately for each prime through 65,535. The flags agreed
at **every position** with the independent lift of \(\sqrt2\).
The SHA-256 of the unresolved masks, in order 3, 5, 9, 11 with
increasing \(j\) and little-endian bits padded separately, is

~~~text
deac43991fed79718f94ce89260646f5fd9eea6f92e0e9d6e81499d9b6e07d4a
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_order.py
~~~
