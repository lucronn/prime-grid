# One Euler/theta coefficient for a selected subset of the rectangle

A **single 256-bit field element** can encode every prime in a fixed
mask if the mask contains at most three primes. For larger sets a checksum
flags the need to split. The probability of either a spurious composite
or an accepted wrong small list is below \(2^{-128}\) for a fixed query
using independent uniform seeds. Every proposed prime has an individual
[base-five proof](grid_parallel_pelldiskmiddenserectangle.md).

The target index has **85,063,041,280 bits**, all ones. The expression
specifies this index implicitly. Extracting the coefficient efficiently
remains open. The experiments measured correctness on reduced instances
and provide no prize-scale speedup estimate.

[Replay](grid_parallel_pelldiskmiddenserectpack.py) ·
[Rectangle and proof](grid_parallel_pelldiskmiddenserectangle.md) ·
[Related eta coefficient](grid_parallel_pelldiskmiddenserecteta.md)

## Recognizing primes by extra representations

Take the rectangle
\[
 a=166096406+4i,\quad b=104795165+4j,\quad
 n=1+2^a3^b=1+12k,\quad k=2^{a-2}3^{b-1}=U^2,
 \qquad 0\le i,j<8192 .
\]
Each n is three modulo five and therefore nonsquare. Every prime
divisor exceeds three and splits in the Eisenstein integers since
\(n=1+3(2U)^2\) gives a square root of minus three modulo that divisor.

Consequently there are \(\tau(n)\) ideals of norm n, from distributing
each prime exponent between its two ideals. As in the
[eta calculation](grid_parallel_pelldiskmiddenserecteta.md), normalize
each generator \(x+y\sqrt{-3}\) to have integral coordinates and
\(x=1\bmod3\). Conjugation pairs these generators since y is nonzero.
Taking absolute values gives exactly \(\tau(n)/2\) positive solutions
of \(x^2+3y^2=n\). This count handles repeated prime factors too.
The pair \((1,2U)\) always occurs. Every composite has another pair
because nonsquare composites have at least four divisors.

Here y is even by reduction modulo four and x is odd and coprime to
three. Write \(x=|6m-1|\) uniquely for a signed integer m, and \(y=2v\).
Then \(m(3m-1)+v^2=k\). Omitting \(m=0\) removes exactly the known pair.

## Distinct formal monomials

Let \(K=\max k\). Write each x in base \(2^{80}\) with digits \(x_h\)
and define \(w(x)=\prod_{h=0}^{d-1}z_h^{x_h}\) over
\(\mathbb F_{2^{256}}\). Use
\[
 F(q)=
 \left(\sum_{\substack{m\in\mathbb Z\setminus\{0\}\\m(3m-1)\le K}}
       w(|6m-1|)\,q^{m(3m-1)}\right)
 \left(\sum_{1\le v\le\sqrt K}q^{v^2}\right),
 \qquad C_k=[q^k]F(q).
\]
Setting all weights to one gives the first factor as the truncation of
\(E(q)^2-1\) in characteristic two by Euler's pentagonal identity, where
\(E(q)=\prod_{j\ge1}(1-q^j)\).

Each extra representation at k has a distinct x because x fixes positive
y. Its monomial is unique. Thus \(C_k\) is the zero polynomial exactly
for prime labels. Evaluate all variables independently and uniformly
in the field, using the same values at all positions. Interval logs give
\(\log_2 K=332277502.90829\ldots\) and
\(\log_2(12K)=332277506.49325\ldots\).
Every x fits in 166,138,754 bits, so \(d=2,076,735\) suffices.
Schwartz–Zippel and a union bound over the rectangle give
\[
 \Pr[\text{any composite has }C_k=0]
 \ \le\ 2^{26}d(2^{80}-1)/2^{256}<2^{-129}.
\]
A prime always gives zero. The random variables plus one independent
checksum seed require 66,455,552 bytes of uniform randomness at full scale.

## A single coefficient with disjoint radix blocks

Set \(e=332277505,\ R=2^e,\ W=\sum_{j=0}^{255}R^j\).
The two truncated factors give \(\deg F\le2K<R\).
In characteristic two, raising F to \(R^j\) scales all exponents by
\(R^j\) and acts on each coefficient by the j-th binary Frobenius,
since \(e=1\bmod256\). Therefore
\[
 [q^{kW}]F(q)^W
 = [q^{kW}]\prod_{j=0}^{255} F(q)^{R^j}
 = \prod_{j=0}^{255} C_k^{2^j}
 = C_k^{2^{256}-1}.
\]
The base-R expansion of \(kW\) has every digit k. No factor can
supply a carry into the next digit. This proves the equality for
all weighted coefficients even when many extra representations occur.

For any fixed set M of addresses \(\ell=i+8192j\), any field tags
\(t_\ell\), and \(k_\ell=k_0\,16^i81^j\), request
\[
 \boxed{\ [q^{R^{256}-1}]
  \left(\frac1{1-q^W}+F(q)^W\right)
  \sum_{\ell\in M} t_\ell q^{(R-1-k_\ell)W}\ } .
\]
Each shift asks for the coefficient at \(k_\ell W\) since
\((R-1)W=R^{256}-1\). The geometric term contributes one and the norm
contributes zero or one. The result is the bitwise XOR of the tags
at exactly the positions with \(C_{k_\ell}=0\). The mask can use the
entire grid or the 11,799,688 surviving positions from the earlier screen.

## Reading the 256 bits

Use polynomial-basis bits. Regard each address as an element of
\(\mathbb F_{2^{32}}\) and concatenate, low part first,

* one bit set to one,
* three 32-bit words \(\ell,\ell^3,\ell^5\) in the address field,
* the low 159 bits of \(\rho^\ell\) in the 256-bit field, using the
  integer address as exponent and an independent uniform seed \(\rho\).

The sum of the first 97 bits gives parity and the power sums
\(s=p_1,p_3,p_5\). Put \(\Delta=p_3+s^3\). For up to three distinct
addresses the following rules give a unique list.

* Even parity with \(s=0\) gives the empty set. Otherwise take the
  two roots of \(X^2+sX+\Delta/s\).
* Odd parity with \(\Delta=0\) gives the singleton s. For three
  distinct values a, b, c, \(\Delta=(a+b)(a+c)(b+c)\ne0\).
  Newton's identities give \(e_2=(p_5+p_3s^2)/\Delta\) and
  \(e_3=\Delta+se_2\). Take the roots of
  \(X^3+sX^2+e_2X+e_3\).

The replay recovers roots by separating the addresses with the 32 trace
coordinates \(\mathrm{Tr}(z^iX)\) modulo the locator, where z is the
address field generator. These coordinates distinguish values by
nondegeneracy of the trace pairing. Start with residue 1. At each
coordinate T split each residue f into \(fT\) and \(f+fT\) modulo the
locator and discard zeros. Once each part isolates one root c it obeys
\(Xf=cf\) in this quotient. Reject invalid lists, repeated addresses or
addresses outside the grid. Recompute the full word for the proposed
list and require equality.

A wrong list inferred from the low payload alone differs from the actual
hit set by a nonempty symmetric difference D independent of \(\rho\).
The polynomial \(\sum_{\ell\in D}\rho^\ell\) has degree below \(2^{26}\).
For a nonconstant polynomial at most \(2^{97}2^{26}\) inputs project
to zero because the projection kernel has size \(2^{97}\). A constant
nonempty case gives one. Hence the chance of accepting a wrong list is
below \(2^{-133}\) for a fixed query. Adding the digit-weight error gives
less than \(2^{-128}\). This bound also covers a nonempty hit set
returning zero.

If a nonzero word fails decoding, query one half with the same seeds
and recover the other half by XOR. At least one half has a nonzero word.
Following one such half for at most 26 levels isolates a position.
The individual order check proves any proposed prime.

## Bounded controls

* Ordinary convolution in \(\mathbb F_8\) with \(R=2^{10}\), three
  blocks, \(U=1,4,6,9,16\) and 16 seed draws matched independent norm
  sums on all **496 nonempty masked queries**. The tiny field let
  **14 of 32 composite controls** through, demonstrating how accidental
  composite zeros can arise with a deliberately small field.
* At 256 bits the replay evaluated the diagonal formula on 46 reduced
  labels over three panels with \(U=U_0\,4^i9^j\), using three-bit
  digits to exercise multiple weights. All 10 prime and 36 composite
  outcomes matched FLINT, including a composite divisible by \(7^2\).
  All 39 applicable base-five checks and 99 masked results agreed.
* The decoder recovered 42 synthetic sets of size zero through three
  including address zero and the last address. The eight addresses
  zero through seven have a vanishing 97-bit payload. The checksum
  detected that collision.

The deterministic replay uses a fixed pseudorandom seed for reproducibility.
Only the small-field run expands the shifted convolutions. No prize-sized
coefficient or prime test was evaluated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectpack.py
~~~
