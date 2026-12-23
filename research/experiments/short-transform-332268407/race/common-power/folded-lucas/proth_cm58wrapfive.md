# A 240-bit readout of the full quadratic list

One modular linear system with two entries per equation encodes
the exact prime count among the [12,796,732 survivors](proth_cm58wrapcollision.md)
and all their ranks when the count is at most eight. The input
uses multiplication by three, a counter with at most 63 bits,
and a factor of five when the counter wraps. Every solution gives
the same 240 output bits. No common smoothness cutoff is needed.

Five reduced tests gave counts 0, 8, 2, 11 and 10. The first three
decoded completely and both larger counts triggered overflow. The
fastest implementation tested still uses a full modular power per
candidate. A [lower bound](proth_cm58wrapfive_sparse.md) rules out
one shortcut for representing the solution. Computing the scalar
efficiently at prize size remains open. [Replay](proth_cm58wrapfive.py)

## Removing the unknown odd part of the order

Use \(m=332192807\), \(s_i=3073+6i\), \(k_i=29s_i^2\) and
\(n_i=1+k_i2^m\). Below omit the label subscript. Write \(b=240\)
and work modulo \(2^{m+2+b}\). On the \(nk\) pairs
\((x,t)\in(\mathbb Z/n)\times(\mathbb Z/k)\), use the permutation
\[
 T(x,t)=(3x,t+1),\qquad
 y_{T(x,t)}=5^{[t=k-1]}y_{x,t}-2^{m+2}[T(x,t)=(1,0)] .
\]
Take the direct sum over the selected labels. In contrast to the
[earlier cycle lengths](proth_divisor_cycles.md), the count of
wraps at a prime is known exactly. Eliminating the other phases
leaves \(v_x=y_{x,0}\) and
\[
     u=3^k\bmod n,\qquad v_{ux}=5v_x-2^{m+2}[ux=1].
\]
On the cycle through 1 let \(L=\operatorname{ord}_n(u)\). If
\(d=\operatorname{ord}_n(3)\), then the length in the original
permutation is \(\operatorname{lcm}(d,k)\), with
\(L=d/\gcd(d,k)\) wraps. Thus
\[
                  (5^L-1)v_1=2^{m+2}.
\]
Every doubling adds one to the valuation of \(5^L-1\), starting
at two for odd \(L\). Hence its valuation is \(2+\nu_2(L)\).

* A prime \(n\) is 17 modulo 24. Euler's criterion gives
  \(3^{(n-1)/2}=-1\bmod n\). The order \(d\) has two-part
  \(2^m\), with its odd part dividing \(k\). Now \(L=2^m\).
* On a composite, if a prime divisor \(q\) were 1 modulo
  \(2^{m-b}\), then \(n/q>1\) would also be 1 modulo \(2^{m-b}\).
  Their product would exceed \(2^{2(m-b)}\ge2^{m+63}>n\).
  This bound needs \(m\ge543\) and \(k<2^{63}\). Since \(q\)
  is odd, the order at \(q^e\) divides \(q^{e-1}(q-1)\), so
  \(\nu_2(L)<m-b\) also holds for repeated factors.

In both cases the equation has solutions. Dividing by the common
power of two leaves an odd coefficient and at least \(b\) bits
of precision. The low \(b\) bits are therefore unique. The
other cycles admit zero, and their solutions all vanish modulo
\(2^b\), since their lengths divide \(L\) after phase elimination.

Set \(U_j=(5^{2^j}-1)/2^{j+2}\). The [normalization recurrence](proth_eta_phases.md)
\(U_0=1,\ U_{j+1}=U_j+2^{j+1}U_j^2\) stabilizes modulo \(2^b\)
by \(j=b\). Computing just \(U_b\) takes 240 small squarings.
The result is odd. Consequently
\[
                  U_b v_1=[n\text{ prime}]\pmod{2^b}.
\]

## One scalar with an exact overflow check

Number survivors by increasing index, starting at rank zero.
Let \(Q=16777213\), a prime larger than the survivor count \(N\).
For rank \(a\) take
\[
 w(a)=1+\sum_{j=1}^{8} (a^j\bmod Q)\,2^{24+27(j-1)},\qquad
 W=U_b\sum_a w(a)v^{(a)}_1\bmod 2^{240}.
\]
The first 24 bits count the primes exactly since \(N<2^{24}\).
For count \(r>8\) stop. Otherwise each of the eight sums is below
\(8Q<2^{27}\). Read them separately and reduce modulo \(Q\) to
obtain \(s_j\). Starting with \(c_0=1\), use
\(c_j=-j^{-1}\sum_{h=1}^j c_{j-h}s_h\bmod Q\) through \(j=r\).
Newton's identities give the polynomial
\(\sum_{j=0}^r c_j X^{r-j}=\prod_{a\text{ hit}}(X-a)\).
All roots identify unique positions in the live list. Every proposed
prime would still need a recorded proof and independent verification.

For scale, the equal-probability independent model with probability
\(\lambda/N\) per label gives probabilities 0.776842, 0.832643 and
0.888727 of one to eight primes at \(\lambda=1.5,1.78825,2.2\).
These estimates presume access to the scalar. They give no timing
forecast for its calculation.

## Experiments

The small replay traversed the anchor cycle first with the explicit
counter, then with a precomputed \(u\). It checked every return
equation and compared the low bit with FLINT primality. At each of
\(m=5,7,9,11\), it used \(k=5,11,17,23,29\). All 20 agreed,
including six primes. Eliminating the phases reduced the total
states visited from 637,698 to 32,706 per pass. This improvement
applies to the literal counter implementation. A successful folded
cycle at prize scale still has \(2^{332192807}\) positions.

An [independent rational elimination](proth_cm58wrapfive_check.py)
checked the underlying multiplier-five equation without a counter.
It verified the uncorrected odd index \(k/\operatorname{oddpart}(d)\)
and the parity, across 14 individual moduli and a product of 17 and
209. It checked 12,456 equations including a source on every cycle
of the product. A separate check of the counter composed the affine
steps at 13,038 positions of these 14 individual examples and
enumerated all 6,336 possible anchor seeds modulo \(2^{m+3}\).
All 2,328 compatible seeds gave the correct prime bit.

For the larger reduced tests, the prototype found the needed
period class using \(x=u^{2^{m-1}}\bmod n\). If \(x\ne1\) and
\(x^2=1\) then \(L=2^m\). Otherwise the low bits vanish by
the composite bound. This evaluation is comparable in cost to
the ordinary Proth test. Timings in milliseconds are three-run
medians for projection including decoding and for direct Proth.
Weight preparation was timed once and is listed separately.
The overlapping prefixes test both sides of the count limit.

| \(m\) | First index | Count | Prime ranks within block | Weights | Projection | Proth |
|---:|---:|---:|---|---:|---:|---:|
| 553 | 0 | 128 | None | 0.183 | 8.104 | 7.783 |
| 607 | 700,109 | 300 | 1, 24, 102, 151, 198, 212, 237, 266 | 0.454 | 25.401 | 24.997 |
| 659 | 64,500,391 | 512 | 294, 344 | 0.686 | 55.519 | 55.896 |
| 607 | 700,109 | 512 | Overflow, 11 | 0.765 | 43.433 | 42.378 |
| 659 | 64,500,391 | 1,024 | Overflow, 10 | 1.429 | 95.131 | 91.997 |

FLINT primality agreed at all 1,664 distinct inputs. A separate
Python modular-power calculation with a truncated exponential
decoder and a scan for roots reproduced the digest over the five
30-byte outputs. The real mask was loaded and 1,200 artificial
subsets tested at full rank spacing. The following values are
\(U_b\) in hex, the reduced digest and the artificial-case digest,
using little-endian codes and SHA-256.

~~~text
98378b6e6d9954de94f46625a0e10f427eafe3fb6358d74a71d9201c899f
710b9a0dd117ea6d5bed509364108c188f534fd26341c3bce0de8df2823f9a8b
fad586cd0431e5ed71276c14bd324506f5125c237401a6ab151911e16bac6289
~~~

The timed replay used 4.101 internal CPU seconds. The independent
rational solve used 1.302 and the additional counter and decoder
checks used 2.89. Pilots were extra. All used low-priority CPU
threads, with zero GPU or Colab use.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapfive.py
rtk proxy nice -n 19 python3 -B proth_cm58wrapfive_check.py
~~~
