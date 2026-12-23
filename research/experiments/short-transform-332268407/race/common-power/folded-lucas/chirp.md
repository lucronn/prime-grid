# An inversion-free polynomial second stage for Pollard P−1

Of the **53 archived prime divisors above \(2^{84}\)**, 19 satisfy the
first stage at \(B_1=2{,}500{,}000\). The second stage covers 31 more
through \(B_2=1{,}201{,}276{,}440\). Extending it to \(2{,}400{,}000{,}000\)
covers the remaining three. Their residual orders are 1,223,829,883,
1,547,581,603 and 2,280,710,099. These counts describe the published
factor sample. The [prior smoothness model](../../broad-screen/rank.py)
estimates **0.475%** additional rejection on inputs surviving the
reference bounds. [Exact replay](chirp.json)

## From the orbit product to the wheel

For \(N=2^p-1\) with \(p\) an odd prime, the
[orbit factorization](orbit_product.md) gives
\(\prod_{j=0}^{p-1}(u-2^j)=u^p-1\bmod N\).
Putting \(u=3^{2Lr}\) and \(L=\operatorname{lcm}(1,\ldots,B_1)\)
yields \(X^r-1\) with \(X=3^{2pL}\bmod N\). Thus the usual first
stage already absorbs all \(p\) shifts. The next calculation shares
work across many different \(r\).

For any modulus \(N\ge2\), take a unit \(X\bmod N\). A nonunit already
gives a gcd to inspect. Let \(D=210\), \(Y=X^D\), and use the 48 signed
offsets \(S=\{b:-105<b<105,\ \gcd(b,D)=1\}\). Set \(m=48\) and
\[
 P(z)=\prod_{b\in S}(z-X^{D+b})=\sum_{i=0}^m P_i z^i.
\]
For a positive center index \(k\), factoring one power from each term
and using the symmetry of \(S\) gives
\[
 P(Y^{k+1})=Y^m\prod_{b\in S}(X^{kD+b}-1).
\]
This covers every prime residual order in \((B_1,B_2]\) by taking
\(k=\lfloor(r+105)/210\rfloor\). Complete endpoint wheels also test
some orders just outside the bounds. A proper gcd of the accumulated
product with \(N\) proves compositeness. If the gcd is \(N\), individual
blocks and then offsets can be checked separately.

## Cyclic convolution using positive powers

Set \(T(j)=j(j-1)/2\). For \(n=k+1\), use
\[
 A_i=P_iY^{T(m)-T(i)},\qquad B_j=Y^{T(j)}.
\]
As \(T(n+i)=T(n)+T(i)+ni\), the desired scaled evaluation is
\[
 \sum_{i=0}^m A_iB_{n+i}=Y^{T(m)+T(n)}P(Y^n).
\]
All exponents are nonnegative. Every scale is a unit when \(X\) is
a unit, so the gcds agree over arbitrary composite rings, including
prime powers. This identity also holds for nonunits before gcds are
taken.

Place \(A_i\) at index \(-i\bmod128\) of a zero-filled vector. Convolve
cyclically with \(B_n,\ldots,B_{n+127}\). Outputs 0 through 79 have
\(j+i\le127\), giving 80 consecutive centers without wraparound.
Advancing by 80 retains 48 inputs. New inputs follow by multiplying
\(B_j\) by \(Y^j\) and advancing that ratio by \(Y\). The
[reference code](chirp.py) computes each targeted block independently
with an exact integer polynomial multiplication followed by cyclic
folding and modular reduction.

## Checks and scope

A two-block search on \(2^{41}-1\) at \(B_1=7\) found the proper
factor 13,367 starting from base 3 without supplying a factor. Six
additional composite-ring examples include repeated factors and
a nonunit. All 640 outputs agreed with direct modular powers, and
overlapping blocks agreed at the boundary.

The archive replay checked the [same set of 3,895 pairs](orbit_product.json)
and selected all 53 above the 84-bit threshold. For each known prime
\(q=2pt+1\), it verified \(2^p=1\bmod q\) and used
\(2pL\bmod(q-1)=2p(L\bmod t)\). The order of \(X\bmod q\) divides
\(r=t/\gcd(t,L)\). Every \(r>1\) here is prime and \(X\ne1\bmod q\),
so each is the exact order. For those 34 factors, the calculation
used **only the block containing \(r\)**. Every one of the 2,720
outputs matched the literal product, with a single zero at the predicted
index in each block. This projection relies on knowing the factors.
The full search would use the entire candidate modulus and visit
every block. The small and targeted checks plus model replay took
0.97 seconds on one low-priority Apple M4 thread after Python imports.

## Cost and discovery estimate

| Second bound | Centers | Blocks | Median tests if the extension is free | T4-years |
|---:|---:|---:|---:|---:|
| 1,201,276,440 | 5,708,460 | 71,356 | 1,546,929 | 110,663 |
| 2,400,000,000 | 11,416,667 | 142,709 | 1,539,588 | 110,138 |

An idealized streaming calculation charges two modular products for
each new chirp input, one to accumulate each output and a hypothetical
128 product equivalents per length-128 convolution. This gives
\(3+128/80=4.6\) product equivalents per center before setup, gcds,
precision overhead and recovery. A single tightly packed 128-entry
vector at \(p=337{,}223{,}773\) takes 5.025 GiB. Three such vectors
take 15.075 GiB before transform scratch, precision headroom or
auxiliary data. The earlier [pair planner](../../cofactor/p1-pairs/README.md)
compares different memory and arithmetic schedules. Full-size timings
and GPU workspace feasibility for this convolution remain unmeasured.

The table uses the [reference odds](../../broad-screen/ranking.json),
the ratio of modeled survival probabilities at the two bounds and
the [26.111-day test projection](../../broad-screen/cuda/summary.json).
It assumes independent inputs with equal odds. At that rate, the extra
rejection would save at most about **2.97 hours** per reference survivor
before paying for the extension. The 5,708,207 extra centers would
therefore need to average under 1.88 ms each, including any work to
recover a missing first-stage residue.

Run from this directory to replay the exact calculations.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B chirp.py
~~~
