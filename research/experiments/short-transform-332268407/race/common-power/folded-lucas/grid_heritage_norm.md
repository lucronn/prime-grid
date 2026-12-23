# A faster witness producer for fourth powers of shifted Mersenne primes

For \(F=v2^h(2^s-1)\) and \(n=1+F^4\), the [replay](grid_heritage_norm.py)
computes \(z=3^{F^3}\bmod n\) with a signed reciprocal reduction.
At 17,896 bits the complete producer took **189.68 ms**, against
**330.13 ms** for the same checkpoints using GMP powers. At 869,272
bits one repeated square took **1.15 ms** against **5.45 ms** for
a direct square and remainder. These are reduced single-thread CPU
measurements. The count at \(s=82589933,\ h=458270\) is still
**249,144,609 sequential squares** before the short check, plus a
small initial power and the final checkpoint combination.

The [full-width comparison](grid_heritage_supply.md#what-would-have-to-become-faster)
checked a 332,192,920-bit square and measured 1.146 CPU seconds
against 5.210 seconds for a general square and remainder.

## Encoding and quotient

Write \(D=2^s,\ H=2^{4h},\ k=v^4,\ R=HD^4\) with \(v\) odd and
positive, \(h\ge1,\ D\ge1024k^2H\). This includes \(v<2^{28}\)
at the displayed s and h. Store x as a signed integer X of magnitude
less than n with \(kX=x\bmod n\). The encoding multiplier is
\(-H(D-1)^4\bmod n\). For \(Z=X^2\) seek
\[
                 X'=kZ-qn,\qquad |X'|<0.6n .
\]
Then \(kX'=x^2\bmod n\). The factor k in this update removes the
large division by k from the leading terms of the quotient.

Use eight guard bits, \(S=256\), and compute
\[
 A=\lfloor SZ/R\rfloor,\qquad
 T=4A+10\lfloor A/D\rfloor+20\lfloor A/D^2\rfloor+
            35\lfloor A/D^3\rfloor,
\]
\[
 q=\left\lfloor
 \frac{A+\lfloor T/D\rfloor-\lfloor\lfloor A/R\rfloor/k\rfloor+128}{256}
 \right\rfloor.
\]
The division by k acts on an integer below \(256k^2\), at most
232 bits for the stated v. All other divisions are shifts. To
recover the signed output, take \(B=2^{\mathrm{bits}(k)}R>n\) and
reduce the following expression modulo \(2B\) to \([-B,B)\).
\[
 k\left(Z+H(-q+4Dq-6D^2q+4D^3q-D^4q)\right)-q.
\]
The replay masks off the high bits of each shifted q before using it.

### Error bound

Put \(u=(1-1/D)^{-4},\ e=1/(kR)\) and
\(U=1+4/D+10/D^2+20/D^3+35/D^4\). The ideal quotient is
\((Z/R)u/(1+eu)\). The omitted tail \(u-U\) is below \(57/D^5\)
since it starts at \(56/D^5\) with successive ratios at most
\(1.5/D\). Moreover
\[
 \left|\frac{u}{1+eu}-(u-e)\right|
  =e\left|1-\frac{u^2}{1+eu}\right|\le9e/D.
\]
Indeed \(u^2-1\le8/(D-8)\) by Bernoulli's inequality and
\(u^2-1\ge8/D>eu\). With \(Z/R<k^2R\), the error in using
\((Z/R)(U-e)\) is at most \(57k^2H/D+9k/D\).
Truncating A costs less than \(2/S\), and the floors in T and
the two final terms together cost at most \((65/D+2)/S\).
Including the nearest-integer rounding, the total quotient error is
less than
\[
  1/2+57k^2H/D+9k/D+(4+65/D)/256<0.6 .
\]
Thus the signed output recovers the exact difference \(kZ-qn\)
and stays within the input bound for the next square. It can use one
full-width square and a fixed number of linear operations regardless
of the ratio \(s/h\).

## Two uses of the chain

For the [supplied witness](grid_heritage_chain.md), start with
\(3^{v^3}\) and save
\(A_j=(3^{v^3})^{2^{3h+js}}\) for \(0\le j\le3\). Then
\[
              z=\frac{A_3 A_1^3}{A_0 A_2^3}=3^{F^3}\pmod n .
\]
For the extended family the order of z can include v. Even a prime
can yield a shorter order, so a verifier requiring exact order F
can need another base.

A separate recognition test starts with \(3^{v^4}\) and uses
\(A_j=(3^{v^4})^{2^{4h-1+js}}\) for \(0\le j\le4\). Use the
two [fused comparisons](grid_heritage_chain.md#using-a-single-chain-twice).
For \(P=D-1\), these check \(y^P=-1,\ y\ne-1\bmod n\) where
\(y=3^{(n-1)/(2P)}\). The seed three is always a unit. At a prime
in the replay \(3\nmid v\) gives \(n=5\bmod12\), hence three is
a nonsquare. A short order can still require a retry.

For a proof of a positive decision, assume P prime. The comparisons
give order P for \(y^2\) at some prime power dividing n. There 3
has order divisible by \(P^4\), since the exponent for \(y^2\)
contains \(P^3\). The underlying prime r differs from P, so
\(r=1\bmod P^4\) and \(n/r=1\bmod P^4\). As \(P^8>n\), this
forces \(r=n\). This proof uses the known production exponent for y.
The shorter independent verification of a supplied z needs its own
divisor exclusion.

## Reduced checks and timings

The script checked 559 complete producers against direct powers
and 559 fused decisions against FLINT, including 217,669 squares
in the fused chains. All 11 primes passed the fused comparisons.
Eight gave exact order F at base three. In the three exceptions
\((s,h,v)=(89,6,35),(107,1,85),(107,6,77)\), the corresponding
orders divided \(F/5,F/5,F/7\). Direct powers with bases 6, 15 and
5 respectively gave full order. Another 1,500 checks at the smallest
allowed s for each h and v confirmed the signed representative,
bound and decoded square.

Complete producer timings include the initial power, four checkpoints,
encoding and decoding for the sparse version, and final products and
inversion. The baseline uses the same formula with GMP powmod at
each checkpoint. These are median CPU milliseconds across four
alternating trials, \(v=134217719\).

| s | h | Bits of n | Squares | GMP | Sparse | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 2,203 | 12 | 8,968 | 6,645 | 58.495 | 41.174 | 1.42× |
| 4,423 | 24 | 17,896 | 13,341 | 330.125 | 189.676 | 1.74× |

The following times are median CPU microseconds per step over six
alternating trials. Initial and final conversions are outside these
timers. GMP powmod includes its setup, which matters for short runs.
All three paths gave identical decoded results.

| v | Bits of n | Steps | GMP powmod | Square and remainder | Sparse | Direct / sparse |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 17,788 | 128 | 24.64 | 30.59 | 11.29 | 2.71× |
| 1 | 80,188 | 32 | 232.56 | 301.55 | 81.45 | 3.70× |
| 1 | 346,888 | 8 | 1,839.25 | 1,712.44 | 431.19 | 3.97× |
| 1 | 869,164 | 4 | 6,441.00 | 5,761.75 | 1,196.13 | 4.82× |
| 134,217,719 | 17,896 | 128 | 40.82 | 44.96 | 20.57 | 2.19× |
| 134,217,719 | 80,296 | 32 | 237.05 | 309.38 | 83.14 | 3.72× |
| 134,217,719 | 346,996 | 8 | 1,640.13 | 1,560.25 | 375.44 | 4.16× |
| 134,217,719 | 869,272 | 4 | 6,744.50 | 5,448.63 | 1,150.50 | 4.74× |

The evidence measures speed relative to general GMP arithmetic.
The improvement over specialized GPU arithmetic remains unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_norm.py
~~~
