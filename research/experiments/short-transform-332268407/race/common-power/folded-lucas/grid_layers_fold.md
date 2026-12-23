# Signed modular squaring on the power-of-four grid

One actual step on the first surviving 100-million-digit candidate took
**1.89 seconds** with two signed reductions, against **4.09 seconds**
for an ordinary square followed by a remainder. Both methods produced
the same integer. A second comparison using different setup gave 2.04
and 4.47 seconds respectively. The full test requires 332,192,838
squarings on this particular candidate plus the work for the one bits.

[Native arithmetic](grid_layers_fold.cpp) · [Replay](grid_layers_fold.py) · [Grid and divisor table](grid_proth_windows.md)

## A division-free inner loop

Write \(H=L^2\), \(A=6j+5\), \(0\le j<2^{23}\), \(m=186964201\),
\(M=m+2t\), \(0\le t<32\). The 32 layers consist of
\[
 n=1+2^M h,\qquad h=H/A,\qquad H<2^{145228641}.
\]
Each \(A\mid L\). The ordinary Proth test requires \(3^{(n-1)/2}=-1\bmod n\).

For \(0<d\le M\), write \(z=2^d u+v\) by truncating toward zero,
so \(u,v\) have the same sign when both are nonzero. Set
\[
 F_d(z)=u-h2^{M-d}v .
\]
Then \(2^d F_d(z)=z-nv\), so one fold divides by \(2^d\) modulo
\(n\). The subtraction of like-signed quantities gives
\[
 |F_d(z)|\le\max(|z|/2^d,n-1).
\]
Choose \(R=2^{d_1+d_2}\ge3n\), \(d_i\le M\).
Keep \(x\) representing \(3^e R\bmod n\) in \((-n,n)\).
The next bit \(b\in\{0,1\}\) uses
\[
  x'=F_{d_2}(F_{d_1}(3^b x^2)).
\]
This is \(3^{2e+b}R\bmod n\) and has magnitude below \(n\).
Applying both folds to the last value and adding \(n\) if negative
decodes the ordinary residue. A supplied initial value can be encoded
once and used for a sequence of squares. The loop uses shifts, signed
subtractions, one square and two products of shorter operands.
The tiny controls where \(2^{2M}<3n\) use an extra correction.

For one label take \(d_1+d_2=m+\operatorname{bitlength}(h)+64\).
This common scale leaves at least two guard bits even on layer 31.
The native replay compares \(d_1=M\) against splitting the scale as
evenly as possible. The two smaller products replace an ordinary
integer remainder. All implementations use GMP on one low-priority CPU
thread.

## Measurements and checks

The [updated mask](grid_proth_windows.py) retains label zero. With
\(A=5,t=0\) the candidate has 332,192,840 bits. The first 29 bits
of the exponent are 292,611,758 and the next bit is zero. The replay
squares the actual residue at this prefix, with a 332,192,904-bit
radix exponent split equally. It compares the entire decoded output to
an independent GMP multiply and remainder. The output has 332,192,833
bits and remainder 208,389,916 modulo 1,000,000,007.

| Setup of the starting residue | Ordinary ms | Folded ms | Ratio |
|---|---:|---:|---:|
| GMP modular power | 4,466.49 | 2,035.47 | 2.19× |
| Integer power then reduction | 4,089.35 | 1,894.72 | 2.16× |

Both runs used the same input. These timings cover one interior step,
excluding encoding, decoding and setup. The integer-power setup in
the replay reduced whole-process wall time from 128.48 to 15.71 seconds
on this example. That shortcut works because the unreduced prefix needs
under twice the candidate width. It cannot expand the full power.
The second run used 1.32 GB peak resident memory.

The smaller tests time GMP's **mpz_powm** against both folded schedules,
including encoding and decoding. Moduli and fixed factors are prepared
before timing. The benchmark rotates all three methods and takes the
median over nine runs through 1,254 bits and three runs thereafter.
For short tails the starting residue comes from a prefix of the real
scaled exponent, followed by the stated number of zero bits.

| Bits | Test | GMP ms | Split at \(M\) ms | Even split ms |
|---:|---|---:|---:|---:|
| 297 | Complete | 0.011 | 0.015 | 0.016 |
| 1,254 | Complete | 0.297 | 0.263 | 0.258 |
| 4,165 | Complete | 9.037 | 6.927 | 5.851 |
| 8,266 | Complete | 59.637 | 41.769 | 35.421 |
| 32,995 | 128 squares | 7.791 | 5.398 | 4.945 |
| 131,837 | 32 squares | 14.302 | 9.336 | 8.927 |
| 1,056,230 | 8 squares | 47.325 | 30.896 | 30.687 |

Exhaustive checks covered 2,397,168 signed transitions on small moduli.
Both schedules also matched direct powers on 7,279 [diagonal positions](grid_proth_diagonal.md)
and their extension. Python and FLINT verified all classifications,
including 1,083 primes. The measured ratios apply to this CPU code.
A GPU ratio and a full prize-size primality result remain unknown.

## One multiplier for all 268,435,456 positions

There is a version in which every fold uses exactly the same large
factor. Set \(d=166096448\), \(B_t=2^{d+2t}\),
\(C=H2^{m-d}\), \(Y_t=C B_t\), and \(N=50331647\). The replay verifies
\(3N^2 Y_t<B_t^2\) at \(t=0\), and the margin grows with \(t\).
The constant \(C\) has 166,096,394 bits. With the same signed
truncation, put
\[
 z=B_t u+v,\qquad F(z)=Au-Cv .
\]
Now \(B_t F(z)=Az-(Y_t+A)v\), and \(Y_t+A=An\).
Hence \(F\) multiplies by \(A/B_t\bmod n\). Its output has
magnitude at most \(\max(A|z|/B_t,Y_t-1)\).
Two folds on \(3^b x^2\) preserve \(|x|<Y_t\), since
\(A<B_t\) and \(3 A^2Y_t<B_t^2\). The encoding scale is
\(B_t^2/A^2\bmod n\), valid because \(n=1\bmod A\).
Decoding needs a final reduction modulo \(n\) with quotient smaller
than \(A\). Raising to \(Y_t/2=A(n-1)/2\) gives the same prime
decision by the [order argument](grid_layers_series.md).
Three scaled grids checked 95,744 internal residues, every final result
and all 17 primes among 448 positions. The schedules can reuse a
transform of \(C\). The other operand and the square still vary with
the label. The timings above use the individual implementation.

## A common cutoff for proof verification

For all 32 layers a supplied scalar \(x\) with
\(x^{2^{s-1}}=-1\bmod n\) proves primality at **\(s=95484317\)**.
The [two-window argument](grid_proth_gap.md) extends as follows.
Let \(b=145228641\), \(D=2s-M\), and let \(r=6\) when \(t<30\)
and \(r=4\) otherwise. The replay reads \(r\) bits below position
\(D\), and four below position \(s\), in the common \(H\).
In every case they contain both digits. Therefore
\[
 \operatorname{dist}(H,2^D\mathbb Z)\ge2^{D-r},\qquad
 \operatorname{dist}(H,2^s\mathbb Z)\ge2^{s-4}.
\]
If a proper divisor were \(\epsilon=\pm1\bmod2^s\), the cofactor
would have the same residue. Write them as \(2^s a+\epsilon\)
and \(2^s c+\epsilon\) with \(1\le a\le c\). Expanding gives
\[
 T=\frac{A(a+c)}{2^{M-s}}\in\mathbb Z,\qquad
 H=2^D Aac+\epsilon T=2^s aT-2^D Aa^2+\epsilon T .
\]
The first window forces \(T\ge2^{D-r}\).
Since \(ac\ge a+c-1\), one has
\((2^s-1)T\le H+2^D A\) and \(T<2^{b-s+1}\).
This is below both \(2^{b-6}\) and \(2^{s-10}\).
Thus
\[
 a\le\frac{2ac}{a+c}
    =\frac{2(H-\epsilon T)}{2^s T}
    <2(65/64)2^{b-s-D+r}.
\]
The 32 integer checks give \(2b+M+24-5s+2r\le-8\).
Using \(A<3\cdot2^{24}\) yields
\[
 \frac{2^D Aa^2+T}{2^s}
 <12(65/64)^2/256+1/1024 <1/16,
\]
contradicting the second window. A scalar passing the stated test
would have exact order \(2^s\) at every prime factor, proving the claim.

At a prime the common prefix \(3^{H2^{m-s}}\) has order \(2^{s+2t}\).
It costs 236,708,524 binary squarings to produce, plus the products.
Verification then takes \(95,484,316+2t\) squarings. Their sum is
\(332,192,840+2t\) for the common exponent. Using the individual odd
part \(H/A\) saves up to 26 leading bits. The earlier
[elliptic verifier](grid_layers_norm.md) uses fewer doublings, each
with more products. [Changing the odd order](grid_layers_odd.md)
saves little in the random-seed model studied.

## Why the arithmetic gain is insufficient

Under the [original-list model](grid_proth_windows.md), 4,898,768
tests are necessary for a 50% chance even under its optimistic rate.
Allowing 365 days gives 6.44 seconds per candidate. If an implementation
writes one full residue to external memory after each binary squaring,
even 332,192,813 steps per candidate and 41,524,102 bytes per residue
would require more than **2.14 petabytes per second** of sustained writes.
This figure omits reads and all temporary arithmetic. It applies to
explicitly materialized trajectories. Reusing a constant multiply or
shortening a verifier alone leaves that traffic problem in place.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_layers_fold.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_layers_fold.py --full-step
~~~
