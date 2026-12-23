# One full-size square in two layouts

For the first [screened word base](grid_affine_word_search.md),
\(B=912987,\ t=2^{23},\ n=B^{2t}-B^t+1\), a single modular step
\(v\mapsto7v^2\bmod n\) took **1.51923 CPU seconds**. Direct GMP
took **3.97201 CPU seconds** for the same residue. Both agreed with a
closed form at 332,192,816 bits. The 2.61× ratio describes one
structured input on one CPU core. The first witness power alone
takes 332,192,795 binary squarings after initialization. At a constant
1.51923 seconds each, that would be about 16 CPU-years for one base.
Repeating the same input gave 1.47912 seconds versus 4.05646
seconds for GMP, a ratio of 2.74×.

For the [three earlier candidates](grid_affine_norm_chain.md), all
three squares use the same transform length. The coefficients, carry
reduction and exponent digits depend on each candidate. One packed
square at degree 2,048 took **2.92956 CPU seconds** before Montgomery
reduction. All 2,048 coefficients agreed with their exact integer
values. The repeat took 2.90233 seconds. Primality for all these
large integers remains open.

[Compiled kernels](grid_affine_norm_transform.cpp) ·
[Field arithmetic](grid_gold_transform.hpp) ·
[Checks and timings](grid_affine_norm_transform.py)

## Full-size checks

Let \(y=B^t\). The word input has \(t\) digits \((B-1)/2\) followed
by \(t\) digits \(-(B-1)/2\), least significant first. This represents
\[
  v=-(y-1)^2/2\equiv y/2\pmod n.
\]
Its ordinary representative is \((n+y)/2\). Since \(y^2=y-1\bmod n\),
the expected answer is exactly \(7(y-1)/4\), an integer because
\(B=3\bmod4\) and t is even. Put \(d=(B+1)/4\). Alternating digits
\((d,-d)\) in the lower half give \(-(y-1)/4\). Subtract two from
digit zero and add two to digit t to give the expected answer. The
replay checks all 16,777,216 digits and separately computes the
ordinary GMP residue. Both timers exclude preparing the input and
checking the output. The word timer includes allocation and carries.

For the packed check take the seeded degree-2,048 base \(a=2^su\)
and \(h=\lfloor2a/3\rfloor\). In the polynomial ring modulo
\(X^{2t}-X^t+1\), square
\(h(1-X^t)(1+X+\cdots+X^{t-1})\).
The identity \((1-X^t)^2=-X^t\) gives lower coefficients
\((t-1-i)h^2\) and upper coefficients \(-th^2\) for \(0\le i<t\).
This independent formula checks packing, the integer convolution
and unpacking.

## Four transforms per square

Work in the field \(P=2^{64}-2^{32}+1\). For each power-of-two length L
used here the replay checks that \(\tau=7^{(P-1)/(6L)}\) has order
\(6L\). Then \(\eta=\tau^L\) and \(\bar\eta=1-\eta=\eta^{-1}\)
are the distinct roots of \(x^2-x+1\). This splits
\[
 Z^{2L}-Z^L+1=(Z^L-\eta)(Z^L-\bar\eta).
\]
For \(A+Z^LC\) with both pieces of degree below L, form
\(A+\eta C\) and \(A+\bar\eta C\). Multiply their coefficients at
position i by \(\tau^i\) and \(\tau^{-i}\) respectively. Run a forward
transform, pointwise square and inverse on each, using the same
length-L root \(\tau^6\). Undo the twists and normalize by L.
From the two results \(U,V\) recover
\(C'=(U-V)/(\eta-\bar\eta)\) and \(A'=U-\eta C'\).

At length t in base B, let \(c_j\) be the ordinary convolution,
zero outside its support. Reduction at \(0\le i<t\) gives
\(c_i-c_{2t+i}-c_{3t+i}\) and \(c_{t+i}+c_{2t+i}\).
At most \(3t\) products enter either coefficient. For
\(M=\lceil B/2\rceil+3\), the [base range](grid_affine_word_search.md#range-and-trial-screen)
ensures \(6tM^2<P\), so the centered field answer is exact.
The optional small multiplier is applied **after** centering in
128-bit signed arithmetic.

Carry propagation balances each digit to magnitude at most \(B/2\).
An outgoing carry c contributes \(-c\) at zero and \(+c\) at t.
For already balanced digits one step takes an incoming magnitude x
to at most \(x/B+1\). Two half passes therefore give a new carry of
magnitude at most
\[
 (B^{-t}+B^{-2t})|c|+\frac{B}{B-1}(1+B^{-t}).
\]
For \(B\ge8,\ t\ge2,\ |c|>3\) this strictly decreases. The final
carry fits the three units of slack at the two entry positions.

## Packed bases and reduction

Use \(D=2t\) coefficients evaluated at \(X=a\). Put each in W
balanced base-\(2^{20}\) digits and append W zeros. Substitution
\(X=Z^{2W}\) gives \(L=2tW\). The padding separates adjacent
coefficient products, including through the polynomial reduction.
The largest absolute field coefficient is at most
\(3tW2^{38}=3\cdot2^{61}<P/2\) at full size. Each input block
includes three guard bits so the half-radix bias fits even for
coefficients close to \(2a\).

| Degree D | W | L | s | d | Squarings to checkpoint |
|---:|---:|---:|---:|---:|---:|
| 256 | 65,536 | 16,777,216 | 865,088 | 432,556 | 332,192,801 |
| 1,024 | 16,384 | 16,777,216 | 216,274 | 108,151 | 332,192,799 |
| 2,048 | 8,192 | 16,777,216 | 108,138 | 54,084 | 332,192,798 |

Use Montgomery scale \(R=2^{s+d}\), with
\(d=\operatorname{bitlength}(u)+\operatorname{bitlength}(t)+7\).
Start from \(7R\). After each square and optional multiplication
by seven, divide modulo n first by \(2^s\), then by \(2^d\).
To divide by \(2^j\), write the polynomial as \(2^jH+E\) with
centered low parts E, and replace it by
\[
 H+u2^{s-j}X^{-1}E,\qquad X^{-1}=X^{t-1}-X^{2t-1}.
\]
This works at \(X=a\), since \(a=2^su\) is a unit modulo n.
Starting below \(2a\) in absolute value, the square times seven is
bounded by \(84ta^2\). Each division takes a bound A to at most
\(A/2^j+a+1\), including the coefficient receiving two low parts.
Thus the final bound is
\(84ta^2/R+(a+1)/2^d+a+1<2a\), since \(2^d>256tu\) and \(d\ge10\).
Two multiplications by u per coefficient remain outside the transforms.
A final division by R gives the ordinary residue for the
[base-seven checkpoint](grid_affine_norm_witness.md).

## Reduced controls and interpretation

The replay checked 315 boundary and random word squares, 170 common
powers and 248 small certificate inputs. All 61 primes in that last
set were certified, with eight extra witnesses. Nine smaller packed
checkpoint tests compared all 10,145 intermediate residues with
ordinary arithmetic. Four passed. A separate edge case exercises
packing near the maximum positive coefficient.

These times are medians of five 12-step chains, in CPU milliseconds
per step. Both paths start from the same mathematical residue and
alternate multiplication by seven and one. The packed timings
include Python conversion and reduction. All final residues matched.

| Layout | Bits | Direct GMP | Transform |
|---|---:|---:|---:|
| Packed D=256 | 130,859 | 0.4839 | 1.0093 |
| Packed D=1,024 | 130,092 | 0.4819 | 1.5750 |
| Packed D=2,048 | 130,091 | 0.4795 | 2.2729 |
| Word t=1,024 | 40,551 | 0.0916 | 0.0933 |
| Word t=4,096 | 162,204 | 0.6008 | 0.4193 |
| Word t=16,384 | 648,815 | 3.0398 | 1.8792 |

For a hypothetical bandwidth of 320 GB/s and one 8-byte read and
one 8-byte write per entry per complete transform, four transforms
cost \(64L\) bytes per square. Multiplying by the squaring counts
gives 6.45 days of transfers for the first word power and 12.90 days
per packed power. The actual radix-two loops have 23 or 24 stages.
Streaming each stage externally would multiply the respective
figures by 23 or 24. Both scenarios omit arithmetic, twists, pointwise
operations and carry work. The [direct Mersenne projection](grid_census.md)
uses a different modulus and GPU implementation. The CPU timing
ratio here cannot be applied to that projection.

Run from this directory. Omit the final flag for reduced tests only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_norm_transform.py --full
~~~
