# How far two shared power prefixes reach

The [grid candidate family](grid_proth_windows.md) admits a short
calculation of the low 16 bits of **two early modular powers at all
268,435,456 positions**. One run used 10.91 CPU seconds for the powers,
coefficient preparation and both sweeps. The same representation would
need degree at least 3,659,825 by exponent bit 50 to recover full residues
on a surviving layer. The complete test uses over 332 million bits.

[Arithmetic and replay](grid_prefix_bands.py) · [Sweep](grid_prefix_bands.cpp) · [Timing code](grid_prefix_bench.cpp) · [Viewer test](grid_prefix_holdout.py) · [Divisor patterns](grid_divisor_runs.md)

## Testing whether the early bits predict primes

The [viewer's](<../../../../../../Explore Prime Grid.html>)
center diagonal reads \(n=1+32768s\). Use \(1\le s\le16383\) first
and then extend through 32,767. Keep \(n=1+2^m h\) with \(m\) odd and
\(h=5\bmod6\) odd. The viewer, FLINT and the individual Proth congruence
agreed on all 7,279 prime and composite outcomes. Restrict the selection
test to numbers without a prime factor through 251.

Use the least common multiple of these odd \(h\)'s as a shared odd
exponent. Its leading six and seven bits give 36 and 73. Read the
low 15 bits of \(3^{36}\bmod n\), of \(3^{73}\bmod n\), and of their
bitwise XOR. For each input try all 12 four-bit windows and all 16
patterns, 576 rules in total. Choose the strongest standardized excess
on the first segment and use that single rule on the extension.
It picked \(3^{36}\bmod n\) equal to 4 or 5 modulo 32.

| Segment | Eligible | Primes | Picks | Primes picked | Matched expectation | Reference SD |
|---|---:|---:|---:|---:|---:|---:|
| Original | 1,100 | 558 | 57 | 41 | 29.90 | 3.59 |
| Extension | 1,081 | 525 | 63 | 28 | 31.14 | 3.72 |

Each comparison conditions on \(m\) and consecutive blocks of 1,024
diagonal steps. Within each block use uniform sampling without replacement
from the eligible positions with the observed number of picks. Add the
hypergeometric means and variances. The selected rule scored 3.09
reference standard deviations above the first mean and 0.85 below the
second. On the extension it missed 497 of the 525 primes. We discarded
it as a selection rule.

## Exact low words at prize size

Let \(T=4^tY,\ a=6j+5,\ n=1+T/a\). Use the common exponent \(T/2\)
whose prime decision is [exact](grid_layers_series.md).
The leading 29 and 30 bits of this exponent are \(k=365764697\) and
\(k'=731529395=2k+1\). Compute \(X=3^k\) once and then \(3X^2\)
once. Use degree \(d=1\) for the first power and \(d=3\) for the
second. In the formulas below \(X\) denotes the power being evaluated.
Since \(n=1\bmod 2^{16}\),
\[
 (X\bmod n)\bmod 2^{16}
   = (X-\lfloor X/n\rfloor)\bmod 2^{16}.
\]
For odd \(d\) the geometric expansion is
\[
 X/n=\sum_{i=1}^{d}(-1)^{i+1}a^i X/T^i
      - X(a/T)^{d+1}/(1+a/T).
\]
The omitted term has magnitude below \(2^{-112}\) for every label,
checked using the actual bit lengths.

For each \(i\) compute the low \(128+62i\) bits of
\(\lfloor 2^{112}X/Y^i\rfloor\). The base-\(Y\) digit just below the
integer part, divided by \(Y\), encloses the fractional part within
\(1/Y\). Keeping 256 leading bits of that digit and \(Y\), allowing
one unit for each discarded tail, gave the same 112-bit floor at
both endpoints in every case. Shifting the coefficient right by \(2ti\)
now gives the desired floor at \(T\) modulo \(2^{128}\).

Round the positive coefficients down. For a negative term take the
negative of the corresponding floor minus one. Subtract one more unit
from the polynomial for the omitted geometric term. This gives a lower
bound in units of \(2^{-112}\). The width of the enclosure is at most
\(1+\sum_{i=1}^d a^i\) units. In both sweeps every enclosure had a
single integer floor. Unsigned 128-bit arithmetic retains the complete
fractional part and the low 16 integer bits. Forward differences
evaluate the polynomial by addition for each next \(a\), with step six.
In the cubic case the third difference is \(6^3\cdot 3!\) times its
leading coefficient.

| Prefix bits | Power bits | Power CPU s | Coefficients CPU s | Sweep CPU s | Zero low words | Weighted checksum |
|---|---:|---:|---:|---:|---:|---:|
| 29 | 579,723,329 | 1.4695 | 1.4137 | 0.1140 | 4,064 | 145,133,339,924,596 |
| 30 | 1,159,446,660 | 0.6217 | 6.8977 | 0.3970 | 4,105 | 145,133,121,314,720 |

The checksum adds each word times \(t+1\). The timings exclude constructing
the input \(Y\), diagnostics, and separate validation. The sweeps stream
one layer at a time. A zero word at either prefix carries no prime
certificate.

For full recovery write \(X=\sum_{i=0}^d D_iY^i\). Since
\(4^tY=-a\bmod n\), the polynomial
\[
 W=\sum_{i=0}^d D_i(-a)^i4^{t(d-i)}
\]
equals \(4^{td}X\bmod n\). Subtracting \((W\bmod4^{td})n\) permits
an exact right shift by \(2td\) because \(n=1\bmod4^{td}\). Reduce
once more modulo \(n\). This matched direct full remainders at
\((j,t)=(0,0),(8388607,31)\) for both powers and individual modular
exponentiation at all 1,024 scaled positions for both powers.
Independent checks included 9,216 additional projections and 60
rounding-boundary cases.

## Growth of a shared polynomial

Fix a layer and any 7,149,747 distinct labels. Every layer has at least
that many [survivors](grid_divisor_runs.md). Suppose integer polynomials
\(P,Q\) give \(P(a)/Q(a)=3^k\bmod n\) on all those labels, with
\(Q(a)\) a unit and coefficients of magnitude less than \(2^W\),
\(W=332192904\). Put \(U=332192842+2t\).
Since \(a=-T\bmod n\), the product of the selected moduli divides
\[
 P(-T)-3^k Q(-T).
\]
Indeed a shared prime factor of any two moduli divides their nonzero
offset difference of magnitude below 50,331,647, and all prime factors
exceed this bound. The product exceeds \(2^C\) with
\(C=(U-27)7149747\). Also \(Q(-T)\ne0\).

For degree \(d\), evaluation at \(-T\) has magnitude below
\(2^{dU+W+1}\) by the geometric sum. Put
\(l=50508/31867<\log_2 3<24727/15601=u\), checked by integer powers.
If \(d_P U+W+2\le lk\) then \(|P(-T)|<3^k\), so the difference is
nonzero. If also \(d_Q U+W+2\le C-uk\), it has magnitude below
\(2^C\), impossible. For \(Q=1\) use \(uk+1<C\).
Taking minima over the 32 layers gives these necessary degrees.

| Prefix bits | Polynomial | Rational, maximum of both degrees |
|---:|---:|---:|
| 29 | 1 | 1 |
| 30 | 3 | 3 |
| 31 | 6 | 6 |
| 32 | 13 | 13 |
| 37 | 446 | 446 |
| 40 | 3,574 | 3,574 |
| 45 | 114,369 | 114,369 |
| 49 | 1,829,912 | 1,829,912 |
| 50 | 3,659,825 | 3,489,920 |

At layer zero, degree one works at bit 29 with \(P(a)=D_0-aD_1\).
In fact \(P(-Y)=X\), so the [earlier argument about quadratic tags](proth_interval_paths.md)
does not exclude this affine parameterization. The table concerns
full residues described by one bounded-coefficient formula in \(a\).
Sparse evaluation, other coordinates and direct extraction of a final
bit require separate analysis.

## Complete scaled tests

Each timing includes eight tests using offsets 5, 11, 17, 23 and layers
0 and 31, after construction of the common constants and moduli.
The direct baseline is GMP at the individual Proth exponent. The
[shared multiplier](grid_layers_fold.md) uses the common exponent with
two folds per bit. The final column also shares the longest initial
integer power fitting four base-\(Y\) digits. It includes the power,
digit extraction, encoding, remaining folds and decoding. Every full
shared result agreed with the corresponding individual result raised
to \(a\), including composite cases.

| Bits in \(Y\) | Prefix bits | Repetitions | Individual GMP ms | Common multiplier ms | With shared prefix ms |
|---:|---:|---:|---:|---:|---:|
| 269 | 9 | 15 | 0.111 | 0.188 | 0.185 |
| 1,196 | 12 | 9 | 2.359 | 2.318 | 2.237 |
| 4,109 | 13 | 3 | 73.450 | 48.222 | 47.825 |

These are median CPU times in rotating order. At 4,109 bits the shared
prefix reduced the folded time by 0.8% in this run. The small differences
are sensitive to timing variation. The long sequence after the prefix
still dominates at prize size.

Further experiments tested [a terminal low-word check](grid_fold_aggregate.md),
[exact rank on selected boards](grid_fold_rank.md) and
[an elliptic test for a square class](grid_fold_curve.md). The rank
experiment used the masks available before the new divisor run scan.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_prefix_holdout.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_prefix_bands.py --full
~~~
