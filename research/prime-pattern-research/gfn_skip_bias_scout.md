# Centering a corrected butterfly with a shared high addend

## Identities · December 21, 2026

The [packed split](gfn_skip_butterfly_scout.md) has corrected
outputs \(s=x+y-q,\ d=x-y\), or \(d,-s\) in reverse. With
\(R=2^{32}\), input a, weighted input b and encoded root
\((w,t)\), set

\[
 j=\lfloor4a/R\rfloor,\quad h=\lfloor bt/R\rfloor,\quad
 x=a-jq,\quad y=bw-hq.
\]

All subsequent low-word identities hold modulo R. The
[generator](gfn_skip_bias_scout.py) changes only corrected splits.
Returning the same two signed bit patterns preserves every
downstream range and rounding decision.

In a reversed split the original code can materialize the
positive sum before negating it for the following high product.
This occurs at forward PCs 1,755 and 1,766 of the packed ×1 build.
The negative variant forms \(z=hq-bw\) and returns
\((x+z,q-x+z)\). The biased variant instead forms
\(z=hq-(bw-q)\) and returns \((x+z-q,z-x)\). Both retain the
original signed floor. Reversing the sign inside the floor fails
when \(bt\) is an exact multiple of R.

In the ordinary order the skipped-layer trick would require
\(s=2x-q-d\). A single doubling leaves an odd offset because q
is odd. For all eleven fields \(q\equiv1\bmod 2^{19}\). Put
\(c=(q-1)/2\). Then \(qc-c=(q-1)^2/2\) is divisible by
\(2^{37}\), hence

\[
 qc\equiv c,\qquad q(1-c)\equiv c+1\pmod R.
\]

Use the same high addend \(kR\) with both signed wide products,
for \(k=c\) or \(1-c\). The resulting high words are \(j+k\)
and \(h+k\). Set

\[
 X=a-(j+k)q,\qquad P=bw-X,\qquad D=(h+k)q-P.
\]

The two offsets cancel in \(D=x-y\). In the lower variant
\(X=x-c\), giving \(s=2X+\mathord{\sim}D\), where the word
complement equals \(-D-1\). In the upper variant \(X=x-c-1\),
giving \(s=2X-D+1\). Omitting that final unit changes the
answer on every input. The wide additions are safe even at
signed 32-bit input extremes. The product magnitude is at most
\(2^{62}\) and \(|k|<2^{30}\), so their sum has magnitude
strictly below \(2^{63}\).

The proposed instruction count is two high multiply-adds,
three low multiply-adds and one final add. The saving depends
on obtaining the common high addend cheaply and issuing the
last correction inside a single operation. Four local runs
each have twelve ordinary corrected splits, followed by
eight terminal corrected splits. Saving one visit at every
such site would remove 56 × 45,056 = 2,523,136 visits before
compiler effects and setup.

## Funnel shift

The most significant bit of the unsigned word \(-q\) is one.
A left funnel shift by one with low word \(-q\) and high word
Z produces \(2Z+1\). The upper ordinary variant can use this
shift on X and subtract D. In reverse use the lower bias
\(k=c\) and compute \(T=(j+k)q-a=-X\). Then
\(D=(h+k)q-(bw+T)\), and the reflected output is
\(-s=2T+1+D\). This variant requires two distinct high
addends over a run, each shared by the input and weighted
products within its split.

## Host comparison

The checker extracts the generated split bodies for both reverse
sign choices, each with the original, lower and upper ordinary
split. It adds the ordinary funnel shift with either reverse
sign choice and the variant with both shifts. Three controls
use ordinary signed C++ wide multiplication in place of
inline PTX on the device. It compares all twelve generated
versions against the original C++ under Clang
undefined-behavior checks. The four depth-two roots at all 8,738
starts and eleven fields exercise ordinary and reverse orders.
Inputs include both signs of the signed bound, the three fold
transitions and their neighbors, plus a deterministic random pair
per root. Extra exact-division controls use the encoded unit
with weighted inputs \(0,\pm2^{30}\).

Each build matched **110,728,728 signed outputs**, rejected
4,613,697 omitted-unit controls and detected all 33 exact-floor
sign errors. The shifts share these depth-two roots. This test
checks the host expressions. The device branch uses PTX
mad.wide.s32 and the CUDA funnel-shift intrinsic and needs
separate binary inspection and timing.

~~~sh
python3 -B gfn_skip_bias_scout.py native/packed_one
python3 -B gfn_skip_bias_scout.py native/packed_four
~~~

| Single-thread M4, including compilation | User s | System s | Wall s | Peak RSS bytes |
| --- | ---: | ---: | ---: | ---: |
| packed_one | 0.57 | 0.07 | 0.82 | 118,652,928 |
| packed_four | 0.56 | 0.07 | 0.76 | 118,587,392 |

## Compiled comparison

The negative form removes all six standalone single-register
negations from the packed forward loop. The two middle field
paths each lose six visits too. Across 45,056 traversals of
each kernel the saving is **540,672 visits, 0.397888%** of an
internal step. This is the measured instruction delta on the
isolated shift-one change. Other changes in a combined build
can alter the compiler's choices.

The table gives static forward sites from loop entry through
its back edge, including the retry code, followed by visited
middle sites for the six S and five T fields. The final column
uses the complete first-poll schedule, including setup and each
role's edge cases. The two sm_75 listings and both multipliers
agree on every row.

| Variant | F sites | F negates | F signed wide products | Middle S / T | Internal visits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Packed | 520 | 6 | 1 | 1,399 / 1,353 | 135,885,544 |
| Negative | 514 | 0 | 1 | 1,393 / 1,347 | 135,344,872 |
| Biased | 526 | 8 | 1 | 1,397 / 1,351 | 136,065,768 |
| Lower | 598 | 8 | 25 | 1,523 / 1,477 | 144,986,856 |
| Upper | 604 | 10 | 25 | 1,528 / 1,482 | 145,482,472 |
| Funnel | 600 | 9 | 25 | 1,524 / 1,478 | 145,122,024 |
| Funnel both directions | 616 | 10 | 33 | 1,540 / 1,494 | 146,563,816 |
| C++ lower | 528 | 10 | 1 | 1,422 / 1,376 | 137,282,280 |
| C++ funnel | 530 | 8 | 1 | 1,429 / 1,383 | 137,687,784 |
| C++ funnel both directions | 532 | 9 | 1 | 1,424 / 1,378 | 137,552,616 |

With inline PTX the forward loop emits zero IMAD.HI instructions
with a register-pair addend in every row. The funnel build uses
IMAD.WIDE, a carry-setting addition and an extended addition
for a weighted high product. For the high product by four the
compiler emits a low LEA with a carry predicate and a high
LEA.HI.X.SX32. All 24 ordinary funnel shifts stay separate
from the subtraction. With both directions enabled the eight
additional reverse shifts combine with their positive addends
into LEA.HI. These changes lose overall.

Writing the signed wide multiply-add directly in C++ recovers
all 48, 48 and 64 intended register-addend IMAD.HI instructions
in the three forward loops, respectively. The lower variant
uses a separate LOP3.LUT for each word complement before LEA
or IMAD. Both C++ funnel builds still issue 24 separate
ordinary shifts. Only the eight extra reverse shifts in the
last build combine with the addition. Even the cheapest of
the three costs 1,396,736 more visits than packed. Retain the
negative reverse product for combined tests and retire the
common high addend on this compiler.

Run the comparison with the [offline environment](gfn_skip_divide8_native.md#reproduction)
and the [compact experiments](gfn_skip_compact.md).

~~~sh
python -B gfn_skip_bias_scout.py BANK/native/packed_one --listings \
  COMPACT/native/{negative,biased,lower,upper,funnel,reverse}_one \
  COMPACT/retry/{clower,cfunnel,creverse}_one
~~~

The ten-folder check used 0.94 user seconds, 0.07 system,
1.04 elapsed and 81,690,624 bytes peak RSS on one low-priority
M4 thread. Compilation, pilots and exploratory checks were
additional. GPU elapsed time remains unmeasured.
