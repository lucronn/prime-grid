# Rolling inverse, signed reconstruction and two short convolutions

At the [aligned exponent](prime_norm_window_reciprocal_aligned.md)
the last three field inverses can feed the paired fold in the same
workgroup. With 64 columns per strip this schedule reduces logical
buffer traffic by **24.777%**, adds **4.613%** full modular products
and saves **6.128%** of logical bytes if every twiddle lookup is also
charged. All three comparisons use the same exponent, fields, digit
row, jitter table, taps and 11-product transform center. The
[CPU replay](prime_norm_window_reciprocal_roll.py) checks the arithmetic
from the inverse outputs onward. GPU throughput remains unmeasured.

## Strip ownership

Use \(B=2^{40}, H=B/2, W=4096, R=1014, m=RW, n=2m+1\).
Set \(L=16 B^m,\ N=L^2+uL+1\), with \(0<u<2^{360}\),
\(u\equiv3\bmod6\) and multiplier \(f\in\{1,3,6\}\).
The [slab transform](prime_norm_window_reciprocal_sixteenpass.md)
gives the full raw square down a column \(b\) after a length-\(W\)
inverse in each field. A 1024-thread group owns the strip
\([s,s+T)\), for \(T=32,64,128,256\). Lane \(a<R\) consumes four
triples at rows \(a+jR\), \(j=0,1,2,3\), for the local index
\(i=aW+b\). The scaled inverse residues have multiplier
\(2^{24}2^{-96}\) in each field. Reconstruct their centered value
using the existing five-product [Garner lift](prime_norm_window_reciprocal_sixteen.metal).
The aligned jitter bound supplies the signed range on its good event.

Compute columns from \(s-13\) through \(s+T-1\). For \(b<0\) read
column \(b+W\) and decrease the row within each block by one.
Lane zero takes exact zeros on that side. The two inner blocks
skip lifts until \(s-5\). Start the two short convolutions at
\(s-3\), except at the absolute origin where both begin at zero.
Only the final warmup position \(s-1\) needs its jitter threshold.
Emit each owned output once. Check every field at every owned
padding position before discarding it. Row \(4R\), column zero
holds the live top square \(t\), followed by 163,839 padding sites.

Only strip zero needs a boundary calculation. For its negative
columns, spare lane \(R\) takes the last row of each block. It
consumes \(13+5+5+13=36\) raw values, exactly offsetting lane
zero's skipped warmup lifts. Ten zero packets complete its short
convolutions. All other strips begin using coefficients at or after
index \(T-3>19\). This places the 20-term boundary correction
entirely in the first strip.

## State per lane

For a shifted signed coefficient write
\(x=2^s w=\ell+B d+B^2 h\) with \(0\le\ell,d<B\), signed \(h\).
Use shifts \(16,12,12,8\) in block order. Each shortening keeps
\(p=d_{i-1}+h_{i-2}\) and \(h_{i-1}\). Its output is \(\ell_i+p\).
Replace the pair by \(d_i+h_{i-1},h_i\). A 96-bit centered lift
has \(|w|<2^{95}\), so the largest shift gives a signed 32-bit
high word. Extract the three windows from the original words.

The last block needs shift four as well. For its shift-eight short
value \(V_i\), set \(z_i=(d_i\bmod16)+(h_{i-1}\bmod16)\).
Since the low word is divisible by 16, the extra short value is
\[
 V^{(4)}_i=\lfloor V_i/16\rfloor-\lfloor z_{i-1}/16\rfloor
                 +2^{36}z_i .
\]
The subtraction removes the carry from dividing the previous
middle and high terms together. The last term inserts the two
nibbles entering adjacent words. The identity uses floor division
for negative highs. Retain only one carry bit across positions.

Write \(W_i\) for the first shortened block and \(I_i,J_i\) for
the inner two. With nine base-\(B\) taps \(u_k\) of \(u\), form
the uncorrected pair
\[
 F_i=f(I_i-V^{(4)}_i-\sum_{k=0}^8 u_k W_{i-k}),\qquad
 G_i=f(J_i-16W_i-\sum_{k=0}^8 u_k V_{i-k}).
\]
The extra top terms enter at the boundary below. Keep eight
previous pairs \(W,V\). Every value lies in
\([-2^{31},2B+2^{31})\), so each pair fits two low 32-bit words
and two signed 11-bit high pieces in a third word.

For either corrected half, split \(Y_i=l_i+B b_i+B^2 h_i\)
with both low parts balanced. A single division of
\(Y_i+(B+1)H\) by \(B^2\) gives the high and the two biased
low parts. Retain \(P=b_{i-1}+h_{i-2},h_{i-1},\alpha_{i-1}\).
For the original [shared thresholds](prime_norm_window_reciprocal_sixteenjitter.md)
compute
\[
 T_i=l_i+P,\quad \alpha_i=\lfloor(T_i+\theta_i)/B\rfloor,\quad
 x_i=T_i-B\alpha_i+\alpha_{i-1}.
\]
Update with \(b_i+h_{i-1}, h_i,\alpha_i\). This uses two previous
splits and one previous quotient. Three warmup pairs suffice.

Four input states use 12 private 32-bit slots including the extra
carry bit in a spare position. History takes 24 slots. The two
output states take six with 64-bit pending values and signed
highs packed with shifts. This totals 42 slots before inverse and
CRT temporaries, dot products, thresholds, indices and output
staging. It is an arithmetic storage budget. Register allocation,
occupancy and spill costs require compilation and measurement.

## Boundary computation

Lane \(R\) produces the 13 pairs \(F,G\) at \(m-3,\ldots,m+9\).
Feed the first three \(F\) into the output recurrence with final
threshold \(\theta_{m-1}\). This seeds lane zero's upper state.
Its lower state starts at zero. Feed the three final live \(G\)
with final threshold \(\theta_{2m-1}\) to obtain the last jitter
shift and \(v=\lfloor(T_{2m-1}+H)/B\rfloor\). Append the ten
remaining \(G\) and two zero coefficients. Their 12 diagonals
give \(k_0,\ldots,k_{11}\). Add \(v\) to \(k_0\).

Take \(c=(k_0+128)\bmod256-128\), subtract it from \(k_0\), and
set \(k_{12}=0\). As in the [dense fold](prime_norm_window_reciprocal_sixteenfold.md),
\[
 K'_j=\lfloor k_j/256\rfloor+(k_{j+1}\bmod256)2^{32}.
\]
Emit \(x_{2m}=c+\alpha_{2m-1}-v\). Once column zero supplies \(t\),
add these edits to the first 20 pairs, treating missing indices as
zero and \(d_i\) here as the limbs of \(u^2-1\).
\[
 \Delta F_i=-K'_i+ftu_i,\qquad
 \Delta G_i=F_{m+i}-16\sum_{k=0}^8 u_k K'_{i-k}+16ftd_i .
\]
The final three coefficients in each half precede its spill and
are independent of the edits. The seeds therefore agree with the
fully corrected dense row.

## Device schedule and costs

For one column at a time, use 4096 shared words for one field
inverse. The eight 512-point transforms need 512 active lanes.
All 1024 lanes must reach each barrier. Retain the field residues
or partial Garner values across the three inverses and reuse
the scratch with a barrier after every consumption. The remaining
16 KiB of a 32 KiB workgroup budget can stage the boundary data.
Two simultaneous columns can use 1024 transform lanes but exhaust
the scratch budget. The current slab uses stride eight for fixed
\(b\). The height group owns each full \(4\times8\) patch of
adjacent \((v,b)\). Transposing the low bits of its final stores
from \([v\bmod4][b\bmod8]\) to \([b\bmod8][v\bmod4]\) preserves
ownership and gives four contiguous words per column. Outputs
are still \(W\)-strided across lanes. Staging four consecutive
columns for two aligned four-long stores adds 12 private words.

Set \(D=W^2,\ J=W/T\). Each field completes \(W+13J\) inverse
columns. The number of lifts is \(C=4m+36RJ+1\).
The tap count is \(18(m+3RJ+10)+135\). The spare lane adds
13 pairs while the origin saves three. The boundary uses
\(12\cdot9+9+18=135\) products. Full modular products total
\(1101201408+3\cdot18433\cdot13J+5C\).
Logical surface bytes are
\[
 3(12D+8n+4W(W+13J))+8n+8RJ(T/8+2)+4.
\]
The terms cover entry and height slabs, inputs, inverse reads,
output, and packed thresholds with predecessor metadata and
an extra endpoint read. For shorter strips repeat the original
256-site displacement across substrips. Each extra width inverse
also references \(8(64(3+14)-63)+512+7\cdot511=12289\) twiddles.
The [ordinary tile comparison](prime_norm_window_reciprocal_sixteencost.md)
uses \(m/256=16224\) tiles per half at this exponent.

| Width | Groups | Lifts | Surface bytes | Full products | Bytes with twiddles |
|---|---:|---:|---:|---:|---:|
| Ordinary tile | 16,224 | 17,197,441 | 1,485,196,772 | 1,187,188,613 | 4,003,155,428 |
| 32 | 128 | 21,285,889 | 1,159,139,364 | 1,299,648,389 | 3,922,484,772 |
| 64 | 64 | 18,949,633 | 1,117,206,564 | 1,241,958,341 | 3,757,858,596 |
| 128 | 32 | 17,781,505 | 1,096,240,164 | 1,213,113,317 | 3,675,545,508 |
| 256 | 16 | 17,197,441 | 1,085,756,964 | 1,198,690,805 | 3,634,388,964 |

Ordinary tile groups count the final paired tiles only. The
ordinary inverse also launches 512 groups per field. In the
rolling cases the groups perform both tasks. Shorter strips
expose more parallel groups while repeating more inverse work.
The model excludes cache line overfetch, barrier stalls, constant
taps, padding flags and spills. A full device test needs the
ordinary aligned control and the same input and table for each
width, with exact endpoint and padding checks before timing.

## Replay

The simulator supplies scaled residues from direct signed squares
and centered-range test arrays. It serializes lane consumption,
checks every emitted digit against the independent dense correction
and jitter implementations and verifies
\(16B^m\sum x_iB^i=16^4 f\sum w_i B^i\bmod N\).
Widths 64, 128 and 256 used two or three rows, factors 1, 3 and 6,
and strips from 32 through each width. Six square cases and 27
stress cases covered 22,305 output digits, 51,381 lifts, 6,102
nibble carries, 221,049 tap products and 9,951 padding checks.
All 12 padding faults were detected and 49 signed packing edge
pairs recovered exactly. The low-priority M4 run took 0.29 CPU
seconds, 0.30 wall seconds and 19,464,192 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_roll.py
~~~
