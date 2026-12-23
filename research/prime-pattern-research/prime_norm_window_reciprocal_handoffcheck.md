# Two-dispatch handoff for the aligned square

The [independent integer replay](prime_norm_window_reciprocal_handoffcheck.py)
verified all 35,328 emitted digits in 26 cases. Each input position
was consumed once by the strip schedule. Two different exact squares
give the same four raw blocks throughout an odd strip and different
true answers at local position 12. Position **13** is the earliest
uniformly safe start for publishing the suffix with zero incoming state.

## Which values become exact

Use the [unit fold](prime_norm_window_reciprocal_aligned.md) with
\(B=2^{40}\), \(H=B/2\), \(m=1014\cdot4096\) in production and
\(u=\sum_{k=0}^8 u_k B^k\). Divide every row into 64-column strips
numbered from zero. The [first dispatch](prime_norm_window_reciprocal_handoff.metal)
starts each odd strip independently. For each of the four raw streams
write \(x_j=l_j+B d_j+B^2 h_j\) with \(0\le l_j,d_j<B\) and signed
\(h_j\). Within a block the shortened value is
\[
 s_j=l_j+d_{j-1}+h_{j-2}.
\]
Zero initialization loses \(d_{-1}+h_{-2}\) at \(j=0\) and \(h_{-1}\)
at \(j=1\). Both terms are already in the preceding even strip's
terminal state. The cold shortener state is exact after processing
\(j=1\), and all its outputs are exact starting at \(j=2\).

Call the four shortened sequences \(w,b,c,v\). For multiplier \(f\)
the two ordinary coefficients are
\[
 F_j=f\left(b_j-v_j-\sum_{k=0}^8u_k w_{j-k}\right),\qquad
 G_j=f\left(c_j-w_j-\sum_{k=0}^8u_k v_{j-k}\right).
\]
The first exact pair is at \(j=10\). Before then, update the history
of eight outer pairs without evaluating the dot products. All odd
strips lie beyond the support of the origin corrections.

In either half write the coefficient as \(a_j+B b'_j+B^2 c'_j\)
with the first two limbs in \([-H,H)\). The diagonal, shift and
emitted digit are
\[
 T_j=a_j+b'_{j-1}+c'_{j-2},\qquad
 q_j=\lfloor(T_j+\theta_j)/B\rfloor,\qquad
 e_j=T_j-Bq_j+q_{j-1}.
\]
At \(j=12\), both \(T_j\) and \(q_j\) are exact. So are the next
pending value \(b'_j+c'_{j-1}\) and the delayed high \(c'_j\).
The old \(q_{11}\) can still be wrong. Starting at \(j=13\) every
term of \(e_j\) is exact. Publish positions 13 through 63 and save
the complete state after 63. Use the actual thresholds, including
the forced \(H\) at the last site of the upper half.

## Counterexample at position 12

Take \(m=256\), \(f=1\), \(u=718048409977 B^8+5\), and
\(\theta=32(63\cdot2^{24}+7)\), corresponding to level zero and
displacement three. For \(t\in\{0,-1\}\) the only potentially nonzero
input digits are
\[
 X_0=1,\quad X_{31}=t,\quad X_{32}=7B/8,\quad
 X_{75}=\theta/10,\quad X_{106}=-tX_{75}.
\]
The last term cancels the cross product at \(31+75=106\). Every
raw coefficient of both linear squares agrees over columns 64
through 127 in each of the four blocks. In the first block the
raw coefficient at 63 is \(2tX_{32}\), whose signed high is \(t\).
Thus the true local \(w_1=49B/64+t\). Put \(M=49B/64\) and
\(U=718048409977\). Since
\[
 U(M-1)\le H(B+1)<UM,
\]
the balanced high of \(F_9=-U(M+t)\) is \(-1\) for \(t=0\)
and zero for \(t=-1\). Here \(F_{10}=F_{12}=0\) and
\(F_{11}=-\theta\). The high of \(F_9\) consequently determines
whether \(T_{11}+\theta\) is \(-1\) or zero. The true digit at
global index 76 is respectively \(-1\) or zero. Both cold evaluations
give zero there. Even reading the rest of this same strip cannot
distinguish the two cases.

## Completing the heads and the seam

The second dispatch starts each even strip from the preceding odd
tail. Strip zero uses the final strip of the previous row. The
first row wraps to the final row and applies the
[seam calculation](prime_norm_window_reciprocal_unitroll.metal).
Keep the lower carry to seed the upper half. Flush the two shortener
delays and eight tap delays with ten zeros, then flush the upper
diagonal with two further zeros. The 12 outgoing diagonals, with the
last upper shift added to the first, form \(K\). Subtract \(K\) at
the origin and add the lower spill minus \(uK\) at the midpoint.
Reset all other state. Only this origin needs those corrections.

Emit all 64 even positions. For each of the four streams add the
saved pending value to the succeeding odd head at position zero
and the saved high at one. Feeding two raw zeros to the incoming
shortener yields these terms in order. Fold the 13 repaired samples
with the continuous outer and carry histories, using the original
odd thresholds, and emit positions 0 through 12. This exactly
partitions the writes between dispatches. The repaired outer history
and both digit carries at 12 agree with the independent cold state.

Discard the replay state at this boundary. The raw pending and high
after 12 cannot in general be recovered from the shortened head.
Adding \(B\) to raw position 12 can preserve every shortened sample
through 12 while changing the pending value for 13. The first dispatch
already obtained the full state from the actual raw values.

The [Metal record](prime_norm_window_reciprocal_handoff.metal) uses
33 words for the tail and six per four-stream head sample. A shortened
value lies in \([-32768,2B+32765]\). The two extension words contain
four ten-bit codes, with 0 through 512 representing nonnegative high
parts and 1023 representing \(-1\). Ordinary signed 42-bit extension
would misinterpret code 512. The replay checks the six-word round
trip, including both extremes, \(2B\) and \(-1\).

## Numerical checks

The reference scatters all raw limbs and tap contributions into
global arrays before computing diagonals, \(K\), corrected shifts
and digits. The two-dispatch simulation runs both sets of strips in
reverse order. It checks exact raw coverage, unique writes, all 12
outgoing terms, both incoming corrections at every head, complete
states at odd positions 12 and 63 and even position 63, and the
repaired outer and carry states. The 138 odd records cover 70,656
supplied raw positions including padding. The smaller geometries also
check the integer congruence \(B^m X_{\rm out}\equiv f X_{\rm in}^2\)
modulo \(B^{2m}+uB^m+1\) for actual squares.

The cases include 18 dense chain steps with multipliers 1, 3 and 6,
four exact signed terminal steps, both sparse counterexamples and
two synthetic centered-coefficient stress cases. The latter include
the full 4,096-column width with two rows, all 64 production strips,
both kinds of row wrap and values near both signed lift limits.
The simulation supplies exact integers at the inverse output and
keeps the saved tail unpacked. Metal execution, physical layout and
timing require separate checks.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_handoffcheck.py
~~~

The low-priority CPU replay took 1.14 CPU seconds, 1.18 wall seconds
and 24,215,552 bytes peak RSS.
