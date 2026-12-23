# Host control for a scaled generalized Fermat square

The [C++17 oracle](gfn_skip_scale_oracle.h) uses GMP and a 64-bit
long. Link with `-lgmpxx -lgmp`. Call `scale_oracle::prepare` before
the transform. Save the eleven signed field planes immediately after the
inverse, before carry overwrites them. Pass these planes and the carried
output planes, parity bytes and original draws to `scale_oracle::verify`.
Both word arrays are field-major, with \(n=2^{21}\) words per field.
The first mismatch throws with an index and, where applicable, field.

## Independent construction

Use \(C=b^4\), with \(b=425666959249\cdot2\) or
\(55826137939\cdot16\). For \(m=n/2\), take

\[
x_i=37-\lfloor C/49\rfloor+(2\lfloor C/(64n)\rfloor+1)i+[i\ge m].
\]

The endpoints guarantee \(|x_i|<C/32\), so every squared coefficient
is below \(nC^2/1024<0.995ST\). The two halves have opposite digit parity
at matching offsets. Encode each digit as a centered \(x_i/R^2\) residue
with \(R=2^{32}\). The draw at each position uses the upper 14 bits
of a seeded 32-bit linear congruential generator, multiplied by four
and offset by two. This is a deterministic test vector.

Write \(x=L+X^mH\). The exact square in \(\mathbb Z[X]/(X^n+1)\)
is \(L^2-H^2+2X^mLH\). With common slope \(v\) and intercepts \(b,d\),
the low coefficient at \(t<m\) of a product of progressions equals

\[
(t+1)bd+v(b+d)t(t+1)/2+v^2(t-1)t(t+1)/6.
\]

Reverse both progressions for the high part. Each half of the resulting
square is cubic in its index, so three exact differences advance the
coefficients \(c_i\) with constant storage. Their parity is one at even
indices and zero at odd indices, by cancellation of pairs off the diagonal.

Use the notation of the [scaled carry derivation](gfn_skip_scale_split.md).
For each T field, check the saved inverse against
\(Rc_i/(ST_j)\pmod{q_j}\). For each S field, take the saved signed
representative \(u_{j,i}\) as supplied and form \(k_i=\sum_j u_{j,i} S_j\).
Require exact divisibility in

\[
d_i=(c_i-Ck_i+k_{i-1})/S,\qquad k_{-1}=-k_{n-1}.
\]

Divisibility around the whole cycle uniquely checks all six residue planes
because \(C-X\) is a unit in each S field. Signed representatives affect
the integer lift, so the check retains their actual signs.

For \(a\) in \(\{1,3\}\), evaluate the floor of
\(ad_i/C+U_i/65536\) with GMP. The projected carry may select the
adjacent floor only within \(2.457\cdot10^{-8}\) of a boundary.
In this interval, the following output parity identifies which correction
\(h_i\) was used since \(e_{i+1}\equiv c_{i+1}+k_i+h_i\bmod 2\).
The sign flip at wrap preserves parity. Check \(|h_i|\le14\),
\(|e_i|\le C\), every output parity bit and every \(e_i/R^2\) residue
using \(e_i=ad_i-Ch_i+h_{i-1}\) with \(h_{-1}=-h_{n-1}\).
This accepts mathematically admissible neighboring carries and checks
that the entire output agrees with the selected carry.

## Oracle controls

Compiled with Clang C++17 at `-O3 -Wall -Wextra -Werror` with UBSan
enabled and recovery disabled. A temporary copy changed
only the length to 128. An independent Python integer fixture computed
\(c\) by direct pairwise convolution with signed wrap. It solved
\(k_{n-1}=(\sum_i c_i C^i)/(C^n+1)\bmod S\), then walked backward
by \(k_{i-1}=Ck_i-c_i\bmod S\) and centered \(k_i/S_j\bmod q_j\).
It rebuilt the signed lift and formed exact outputs with integer floors.

- Both base choices crossed with both multipliers passed, including
  input planes, parity and draws. The four runs used zero adjacent floors.
- All 384 single-bit corruptions were rejected. At indices 0, 63, 64 and
  127, flip the low bit of each of the eleven saved and eleven output
  fields, the output parity and the draw separately, for each run.
- All 72 synthetic boundary assertions passed. At indices 0, 1 and 127,
  test both indicated parities on either side of a floor and check
  rejection of the alternate floor at distance about \(10^{-6}\).
- At production length both constructor guards passed. A separate probe
  matched the cubic extrapolation and coefficient parity at six offsets
  in each half for both bases, including the last two positions.

These controls test the oracle. A full transform and carry run requires
its own result against the saved inverse and output buffers.
