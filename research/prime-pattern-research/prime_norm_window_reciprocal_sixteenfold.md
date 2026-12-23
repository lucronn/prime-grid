# Local fold for the 16M reciprocal square

The [integer replay](prime_norm_window_reciprocal_sixteenfold.py)
uses nine base-\(2^{40}\) limbs for the [short progression](prime_norm_window_reciprocal_ten.md).
Four consecutive folded coefficients suffice for each ordinary output
digit. A single boundary calculation supplies a 12-digit correction
and a signed eight-bit top digit. The derivation assumes that the exact
signed square coefficients have already been recovered.

## Representation

Put \(B=2^{40}, H=B/2, A=B^m, D=16, L=DA\) and
\(N=L^2+uL+1\), where \(0<u<2^{360}\) and \(u=3\bmod 6\).
The production exponent \(166096404=40m+4\) gives \(m=4152410\).
The argument applies to every \(m\ge23\). Represent \(x\) by
\[
 X=\sum_{j=0}^{2m}d_jB^j\equiv Sx\bmod N,\qquad
 S=L/D^4=A/4096 .
\]
Allow ordinary digits \(-H-1\le d_j\le H\) and top
\(-129\le d_{2m}\le128\). The fold emits the narrower top interval
\([-128,127]\). The base-three and base-six starts use a single
digit \(d_{m-1}=\text{base}\cdot 2^{28}\).

An equivalent signed input to the linear square may have different
digits. The only arithmetic requirements of the fold are
\(|w_i|<2^{96}\) for each raw coefficient of that square and
\(0\le w_{4m}<2^{15}\). The top coefficient is the square of
the last input digit. This magnitude bound also covers a one-unit
recoding adjustment at either top endpoint. The magnitude and sign
must both be known. A standard signed 96-bit word covers only half
of this magnitude interval on each side of zero.

The input length is 8,304,821 and the full linear square has
16,609,641 coefficients, within \(2^{24}\). The scale is a unit
modulo odd \(N\), so for each \(f=1,3,6\) the desired output is
\(fD^4X^2/L\equiv S f x^2\bmod N\). For a final sign
\(\sigma=\pm1\), the inequalities
\[
 |X|<(129+.501)A^2,\qquad
 |\sigma S\pm N|\ge N-S>255 A^2
\]
exclude any other lift. Equality to \(\sigma S\) requires a single
nonzero digit \(d_{m-1}=\sigma 2^{28}\). Proceed from the bottom
modulo \(B\). Zero has just one representative in the ordinary
interval, and adding or subtracting \(B\) from the target digit
also leaves that interval. The final top must be zero. The
[Euler certificate](prime_norm_window_reciprocal.md#sparse-deterministic-certificates)
uses the negative sign.

## Two short convolutions

Write \(X^2=\sum_{j=0}^3 C_j A^j+t A^4\) by grouping consecutive
blocks of \(m\) signed coefficients, with \(t=w_{4m}\).
The identities \(L^{-1}=-u-L\), \(L^2=-1-uL\) and
\(L^3=u+(u^2-1)L\) modulo \(N\) give
\[
\begin{aligned}
 W&=D^4 C_0,\qquad V=D^2 C_3,\\
 F&=f(D^3 C_1-D C_3-uW+ut),\\
 G&=f(D^3 C_2-DW-uV+D(u^2-1)t),\\
 Y&=F+AG\equiv fD^4X^2/L\pmod N .
\end{aligned}
\]
Precompute nine unsigned limbs of \(u\) and eighteen of \(u^2-1\)
once per candidate. Only \(W,V\) require a full row of products
with the nine taps. Both top terms use the single scalar \(t\).

Before multiplication, shorten every shifted block independently.
For raw coefficient \(w\) with shift \(s\in\{4,8,12,16\}\)
contribute the following limbs at the current and next two positions.
\[
 (w\bmod 2^{40-s})2^s,\quad
 \lfloor w/2^{40-s}\rfloor\bmod B,\quad
 \lfloor w/2^{80-s}\rfloor .
\]
The first two lie in \([0,B)\) and the last has magnitude at most
\(2^{32}\). These windows can be extracted before shifting, so
no 112-bit shifted temporary is necessary. Each shortened row has
\(m+2\) signed coefficients of magnitude below \(3B\).
The two uses of \(C_3\) share the same raw loads. Keep the ten
spill positions of each of \(F,G\). In particular add the spill of
\(F\) to the beginning of the upper block before emitting digits.

## Local output and the signed remainder

Let \(n=2m\), and \(Y_i\) be the combined array of length \(n+10\).
As in the [radix-36 local rule](prime_norm_window_reciprocal_local.md),
split \(Y_i=\ell_i+B b_i+B^2 h_i\), where
\(\ell_i,b_i\in[-H,H-1]\). The bound \(|Y_i|<2^{90}\) proved below
ensures \(|h_i|\le1024\). With zero padding compute
\[
 T_i=\ell_i+b_{i-1}+h_{i-2},\qquad
 q_i=\lfloor(T_i+H)/B\rfloor,\qquad
 d_i=T_i-Bq_i+q_{i-1}.
\]
Because \(|T_i|\le B+1024\), every \(q_i\) lies in \(\{-1,0,1\}\).
The output range follows, and \(d_i\) depends only on
\(Y_{i-3},\ldots,Y_i\). No earlier quotient is an input.

The local identity before the boundary correction is
\[
 Y=\sum_{i<n} d_iB^i+K A^2,\qquad
 K=q_{n-1}+\sum_{j=0}^{11}T_{n+j}B^j .
\]
Only \(Y_{n-3},\ldots,Y_{n+9}\) are needed to compute \(K\).
Absorb \(q_{n-1}\) into the lowest coefficient of \(K\) to give
the signed array \(k_0,\ldots,k_{11}\), bounded by \(B+1025\).
Set \(c=(k_0+128)\bmod256-128\), replace \(k_0\) by \(k_0-c\),
and put \(k_{12}=0\). Then
\[
 K=256K'+c,\qquad
 K'=\sum_{j=0}^{11}
 \left(\lfloor k_j/256\rfloor+(k_{j+1}\bmod256)B/256\right)B^j .
\]
Here the divisions round toward minus infinity even on negative
coefficients. The next coefficient supplies the low eight bits
that would be lost by dividing each coefficient separately.
Every resulting digit of \(K'\) has magnitude below \(2B\).

Subtract the 12 digits of \(K'\) at index zero and the 20 terms of
\(16uK'\) at index \(m\) before applying the local output rule.
At \(m\ge23\) both edits miss the last three sites and the outgoing
tail. Thus \(K\) is identical after the edits. Write \(c\) at
index \(n\). The complete represented output is exactly
\[
 Y-K'(1+16uA)-K A^2+cA^2=Y-K'N .
\]
The four-coefficient rule automatically propagates the low correction
through the necessary neighbor digits. For example, edits at indices
zero through 11 can affect outputs through index 14.

At any point, including both the midpoint overlap and the corrections,
the absolute coefficient is bounded by
\[
 6\left(2\cdot9\cdot3B^2+19\cdot3B+17\cdot2^{15}B\right)
 +16\cdot9\cdot2B^2+2B<2^{90}.
\]
The first two terms inside the parentheses count both tap sums
and the four other shortened rows. The two top terms use at most
one limb each per position. The outgoing calculation first uses
this bound without the corrections, then the bound on \(K'\)
establishes the complete inequality.

## Tiling and checks

For a paired tile \([a,b)\), each outer raw block needs indices
from \(a-13\) through \(b-1\), clipped to the row. The 13 predecessors
cover eight tap offsets, two shortening offsets and three emission
offsets. The inner blocks need five predecessors. Tile zero also
fetches these four intervals at the far ends for the midpoint and
outgoing tail. It handles both corrections when its width is at
least 23. At the production length with \(J=\lceil m/256\rceil=16221\),
this gives \(4m+36J+1=17{,}193{,}597\) raw reads including \(t\).
Counting all nine taps, including repeated halo sites and the short
correction and top terms, gives
\(2(m+2+3J)9+12\cdot9+27=75{,}619{,}485\) products of differing
operand lengths. These are schedule counts. The replay uses dense
arrays at reduced lengths and measures no device throughput.

At \(m=23,41,65\) the replay checked 81 signed squares and 27
independent full-magnitude raw arrays against the congruence
\(L X_{\rm out}=fD^4\sum_iw_i B^i\bmod N\). Both endpoint signs
of the ordinary and top input boxes, three multiplier sizes per
geometry, and all three factors occurred. The 256 directed cases
with \(w_{3m-1}=(37B+z)B/4096\) as the sole nonzero coefficient
force \(K=37B+z\) for \(0\le z<256\) at \(f=1\). A separate tie
\(w_{3m-1}=H/4096\) yields last ordinary digit \(-H\) and top one.
Among these 365 single folds, 364 had nonzero tops and 184 were
negative. Both terminal signs passed and all 94 single-digit
alterations failed. Another 216 successive steps agreed with
direct modular powering, including the representation scale.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3.13 -B prime_norm_window_reciprocal_sixteenfold.py
~~~

The run used .24 CPU and .27 wall seconds on one M4 thread with
15,581,184 bytes peak RSS. The arithmetic checks assume exact
coefficient recovery. Establishing a sufficient CRT bound on
recoded inputs and costing the complete square are separate steps.
