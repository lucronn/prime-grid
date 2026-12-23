# A common parity for the generalized Fermat quotient weights

## Scope · December 21, 2026

The [compact row carry](gfn_skip_slope.md#native-cost-and-sensitivity)
already applies the multiplier \(a=1,3\) through precomputed constants.
On both timing inputs the tripled arithmetic body has 196,608 extra
warp visits at equal branch choices, about 0.116% of a step. Its
quotient and the ordinary quotient each have six odd whole weights.
Test a different integer split that removes those masked contributions
for either multiplier. Require the original integer quotient, every
Montgomery numerator, both predecessor signs, the 14-bit midpoint
budget and defined damaged-input arithmetic. Separate the established
inverse from the proposed scaled last roots. Keep the prior source
packages available as controls.

## Exact change of split

Let \(Q=\prod_{j<11}q_j,\ M_j=Q/q_j,\ M_{11}=Q\). The lifted vector
\(t=(t_0,\ldots,t_{10},-h)\) satisfies \(c=t\cdot M\) on guard.
All \(M_j\) are odd. Thus \(\sum_j t_j\) has the diagonal bit of c.
This parity relation also follows directly from the choice of h
when the incoming words are damaged. Put \(U=2^{30}, L=2^{24}\)
and denote rounding to nearest with ties toward positive infinity
by brackets. For radix C the current split uses

\[
 x_j=aM_j/C,\quad w_j=[x_j],\qquad
 F_j=[UL(x_j-w_j)],\quad H_j=[F_j/L],\quad l_j=F_j-LH_j.
\]

For a fixed bit b replace all twelve whole weights by
\(w'_j=2[(x_j-b)/2]+b\). Set \(\delta_j=w'_j-w_j\), of magnitude
at most one. The same rounding rule at every integral translation
gives \(F'_j=F_j-UL\delta_j,\ H'_j=H_j-U\delta_j,\ l'_j=l_j\).
For the original signed predecessor P and draw u, the short correction

\[
 s=\left\lfloor
 \frac{t\cdot H+P+2^{14}u+\lfloor t\cdot l/L\rfloor}{U}
 \right\rfloor
\]

becomes \(s'=s-t\cdot\delta\). The integer quotient
\(Z=t\cdot w+s=t\cdot w'+s'\) has parity
\((s'\bmod2)\mathbin{\mathrm{XOR}}(b\mathbin{\mathrm{AND}}\text{diagonal})\).
For b zero the compiler can use the low bit of the short correction
alone. The diagonal still enters the coefficient lift and digit output.

In **every** field row add \(\delta_j\) to the old centered integer
representative for column j. Keep this exact sum even at a centering
boundary. The new dot plus \(s'\) is then the identical signed integer
passed to Montgomery reduction. This preserves the exact emitted
words, the next digit parity and every rounding tie. The two changes
to the whole row and fractional row must travel together.

## Range and projection checks

For \(R=2^{32}\) use \(T_j=\lfloor3q_j/4\rfloor\) for both the scaled
input envelope and the bound after arbitrary signed source words in
the existing recovery. Take \(T_{11}=8\) and \(A=\sum T_j=8953528328\).
An external source that supplies the t words directly must enforce
these bounds or separately establish its own damaged-input behavior.

The two allowed high weights at each column straddle zero and differ
by U. Their absolute values sum to U, even at
ties. Test the even version first and require

\[
 \sum T_j|H'_j|+2^{45}+U+A+1<2^{63}.
\]

The added terms cover any signed 32-bit predecessor times an unsigned
32-bit scale shifted right 18, the full draw, and the low dot shifted
right 24. The odd version passes whenever the even one fails, since
\(AU/2+2^{45}+U+A+1<2^{63}\). The low dot fits by \(AL<2^{63}\).
Both paired operands fit signed 32 bits by \(\max T_j+U<2^{31}\)
and each six-term cross constant fits by \(6U^2<2^{63}\).
The paired sums use unsigned wrap and their final signed values equal
the dense dots. Every modular numerator has magnitude at most
\(A(\lfloor q/2\rfloor+1)+2^{33}\). The [integer checks](gfn_skip_parity_shift.py)
also bound each resulting quotient word and the final output numerator
for the original emission constants.

The fractional error is preserved exactly. For the [signed
predecessor](gfn_skip_slope.md#exact-signed-range-and-projection)
take \(W_j=[D/q_j]\) and \(E=\sum_{j<11}T_j|D-q_jW_j|/(Dq_j)\)
with the respective clean caps. For the old recovery these are
\(\lfloor(q_jR+q_j^2)/(2R)\rfloor\). For scaled roots take
\(\lfloor3q_j/4\rfloor\) and also require a clean
\(\sum_{j<11}|t_j|/q_j<7.14\). This additional condition matters.
The individual scaled caps alone admit a signed top beyond
\(2^{63}-1\). The top divided by \(2^{60}\) is bounded in magnitude
by \((7.14+E)D/2^{60}\) under the additional condition. In either
case the distance to h after the denominator approximation is below
one on the \(.995Q\) guard. The first ten products fit on damaged
inputs, the final unsigned addition permits wrap, and the selected
signed h stays in \([-8,8]\).

For clean cap sum \(A_0\) including eight for h, the absolute floor
argument error is bounded by

\[
 3(10543)(E+2^{28}/D)+.996D/2^{78}+2^{-30}
 +A_0/2^{55}+10^{-10}.
\]

| Input | D | Upper top magnitude divided by \(2^{60}\) | Upper floor error |
| --- | ---: | ---: | ---: |
| Current recovery | 1152794012797632512 | 6.889009 | 0.000030069612 |
| Scaled roots under the extra bound | 1152816599493771264 | 7.139351 | 0.000026524000 |

Both clear \(2/65536=0.000030517578125\), the [14-bit midpoint
limit](gfn_skip_slope.md#interior-thresholds-and-retries). The second
case assumes the scaled inverse provides the required CRT residues
and clean and damaged bounds. This check samples admissible representatives
directly. The scaled inverse and its fault behavior require a separate
implementation check.

## Replay and next experiment

The [pilot](gfn_skip_parity_shift.py) exercised the two timing inputs
and both radix endpoints with multipliers one and three. In all
eight combinations the even choice passes. The largest absolute
high weight was 1,072,754,434 and the largest damaged high dot
bound was below 0.707 of \(2^{63}\). A synthetic extreme forced
the odd fallback. Each parity matched 2,272 exact quotients against
the unsplit 54-bit integer formula, including 1,280 odd diagonals.
There were 768 further damaged-vector checks. Omitting the matrix
shift would change 2,240 integer numerators in the first field
alone. Keeping the earlier parity correction with the new short
word would flip 1,154 quotient bits.

Apply `sources(data)` from `gfn_skip_parity_shift.py` to a source map
from `gfn_skip_slope_native.sources("row_"+point)`. It returns a copy
with only the carry and its plan changed. The specialization lookup
uses the original high row, independent of slope and recovery weights.
The resulting package fingerprints for the current recovery are

~~~
one   9cc9a1095985700156e72d4d677d1db1af44f44890ad11bd3238655ceeb31177
four  7975310eac0c61d424305c2cac8c15107e83640fe8e518979c975f8d31271112
~~~

Single-thread M4 replay took 1.14 CPU and 1.38 elapsed seconds,
peak 75,038,720 bytes. The next tests are an independent generated
word replay and native instruction counts on both bases. No GPU
timing or discovery credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_parity_shift.py
~~~
