# Fusing the fifteen-term twist with the paired carry

## Protocol before the word replay · December 21, 2026

Use the [fifteen-term field inventory](gfn_discovery_odd_fifteen.md)
and \(r=15,\ s=17,\ k=19,\ a=2\), giving \(b=8,\ t=1\)
in the phase formula. Choose the smallest odd d with
\(2^8d^{60}\ge2^{2535}\), rounding up the target bits per
length-\(2^{17}\) group. Check the actual row bound, both
multipliers and every phase. First compare the fused carry with
full integer arithmetic, including all extreme parities, both
wrap signs, signed Montgomery ranges and damaged weights. Use
the short period of the radices and physical moduli. Include
arithmetic controls with an omitted correction and incorrect
phase. Treat these as arithmetic fixtures without a prime label.

Column 13 of the old carry contains the negative lift quotient.
Append the low centered part of the small correction as column
14 and share the new paired product across twelve output rows.
The hypothesis is that this uses one additional wide product per
ring position, with no additional reduction. Charge the ordinary
and wide product prices to a paired weighted row, an unpaired
weighted correction and explicit postweighting. Reject any range
claim failing signed bounds or trajectory equivalence. Report
how much range correction the arithmetic margin can pay for.

After the range pilot fix an unscaled guard of \(.90Q\),
reciprocal scale \(2^{59}\), a signed 31-fraction-bit predecessor
and a 42-bit fractional row split at bit twelve. Require total
projection error below \(1/32\), including the signed wrap, for
both multipliers and every local radix. Test both guard signs,
zero, the units, a fractional-row alignment and a pseudorandom
panel with seed 202612220722. Use each valid sign representation
of the inverse words and an alternating one. Check a connected
30-word ring at full physical field size after the edge replay.

## Strip extension before tightening the slope

The first deterministic bound gives \(.86789Q\) at the fixture
and fails at the top of the [supply rectangle](gfn_discovery_odd_fifteen_supply.md).
Hold the entire enclosing interval \(2176510^2\le d\le2234380^2\)
fixed. Search a denominator within .001 of \(2^{60}\) in relative
units, charging the previous single low-word product for the lift
adjustment. Split the high bits of the predecessor constant and
approximate the low predecessor remainder by shifts and additions.
Keep both fractional projections. Require signed ranges, no extra
products under the common tariff, and an error that still gives
a uniform parity lift at the largest admitted d. Test both
endpoints and nearby denied values. Quantify correction headroom
and any remaining gap relative to the .99 guard.

The first refinement covers the rectangle, with a full-width
residual or slope crossing each predecessor boundary. Test a
signed 32-bit predecessor instead, with the same 50-bit rows
and products, and a digit allowance depending on d. Require a
monotone guard fraction and the same two endpoint controls.

## Result on the entire grid

Both refinements support \(4,737,195,780,100\le d\le
4,992,453,984,400\), including even products. The signed 32-bit
predecessor gives the smaller upper bound, **.998369670 Q**.
The full residual gives a constant digit bound of .502215
times the local radix. Both use the deterministic lift guard
\(.9988Q\) and one extra wide product per ring position.
The earlier \(.99Q\) guard at the larger digit margin admits
only part of the rectangle.

### Weighted rows

Use \(B=2^{32},\ h_0=2^{17},\ m=15h_0\), and the twelve primes
of the [terminal](gfn_discovery_odd_fifteen.md), with product Q.
Let \(M_j=Q/p_j\), \(D=d^4,\ R_i=D2^{v_{i+1}-v_i}\),
\(v_i=\lceil8i/15\rceil\). At each field choose \(t^{15}=2\).
Write \(w_i=t^{15v_i-8i}\), periodic with period 15. Then

\[
             R_i w_i / w_{i+1}=D t^8
\]

is independent of position. The inverse image after the signed
permutation has the form \(\rho_j w_i c_i\), with any known
nonzero transform scale. The isolated carry replay uses
\(\rho_j=15h_0B^{-5}\). With the [implemented terminal](gfn_discovery_odd_fifteen_review.md#scale-and-first-crt-word)
use \(\rho_j=3840h_0B^{-5}\) because its maps contribute
an additional factor of \(8^2\cdot4\). Absorb \(1/w_i\) into the usual
recovery constant \(B/(\rho_j w_i M_j)\) at setup. A signed
Montgomery reduction gives \(x_j=c_i/M_j\bmod p_j\).
Write \(c_i=\sum_j x_j M_j-hQ\). Append \(-h\) to x and Q
to M. The [diagonal parity](gfn_discovery_odd_twist.md#exact-deterministic-lift)
fixes the parity of h.

For \(\lambda=1,3\), let \(A_{ij}=[\lambda M_j/R_i]\),
where brackets round to nearest with ties upward. The projection
below computes \(Z_i=\sum_j x_j A_{ij}+\kappa_i\). For each
field, center the precomputed constants modulo p, use the signed
forward shift J (one negative wrap), and form

\[
\begin{aligned}
 Y_i&=\operatorname{mont}
       \left(\sum_j x_j[w_{i+1} A_{ij}]_p
                      + \kappa_i [w_{i+1}]_p\right),\\
 o_i&=\operatorname{mont}
       \left(x_p [\lambda w_i M_p/B]_p
                    -[D t^8]_pY_i+(JY)_i\right).
\end{aligned}
\]

Here \(x_p,M_p\) denote the input word and cofactor for this
output field. Thus \(B^2 o_i\equiv
w_i(\lambda c_i-R_i Z_i+(JZ)_i)\bmod p\). The sign of the
predecessor changes at index zero. For odd local radices the
output parity also includes \(R_i Z_i\bmod2\).

### Fourteen columns for the cost of thirteen

Split \(\kappa_i=l_i+2^{31}\delta_i\) with
\(|l_i|\le2^{30}\) and \(|\delta_i|\le2\).
Append \(l_i\) after \(-h\) and add
\([2^{31}\delta_i w_{i+1}]_p\) by selecting a prepared signed
offset. For each pair the transformation

\[
 x a+y b=(x+b)(y+a)-xy-ab
\]

shares \(xy\) across all fields and prepares \(ab\) once.
The first six shared products already exist. The seventh
replaces the old unpaired last column in every output row.
Only the shared \((-h)l_i\) adds a wide product. Both projection
rows still use the first thirteen columns. Tables depend on
the field, phase, base and multiplier. Their preparation,
selection traffic, shifts and additions need separate timing.

## Uniform deterministic projection

For signed inverse inputs up to \(p_j\) in magnitude,
\(T_j=\lfloor(p_jB+p_j^2)/(2B)\rfloor\) bounds \(|x_j|\).
Let \(M_*=\sum T_j+10=7,229,464,978\). A low-cost search
tried \(A=2^{60}-u2^{26}\), \(0\le u<16,000,000\), by
updating each remainder modulo \(p_j\) by subtraction. The
replay certifies the selected \(u=2,360,699\) directly. The
smaller reciprocal errors found at larger u lost margin in
the lift estimate.

\[
 W_j=[A/p_j],\quad T=\sum_{j=1}^{12}x_j W_j,\qquad
 E=\sum_{j=1}^{12} T_j|A-p_jW_j|/(A p_j)
       <4.338913\cdot10^{-10}.
\]

The sum of the twelve \(T_j/p_j\) is below eight. Hence the
error of \(T/2^{60}\) against \(\sum x_j/p_j\) is at most
\(E+8(2^{60}-A)/2^{60}<.001099287\).
Adding .9988 leaves less than one. Choose
\(\lfloor T/2^{60}\rfloor\) or its successor to match the
required parity. This recovers the unique h, with \(|h|\le8\).
Put \(L=T-hA\), \(S=[L/2^{29}]\). This uses one low-word
product \(hu\), already charged to the lift. On guard,
\(|L|<A\) and \(|S|<2^{31}\).

For the predecessor use its signed L and S, including the wrap,
and let

\[
 K=\left[\frac{2^{72}\lambda Q}{A R_iR_{i-1}}\right],
 \quad J_0=[K/2^{32}],\quad k=K-2^{32}J_0 .
\]

Since \(R_iR_{i-1}\ge 2d^8\), \(K\le18,570,471,093\).
Thus \(0\le J_0\le4\) and k is signed 32-bit. A shift,
addition or choice of zero implements \(J_0\) times a word.
The 30-bit predecessor contribution uses one signed wide product
in either variant,

\[
 P=\left\lfloor\frac{L J_0}{2^{10}}\right\rfloor
   +\left\lfloor\frac{S k}{2^{13}}\right\rfloor
 \quad\text{or}\quad
 P=2^{19} S J_0+\left\lfloor\frac{S k}{2^{13}}\right\rfloor.
\]

Only the latter needs just S across the boundary. Sign reversal
can be applied after widening. With \(F_j=[2^{50}
(\lambda M_j/R_i-A_{ij})]\), take \(U_j=[F_j/2^{20}]\),
\(V_j=F_j-2^{20}U_j\). Then

\[
 \kappa_i=\left\lfloor
 \frac{\sum x_j U_j +\lfloor\sum x_j V_j/2^{20}\rfloor
                    +P+2^{29}}{2^{30}}\right\rfloor.
\]

### Error and digit induction

Let \(z=d^8\), \(c_0=M_*/2^{51}+3/2^{30}\). Both bounds
include the fractional rounding error and the three final
truncations. For the first slope, the K rounding and discarded
low S remainder contribute at most \(2^{-13}\) each, using
\(|L|<2^{60}\) and \(|k|\le2^{31}\). For the signed-word slope
charge the S error against the full scale. The errors before
the final nearest rounding satisfy

\[
 \epsilon_{\rm full}\le 3QE/(2z)+2^{-12}+c_0,\qquad
 \epsilon_{\rm word}\le 3Q(E+2^{28}/A)/(2z)+2^{-13}+c_0 .
\]

The first is at most .002214262705. Set \(\beta=.502215\).
The second uses \(\beta(d)=1/2+\epsilon_{\rm word}+2^{-100}\).
By the [two-predecessor identity](gfn_discovery_odd_twist.md#simultaneous-carries)
the next magnitude at i is at most
\((1/2+\epsilon)(R_i+1)+3\cdot29h_0\).
The latter additive margin divided by \(R_i\), including the
extra rounding term, is below \(2^{-100}\). This proves the
digit invariant starting from balanced digits.

The [sharp phase](gfn_discovery_odd_check.md#a-sharp-phase-and-a-check-on-integer-endpoints)
has \(t=1\) and gives \(4\beta^2 m z\). With the full slope
its maximum is .998781292 Q. This bound admits d through
4,992,465,673,824 under .9988, or 4,986,946,052,233 at .99.
The replay checks the first rejected integer for both cutoffs.
For the signed-word variant \(\beta(d)=a+b/z\) with \(a>1/2\)
and \(b/z<1/2\), so the derivative of \(z\beta^2\) is
\(a^2-b^2/z^2>0\). The endpoints have \(\beta=.503147802\)
and .502111502, with guard fractions .658779843 and .998369670
rounded up. This closes the induction on the full grid.

### Integer safety and arithmetic costs

The clean signed reciprocal dot fits 64 bits. All paired factors
are signed 32-bit, including the last low correction and all
high fractional coefficients. The first wide stage can use
unsigned wrap for partial sums followed by the bounded signed
result. Use defined unsigned shifts and low words for damaged
inputs, including reinterpretation of the wrapped reciprocal
dot before the parity step. Even for an arbitrary signed
inverse word the magnitude of the first recovered word is at
most \(\lfloor(p+\lfloor p/2\rfloor)/2\rfloor\). With wrapped
T, \(|h|\le8\) and \(|L|\le2^{60}+8(2^{60}-A)\).
Use the low signed word for S in that case. Arithmetic safety
after damage still requires the ordinary checkpoint controls.

| Cap | Clean | Arbitrary signed inverse input |
| --- | ---: | ---: |
| Sum of absolute input limits plus 10 | 7,229,464,978 | 8,821,997,578 |
| Correction magnitude | 3,623,121,100 | 4,419,387,400 |
| First numerator magnitude | 4,529,579,193,345,245,186 | 5,398,340,227,271,491,586 |
| Quotient residue magnitude | 1,600,146,503 | 1,802,420,694 |
| Output magnitude | 835,653,267 | 878,388,079 |

For input mass M, the numerator bound is
\((M+2^{30})\lfloor p/2\rfloor+2p\), followed by division
by B and a \(p/2\) reduction allowance. With resulting bound Y,
the last numerator is bounded by
\(T_p\lfloor p/2\rfloor+Y(1+\lfloor p/2\rfloor)<Bp/2\).
The signed output lies strictly inside \((-p,p)\).

Charge the [common tariff](gfn_discovery_odd_check.md#tariff-and-inventory)
and 24 three-product constants per map pair. The inverse
unweighting folds into recovery throughout. The explicit
forward control skips the unit lane.

| Twist | Wide 1 products | Saved | Wide 2 products | Saved |
| --- | ---: | ---: | ---: | ---: |
| Explicit forward | 2,051,014,656 | −.40423% | 2,340,028,416 | 1.82568% |
| Extra product per output | 2,008,547,328 | 1.67469% | 2,321,154,048 | 2.61754% |
| Shared pair | 1,986,920,448 | 2.73340% | 2,277,900,288 | 4.43222% |

The last row gives 1.02810× / 1.04638× on products, leaving
35.5 / 67.1667 ordinary product equivalents per fifteen-word
group. Charging three per additional normalization, the 12th /
23rd erases the arithmetic gain. Conditional recentering after
each sum can avoid products, with addition and selection costs
outside this tariff. The weighted carry also changes tables,
setup and shuffles. No elapsed campaign saving is credited.

## Replay

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_odd_fifteen_carry.py`.
The [replay](gfn_discovery_odd_fifteen_carry.py) retains the
initial 42-bit pilot and both refinements. At each endpoint
and for each refined slope, 15,120 edge words and 2,160
connected words passed. Dropping inverse unweighting changed
12,096 edge words, using the current phase for the next phase
8,640, and omitting the high correction 2,160. The initial
pilot caught 1,008 high corrections. The connected panels
checked six successive modular updates of a 30-digit ring.

The initial and full-residual panels together took .60 CPU /
.61 elapsed seconds. The signed-word extension separately took
.42 CPU / .43 elapsed. Including development, the denominator
search and compiler, total timed work was 1.56 CPU / 1.66
elapsed seconds on low-priority M4 processes. Peak replay RSS
20,070,400 bytes, compiler 54,968,320. No GPU or cloud work.
