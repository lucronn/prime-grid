# Simultaneous returns to a short formula at the exact proof bases

## Protocol · December 20, 2026

The [compact-state study](prime_norm_window_wheel_quarticcompact.md)
left the first exact powers open just beyond its norm
limit. The hypothesis is that a block of initial pure
squares might end at a short quotient on a significant
share of the physical panel. Use the same two allowed
scalings and signed 64-bit magnitude bound. No screening
labels, model fitting or holdout access. Give any such
jump free recognition and evaluation.

For an exponent interval starting at \(A\), set \(T=2^A\).
A compact hit gives one cubic congruence for the same
integer \(W=b^{2^s}/T^q\) against a quartic evaluated at
\(uT\) for \(u=2^{a-A}\). For six remove as many whole
powers of \(T\) as possible. Prove absence for the next
powers through 27. Then use the agent's simultaneous
interpolation to bound the count of distinct hits across
**all** rows, allowing repeated exponents and common
integer divisors. Seek at most one possible hit per base
at 28, four at 29, 40 at 30, and a nontrivial bound at
31. Stop this line if the bound leaves less than one
percent of the physical panel and the entire free prefix
has negligible value at measured T4 speed.

Prove the denominator and coefficient estimates before
using them. Check the physical intervals with integer
bounds, and the divisibility identity independently
on small examples including noncoprime moduli, opposite
signs, unit shifts and nonunit coefficients. Use two
different implementations of interpolation. Include a
corrupted congruence and repeated identical polynomials
as controls. Compare an exhaustive small compactness
test with direct modular powering. Test the separate
joint restriction when both 3 and 6 return at the same
stage by canceling the common power. Keep any result
about representation separate from primality or a
ranking signal.

Price an ideal prefix across the measured schedule,
including independent proof and fixed charges. Target
under three CPU seconds on one low-priority M4 thread.
No GPU, cloud, new candidate labels or full-size powers.

### Joint refinement after the first run

The nearest-remainder check left only 19 stage/exponent
pairs from 33 through 38 and none elsewhere from 28
through 51. For these 19 try stronger row-specific
height bounds. Apply six Graeffe root squarings to
the defining quartic. Use exact coefficient bounds
on its Mahler measure and \(h(2^r\alpha^j)\ge jh(\alpha)\)
to reject more rows. Check actual widths and TF17
membership of the remaining labels. Also try to build
two compact quotients with the required ratio by
splitting \(j\) evenly over four powers and distributing
the signed binary shift. A constructed ratio is a
control on the necessary condition, with the actual
two proof powers still unknown.

## Results

Across 109,970,845 eligible labels, at most **one
per base** can have a compact output at stage 28.
No initial power at stages 6 through 27 for three,
or 5 through 27 for six, can be compact. At stage
31 the respective upper counts are 440 and 150.
They bound opportunities for a short representation.
No actual compact return or prime is inferred.

### A common integer across a whole exponent interval

Let \(A\le a_i\le A+\Delta,\ T=2^A,\ u_i=2^{a_i-A}\),
\(X_i=u_iT,\ F_i(Y)=f_i(u_iY)\) for the
[quartic family](prime_norm_window_wheel_quarticrows.md),
and \(N_i=F_i(T)\). These irreducible polynomials are
distinct even at a common exponent, since the constant
term fixes the scale and the remaining coefficients
recover the label. For \(m=2^s\) take \(q=0\) for
three or \(q=\lfloor m/A\rfloor\) for six. The
integer \(W=b^m/T^q\) is common to every label.

In the \(i\)-th field use the power basis and the
induced matrix one-norm. Multiplication by the root
or its inverse has norm at most 241. A permitted
denominator, including its optional square shift,
has multiplication norm below \(2^{106}\).
Its determinant \(D_i\) is nonzero with absolute
value below \(2^{424}\). The adjugate has norm below
\(4\cdot2^{318}\) by the minor bounds. Multiply
by the numerator and by \(u_i^q\alpha_i^{-q}\) to get
a cubic \(P_i\) satisfying
\[
 D_i W=P_i(X_i)+J_i N_i,\qquad
 \|P_i\|_1\le2^{410+8q}u_i^q .
\]
All coefficients and \(J_i\) are integers. This
uses only the original denominator's invertibility
at \(X_i\). There is no need to divide by \(D_i\)
modulo the integer modulus.

### Interpolating at distinct quartics

Suppose \(k\) labels return. Let
\(G_i=\prod_{j\ne i}F_j\) and let \(V_i(Z)\) be
the cubic inverse of \(G_i(Z/u_i)\) modulo \(f_i(Z)\)
over the rationals. For \(u_i\le u_j\) use the
positive integer
\[
 R_{ij}=\frac{|\operatorname{Res}(F_i,F_j)|}{u_i^{16}}
 =|\operatorname{Norm}_i f_j((u_j/u_i)\alpha_i)|.
\]
In the opposite direction this is also the absolute
norm in the \(j\)-th field of
\((u_j/u_i)^4 f_i((u_i/u_j)\alpha_j)\).
Thus \(R_{ij}\) clears the inverse in either field
by the adjugate formula. The matrix bound gives
\(R_{ij}\le2^{136+16|a_i-a_j|}\).
Put \(D=\prod_i|D_i|\prod_{i<j}R_{ij}\).
Summing interval distances across each cut, at
most \(\lfloor k^2/4\rfloor\) pairs cross, so
\[
 \log_2 D\le B=424k+136\binom{k}{2}
                   +16\lfloor k^2/4\rfloor\Delta.
\]

To bound the *rational* inverse independently of
the separation, write \(C_i\) for multiplication
by \(\alpha_i\) and \(r=u_j/u_i\). For
\(r\le2^{-14}\), \(f_j(rC_i)\) differs from the
identity in norm by at most
\(239/64^2+1/64^3+1/64^4<1/2\).
For \(r\ge2^{14}\) factor out \(r^4 C_i^4\)
and apply the same estimate in reverse, with
\(1/64+239/64^2+1/64^4<1/2\).
For intervening ratios multiply the matrix by
\(\max(1,r^{-4})\) to get an integral matrix of
norm below \(2^{90}\). Its determinant has magnitude
at least one. Undoing the scaling after the
adjugate bound gives inverse norm below \(2^{340}\)
in all cases.

Set \(H_i=V_i P_i/D_i\bmod f_i\) and
\(R(Y)=\sum_i H_i(u_iY)G_i(Y)\). The degree is
at most \(4k-1\). Products of the individual
inverse bounds, the cubic rescaling, and
\(\|F_j\|_1\le2^8u_j^4\) give
\[
 \log_2\|R\|_1\le C=410+8q+(q+4k-1)\Delta
                 +348(k-1)+\lceil\log_2 k\rceil
\]
for nonzero \(R\). The integer \(D\) clears every
coefficient. Moreover
\[
 \prod_i N_i\ \mid\ D(W-R(T)).
\]
Indeed \(\sum_i V_i(u_iY)G_i(Y)=1\) exactly by
interpolation and degree. In each summand of the
difference use \(D_i W-P_i(X_i)=J_i N_i\).
The polynomial division remainder used in \(H_i\)
also changes the evaluation by a multiple of \(N_i\)
after clearing denominators, since \(f_i\) is monic
in the unscaled coordinate. Multiplying by \(G_i(T)\)
supplies all other factors. This proves product
divisibility even when the integer moduli overlap.

### Integer size contradictions

Put \(d=\lfloor\log_T W\rfloor\) and
\(k=\lfloor d/4\rfloor+1\). Check
\[
 A>B+C+k+3,\quad
 2^C T^d<W<2^{-B-2}T^{d+1}.
\]
Both cleared terms are then below half the product,
using \(\prod_i N_i>2^{-k}T^{4k}\), hence \(W=R(T)\).
A polynomial of degree at most \(d\) is too small.
One of degree at least \(d+1\) has a leading
coefficient of magnitude at least \(2^{-B}\), with
the lower terms too small to cancel half its value.
This is a contradiction. At most \(k-1\) hits occur
in the interval. The \(k=1\) case already suffices
through 27, including six at 27 where the original
power exceeds the modulus.

Use the bit length of \(3^{65536}\) to bracket
\(\log_2 3\) between consecutive multiples of
\(1/65536\). Every interval calculation uses both
endpoints. In the adaptive check, fix the left end
and binary search the largest permitted width, then
continue at the next uncovered exponent. At fixed
left end all three margins are nonincreasing in
width. Even the smallest positive slack of one bit
is after rounding outwards.

| Base | Stage | \(d,q\) | Fixed width | Fixed cap | Adaptive blocks | Adaptive cap |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 28 | 5, 0 | 1,048,576 | 1 | 1 | 1 |
| 6 | 28 | 5, 3 | 1,048,576 | 1 | 1 | 1 |
| 3 | 29 | 10, 0 | 1,048,576 | 2 | 1 | 2 |
| 6 | 29 | 10, 6 | 524,288 | 4 | 2 | 4 |
| 3 | 30 | 20, 0 | 262,144 | 20 | 4 | 20 |
| 6 | 30 | 21, 12 | 131,072 | 40 | 4 | 20 |
| 3 | 31 | 40, 0 | 2,048 | 5,120 | 44 | 440 |
| 6 | 31 | 41, 25 | 16,384 | 640 | 15 | 150 |

### A joint obstruction through stage 51

If both bases have compact outputs at stage \(s\)
on one label, their quotient represents \(2^m\).
Write \(m=ja+r\) using the nearest integer \(j\).
The two lifts must have quotient \(2^r\alpha^j\)
provided the norm argument lifts the relation.
For either sign of \(r\) clear the binary denominator
before taking norms. All root magnitudes and their
reciprocals are below 17 by the two quartic equations.
For the four values \(x=\log_2|\sigma\alpha|\)
we have \(|x|\le33/8\) and mean zero. Bounding
the convex function \(\max(r+jx,0)\) by its chord,
and using the reciprocal for negative \(r\), gives
\[
 h(2^r\alpha^j)\le\max\{|r|,(|r|+33j/8)/2\}.
\]
The two binary coefficients have no common finite
factor since \(\alpha\) is a unit. The norm of the
cleared difference is bounded by two to the power
\(4(1+152+h(2^r\alpha^j))\). Through stage 51 the
largest possible \(j\) is 27,114,372. The bound is
strictly below \(N\) even using the largest possible
remainder and smallest \(a\) simultaneously.

After lifting, \(h(2^r\alpha^j)\le132+10h(\alpha)\le152\).
This height is at least both \(|r|\) and \(jh(\alpha)\)
by taking the reciprocal if necessary. The weaker
triangle estimate and the [unit bound](prime_norm_window_wheel_quarticcompact.md)
already require \(j\le3404\). Scanning the short
intervals \(|2^s-ja|\le152\) leaves just 19
stage/exponent pairs, all in stages 33 through 38.
For each row, form the monic polynomial of the four
64th powers by six root squarings. Its largest
absolute coefficient divided by the corresponding
binomial coefficient bounds \(\mathcal M(\alpha)^{64}\)
from below, and its Euclidean norm bounds that
quantity from above. The resulting integer tests
for \((j-10)h(\alpha)\le132\) and
\(|r|\le132+10h(\alpha)\) reduce 1,717 eligible
stage/label incidences to 111. Just 26 survive TF17,
with 23, 2 and 1 at stages 33, 34 and 35.

Splitting \(j\) into four near-equal powers and
placing the binary shift on the numerator or
denominator constructs exact pairs of compact
quotients with the required ratio in 16 cases.
Three survive TF17, all at stage 33, with
\((a,v)=(83397423,17),(83397423,-5),(83397424,1)\).
The ratio condition alone cannot disqualify those
examples. It gives no evidence either actual proof
power has been reached.

### Controls and price

The [replay](prime_norm_window_wheel_quarticreturn.py)
compared rational polynomial interpolation with
an independent power-basis linear solve on 60
systems through 11 quartics. These included 33
with noncoprime integers and 45 with repeated
exponents. All 24 deliberate corruptions with
invertible clearing factor failed divisibility,
and identical polynomials failed the resultant
check. An exhaustive tiny quotient alphabet and
558 direct power checks found 107 toy hits and
29 joint hits. Small cases admit genuine returns.

Grant every slot and the independent wider proof
31 free squares regardless of the bounds. Under
the [first full T4 timing](prime_norm_window_wheel_quarticdevice.md)
and the frozen 11 releases with 2,193,248 slots,
the .8 ns price falls from 524,656.389350 to
524,656.340545 years. The 1 ns price falls from
524,663.080603 to 524,663.031797 years. Either
saves at most 17.8264 days over the entire search,
about **.00000930%**, or 1.000000093×. This includes
the original preparation, handoff, corrections,
proof and reserve, with the same .500000134486
conditional score and survival assumptions. The
100-million-digit arithmetic price is a short-run
measurement extrapolated across labels and time.
Retire the initial compact prefix as a material
source of savings. No result here tests an arbitrary
jump much later in the chain.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticreturn.py
~~~

The final run used 1.00 CPU and 1.03 wall seconds.
Including the polynomial API probe and preliminary
checks gave 2.57 CPU and 2.90 wall seconds, peak
RSS 45,809,664 bytes on one M4 thread. The price
uses the archived timing and census from the device
study. No new GPU, cloud, target powers or prime labels.
