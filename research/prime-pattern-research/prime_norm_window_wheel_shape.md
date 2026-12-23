# A packed ordinary rank in place of the two-band determinant

## Protocol · 2026-12-20

Use the [two-band ordinary progression](prime_norm_window_wheel_twobands.md)
with \(L=2^{19}\), 16 panels, \(R=2^{166096532}\),
\(V=2^{166096644}\), its fixed passing lower residue and
no prior exclusions. Try \(S=16L,\ w=1+St\) and
\(a_j=jLw+St_j\) with independent draws for the slope
and offsets. A packed rank is \(r=jL+i\).

Predict that ordinary signed Euclidean division by the
low power of two and one 23-bit inverse of the wheel
give a single high equality for the two coordinates,
with one rank carry and at most 17 ordinary interval
queries across all panels. Compare the 64-query
two-band reference. Count all preparation, large
products, query construction, hits, digits, proof and
replay. Also derive the closest unshaped version using
the same idea on the original draw before attributing
any saving to the new sampler.

Check the GRH modulus for every panel gap and the padded
ordinary endpoints. First try full uniform words below
\(R\), then the shared random denominator with rounded
numerators. Account for the different conditional panel
means. Compare the shortest passing denominator with
the original seed and require .50 after all losses.
Test the exact reader against direct integer levels
including signed quotients, false low remainders, both
carry values, all rank endpoints, both arms and address
zero. Check the nonuniform probability transfer and
any stronger common-mean claim on tiny controls. Use one
low-priority local thread, no production inputs,
predictive holdouts, GPU or cloud.

### Matched unshaped variant before the first replay

On the original draw take \(S=2^{64}\) and normalize
the rank digit by \(Pw\bmod S\). Bound overlapping
offset intervals using the rounding-error atom and
compute the exact expected number of ranges via the
uniform long intercept. Include a second carry for
offsets near \(S\). For the shaped variant clip the
conditional means to a common interval and use a
multiaffine estimate for the two-arm success law.

For an acquisition cost control compare the full
two-band keys, a one-component centered inverse and the
ordinary shear on matched synthetic energies at 2,048
and 8,192 bits. Use 12 batches, seed 20261223, both
method orders, a 61-bit lower prime exponent, 16 panels
of length \(2^{19}\), 32 horizontal and 64 vertical
energies per batch, planting rank hits and repeats.
Charge fresh setup, all unary keys, indexing, range
lookup and decoding separately from mock-input creation.
Use feasible wraps in the two-band comparison. Require
identical full counts against ordinary integer sums
and lower pooled CPU for a timing gain. Keep tiny
signed norm tests independent of this kernel timing.

## Result

The original odd slope already permits a full exact
join using **one 64-bit inverse and one word-times-long
product per supplied coordinate**. No long inverse,
determinant or division by an odd integer enters the
per-coordinate key. The unchanged sampler retains the
[.51069252 conditional floor](prime_norm_window_wheel_twobands.md).
Across the two small timing runs the new reader used
21.699 ms of CPU versus 151.564 ms for a two-band
reader with impossible wraps removed, **85.68% saved
or 6.985×**, and 125.903 ms for a centered inverse,
**82.77% saved or 5.802×**. These are supplied-energy
benchmarks. Producing or indexing the physical unary
lists remains unsolved.

A deliberately shaped step makes the 23-bit address
visible without a slope inverse. At most 17 ordinary
range queries then suffice for all panels. Its
short-seed version gives .50493479 under the same
probability and execution assumptions. The original
step also needs at most 17 ranges except on a set of
draws of probability below \(1.092\cdot10^{-10}\).
Both versions always check the full level and rank.

### One signed quotient and a short digit

Write \(A=2^{110730963},\,D=4A,\,P=\prod_{5\le p\le 2^{25}}p,\,
H=AP,\ X=2^{332192808}\). Use the [passing residue and
ordinary levels](prime_norm_window_wheel_twobands.md)
with \(B=(X+1+3D-17)/72+Ac\),
\(R=2^{166096532}, V=2^{166096644}, L=2^{19}\).
For panel \(j\) the target is
\[
 f(x)+g(z)=B+Hv+H(a_j+iw),\qquad 0\le i<L ,
\]
with \(f(x)=2x^2+x,\ g(z)=9z^2-2z\), and \(v\)
uniform below \(V\). There are 16 panels, eight per
arm. Use the fixed lower wheel without upper strikes
or prior exclusions. Keep both signed clips. Define
the two unary inputs \(U_x=f(x)-B-Hv,\ U_y=-g(z)\).

Take \(S=2^{64}\) and \(\Theta=Pw\). Once per draw
invert the odd \(\Theta\bmod S\). For either unary
use Euclidean division with nonnegative remainders,
including at negative inputs,
\[
  U=A Y+\alpha,\qquad
  z_U=(\Theta^{-1}Y)\bmod S,\qquad
  k_U=(Y-\Theta z_U)/S .
\]
Only the low 64 bits of \(Y\) are needed for \(z_U\).
Both divisions are shifts. For each panel precompute
\[
  b_j=(\Theta^{-1}P a_j)\bmod S,\qquad
  d_j=(P a_j-\Theta b_j)/S.
\]
Use the same formulas with \(z_x,k_x,z_y,k_y\) naming
the corresponding unary digits. Then the exact ordinary
equation is equivalent to
\[
  \alpha_x=\alpha_y,\quad k_y=k_x-d_j-\lambda\Theta,\quad
  b_j\le z_x-z_y+\lambda S<b_j+L.
\]
Indeed \(Y_x-Y_y=\Theta(b_j+i)+Sd_j\). Reduction
modulo \(S\) fixes the digit difference, and substitution
gives the displayed high equality. Conversely return
\(i=z_x-z_y+\lambda S-b_j\). There is no wrap in the
high equality. This remains valid when different
panels have identical offsets or repeated sites.

Group the vertical entries by \((\alpha_y,k_y)\)
and sort each list of \(z_y\), retaining multiplicity.
Let \(e=z_x-b_j\) and start at \(\lambda=1_{e<0}\),
so \(e'=e+\lambda S\in[0,S)\). Query the indicated
group for \(z_y\in[e'-L+1,e']\). If \(e'<L-1\),
increase \(\lambda\) by one and query the next group
on the translated interval \(S+[e'-L+1,e']\).
**The second carry can be two** when \(b_j\) is near
the upper endpoint. Every returned rank contributes
to parity and to the address XOR in its arm. Only
the parity of the first arm and the local address
XOR of the chosen arm need be released.

On the original draw \(w<2R\), so \(\Theta<2^{214499451}\)
and \(\Theta z_U<2^{214499515}\). A 64-bit limb
implementation requires at most 3,351,554 limb
products per supplied unary, plus linear carry,
subtraction and key operations. The corresponding
large key has up to 110,730,963 low bits and about
221.46 million high bits. Precise comparisons must
still retain the full signed high value. A small
index alone does not establish equality.

### How often does a panel split?

For fixed \(w,a_j,x\), changing \(v\) changes \(z_x\)
by \(-w^{-1}v\bmod S\), with the other terms fixed.
Since \(S\mid V\), the expected number of ranges at
each horizontal input, before any data-dependent
pruning, is exactly
\[
 16+16(L-1)/S=16.0000000000004547\ldots .
\]
No independence between horizontal coordinates is
needed. The worst possible count is 32.

In fact there is a uniform bound for nearly all
short draws. In the original law
\(a_j=1+\lfloor(hR+b')/q\rfloor\) for
\(2^{61}<q<2^{62}\), with \(0\le b'<q\) and
\(\Pr(h=i)=4\min(i,q-i)/(q^2-1)\).
Put \(e=q(a_j-1)-hR\), with \(-q<e<q\).
Because \(S\mid R\) and \(2q<S\), an \(a_j\bmod S\)
fixes at most one signed \(e\). This fixes \(h\)
modulo \(q\), hence the actual \(h\). Every atom
of \(b_j=w^{-1}a_j\bmod S\), conditional on \(q,w\),
therefore has mass at most \(2/(q+1)<2^{-60}\).
The 16 offsets are conditionally independent. Two
circular length-\(L\) intervals overlap for at most
\(2L-1\) relative starts. The probability of any
overlap is at most
\[
       \binom{16}2(2L-1)2^{-60}<1.092\cdot10^{-10}.
\]
If disjoint, at most one interval splits at any
horizontal digit. The implementation processes all
intervals even on the exceptional draws, with zero
probability debit.

### Shaping the actual progression

Alternatively take \(S=16L=2^{23}\), draw \(0\le t,t_j<R\),
and put
\[
     w=1+St,\quad a_j=jLw+St_j,\quad
     a_j+iw=(jL+i)w+St_j .
\]
The fixed low one keeps the slope odd. Now
\(b_j=jL,\ d_j=Pt_j\) deterministically and
\(\Theta^{-1}=P^{-1}\bmod S\) can be precomputed
before the draw. The 16 intervals partition the
low digit. At most one extra range is required for
all panels, every carry is zero or one and the digit
difference modulo \(S\) is the full packed address.
Dropping the low one and using \(w=St\) would lose
invertibility and erase this rank digit.

All shifts are below \(S^2R=2^{46}R\). The padded
prime indicator \(f_0(y)\) on \([0,V+2^{47}R)\)
has squared norm at most \(Vp^*\), where
\(p^*=p_+(1+2^{-65})\) and \(p_\pm\) are the
[original conditional bounds](prime_norm_window_wheel_twobands.md).
The new endpoint lies well inside \(2X\).
For a panel offset the GRH step in lift units is
\(S\), and for a within-panel gap \(1\le g<L\)
it is \(Sg\). All prime factors of these steps
already divide \(18DP\). Even \(18DPSg\) has fewer
than 160 million bits. Averaging over \(R/2\) values
still gives the original endpoint cost below
\(2^{-95}\) per slot. When shifting to the first
prime of a pair enlarge its interval by \(2^{46}R\)
before averaging the slope. The other prime stays
inside the padded range. This permits the initial
offset to depend on the slope.

With independent full uniform \(t,t_j<R\), the
conditional panel means given \(v,w\) lie in
\([Lp_-,Lp_+]\), and the expected factorial pair
moment per panel is at most \(L(L-1)p^*p_+\).
The [panel bound](prime_norm_window_wheel_panels.md)
then gives .515494732524 after debits. This uses
373,717,211 input bytes before separate alignment.

### The same short denominator with unequal panel means

Use the original 61-bit lower prime exponent and
independent rounded draws
\(t=\lfloor(hR+b')/q\rfloor\) for all 17 parameters
given \(q\). The [real-frequency bounds](prime_norm_window_wheel_twobands.md)
hold after multiplying by either \(S\) or \(Sg\).
Let \(M_j,U_j\) denote conditional prime mean and
second factorial moment on panel \(j\) given \(q,v,w\).
The panels are conditionally independent but have
different means. With \(x=Lp_-\), the same Fourier
argument at translated starting points gives, for
every \(j\),
\[
 E M_j\ge x,\qquad
 E(M_j-x)^2\le s^2=L^2(p_+-p_-+\delta_2\sqrt{p^*})^2,
 \qquad E U_j\le u=L(L-1)p^*(p_++\delta_1).
\]
The uniform \(v\) gives the first bound. Translation
by \((jL+i)w\) preserves the whole-line squared norm
in the second. The enlarged first-prime interval
above gives the last bound.

For \(0<t_0<x\), clip \(M_j\) to
\(m_j\in[x-t_0,1/2]\). This can be coupled at cost
at most \(|M_j-m_j|\). If the mean is too small,
move enough empty outcomes to one. If too large,
replace the entire count by zero with probability
\(1-m_j/M_j\), changing a nonempty outcome with
probability at most \(M_j-m_j\). Neither operation
increases the second factorial moment. The total
coupling cost is at most \(\sum_j (M_j-x)^2/(4t_0)\)
by the elementary positive-part quadratic bound.

Let \(F(\mathbf m)\) be singleton-on-the-selected-arm
probability for independent Bernoulli panel flags of
means \(m_j\). For general clipped counts each singleton
term loses at most \(U_j\) times the product of the
other seven empty lower bounds \(1-m_i\). For the
second arm multiply by the first arm's even lower
bound \((1+\prod_{i\in A}(1-2m_i))/2\), using
\(\Pr(\text{odd})\le m_i\le1/2\). Averaging, the
total loss is at most \(H(x-t_0)u\), where
\[
        H(y)=4(1-y)^7(3+(1-2y)^8).
\]
At equal means \(F(x\mathbf1)=xH(x)\). Every mixed
second derivative is bounded in absolute value by
two because \(F\) is a multiaffine interpolation of
zero-one values. The diagonal derivatives vanish,
so the Taylor remainder costs at most
\(15\sum_j(M_j-x)^2\). The two first derivatives
at equal means are
\[
 (1-8x)(1-x)^6-(1-2x)^7\,8x(1-x)^7,\qquad
 (1-8x)(1-x)^6(1+(1-2x)^8)/2 .
\]
Both lie in \([0,1]\). The expected linear term is
therefore bounded below by charging only upper
clipping, at most \(16s^2/(4(1/2-x))\).
Combining gives the gross floor
\[
 xH(x)-16s^2\left(15+\frac1{4t_0}+
                        \frac1{4(1/2-x)}\right)-H(x-t_0)u .
\]
At \(t_0=.01\) the resulting net is .504934794709.
The grid \(t_0=.0001,\ldots,.0700\) gave .49888427,
.50493532 and .50862072 at lower denominator exponents
60, 61 and 62. The 60-bit result is a failure of this
certificate. This calculation costs no additional
sampling. The clipped distributions are proof devices.

### Matched reader timing

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_shape.py
~~~

The [replay](prime_norm_window_wheel_shape.py) uses
synthetic clipped energies, with deliberately planted
matches, repeated entries and first and last ranks.
For each width it generates 12 batches of the same
32 horizontal and 64 vertical inputs per reader,
alternating execution order. All outputs are compared
as integer rank multiplicities with direct pair sums.
Fresh inverses, all unary keys, grouping, sorting,
all panel queries and rank recovery are timed. Input
generation and the independent direct check are outside
the timer. The two-band comparison eliminates wraps
whose full residual interval is already outside the
allowed digit. The centered comparison applies
\((Pw)^{-1}\bmod T\) and performs a circular interval
lookup in the normalized quotient.

| Width | Run | Two bands, CPU ms | Centered, CPU ms | Ordinary shear, CPU ms |
|---|---:|---:|---:|---:|
| 2,048 | 1 | 12.328 | 7.424 | 2.923 |
| 2,048 | 2 | 12.328 | 7.435 | 3.002 |
| 8,192 | 1 | 66.740 | 57.247 | 8.092 |
| 8,192 | 2 | 60.168 | 53.797 | 7.682 |

The second execution added paired timing counts
and favored the ordinary shear in 24 of 24 batches
against each comparator. The runs repeat identical
inputs and test implementation cost on small widths.
They do not estimate a target-scale speedup.

Separately, 96 miniature signed panels gave 314
sites including 83 cancellations and 33 occurrences
of address zero. The first signed grid never exercised
carry two, so an added endpoint control forced two
such ranges and lost 14 hits when the split was
omitted. The 512 heterogeneous laws required 2,133
panel clips and gave 384 positive lower bounds.
Substituting the first panel's distribution everywhere
changed all 512 probabilities. Four timed low-priority
local runs including the first missing-control assertion
used 1.86 CPU and 2.07 summed wall seconds, peak
21,594,112 bytes RSS, plus one short diagnostic.
No production candidates, label fitting, GPU or cloud.

### Full cost and remaining obstacle

The original and rounded shaped samplers each use at
most 20,793,859 bytes of seed, including the 4,096
prime attempts and 51 short draws. The padded shift
is below \(2^{-66}V\). At fixed offsets the low
166,096,644 bits of the proof quotient stay uniform
by the odd coefficient of \(v\). The next overlapping
window and its five high bits keep the original
Hoeffding and guard bounds. Preserve .002002 execution
loss, \(16L(13404080092/10^{17})2^{-23}\) for false
marks, \(2^{-59}\) for guard and input and \(2^{-259}\)
for digits. The deterministic base-3 primary and
independent base-6 replay use 332,192,807 squares and
107,427,787 small products each, about 4,981,829.14
T4 seconds combined plus one CPU second. After 75
reserve days, .0010003 seconds per slot and 9,400
assumed setup seconds the residual is 20,077,978.73
seconds for the original or rounded shaped design.

Even at zero cost to compare keys, the literal sweep
includes at least \(2^{166096400}\) horizontal visits.
The probability and timing results leave the direct
discovery estimate unresolved by this method. The
next test is to locate an equal signed high key
without constructing all the unary inputs.
