# A two-coordinate population for one four-factor residue

## Protocol · 2026-12-19

Try to retain the [trace-three proof](quadratic_line_radius_strip_singular_grid_allproof.md)
at a width below \(K/3\) and reduce the
[two-layer mark](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md)
to \(\tau_4(N)/4\bmod2\). Vary both coordinates of the norm
\(N=2y^2-x^2\) independently. Freeze \(y\) at all primes
through \(2^{17}\). Remove their multiples in a small
preliminary mask. For larger primes predict that all fourth
power hits lie in at most five congruence lattices per prime,
and that two points in one lattice have separation of order
\(p^2\) before the dyadic scaling. Require a debit below
\(10^{-7}\) across the five groups, including all common
factors of \(x,y\) and adaptive descendants.

Check every condition on the signed positions, proof geometry,
and old complete-wheel upper bound affected by this change.
For the order-17 terminal bound, test the count of collisions
between opposite roots as \(y\) varies. Predict a multiplier
below 1.0023 on the previous main term after finite-start
averaging. Compare the [24-answer schedule](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
at theoretical parameters 672 and 1024 with conservative
5% prime moments on the new population. Price two long input
reductions, the mask, one terminal sieve, setup, deterministic
proof, independent verification and 75 reserve days.

Check direct ordered convolutions on tiny norm pairs against
elementary prime labels. Include noncoprime coordinates,
inert primes and examples missing under a unit-root test.
Compare both trace recurrences against a separate proved
primality implementation on widths 20 and 24. Compare the
collision formula to direct root unions and a whole CRT
period on small primes. Reject exact claims on the first
disagreement. No production powers, physical sieve or GPU.

## Two independent starts in one norm

Take \(K=166490646,\ H=2K+3=332981295\), and put
\[
 \begin{gathered}
 W=46000000,\quad d=K-W,\quad D=2^d,\quad B=2^{17},
 \quad C=B!,\\
 M=W-75=45999925,\qquad U=M-17B=43771701 .
 \end{gathered}
\]
Draw \(0\le v<2^M,\ 0\le u<2^U\) independently and
uniformly, afresh for each lag \(a=22,22,21,20,20\).
Use the same range \(|i|\le J=\lfloor2^{a+1}\sqrt8\rfloor\)
as the [one-coordinate population](quadratic_line_radius_strip_singular_grid_cmlength.md).
The new center is fixed throughout the group:
\[
 \begin{split}
 Y&=2^{W+1}-Cu,\qquad y=DY,\\
 b_i&=27+90v+i2^{W-a},\qquad x_i=1+Db_i/2,\\
 N_i&=2y^2-x_i^2 .
 \end{split}                                                   \tag{1}
\]
Since \(C<2^{17B}\), \(0\le2^{K+1}-y<2^{K-75}\).
Also \(0<x_0<2^{K-60}\). For \(j=2^{a+1}\) the small
integer endpoint comparisons are
\[
 (J/j+2^{-60})^2+2^{-22}<2(2-2^{-75})^2,\qquad
 ((J+1)/j-2^{-60})^2>8.
\]
Thus the same interval is exact with
\(2^{H-25}<N_i<2^H\), giving 100,237,351–100,237,358
digits. At both three and five \(y=2^{K+1}\) modulo the
prime and two is nonsquare, so neither divides a label.
Also \(x_0=0\bmod5,\ 2y^2=3\bmod5\). Keep \(x_i=0,\pm1\bmod5\).
The selected counts at lags 22, 21 and 20 are 28,471,879,
14,235,939 and 7,117,969. An additional mask below only
removes known composites.

Put \(A_i=8Y^2-b_i^2,\ c_i=A_i2^{d-2}-b_i\). Then
\[
  N_i=c_iD-1,\quad 0<A_i<2^{2W+5},\quad A_i=3\bmod4,
  \qquad |b_i|<2^{W+3}.
\]
The residue of \(c_i\bmod 2^{d-2}\) fixes \(b_i\) since
the possible interval has length less than that modulus.
The range of \(90v\) is shorter than \(2^{W-a}\), so this
fixes \(i,v\). The positive \(y\) then fixes \(u\).
There are \(2^{M+U}\) distinct starts per lag.

As \(d>2W+7\), the old bounds
\(\operatorname{dist}(c_i,D\mathbb Z)>D/8\) and
\(\lfloor(c_i-1)/(D-1)\rfloor\le2^{2W+3}\) apply.
For the latter use \(c_i\le 2^{2W+3}D-D/8\) from the
integral upper bound on \(A_i\). Thus the
[opposite-trace criterion](quadratic_line_radius_strip_singular_grid_sparseproof.md)
with initial trace three and its negative-trace replay
are deterministic here. The witness at five is assured
by the selection. The short indices are \(A_i,|b_i|\).
Any perfect power would have odd exponent at least three
since \(N_i=7\bmod8\). Odd powering permutes the units
modulo \(D\), so its base would be at least \(D-1\).
This contradicts \(3(d-1)>H\).

## The three-bit query

Write \(\tau_4\) for the count of ordered positive
factorizations into four factors, allowing ones. For
each addressed subset of the selected indices use
\[
  \sum_{\substack{i\ {\rm in\ subset}\\p\nmid N_i\ (p\le B)}}
                      \tau_4(N_i)\pmod 8 .                     \tag{2}
\]
The primes in the preliminary mask are all tested once at
the root. Return the bit at four, since every summand is
divisible by four. Indeed
\(\tau_4(N)=\prod_{p^e\parallel N}\binom{e+3}{3}\), and
an odd exponent gives a multiple of four. For \(e=1,2,3\)
the factors are \(4,10,20\). Thus every prime gives four,
and a composite with no fourth-power divisor gives zero
modulo eight unless it is a prime cube. Proper powers were
excluded above. This argument includes common factors of
\(x_i,y\), which can now introduce primes three or five
modulo eight. It uses no splitting hypothesis about the
prime factors of a particular label.

For \(p\le B,\ y=2^{K+1}\bmod p\). At odd primes only
the two classes \(p=\pm1\bmod8\) can hit. Their normalized
root displacements and the initial center modulo the prime
are the old ones. The mask leaves all genuine primes. It
can be applied by striking the two progressions per active
prime in the root array, before any descendant is asked.

### The five lattices

Fix \(i\) and \(p>B\). At active primes use both lifted
roots \(\rho^2=2\bmod p^4\). The entire condition
\(p^4\mid 2y^2-x_i^2\) is the union of the following
subgroups of the integer coordinate plane:

1. \(x_i=\rho y\bmod p^4\), one subgroup per root.
2. \(p\mid y,\ x_i=\rho y\bmod p^3\), one per root.
3. \(x_i=y=0\bmod p^2\).

For an inert prime only the third is present. For the
proof, if \(p\nmid y\) take the ratio \(x_i/y\). Otherwise
\(p\mid x_i\) as well. Divide both by \(p\) and repeat
modulo \(p^2\) unless both are already multiples of \(p^2\).
The reverse implications follow by multiplication.
Every difference within one subgroup also has norm
divisible by \(p^4\).

For \(B<p\le 2^{U-128}\) the affine slopes in \(v,u\)
are units. Bound the incidence probability by
\[
 \begin{split}
 &2(p^{-4}+2^{-M})
   +2(p^{-1}+2^{-U})(p^{-3}+2^{-M})\\
 &\quad +(p^{-2}+2^{-U})(p^{-2}+2^{-M})
           \le 5p^{-4}+11\cdot2^{-U}.
 \end{split}
\]
For the first two rows condition on \(u\) before using
the uniform count in \(v\). In the second also require
\(p\mid y\). The third uses independence directly.
Summing over all integers above \(B\) in the main term
and counting up to \(2^{U-128}\) in the rounding term
costs at most \(5/(3B^3)+11\cdot2^{-128}\) per slot.

For \(p>2^{U-128}\) each subgroup has **at most one**
start pair at this slot. Divide a difference of coordinates
by \(2^{d-1}\) to obtain \((90\Delta v,-2C\Delta u)\).
For distinct pairs its norm is nonzero by irrationality
of \(\sqrt2\), has absolute value below \(2^{2M+14}\)
and is divisible by \(p^4\). This is impossible because
\(4(U-128)>2M+14\). The five subgroups and
\(p<2^{H/4}\) now cost at most
\(5\cdot2^{\lceil H/4\rceil-M-U}\) per slot. The exponent
is \(-6526302\). This second independent coordinate pays
for the rounding at the large prime powers.

Across all 85,415,635 selected indices in the five
pre-sampled groups the probability of **any** wrong mark
is below **\(6.33\cdot10^{-8}\)**. This covers every later
adaptive query. The bound is unconditional under the stated
start distribution. It also applies to (1) before the mask
for the primes above \(B\) only.

## Transferring the terminal sieve

Use the [order-17 complete wheel](quadratic_line_radius_strip_singular_grid_cmdeep.md)
on the same bin shapes and the same active primes through
\(2^{40}\). At larger inert primes common to the coordinates
the terminal sieve is allowed to keep a composite.
Condition on \(u\). Each selected subset of 17 offsets
has at most 34 forbidden \(v\) classes per active prime.
Through \(B\) the values are unchanged. In particular this
includes the entire old tail-collision interval, since
for \(1\le h\le362\) the old positive collision determinant
\(2^{17}-h^2\) is less than \(B\).

Above \(B\), within each of the two signs the forbidden
classes are distinct since the offsets span at most 362
and all slopes are units. For \(\nu_p\) forbidden classes
let \(c_p=34-\nu_p\). It counts equalities across the two
signs, even if \(p\mid y\). Every one of the \(17^2\)
cross pairs imposes exactly one residue of \(u\), since
the difference of their slopes has the nonzero factor
\(2\rho DC\). Thus \(c_p\le17\) and
\(\sum_{u\bmod p}c_p=289\). Relative to the previous
tail upper estimate use
\[
     1-\nu_p/p\le (1-2/p)^{17}
                         (1+c_p/(p-34)).
\]

To average the product of the last factors over finite
\(u\), expand by subsets up to order 2048. Each such
subset has CRT modulus at most \(2^{40\cdot2048}\).
Nonnegativity bounds its mean by the complete mean times
\(1+2^{40\cdot2048-U}\). The complete product is at most
\(\exp(289/(B-34))\), by summing \(289/(p(p-34))\)
over all integers \(p>B\). The discarded orders together
are below \(2^{-2048}\) uniformly, since
\[
 \sum_{B<p\le2^{40}}\frac{17}{p-34}
 \le17(23\log 2+34/(B-34))<272,\qquad
 \sum_{j>2048}\frac{272^j}{j!}<2^{-2048}.
\]
Here \(j!\ge(j/e)^j\) gives the last bound. No independence
of prime residues in the finite box is required.

For the [distinguished-position upper sieve](quadratic_line_radius_strip_singular_grid_cmdeep.md)
use \(Y_*=2048\delta,\ \delta=672\) or \(1024\). On active
primes between \(2^{40}\) and \(2^{Y_*}\) one forbidden
residue replaces two when \(p\mid y\). The product upper
bound grows by at most
\[
        \exp\left(\frac{K+2}{40(2^{40}-2)}\right)
\]
because \(0<y\le2^{K+1}\). The random product used to
lower-bound the Selberg denominator is stochastically
smaller under reduced inclusion probabilities, so its
probability of fitting still exceeds .54. The previous
finite error bounds use only the upper counts and
\(W\ge4096\delta+1024\), which hold here. Combining the
two product factors and the finite \(u\) errors costs
less than **1.0023** times each old main omission debit.

## Conditional cost and limits

Use the [same five-group recursion](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
with the original 5% adverse genuine-prime moments assumed
on **this two-coordinate population**. These hypotheses
have not been measured at the target. Rescale the gap-five
losses by \((39/40)^{16}(288/\delta)\), the 1.0023 bound
above, and \(22/21\) except for group one. Retain the
finite additive allowance \(2^{-490}\) per group. Use the
same 24 questions and subtract .002 once for acquisition.
The figures below are rounded down.

| \(\delta\) | Before the new mark debit | After the mark debit |
|---:|---:|---:|
| 672 | .50099247 | .50099241 |
| 1024 | .50303126 | .50303120 |

At 142,359,399 raw indices, marking active primes through
\(B\) on five arrays needs at most \(5B/4\) prime visits
and \(2.77\cdot142359399+5B/2\) strikes by the old active
mass bound. At 32 microseconds per visit, 50 ns per strike
and 10 ns per raw index the projected cost is below 27 M4
seconds. The arrays together use under 18 MB at one bit
per raw index. Allow one hour total for setup, including
the masks, short constant and input preparation, and
decoder. The mask must also be respected by the evaluator.

In the one reached bin charge both long reductions at
seven chunks each, two microseconds per chunk and one
per recombination per input, plus two microseconds for
both translated roots. At 32 microseconds per active
prime, the [existing generation and strike model](quadratic_line_radius_strip_singular_grid_cmdeep.md)
gives 11.67425 serialized M4-days at TF40. The trace
chain bounds remain \(H+7W+13\) square equivalents and
\(H+19W+38\) linear operations per path. Using the
[two-layer rate assumptions](quadratic_line_radius_strip_singular_grid_cmspindilationprice.md),
the deterministic proof and independent replay take
101.67070–129.67640 T4-days. In 365 days with 75 reserve
days the available allowance per answer is **6.19198–7.35889
T4-days**. These are unmeasured projections. Even with the
reduced three-bit target, a fast evaluator for (2) remains
open. The setup price does not include evaluation.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinfourprice.py
~~~

The [checks](quadratic_line_radius_strip_singular_grid_cmspinfourprice.py)
compared direct ordered counts on 848 tiny labels including
162 noncoprime coordinate pairs. A test using only the
unit-root lattices missed nine fourth-power incidences at
the label level. Both trace paths agreed with FLINT proved
primality on 1,968 selected labels, 65 prime, including
64 noncoprime pairs and 960 negative signed coordinates.
The small proof checks used \(C=7!\) at widths 20 and 24.
There were 1,200 collision checks and a complete period
of 12,121 translations. One run used **.45 M4 CPU seconds**,
.53 wall, peak RSS 33,767,424 bytes. No large search,
training, GPU or cloud.
