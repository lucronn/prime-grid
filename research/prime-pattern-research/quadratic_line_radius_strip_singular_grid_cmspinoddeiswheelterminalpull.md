# Projecting the requested coefficient through the entire unary tower

## Protocol · 2026-12-19

Work on the [23-answer plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
Use the ordinary bit \(A(q)A(q^6)\) at \(N=h^2-2t^2\).
Normalize by \(x=q^8\), \(k=(N-7)/8\). The companion
series at scale six and the pooled shifts are known,
and only one final bit is required. Ask whether all
binary lifts of the first unary series can be
contracted against this common target before any
high words are expanded. Charge the work of every
coefficient, including zero answers and unproductive
parts of a convolution.

* Try a division-free update for **any** branch
  using two reciprocal ratios scaled by powers of
  the ordinary unary series. Check all odd parents
  at moduli 4 through 128 and both child choices.
  Compare a direct power-series inverse, logarithmic
  derivative, paired divisor classes, a complementary
  product and the scalar Artin–Schreier step. Check
  the independent logarithmic controls through at
  least 1,024 normalized coefficients and drop one
  sign or swap an update deliberately.
* Pull the target weights backwards through every
  matched child against the exact scalar splits.
  Compare the complete result with one projected
  product divided by a **single** base unit. Test
  whether the transpose reduces to this projection
  also for an arbitrary perturbation of the input.
  Check the first nonzero of the projected product
  and what survives of the inverse series after
  summing all weights. Count actual nonzero weights
  and the subset paired with a triangular input.
  A support lower for a high series has to be kept
  distinct from a lower for its requested scalar.
* Compare a literal coefficient recursion, its
  denominator-free form, direct two-square counting
  and an independent bitset identity. Count unique
  requests to the ratios, their products and
  inverses separately, largest required precision,
  leaf probes, product visits and nonzero results.
  Use deterministic centered grids at \(D=16,32,64\),
  \(M=1\), width two with one-bit endpoints and two
  slices as in the [signed controls](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlylift.md).
  Choose samples before looking at the representation
  counts. Use both signs, include repeated rows,
  both clipping endpoints, empty queries and
  contiguous partial rows. Reserve a further grid
  with wheel five or a larger height to confirm any
  claimed speed gain. Compare at several depths and
  test the effects of dropping the unit, omitted
  carry or removing quadratic shifts. No large
  powers, training or production search.
* For a cost claim require evidence of retrieving
  the individual bit, including all preparatory
  series. Test overlap after arbitrary cancellations
  across clipped rows. Seek a uniform explanation
  for the observed support or an explicit shortcut
  using actual coefficients. Reject any identity
  on a single mismatch. Record exploratory failures
  before repairs. Use only small single-threaded
  low-priority verification.

### Finite choices before the first run

Use the first nonempty strip of each sign and
height branch, one last nonempty strip per sign
and the first empty strip per grid, and the first
two-slot clip per sign where available. Exercise
each strip, each half, the pool of the selected
strips and the same pool with one duplicate.
Choose a fixed pool of the four first strips for
costs, sharing work with the other queries only
during correctness checks. Try one through four
dyadic lifts of the first coordinate. Compare
the full transpose, a fresh perturbation and the
direct result at every chosen depth. Check the
independent [logarithmic formulas](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalunit.md),
[terminal rotations](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalorbit.md) and paired
traces on the same small scales or by separate
finite enumerations. For the rotations use odd
heights up to 129 and all mixed integral rows
with denominator through 12 on a smaller set.
For the auxiliary trace formulas use moduli
through 32 and all odd classes in the two
compatible signs, through exponent 4,095.

## An arbitrary branch with two scaled states

Use the notation of the [logarithmic split](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalunit.md),
with \(c=M/2-a\), \(x=q^{2M}\), \(F=q\Phi(q^8)\),
\(\Phi(x)=\sum_{j\ge0}x^{j(j+1)/2}\) and
\(U_a(M)=q^{a^2}H_{a,M}(x)\). Over the binary field define
\[
 s=\frac{U_{M-a}(2M)}{U_a(M)},\quad
 Z=F^{M^2/4}\frac{U_c(M)}{U_a(M)},\quad
 Y=F^{M^2/4}\frac{U_a(M)}{U_c(M)}.
\]
The [sibling product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltrace.md) gives
\(s(1+s)=Z^2\) and \(ZY=F^{M^2/2}\). In fact the product
of the two children is \(F^{M^2/2}U_c(M)^2\). The
complementary product at the parent level likewise gives
\(I_a(M)=U_c(M)I_{|M/4-a|}(M/2)^2\) for
\(I_a(M)=F^{M^2/4}/U_a(M)\), starting at \(I_1(4)=F^3\).
These are identities of series with the indicated leading
powers included.

At the child \(a\) the new pair is
\[
 (Z',Y')=((Ys)^2,(Y(1+s))^2).
\]
Indeed \(Z'=F^{M^2}s/(1+s)\), and \(Y'\) follows by exchange.
At the other child \(M-a\), exchange \(Z',Y'\).
Strip the leading powers by writing
\(Z=q^{Mc}z(x),\ Y=q^{Ma}y(x),\ s=x^c l(x)\).
The update for the normalized pair, with the output variable
renamed from \(x^2\) back to \(x\), is
\[
 l=z^2+x^c l^2,\qquad
 (z',y')=(yl,\ y+x^c yl)
\]
or its exchange. At \(M=4\), \(z=y=\Phi(x^4)\).
The positive shift makes the solution for \(l\) unique.
Its successive terms are \(x^{c(2^i-1)}z^{2^{i+1}}\).
The [earlier recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelthirdmoment.md) handled
the common label one. Here no inverse is needed along any
branch. The literal comparator computes
\(z=\Phi(x^M)H_{c,M}/H_{a,M}\) by a separate series inverse.

## What does the entire linear transformation do?

Freeze these true split multipliers. At the parent apply
the child maps to **any** series \(f=H_{a,M}V\). Set
\(C_{2,c}(g)=\sum_{i\ge0}[x^{2i+c}]g\,x^i\), allowing the
whole shift \(c\) even when it exceeds one. Then
\[
 \begin{aligned}
 C_{2,0}(f(1+s))&=H_{a,2M}\,C_{2,0}V,\\
 C_{2,c}(fs)&=H_{M-a,2M}\,C_{2,0}V .
 \end{aligned}
\]
This follows by substituting the two children
\(H_{a,2M}(x^2)\) and \(x^cH_{M-a,2M}(x^2)\) for the
corresponding products with the true parent.

Let \(L=2^h\) for \(h\) lifts and write \(\Pi_{b,L}\) for
keeping just exponents \(b\bmod L\) at their original positions.
At the root use \(P=\Phi\). The leaves reassemble at offsets
\((a^2-1)/8\) and step \(L\). Each leaf has the same section
of \(f/P\), so the full map is the idempotent
\[
                        f\longmapsto P\Pi_{0,L}(f/P).
\]
After cancelling duplicate norms let \(k_N=(N-7)/8\),
\(k_*=\max_N k_N\) and \(G=\Phi(x^6)\sum_N x^{k_*-k_N}\).
The empty case returns zero. Testing the output against \(G\)
at degree \(k_*\) yields the **one common transpose**
\[
 [x^{k_*}]PG\Pi_{0,L}(f/P)=[x^{k_*}] f W,\qquad
        W=\frac{\Pi_{k_*,L}(PG)}{P}.                         \tag{1}
\]
The paired exponent of \(PG\) must match \(k_*\bmod L\).
This proves the formula for every perturbation of the input.
For the actual \(f=P\) the desired bit is already present
in the numerator of (1). Equation (1) audits a computation.
Using it to read the bit directly would assume its acquisition.

## A window after all row and branch cancellations

Use \(K=166490646,\ d=111490646\) and the
[simultaneous spacing bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalunit.md).
Except on an event of probability below \(2^{-169}\), every
pair of distinct slot norms has gap at least \(2^{2K-512}\).
Then the first \(2^{2K-515}\) terms of \(G\) agree with the
unshifted second factor, simultaneously on all nonempty queries.
For \(d-3\le h\le K-260\), take \(j=k_*\bmod L\).
There is an odd \(u<6L\) coprime to 21 with
\(7u^2=8j+7\bmod8L\). The desired square is one modulo eight,
so choose a signed square root \(a\) with \(|a|<2L\) using
period \(4L\). Of \(a-4L,a,a+4L\) at most one is divisible
by three and one by seven. Take the absolute value of another.

The exponent \(v=(7u^2-7)/8<31.5L^2\) is a witness.
The [ordinary parity identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md) gives
\(\tau(7u^2)/2=\tau(u^2)=1\bmod2\). Since
\(v+L<2^{2K-515}<k_*\), the projected numerator has a first
one \(g_0\le v\) followed by at least \(L-1\) zeros.
Consequently the length-\(L\) window of \(W\) starting at
\(g_0\) equals the corresponding initial segment of \(1/P\).

For every positive triangular number \(T_n<L\), the identity
\(P(1/P)=1\) forces some positive \(i\) in the inverse with
\(T_n-T_m=i\). A fixed \(i\) accounts for at most \(\tau(2i)\)
such \(n\), by \((n-m)(n+m+1)=2i\). For \(2i<2^{h+1}\),
\[
               \tau(2i)\le 2^{(h+1)/21+387072}.
\]
Indeed below \(2^{11}\) charge 29 bits per prime. Up to
\(2^{16}\) charge one extra bit per prime over \(p^{e/21}\),
using \(e+1\le2^{e/2+1}\). From \(2^{16}\) through
\(2^{21}-1\) charge a quarter bit by \(e+1\le2^{3e/4+1/4}\),
with at most \(2^{20}\) odd primes. Larger primes need no
extra bits. This gives \(29\cdot2048+65536+2^{18}=387072\).

There are at least \(2^{h/2-1}\) such triangles. The base-two
logarithm of the weight in that one window exceeds
\(19h/42-387074>50000000\). Even a representation retaining
only nonzeros of the fully combined transpose in the monomial
basis cannot list them. The result concerns the vector for
arbitrary inputs. The special scalar with \(f=P\) can have
additional cancellation. A separate researcher checked the
operator and sharpened the square witness and divisor bounds.

## Measured finite checks

The [pullback replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull.py) starts with
the supplied coefficient mask in reverse order. It interleaves the
two child weights at the exact shifts zero and \(c\), reverses
the resulting word, convolves with \(l\) once through the
last useful position, and reverses back. All tests used exact
binary arithmetic. Here \(T'=12D,\ X_0=T'^2/2\), and the toy
lower clip is \(X_0/8\). The inputs have the actual two signs,
the norm congruences at two and three, and no odd wheel factors.

| \(D\) | Query depths combined | Empty or cancelled | Odd | Slot visits | Positive pairs | Weights before → after | Triangular intersections before → after |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 120 | 36 | 32 | 176 | 248 | 1,932 → 34,511 | 208 → 1,360 |
| 32 | 120 | 36 | 32 | 176 | 208 | 4,356 → 130,362 | 192 → 2,594 |
| 64 | 120 | 36 | 48 | 176 | 232 | 8,320 → 504,073 | 168 → 5,068 |

Both recursions, (1), the perturbed input and direct conic
parity agreed throughout. Removing the inverse changed all
252 nonempty weight vectors. For the perturbed input, 105
answers differed from applying the unchanged original weights.
At depth two the wrong leaf offset changed 28 answers and a
linearized norm changed 21. Replaying depths on the same
slots measures arithmetic identities and provides no extra
independent observations of prime frequency.

At depth four the fixed first four strips gave the following
counts. A probe includes zero coefficients. Each series and
level is charged its largest contiguous prefix across uses.
The scalar pair counts describe the specified schoolbook
convolutions with this reuse. The Python implementation can
revisit a shorter prefix when extending it and uses packed XOR
operations. Its inverse uses the Frobenius product, while the
scalar inverse count uses \(I=HI^2\), charging each parent
one against all possible indices of \(I\) except the constant
self-reference. Neither count is a timing model for a GPU.

| \(D\) | \(k_*\) | Weights | Root probes | Literal product pairs including inverse | Ladder product pairs | Common transpose pairs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 405 | 25 → 196 | 933 | 13,374 | 6,146 | 32,045 |
| 32 | 1,539 | 77 → 766 | 3,793 | 165,003 | 100,256 | 535,449 |
| 64 | 5,223 | 80 → 2,573 | 12,990 | 1,598,110 | 1,164,172 | 5,865,434 |

The largest pool had four positions and six positive pairs.
Eight transpose products yielded 56 nonzero triangular
intersections. The separate counts in the last line were

| Series | Requested | Ones | Largest index | Product pairs |
| --- | ---: | ---: | ---: | ---: |
| Literal numerator | 6,496 | 1,582 | 2,608 | 2,942 |
| Literal inverse | 6,496 | 3,287 | 2,608 | 90,238 |
| Literal \(z\) | 6,496 | 1,238 | 2,608 | 1,504,930 |
| Either \(l\) | 12,990 | 2,596 | 5,216 | 0 |
| Ladder base \(z\) | 2,609 | 36 | 2,608 | 0 |
| Ladder base \(y\) | 1,304 | 26 | 1,303 | 0 |
| Ladder \(yl\) | 2,594 | 733 | 1,302 | 1,164,172 |
| Ladder sum | 2,598 | 753 | 1,303 | 0 |

The [independent controls](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltest.py)
checked the [unit formulas](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalunit.md) at all
63 parents and 126 children through degree 1,024. Dropping
one Lambert sign changed 4,747 bits and exchanging child
states changed 26,492. All 126 parity and four Euler sections,
189 power witnesses, 1,365 progression witnesses and 1,274
prime-avoidance examples agreed. On 30 clipped slots with
1,201 distinct conic and divisor arguments, dropping the
\(48s^2\) term changed 11 answers. The spacing test covered
all 126 residue classes at periods 2 through 64 with two extra
delayed shifts. In 115 classes the first one preceded the
constructed witness. The inverse windows contained 2,576 ones.

The [rotation proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalorbit.md) was checked
on all 65 odd heights through 129. Among 794 shell points
there were 60 fixed points and 183 centers whose companions
left the center. With congruence alone, strides 12 and 24
retained 532 and 236 directed nonfixed partners. For heights
through 41 the 220 mixed rows of denominator at most 12 gave
4,552 integral output addresses, 156 square-discriminant groups
and 4,540 failures of a wrong-sign equation. At real size
the proved return exception is below \(2^{-1116}\) across
256 starts for mixed rational rows of denominator through
\(2^{27498000}\). This rules out the tested direct pairings.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B - <<'PY'
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import grid, verify, Counter
first, rows = grid(16)
print(first, rows)
verify(first, 4, Counter(), True)
PY
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltest.py
~~~

Apple M4, Python 3.14.6. The smoke and full pullback runs
used .12 and 4.54 CPU seconds, .15 and 4.58 wall seconds,
with peak RSS 37,519,360 bytes. The controls before and
after adding the window check used .16 and .18 CPU seconds,
.19 and .20 wall seconds, peak 37,388,288 bytes.
The full transpose shortcut fails its cost test. The extra
wheel grid remains unused for any future speed claim.

