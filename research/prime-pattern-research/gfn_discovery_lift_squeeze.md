# Fusing a packed real square with a twisted split-radix transform

## Protocol · December 23, 2026

Compare the [73-result radix-four estimate](gfn_discovery_real_lift.md#checks-and-cost)
with a packed length $m=2^{20}$ complex square using
$X^m=i$. Count one scalar result for an FP32 multiply,
addition or fused multiply-add. Charge final scaling and
give a second count charging one sign operation per twisted
recursive edge. Treat memory, address calculations, data
movement, roots, packing, guards and conversions separately.
Keep the previous 36-result correction and
[113.70 threshold](gfn_discovery_lift_blocks.md#when-the-arithmetic-could-win)
as sensitivity inputs.

* Use three fused shears for each unit complex rotation.
  Build one forward and one transposed split-radix recursion.
  Use the conjugate odd branches $4j+1$ and $4j-1$, checking
  the sign at the negative index and the shifted root.
  Fuse the outer binary split with pointwise squaring.
* Instrument FP32 arithmetic including fused rounding on
  small dyadic inputs. Compare the forward transform with
  direct complex evaluation at every root through length 64,
  and the inverse with a separate direct sum. Compare the
  packed real square with integer negacyclic convolution
  through length 256 and a sparse length 1,024 case. Use
  seed 20261223077. Check directed errors on the negative
  crossing, the inverse phase and the factor two.
* Compare the counted operations with independent tree and
  closed-form calculations through the physical length.
  Reject the arithmetic saving on a mismatch or if including
  edge signs exceeds 73. This pilot measures arithmetic
  structure. It needs separate physical accuracy, recovery
  and hardware tests. One low-priority CPU thread, no new
  labels or accelerator work.

### Extension after the first small replay

Use local residuals of three shears to bound the worst
normwise roundoff without assuming independent errors.
Account for tangent and sine rounding, both branches of
the fused square and inverse paths. Test whether this can
certify the earlier single-precision lift margin on its own.
Add a length 512 sparse case for a contiguous sweep of
powers of two.

## Result

A conjugate-pair split-radix recursion plus an outer
polynomial square costs **62.166667 scalar results per
real coefficient**, rounded upward. This includes output
scaling and one sign per twisted edge. Combining it with
the [36-result lift](gfn_discovery_lift_quarters.md#price-and-decision)
gives 98.166667 under the same arithmetic conventions,
leaving about 15.53 operations to the proposed limit.
This counts arithmetic alone. The three FMAs of each
rotation depend on one another. Divergent odd and even
subtrees, irregular index permutations and memory charges
may consume the entire allowance.

## Twisted rotation and recursion

Write $z=e^{i\theta}$, $t=\tan(\theta/2)$ and $s=\sin\theta$.
Use three scalar FMAs on the real and imaginary coordinates
of $a+ib$.

$$
 x=a-tb,\qquad y=b+sx,\qquad r=x-ty .
$$

In exact arithmetic $r+iy=z(a+ib)$, since $1-ts=\cos\theta$
and $2t-st^2=\sin\theta$. Negating t and s gives the conjugate
rotation. The transpose therefore costs the same.

At complex length $n=4d$ let the input polynomial satisfy
$X^n=i$. Use three child polynomials

$$
 P(X)=E(X^2)+X P_+(X^4)+X^{-1}P_-(X^4).
$$

E holds the even coefficients and $P_+$ holds those
at $4j+1$. For $P_-$ take the coefficients at $4j-1$,
using $i\,x_{n-1}$ at $j=0$ because $X^{n-1}=iX^{-1}$.
Both child rings retain the same twist i. In the inverse,
multiply that one entry by $-i$ before restoring it.

Use centered representatives $-d/2\le j<d/2$ for even d,
and zero for $d=1$. For each j take

$$
 z=\exp(2\pi i(j+1/4)/n),\quad
 a=zP_+(z^4),\quad b=\overline z P_-(z^4).
$$

The odd branches share one sine and tangent pair.
The four outputs at $z,-z,iz,-iz$ are

$$
 E(z^2)\pm(a+b),\qquad E(-z^2)\pm i(a-b).
$$

All child indices are reduced modulo the relevant child
length. The conjugate transpose reverses these butterflies
and applies the adjoint child transforms. The length-two
case uses $z=\exp(i\pi/4)$ and one ordinary opposite pair.
At each of these levels $|\theta|\le\pi/4$, hence
$|t|\le\sqrt2-1$. Multiplication by i in a butterfly
means interchanging coordinates and choosing which sum
uses subtraction. The implementation assumes those
choices are static. The irregular wrapped coefficient in
each $P_-$ gets a separate sign charge below.

## Outer square

Pack real coefficients $x_j+i x_{j+m}$, so $X^m=i$
and $X^{2m}=-1$. At the root only, use
$P(X)=E(X^2)+X O(X^2)$. Compute E and O with two of
the length $m/2$ transforms. At each child root $w=z^2$,
put $v=z O(w)$. Centering j over the $m/2$ indices
gives $|\theta|\le\pi/2$ and $|t|\le1$ at this level.
The two inverse inputs are

$$
 A=E(w)^2+v^2,\qquad B=E(w)O(w).
$$

Apply the adjoint transforms, multiplying the even
coordinates by $2/m$ and odd by $4/m$. The larger
factor supplies the two in the cross term. No full
length-m forward output is needed.

At one child index, compute v in three FMAs. The real
part of A uses one multiply and three FMAs for
$a^2-b^2+u^2-v_i^2$ where $E=a+ib$ and $v=u+i v_i$.
The imaginary part uses three results for $2(ab+uv_i)$.
A general complex product B takes four. Counting four
output scales gives 18 real results per child index.

## Operation count

Let $F_e$ count the scalar arithmetic in one length
$2^e$ transform, excluding explicit signs. The ordinary
butterfly at $e=1$ takes seven results. Each group of four
at larger e takes six FMAs and six complex sums or
differences. Thus $F_0=0$, $F_1=7$ and

$$
 F_e=F_{e-1}+2F_{e-2}+18\cdot2^{e-2}
     =3e\,2^e+\frac{2^e-(-1)^e}{3}.
$$

The number of wrapped edges per transform solves the
same recurrence with constant one replacing the butterfly
charge and both initial values zero. Its value is
$(2^{e+1}+(-1)^e-3)/6$.

With $m=2^{20}$, four transforms at $e=19$ plus $9m$
give 129,673,900 scalar arithmetic results. Add 699,048
signs and divide by $2m$. The small-ring counters and
the breadth-first count match the formulas. A plan
that reuses a coefficient pair on opposite rotations
still visits 7,631,304 pairs. At two binary32 words
per pair this means 58.22223 MiB if none stay cached.
The distinct angle tables across levels occupy at most
6 MiB. A hardware comparison needs address, exchange,
scheduling, packing, conversion and control costs.

## Error limits

Assume correctly rounded binary32 constants, round-to-nearest
FMAs, normal-range arithmetic including exact power-of-two
scales, and unit roundoff $u=2^{-24}$. For a unit-norm
complex input let errors $e_1,e_2,e_3$ denote the residuals
of each shear relative to exact constants applied to
its *observed* inputs. If $|t|\le T$, $|s|\le S$ and
$L\ge\sqrt{1+T^2}$, the residual bounds are $ua,ub,uc$
for

$$
\begin{aligned}
 a &= L+(1+u)T,\\
 b &= 1+Sua+(1+u)S(L+ua),\\
 c &= 1+u(a+Tb)+(1+u)T(1+u(Sa+b)).
\end{aligned}
$$

For example the exact first value has magnitude at most
L, the exact second at most one, and the observed first
differs by at most $ua$. The second FMA therefore rounds
a magnitude bounded by $1+Sua+uS(L+ua)$, in addition to
the error from rounding s. The last step uses the same
argument. The propagated error vectors multiplying the
three residuals are $(1-ts,s)$, $(-t,1)$ and $(1,0)$.
Their norms are $1,L$ or less, and 1. The
[rational check](gfn_discovery_lift_squeeze.py) bounds
$a+Lb+c$ by 4.83 inside the recursion and 7.83 at the
outer square.

Normalize the child forward transforms by the square
root of their length for analysis. The top four-way
butterfly is a normalized sum and difference on the odd
branches followed by another with the even branches.
The even child uses one sum layer and the odd children
use two plus one rotation. These maps are unitary before
rounding. Errors in normalized two-norm consequently
accumulate with factor at most
$H=(1+u)^{19}(1+4.83u)^{10}$ on a length $2^{19}$ leg.
On the unnormalized inverse the same factor bounds each
output in terms of the sum of input magnitudes, by
propagating one rotation per odd path and one round
per sum. Include the original rounding of each digit.

For A the real rounding residual is bounded by
$((1+u)^4-1)(|E|^2+|v|^2)$ and the imaginary one by
$((1+u)^2-1)(|E|^2+|v|^2)$. Their joint norm costs
less than $4.5u$ times that energy. The doubled cross
term also fits this bound by $2|E O|\le |E|^2+|O|^2$.
Cauchy–Schwarz applied to the perturbed quadratics gives
the same squared forward factor as the
[earlier error analysis](gfn_discovery_real_lift.md#error-of-the-real-square).
The uniform coefficient error bound is therefore

$$
 \big(H^3(1+7.83u)^2(1+4.5u)(1+u)^2-1\big)\|x\|_2^2.
$$

At energy $.26(2m)$ this is 7.282, far above the
earlier .000621-scale lift guard. Even this estimate
assumes exact normalized inputs before their conversion
and correctly rounded coefficients. It cannot certify
the quarter decisions. The pilot uses host trigonometric
values rounded to binary32 and tests the arithmetic only.

## Replay

Run the [arithmetic replay](gfn_discovery_lift_squeeze.py)
with Python and the platform fused single-precision operation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_lift_squeeze.py
~~~

Direct complex sums checked 1,008 components in both
directions with maximum absolute error $5.443\cdot10^{-7}$.
Integer negacyclic convolution checked 16,368 real words,
including sparse inputs through $m=1,024$. Maximum error
was $1.550\cdot10^{-6}$. Omitting either wrapped phase
or the cross-term factor gave errors above .73 on the
32-point control. On one low-priority M4 thread the final
run took 0.19 CPU / 0.21 elapsed seconds and 22,003,712
peak resident bytes. The first pilot was additional.
