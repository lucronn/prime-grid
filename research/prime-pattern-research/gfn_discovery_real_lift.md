# Can one real square replace five quarter transforms?

## Protocol before the replay · December 23, 2026

The [nine-bit repair](gfn_discovery_interval_repair.md)
used one extra field for its low bits. Try estimating the
high part instead. Keep the same $n=2^{21}$, $C=dS$, five
variable fields, six fixed primes with product T and the
same raw guard. Drop the last fixed prime $p=1091043329$
completely and call the product of the remaining fixed
fields U. Also try omitting one of the four branches in
$q=1092616193$. Keep the original independent midpoint
contract and require a definitive proof path.

* Use just one packed real negacyclic square of the
  normalized digits $x/C$ to estimate the raw square in
  units of $C^2$. Try a length-$2^{20}$ complex transform
  at roots of $Z^{2^{20}}=i$. Prove an absolute error
  bound for a specified binary64 butterfly schedule,
  including input rounding, roots, packing, terminal
  squares, inverse and the carry feedback. Test the
  unconditioned full digit box and an energy guard under
  independent redraws. Price any additional failure over
  $2^{20}+683$ frozen states against $2\cdot10^{-11}$
  per attempt, including the existing guard risk.
* Require nearest-integer recovery from the estimated
  quotient for the full omitted field. For the extra
  quarter try parity, a nearest integer translation and
  the quartic factor of norm q. Check scaled inverse
  words, shifts, lift choice, modular value, the new
  projection and the next normalized input. Use both
  multipliers, both inverse conventions, every root,
  signed dense and sparse data, the seven existing
  parameter sets and guard endpoints. Require an
  independent integer reference and damaged controls.
* On synthetic data at physical length verify every
  estimated coefficient against an independent exact
  calculation. Test signs at the wrap, rounding near a
  boundary and deliberately inadequate precision. Keep
  one low-priority thread and a small memory footprint.
  Use an instruction sensitivity including the extra
  arithmetic needed for input and carry. Price serial
  and optimistic concurrent execution separately.
  Advance a speed claim only with matched device and
  campaign evidence. Keep all candidate labels sealed.

## Result

A packed binary64 square can identify the missing integer
after deleting one of eleven modular transforms. It can also
recover one additional quarter by using parity and a bound on
the input energy. The carry recovered all 58,240 short-ring
words. On the T4 the serial price fails even before adding
the conversion and correction work. This is a conditional
arithmetic result for the generalized Fermat search.

## Recovering the high part

Use the [original parity and guard](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks)
with $Q=ST$, $Q/C^2\ge5450$, $|c_i|\le .995Q$ for the
coefficients of $c=x^2$ modulo $X^n+1$. Let J multiply by X,
so the previous word at position zero enters with a minus
sign. Keep the five variable inverses and their odd
cofactors $P_i=k_i S/q_i$. Define

$$
 r=\sum u_i P_i,\quad b=(c-r)/S,\quad D=dr+Jb.
$$

Evaluation at C gives $D(C)=d c(C)$ modulo $C^n+1$. As d
is even, the low bit of D is that of $Jb$. Get b modulo two
by XOR of the five u bits with the square parity. At even
index $2i$ the latter is the XOR of the input bits at i
and $i+n/2$, and at odd indices it is zero.

Set $U=T/p$. For each remaining fixed field t use
$V_t=k_tU/t$, choosing k equal to one or the small odd
nonsquare so that the new scale satisfies
$(n/8)\,\mathrm{scale}^2 S V_t=R^2\bmod t$, $R=2^{32}$.
Change the transfer weights to $R^2 P_i/(S V_t)$ modulo t.
The original pair of Montgomery reductions then gives
$v_t=D/V_t\bmod t$. Indeed the intermediate is
$Rr/(S V_t)$ and the incoming difference is $RJb/V_t$.
The first difference still transports the parity bit. Center
the five v words. With $W=\sum v_t V_t$, the lift is

$$
 A=(D-W)/U=\frac{dC}{U}J(c/C^2)
 +\sum u_i\frac{dP_i}{U}-\sum v_t\frac{V_t}{U}
 -\frac{Jr}{SU}.
$$

Use the real transform for the first term, then ten fused
updates with nearest binary64 weights. Drop the last term,
bounded by $65/U$. Here $|r|/S<65$, $C/U<600$ and
$dC/U\le p/5450$. The input absolute mass of the dot,
including the predicted first term, is below $p+40000$
by the guard and the error below. At unit roundoff
$u=2^{-53}$ the added error is at most
$((1+u)^{12}-1)(p+40000)+65/U<0.000002$.
With the five intact fixed fields A is integral. Just round.

## The extra quarter

At $q=1092616193$ keep only three of the four evaluations in
$Y=X^{n/4}$, $Y^4=-1$. Supply zero at the missing root.
The same transfer gives the correct D images at the three
retained roots, including the J term because the shift
commutes with projection. Let F be the [quartic factor](gfn_discovery_quarter_mask.py)
vanishing at the missing root and G its integer adjoint.
For every choice $FG=q$, $\|F\|_1=251$. The vector $F(D-W)$
vanishes modulo q on all four roots, and at every other
fixed prime coefficient by coefficient. Thus for
$j=\operatorname{round}(\widehat A)$ the vector

$$
 B=F(A-j)
$$

is integral. Since U is odd its parity is $F(D-W-j)$
modulo two. Compute these bits with XOR to avoid a
signed word sum. Round each coordinate of
$F(\widehat A-j)$ to the nearest integer of that parity.
The error below is strictly less than one. The subtraction
of j is exact for nearest binary64 values in range, and the
four products and three additions on residuals of size at
most one half, plus the parity translation, cost less than
$10^{-11}$ in absolute error.

Then $\delta=GB=q(A-j)$ has magnitude below $.504q$ in
each position. The integer B is bounded by 126, so even
the absolute product sum for G is at most 1,062,902,358.
For the q cofactor use $k=1$ or 3. Choose $e=0$ at one and
the centered residue of $\delta$ modulo three at three,
since $q=-1\bmod3$. Put

$$
 z=v_q+(\delta+eq)/k,\quad v'_q=[z]_q,\quad
 L=j-e+k(z-v'_q)/q .
$$

Substitution gives $W'+LU=D$. Both the dividend and z
fit signed 32-bit words. The fully retained case takes
$L=j$ directly.

## Error of the real square

Pack $x_i/C+i_\mathrm{imag}x_{i+m}/C$ at $m=n/2$, using
$X^m=i_\mathrm{imag}$. This identifies the two real halves
of a negacyclic product with one complex product. The
[butterflies](gfn_discovery_real_lift.cpp) evaluate by
successively splitting at opposite square roots. The
[replay](gfn_discovery_real_lift.py) certifies 96-bit dyadic
sine and cosine seeds with Arb, multiplies pairs exactly
and rounds each coordinate once. Two seed errors and their
product contribute less than $2^{-90}$ in complex norm.
The total twiddle error is at most $u+2^{-90}$.

Assume IEEE round to nearest, fused multiply-add as shown
and input normalization error at most $5u$ per real word.
In a complex product the two separately rounded products
form a vector error of norm at most $u|a||b|$. The two
final fused operations add at most $u(1+u)|a||b|$. Hence
a product contributes at most $((1+u)^2-1)|a||b|$.
A butterfly stage adds a factor $1+u$ for its sum and
difference. Write

$$
 \beta=(1+u)^3(1+u+2^{-90}),\qquad
 H=\beta^{60}(1+u)^2.
$$

Divide each forward layer by $\sqrt2$ for analysis. The
exact maps are unitary and the local perturbation norm is
at most $\beta-1$ by the product bound and preservation
of the pair norm under the normalized sum and difference.
After 20 layers, for initial packed vector y, the result
has norm at most $\beta^{20}\|y\|_2$ and error at most
$(\beta^{20}-1)\|y\|_2$. Squaring pointwise changes the
error bound to $(\beta^{40}(1+u)^2-1)\|y\|_2^2$ in the
one-norm by Cauchy–Schwarz applied to differences times
sums. The forward normalization absorbs the inverse scale.
Each path from one squared value to one inverse output
has ideal weight of modulus one and incurs a further
factor at most $\beta^{20}$, by the same local bounds
applied to the sum of input magnitudes. Summing those
paths yields H. Power-of-two scaling is exact in normal
range. Allowing absolute underflow errors below $2^{-1022}$
per operation, even 64 such units per pair and layer,
amplification eight per layer and $2^{30}$ at the square
cost less than $10^{-200}$. All intermediate magnitudes
fit, since even an unscaled forward value is below $2^{22}$
and the unscaled inverse below $2^{65}$.

For $\|x/C\|_2^2\le an$, $b\ge\sqrt a$, the perturbed
input norm increases by at most $5u\sqrt n$. Applying
the same difference-of-squares estimate to this input
change bounds each convolution error by

$$
 n[(H-1)a+H(10ub+25u^2)]+10^{-200}.
$$

| Energy cap a | Convolution error below | Error in A below | Error after F below |
| ---: | ---: | ---: | ---: |
| 1 | 5.868e−8 | .011748 | 2.949 |
| .26 | 1.584e−8 | .003172 | .797 |

Only the first omission is certified on the whole box.
The extra quarter can use a conservative energy check
before pruning, reverting to five intact fixed fields
if the check fails. The original raw guard remains
necessary. A definitive verdict retains the independent
exact verification path.

## Normalization and redraws

The signed inverse and transfer bounds give $|v_t|$
before centering at most 690,960,608. The lift satisfies
$|D|/T\le .995+65(600/p+1/T)<.995036$, so
$|L|<1.1\cdot10^9$. For binary multiplier $a=1,3$ use
$\mu=aU/C<.01$. Split it into the nearest double h₁ and
the nearest double h₂ to its exact residual. Compute t
as the five-term fused dot with coefficients $aV_j/C$.
Let the independent midpoint be z. Take

$$
 h=\lfloor\operatorname{fma}(L,h_1,t)+z\rfloor,\quad
 y=\operatorname{fma}(L,h_1,-h)+\operatorname{fma}(L,h_2,t).
$$

The floor argument has error below $5(11100000)u<10^{-8}$
relative to $aD/C+z$ in absolute units. The guard gives
$|h|<10900000$. The ideal inverse $(C-J)^{-1}aD$ differs
from $aD/C$ by at most $11100000/(C-1)$, keeping total
error below $4/65536$. Thus the [interior midpoint argument](gfn_midpoint_guard.md#interior-draws-close-the-signed-exit)
gives emitted digits $x'=aD-Ch+Jh$ of magnitude at most C.
The absolute mass of the five small terms is below .17.
Their rounding including the residual update costs at most
$((1+u)^7-1)(.17+11100000u)+11100000u^2$. The cancellation
FMA costs at most $1.18u$, the final add $1.01u$ and dropping
$Jh/C$ at most $10900000/C$. Their sum is below $3.381u$.
This closes the $5u$ feedback assumption. Starting from exact
digits rounded after division by C also meets it.

Each variable output uses the five corrected v words, L
and the predecessor of h. The fixed outputs use their own
v, h and the predecessor. The largest sum of absolute
input bounds is 3,857,644,832, below R. Centered weights
therefore give magnitude below $Rq_i/2$ before Montgomery
reduction. The emitted words are valid inputs at the next
step. The bits are the low bit of D XOR the predecessor bit.

For a frozen state the independent midpoint envelopes M of
the [guard analysis](gfn_midpoint_guard.md) satisfy
$E M^2\le1/4+1/8192^2$. Each actual normalized digit is
bounded in magnitude by its own M plus $1/C$ for the shift.
Those independent upper envelopes squared have range in
$[0,(1+1/C)^2]$ and mean at most $1/4+2/8192+3/C$.
Hoeffding gives exponent above 399 for exceeding $.26n$.
Over $2^{20}+683$ states the extra probability is below
$10^{-150}$, in addition to the raw guard bound below
$7.462\cdot10^{-12}$. These are ideal independent redraw
bounds. The fixed replay stream only tests arithmetic.

## Checks and cost

Seven parameter sets, both signed inverse conventions,
both multipliers, the intact option and all four omitted
roots passed 140 boundary seeds and 1,680 connected
32-word squares. Each output was checked against integer
evaluation modulo $C^{32}+1$. The short states use the
physical absolute energy budget, which is loose at 32
words. Of 46,592 pruned words, 26,624 used k equal to one
and 19,968 used three. On stressed seeds we displaced the
lift prediction by ±.00315 along a row of F. Parity changed
3,584 decisions. Flipping parity or adding two to the
projected prediction changed all 46,592 local decisions.
All 140 reversed predictor wraps failed. Using the
uncompensated residual exceeded $5u$ in 46,296 words.

At full length the sign panel used a separate FLINT
polynomial square modulo 469,762,049 and centered folding,
exact since the signed sums have magnitude at most n.
The constant panels use the identity $(2j+2-n)x^2$.
Each comparison covered all 2,097,152 coefficients.

| Input | Peak absolute error, binary64 | Peak absolute error, binary32 |
| --- | ---: | ---: |
| Random ±.5 | 1.478e−12 | .000855 |
| Constant .5 | 2.911e−10 | .1875 |
| Constant 1 | 1.165e−9 | .75 |

The constants intentionally exceed the raw guard in some
positions. These physical tests cover the predictor only.
The CPU replay including compilation took 8.82 CPU / 8.99
wall seconds, 303,693,824 peak resident bytes on one
low-priority Apple M4 thread. Pilots and independent
checks were additional.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_real_lift.py
~~~

The [binary controls](gfn_discovery_trit_wings.md#comparison-per-trit)
use 137,404,118 and 137,338,550 warp instruction visits per bit.
Credit each omitted field $4096(641+591+1286)$ visits
proportionally. For five quarters that gives 12,892,160
visits or 196.71875 lane instructions per coefficient.
The real square takes $40(n/4)8+6(n/2)=83n$ binary64 results.
Add 11 per coefficient for the lift and 10 for emission,
plus 10 for pruning including translation, the seven-operation
quartic dot and parity rounding arithmetic. Grant free integer
correction, rounding instructions, conversion, energy checks,
reordering, restart, memory and shuffles. Hold the existing
carry price fixed as a proxy for the remaining integer work.

For baseline lane count B, deletion D, binary64 count A and
relative cost r, compare $B-D+rA$ and $\max(B-D,rA)$.
The second grants even dependent phases perfect overlap.
The following percentages use the first control and five
quarters. Each row prices 114 double operations.

| r | Serial savings | Ideal independent savings |
| ---: | ---: | ---: |
| 1 | 3.9453% | 9.3827% |
| 2 | −1.4920% | 9.3827% |
| 32 | −164.6116% | −73.9943% |

The T4 sensitivity uses 64 ordinary versus two binary64
results per SM clock at compute capability 7.5 from
[NVIDIA Table 4 and footnote 5](https://docs.nvidia.com/cuda/archive/12.6.0/cuda-c-programming-guide/index.html#arithmetic-instructions-throughput-native-arithmetic-instructions).
The visit mix includes instructions at other rates.
As a second sensitivity only, assume 40 SMs at 1.59 GHz.
The 83-result network takes at least 1.368 ms at that
peak. A conventional radix-four estimate using three
complex twiddles and eight complex additions per butterfly
gives 73 results or 1.204 ms. Free twiddles, terminal
squares and scaling still leave 40 real sums or 0.659 ms
in these networks. A proportional 9.39% of the separate
[mixed price](gfn_family_column_middle.md#independent-subtraction-and-sensitivity)
of 5.2691 ms is only 0.495 ms. The controls differ, so
actual overlap and throughput require device evidence.

Retire the serial binary64 implementation for T4. The next
question is whether a cheaper estimate can certify most
decisions with a bounded number of exact fallbacks. Any such
test must charge the repair, fallback correlation and an
independent final verification. No change to the campaign
estimate and no new candidate labels.
