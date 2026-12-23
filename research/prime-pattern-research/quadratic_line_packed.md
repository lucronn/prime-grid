# Recovering several prime locations from one product

## Protocol · 2026-12-18

Test a one-query alternative to the [interval
search](quadratic_line_deep.md). Use the arbitrary
placement mean hypothesis on one fixed sign, a
single uniform odd affine scan of \(W=2^{26}\)
raw positions in \(R=2^{252}\), and **no**
restriction to the locations of the survivors.
Test if exact algebraic recovery of up to three
hits gives at least 50% by the proved pair law
alone. Compare capacities two and four. Include
the costs of potential failures, the successful
proof and independent replay.

For \(Q=2^f-1\), remove the entire part of an
integer supported on primes of \(Q\), then pass
to the residue of the remaining unit. Use the
product over all \(d\mid N\) to the exponent
\(-\mu(d)\), and multiply across the scan.
Test whether this joint product identifies the
actual primes with one deterministic answer.
Compare the Möbius weights of the ternary
derivative, including all composites, proper
powers and common factors with the modulus.

For the [sparse polynomial](quadratic_line_power.md)
replace \(X=2^{k-j}\) by \(2^a\bmod Q\), with
\(a=(k-j)\bmod f\). Start with the least \(f\)
having \(a>3100,\ f>12a+3100\) for three hits.
Prove coefficient bounds and check all carries.
Use a second search for a shorter packing by
allowing powers to wrap, separating only the
required coefficient ranges. Test failures at
overlap and steps above the design capacity.
Recover the raw indices without factoring any
large integer. Use rational polynomial operations
or symmetric power sums. Independently verify
the membership, dimension, count and index set
returned by every positive control.

Run all subsets of up to three of 16 deterministic
target parameters per sign, including consecutive
positions and extreme endpoints. Choose the first
four, last four and eight next terms of a fixed
odd affine progression with start \(R/3\) rounded
down and step \(R/7\) rounded down then made odd.
Include a run of a wrapped full-length query
with planted prime flags at the endpoints and
an interior position. Test empty and overfull
answers. For shape controls on supplied small
factors, take the earlier miniature lines at
\(k=12,14,16,18\), with the same 63 wheel,
both primitive filters, and raw controls.
Try small composite moduli with shared support.
Use one-core local checks only and no target
primality tests or new prediction samples.

Charge all acquisition, prime extraction, misses
and verification. Test the cost of forming the
product via the supplied-row calculation. State
the number of expensive operations still needed
per row and whether the observed identities
provide a way to avoid the full enumeration.
An affordable decoder on a supplied product
alone earns no discovery speedup.

### Refinement before measuring the folds

The prime-researcher proposal reads only the
coefficients at two, three and four, plus the
number of hits. Divide the product minus one
modulo \(Q\) by \(2^{2a}\) to improve the width.
Test a simple choice \(a\ge780,\ f>10a+3078\)
and the proposed \(f=11004,\ a=764\) via a known
low byte of the fourth coefficient. Recover the
first power sum by a real monotone equation
when all three coefficients are known, or by
low-bit lifting with the partial fourth coefficient
in the three-hit case. Check all Newton identities
by exact multiplication. Compare with low-degree
rational polynomial factorization at the full
fold on a subset of one empty, one singleton,
one pair and one triple per sign. Use a compact
replay on every one of the 697 subsets per sign.
Compare both signs at overlap by deliberately
dropping the correction byte. Use the first four
positions as an over-capacity control. In the
reduced arithmetic use moduli 35, 77 and 511,
without relying on a favorable prime factorization
of the modulus. Compare the full and truncated
products against prime tags and the original
single-logarithm computation. For the universal
row count use the separate [ternary study](quadratic_line_three.md).

### Checks before the shorter-modulus replay

The independent prime-researcher check suggests
dividing the 11,004-bit modulus by
\((2^{262}-1)(2^{21}-1)5\). Require the shift
identity and size bound by direct integer checks.
Repeat the entire 1,394-case set and both wrapped
controls at the reduced modulus. Record how many
planted triples are units at each modulus. They
are shape tests, with no assumption of target
primality. On the small labels compare the
unnormalized ternary sum against the log of the
raw product before stripping. Deliberately omit
all nonunit rows as a negative control.

For each of the 42 small target roots in the
[scalar study](quadratic_line_three.md), time one
complete wrapped rank count, repeated gcd strip,
exponentiation and multiplication on the full
and reduced 11,004-bit folds. Use the same
start and step and 22,213,033 positions.
Check the inverse orientation and count shared
support. Repeat at full scan length. Compare
scans that would populate many small rows with
a schedule that has already removed their multiples.
Charge any acquisition separately.

## A single exact product with no per-index tags

Let \(U_Q(d)\) be \(d\) with every prime power
supported on \(Q\) divided out, reduced modulo
\(Q\). Repeatedly divide by \(\gcd(d,Q)\) until
the gcd is one. The result is multiplicative,
including when both inputs have common factors
with \(Q\). Form
\[
 Z=\prod_{i\in B}\prod_{d\mid N_i} U_Q(d)^{-\mu(d)}
       \pmod Q
\]
on one raw scan \(B\). In the integer quotient
before stripping, the exponent of a prime \(p\mid N_i\)
is \(\sum_{S\subseteq\{r\mid N_i,\ r\ne p\}}(-1)^{|S|}\)
over the other distinct primes. This is one
for a prime power and zero otherwise. Equivalently
the quotient is \(\Phi_{N_i}(1)\), by cancelling
the simple zeros at one in the cyclotomic formula.
The [power exclusion](quadratic_line_middle.md)
holds on every raw input and any target prime
exceeds \(Q\). Consequently \(Z\) is precisely the
product of prime labels in \(B\) modulo \(Q\).
No sieve, per-index weights or lists of earlier
survivors are needed for the identity.

For a supplied divisor \(d\), sign and raw root
the only interval input to the exponent is one
[wrapped rank count](quadratic_line_ideal.md).
Sum all root counts first if desired. Costs
include the divisor supply, determining the sign
and roots, stripping, modular powering and
multiplication. One can maintain separate
numerator and denominator products and invert
once. The formula includes \(d=N_i\) for prime
labels. It does not generate the rows by itself.

## Why three recoverable hits suffice

Fix one sign and let \(C\) be the number of
primes selected by a single uniform start and
odd stride for \(W=2^{26}\) positions among
\(R=2^{252}\). Write \(\mu\) for the actual
global prime count times \(W/R\), here unrelated
to the Möbius function. The [pair law](quadratic_line_stride.md)
gives \(EC=\mu,\ E[C(C-1)]\le\mu^2\) for any
placement. For every nonnegative integer \(n\),
\[
 [1\le n\le3]\ \ge\ n(4-n)/4 .
\]
Thus success on every input of size one to three
gives a floor \(\mu(3-\mu)/4\). This is sharp
using the two moments alone. Put mass
\((\mu^2-\mu)/8\) at four, \(\mu(3-\mu)/4\)
at two and the rest at zero in the assumed bands.
For two hits use \(n(3-n)/2\), sharp with
mass \(\mu^2/6\) at three, \(\mu(2-\mu)/2\)
at one and the rest at zero. For four use
\(n(5-n)/6\). These extremal laws need only
satisfy the moment relaxation.

| Assumed global mean | Two-hit floor | Three-hit floor | Four-hit floor |
|---|---:|---:|---:|
| 1.11–1.30 | .455000 | .524475 | .534650 |
| 1.1489–1.2169 | .476477 | .531682 | .545938 |

The means are projections. The guarantee is
conditional on that count assumption and exact
acquisition within budget. An overfull scan can
decode to a plausible wrong set. Give it zero
credit. Check membership by inverting the odd
stride modulo \(R\) and comparing the rank with
\(W\), then prove one recovered label. A wrong
guess, missed deadline or failed proof costs the
attempt. There is no extra free retry.

## Packing the prime labels

Put \(k=83048208,\ j=256,\ L=2^j,\ X=2^{k-j}\).
For \(m=L/8+1+2i,\ T=L+\sigma(L+m)\) and
\(P=L^2+2LT-T^2,\ H=2L^4-P^2\), the
[sparse norm](quadratic_line_power.md) is
\[
 N_i(X)=1-4(L^2+2T^2)X^2-8PTX^3+2HX^4 .
\]
For \(Q\mid2^f-1\) let \(a=(k-j)\bmod f\),
\(B_0=2^a\). Compute with \(X=B_0\) in this
small polynomial. The same height proof at
\(k'=j+a\) gives
\(2^{4k'+1}<N_i(B_0)<2^{4k'+2}\).
All folds below satisfy \(k'\ge3j\).

For the unwrapped control the first admissible
\(f=41963\) has \(a=3175\). Each factor has
coefficient absolute sum below \(8L^4\), using
\(|T|<9L/4,\ |P|<L^2\). For three factors all
coefficients have absolute value below
\(2^{3081}\), so centered digits recover the
polynomial. Its quartic factors are irreducible
since \(W_m\) in the sparse norm has a nonzero
\(\theta\) coefficient and lies outside the
unique proper quadratic subfield. Its four
conjugates are distinct. The constant coefficient
fixes the sign, and the second coefficient
determines \(|T|\).

For at most three hits let \(Z_0\) be the
ordinary integer product evaluated at \(B_0\).
The observed residue determines the **integer**
\[
 V=(Z-1)2^{-2a}\bmod Q=(Z_0-1)/2^{2a}.
\]
Indeed the right side is integral, nonnegative
and less than \(2^{10a+3078}\). Choose \(Q\)
larger. The empty result has \(V=0\). Recover
\(Z_0=1+2^{2a}V\), then the number \(h\) from
its disjoint height intervals for \(h=1,2,3\).

* The simple choice \(f=11253,\ a=812\) gives
  full centered second and third coefficients.
* At \(f=11004,\ a=764\) the bound is \(2^{10718}\).
  The full modulus works with a correction byte.
  The prime-researcher quotient
  \[
    Q=\frac{2^{11004}-1}{5(2^{262}-1)(2^{21}-1)}
  \]
  also works. The exponents 262, 21 and 4 divide
  11004, the first two are coprime, and neither
  is divisible by 4, the order of two at five.
  Exact arithmetic gives \(2^{10718}<Q<2^{10719}\).
  A response thus occupies **1,340 bytes** rounded
  up. No claim of a globally minimal encoding.

### Recovering the moments across the overlap

Let \(S_j=\sum T_i^j,\ \Delta=L^2S_1-S_3\)
and let \(C_j\) be the coefficients of the product
polynomial. Multiplication gives
\[
 \begin{aligned}
 C_2&=-4hL^2-8S_2,\\
 C_3&=-8(\Delta+2LS_2),\\
 C_4&=(2h+8h(h-1))L^4+(32(h-1)-4)L^2S_2\\
    &\qquad -8L\Delta+32S_2^2-34S_4 .
 \end{aligned}
\]
The centered low digit of \(V\) gives \(C_2\)
and hence \(S_2\). Put \(J_1=(S_2-h)/8\).
For odd \(T\), \(T^4=10T^2-9\bmod128\),
since \((T^2-1)(T^2-9)\) is divisible by 128.
Thus \(S_4=h+80J_1\bmod128\), fixing \(C_4\)
modulo 256. Subtract \(B_0(C_4\bmod256)\)
from \((V-C_2)/B_0\) modulo \(256B_0\).
This determines \(C_3\bmod2^{772}\) at \(a=764\).

In the positive sign \(PT/L^3=(1-2u-u^2)(2+u)\)
for \(u=m/L\in(1/8,1/4)\), decreasing between
\(799/512\) and \(63/64\). In the negative sign
it lies between \(-1/4\) and zero. Each resulting
range of \(C_3\) has width less than \(16L^3\)
even at three hits. Hence the residue determines
the exact coefficient and \(\Delta\). Now
\(C_4\bmod B_0\) gives \(S_4\bmod B_0/2\).

### Lifting one power sum

Write \(x=S_1\), with its sign known. For a
singleton take the signed square root of \(S_2\).
For a pair solve
\[
 x(x^2+2L^2-3S_2)=2\Delta .
\]
The left side is strictly increasing on each
allowed ray \(|x|\ge\sqrt{S_2}\). For three
labels Newton's identities give
\[
 F(x)=x^4+(8L^2-6S_2)x^2-8\Delta x+3S_2^2-6S_4=0.
\]
At the true solution \(F'(x)=24e_3+8L^2x\)
where \(e_3\) is the product of the three odd
parameters. Thus \(v_2(F'(x))=3\). Odd cubes
give \(x=-\Delta\bmod8\). For that representative
\(r\), \(F(r+8y)/64\) has integral coefficients,
odd linear term and even higher terms. Indeed
the quadratic term is \(6r^2+8L^2-6S_2\).
There is a unique root modulo two and Newton
doubling lifts it to 257 bits. The least precise
\(S_4\) has 763 bits, more than enough after
division by 64. The sign and \(|x|<7L\) fix
the integer lift.

With zero padding to three roots, use
\(e_2=(x^2-S_2)/2\) and
\(e_3=(x^3-3xS_2+2(L^2x-\Delta))/6\).
The integer roots of \(z^3-xz^2+e_2z-e_3\)
recover each nonzero \(T\). Invert the signed
affine map, check bounds, parity, multiplicity,
the exact product and scan membership. All
root extraction here is on small polynomials.

## Replay and costs

Run [quadratic_line_packed.py](quadratic_line_packed.py)
with the [one-core command](quadratic_line_supply.md).
The full fold passed eight rational factorization
controls. On **each** compact modulus all 1,394
subsets and both wrapped triples decoded exactly.
Both overfull examples were rejected at each
modulus. Without the correction byte the two
shortest folds each failed 1,392 of 1,394 cases.
Of 1,120 planted triples, 539, 511 and 1,015
respectively were units from longest to shortest
modulus. Nonunits test only the polynomial shape.
The loops used 0.531, 1.001 and 0.875 CPU
seconds, including negative controls where run.

The independent prime-researcher replay used
the direct norm at the folded exponent for each
sign, first and last triples, the two ends and
midpoint, and 29 triples drawn per sign with
seed 883623. It tested possible carries and
lifted the undivided quartic bit by bit through
bit 260. All 64 triples per modulus gave the
right sum. It used 0.29 CPU seconds for the
first two folds and 0.25 for the quotient,
under 16 MB peak RSS. Only the exact algebra
is validated by the planted labels.

On 2,720 miniature labels the integer ratio
and eight-trit log agreed. Of 8,160 tests
with moduli 35, 77 and 511, 948 shared support.
All stripped products agreed. Omitting nonunit
terms caused 75 failures. For example at
\(k=18,j=14,\sigma=-1,i=172\), the label
\(49\cdot294646067888820768977\) gives
17, 10 and 423 in place of one. The
square-root cut failed on 4,647 tests, including
3,129 among 4,218 screened tests. Seven prime
tags equaled one at these tiny moduli. On a
proper power such as \(11^3\) the tag is 11.

For the 42 supplied small roots, two with
shared support on the full 11,004-bit modulus
and none on the quotient, the wrapped count,
strip, positive modular power and multiplication
averaged 1.48–1.76 ms per row across the four
configurations. An individual inverse cost
4.74–4.98 ms per negative row including the
other operations. These are Python timings
for small high-incidence rows, all removed
by the alternative screened schedule. They
exclude acquiring any root or sign. The
[universal table](quadratic_line_three.md)
alone exceeds \(10^{12}\) streaming years.
[One-scan reuse](quadratic_line_reuse.md) is
separately bounded.

The full M4 replay used 5.27 CPU seconds, 5.41
wall seconds and 60,309,504 bytes peak RSS,
plus 3.01 CPU seconds on the first pass. The
independent miniature checks cost 0.16 CPU
seconds. No GPU, cloud, target powers, new
prediction samples or primality inferences.

At one millisecond per raw draw, two projected
25.721604-day paths for proof and replay and
75 reserve days, one year leaves **237.780069
days** for acquisition and decoding, or
0.30613 seconds per raw slot amortized.
Choosing the optional ten-day deep screen
reduces this to 227.780069 days. A feasible
way to obtain the product is still missing.
The [direct forecast](quadratic_line_deep.md)
therefore retains its full cost.
