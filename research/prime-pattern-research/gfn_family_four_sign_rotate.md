# A rotated carry for the independent quadratic signs

## Protocol · December 23, 2026

Use the [unit grid](gfn_family_four_sign_units.md) and the
[old five-by-six carry](gfn_discovery_rotated_carry.py).
An algebra pilot suggested storing $U J^{-1}\lambda^{-k}z$
with U the five-field product and solving a local equation
before the six-field projection. A scalar bound pilot put
the resulting coefficient below $.996V$ with V the
six-field product. Check the following before assigning
any saving.

* Establish the necessary inverse for each sign. Compare
  the order of the quotient with the two-curve generator.
  Verify both sign orientations separately. Test the
  filtered octets by direct evaluation at every terminal
  on short rings, including a singular-sign control.
* Check the parity lift, uniform range, fixed-point precision,
  reuse of the midpoint law and stationary scale. Verify
  short connected walks at lengths 8 and 16 on the eight
  [host geometries](gfn_family_four_sign_host.py), both signs,
  both bit multipliers and all three weights. Compare every
  step with independent integer powers in the original ideal.
  Force a wrong final scale.
* Derive the exact plain suffix length and check it on
  short Euler exponents. Price the extra scalar and shifted
  terms against the previous fourth-power square tariff.
  Calculate the inverse premium after prioritizing zero
  weight in the [38-bit census](gfn_family_four_sign_window.md).
  Keep the 85-to-86-bit proxy, and vary relative yield.
  Treat the observed host ratio as a sensitivity.
* Use one low-priority thread offline. Reuse only public
  labels. No target-size powers or accelerator runs.

## Result

The rotated representation allows a **single reciprocal
projection** for the quadratic carry. It needs a scalar
row and a row shifted by W. The fixed-point construction
uses 32-bit operands and 64-bit dot sums. All 33,792 output
residues in the reduced test agreed with integer arithmetic.

The direct implementation still adds work at six field
transfers and eleven outputs. Pricing just one extra wide
product at each site exceeds the old square's proportional
break-even allowance in the model below. Further fusion or
a different measured tariff would change that comparison.

## Rotation and inverse

Use the [independent sign quotient](gfn_family_four_paired_power.md#keeping-the-signs-together)
at $n=m/2$, $m=2^{22}$ for the target, in
$\mathbb Z[J]/(J^n+1)$. Put $W=J^{n/4}-J^{3n/4}$,
$S=-\sigma W$, $\alpha=x+yS$, $\lambda=S-1$,
$\Delta=\alpha^8=A+B S$ and $H=|x^2-2y^2|$. Then $W^2=2$.
Let U and V denote the products of the five variable and
six fixed fields, respectively, with $Q=UV$.

The index of the relation $J=\Delta$ is
$P_\sigma=\operatorname{Norm}(X^2+\sigma SX+1)$,
$X=\alpha^m$. Indeed $J^{n/4}=X$ implies $X^4=-1$
and $W=X+X^{-1}$, giving the generator. Conversely the
generator gives $X^4=-1$ by multiplying by the other sign
and recovers $S=-\sigma W$ after setting $J=\Delta$.
The two maps are inverse. Consequently $J-\Delta$ is
invertible modulo U precisely when $\gcd(P_\sigma,U)=1$.
That condition also makes U invertible in the sign quotient.
All five field primes lie below $2^{36}$, so the screen
already enforces this for each retained sign. A failed sign
can be dropped even when its partner continues. A joint
implementation needs the inverse on both signs.

Encode the true state z as $Z=UJ^{-1}\lambda^{-k}z$.
Start with the sparse vector for z equal to one. Its
weighted square is $U^2J^{-2}\lambda^{-k}$ of coefficient
magnitude at most $3U^2<.995Q$. At each step form

$$
C=\lambda^k Z^2,\qquad (J-\Delta)K=JC\pmod U,\qquad
d=\frac{\Delta K+J(C-K)}{U}.
$$

The filter makes d integral. Modulo the sign relation,
$d=JC/U=UJ^{-1}\lambda^{-k}z^2$. For bit multiplier
$a\in\{1,3\}$, emit $ad-(\Delta-J)h$.
This preserves the scale across any bit sequence. At
exit or an ordinary checkpoint apply $\lambda^k J/U$.

For a terminal $J^8=t$, W is a scalar when $8\mid n/4$.
Write $\delta=\Delta(t)$ for that scalar radix. With
$C=\sum_{i=0}^7 c_i J^i$ there, solve by

$$
k_0=\frac{t}{t-\delta^8}\sum_{i=0}^7 c_i\delta^i,
\qquad k_8=k_0/t,\qquad
k_i=c_i+\delta k_{i+1}\quad(i=7,\dots,0).
$$

The only denominators are $t$ and $t-\delta^8$. The
latter is nonzero on every terminal by the inverse
condition, since $J^8-t$ and $J-\delta$ then have no
common root. At $\delta=0$ the filter is the identity.
An implementation preweighting by powers of $\delta$
would need to handle that branch. At the target the
two values of W are constant on the four bit-reversed
quarters, as in the [deferred inverse](gfn_family_four_sign_fold.md).

## Small lift and one reciprocal

For each variable prime p use $U_p=U/p$. Choose
$K=\sum_p 2\kappa_p u_p U_p$ with $u_p$ the residue of
the filtered word divided by $2\kappa_p U_p$ modulo p.
Allow $|u_p|<p$ and any $\kappa_p$ equal to 1 or the least
positive nonsquare. The eleven fields have
$\kappa_p\le13$. Thus K is even and $\|K\|_\infty<130 U$.
Let $R=2\cdot1087000^8$ and $L=R/833544587590^8$.
The [weighted bounds](gfn_family_four_sign_units.md#revised-sufficient-guards)
give $\|\Delta\|_\infty\le R$ and
$\|\Delta^{-1}\|_\infty\le L$ as operators.
When $\|C\|_\infty<.995Q$,

$$
\|d\|_\infty/V < .995+130(R+1)/V < .995291,
\qquad \beta=d\bmod2=JC\bmod2 .
$$

Use the weighted diagonal parity of C. For fixed-field
prime q take $V_q=V/q$, $M=2^{15}$ and a representative
$v_q=d/(\kappa_q((q-1)/M)V_q)\bmod q$ with $|v_q|<q$.
The denominator is a unit in that field. At each slot

$$
M d=\ell V-\sum_q \kappa_q v_q V_q,\qquad
\ell=\operatorname{center}_{2M}\left(M\beta+\sum_q \kappa_q v_q\right).
$$

The numerator defining $\ell$ vanishes modulo every q,
and all fields are 1 modulo $2M$. The magnitude bound
$|\ell|<M(.995291)+78<32692$ gives unique recovery.
This adapts the [short lift](gfn_discovery_even_one.py).

For a 16-bit midpoint table D use

$$
h=\lfloor a(A+\sigma B W)d/H^8 + D + e\rfloor .
$$

Dropping all further reciprocal terms costs at most
$3VL^2/(1-L)<1.467\cdot10^{-39}$. For each local or W
coefficient $c\in\{aA/H^8,a\sigma B/H^8\}$ round $cV/M$
to 37 fractional bits and $-c\kappa_q V_q/M$ to 53.
The W action combines two shifted rows. The error over
all three contributions is at most

$$
3\left(\frac{M}{2^{38}}+\frac{\sum q}{2^{54}}\right)
<1.455\cdot10^{-6}.
$$

Together these errors stay below $2^{-19}$. The emitted
carry satisfies $|h|<3VL+2<2^{27}$. After the explicit
first square the encoded ideal trajectory is fixed
independently of the rounding table. In particular the
fractional part of $(\Delta-J)^{-1}ad$ depends only on the
true state. The same per-attempt range bound therefore
applies under the independent uniform midpoint and exact
emission assumptions of the weighted guard.

For the split dot, bring both rows to denominator $2^{53}$.
Separate the whole part of the level multiplier, of absolute
value below $2^{12}$. Split its remaining 53 bits and the
signed residue numerators of magnitude below $2^{39}$
at bit 24 by floor division. All factors fit signed 32 bits.
The three combined low sums plus the midpoint have absolute
value below $3.405\cdot10^{17}$, and the high sums with
incoming carry below $7.001\cdot10^{14}$. The whole part
fits signed 32 bits. Shift only after combining the W
contributions. These bounds cover the projection. The
modular transport and output oracle uses integer arithmetic.

## Exponent schedule

Both this Euler filter and the [old fourth-power plan](gfn_family_four_repack.md#proof-and-capacity)
use multiplication by 1 or 3 selected by one binary exponent
bit. Those constants can enter the projection and output
weights. A set bit selects the tripled row.

Write $r=\nu_2(x)$, $s=\nu_2(y)$ and
$b=\nu_2(H)=\min(2r,1+2s)\ge1$.
For $\alpha^l=u_l+v_l S$ the first square gives
$\nu_2(u_2)=b$ and $\nu_2(v_2)=1+r+s>b$.
On subsequent doublings the valuation of u doubles while
the valuation of v increases by $1+\nu_2(u_l)$. Hence
$\nu_2(v_m)=r+s+\log_2 m+(m/2-1)b$.
With $K_0=H^m$ and $t=2\sigma v_m$,

$$
P_\sigma-1=K_0^2+2t(1-K_0+t).
$$

The parenthesis is odd, and at the target $2mb$ strictly
exceeds $2+\nu_2(v_m)$ since each coordinate is below
1,087,000. The plain suffix of $(P_\sigma-1)/2$ has length

$$
2^{21}b+23+r+s-b\ \ge\ 2,097,175
$$

for either sign. The old suffix was
$2^{21}(2+4\nu_2(z))-1$ for the old product z.
The new height satisfies $\log_2 P<333193720$ by
$5413H^8<.995Q$ and the earlier relative height error.
The former odd proof component shortened the old main
exponent by a few hundred bits at most. The quadratic
proof uses separate curve checks after the filter.

The [old eligible rates](gfn_family_four_even_order_check.py)
were 5.269105 and 5.350469 ms per mixed and plain step
before premiums. On that tariff, shifting $2^{21}$ steps
from plain to mixed saves .009748% of an all-mixed
332,192,807-step bill. This is a scale comparison.
The actual mix, recovery intervals, eligibility and
prices need their own calculation on the selected signs.

## What the price can absorb

The [old operation model](gfn_family_four_repack.md#arithmetic-comparison)
at add price .5 charges eleven fields of terminal degree
eight and the better of dense and paired rotated carries.
For wide product price w the resulting reference per digit is

$$
11(18\cdot4.5+5.5+3/16+9w/2)
+\min(53+106w,94+71w).
$$

In a direct dense extension, evaluating $\Delta K$
adds a W term on each of the six transfer planes.
Evaluating $\Delta h$ adds one on each of the eleven
outputs. Even after forming the shifted differences first,
that schedule pays 17 extra products. This comparison
grants the same proportional margin per square as per
whole job and waives all other changes.

| w | Reference | Extra for break-even | Extra for 1% saving | Direct 17 products |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,162.0625 | 13.6711 | 1.9138 | 17 |
| 2 | 1,288.5625 | 15.1593 | 2.1221 | 34 |

The 17 products price one implementation. Pairing, fusing
weights or moving work across transforms could change
that count. The second projection row, split limbs,
field reductions, data movement and terminal changes
also need pricing. The direct schedule misses the target
even with these costs waived.

For a separate time sensitivity, project $38/86$ later
retention independently on each minimum-k group.
The 38-bit counts give 573,944, 767,536 and 767,391
projected jobs. Taking lower k first at the
[proxy quota](gfn_family_four_sign_units.md#price-and-retention-sensitivity)
of 1,522,712 uses only 181,232 at k=2. This leaves
62.3078% weighted. If the old inverse takes fraction f
of the old all-in price and each weighted inverse bears
the [measured M4 premium](gfn_family_four_sign_fold.md)
of $381743/377539-1$, that adds $.00693814f$ to the
relative job price. Holding every other charge equal,
keeping a 1% saving requires $f\le .23737$. At $f=.25$
the inverse alone costs .17345% extra, leaving 1.00300%
for all other changes to break even. The operation and
host comparisons measure different quantities.

With 1,540,626 baseline jobs set
$p_0=1-2^{-1/1540626}$ and $p_1=y(86/85)p_0$.
At independent gross odds of one half, a small relative
yield change y alters the price margin as follows.

| Relative yield y | Required jobs | Maximum all-in premium |
| ---: | ---: | ---: |
| 1 | 1,522,712 | 1.17645% |
| .999 | 1,524,236 | 1.07529% |
| .995 | 1,530,364 | .67056% |
| .990 | 1,538,093 | .16468% |

All projections assume equal heights and enough later
survivors. Only the small-factor screening and short
arithmetic have been tested here or in the linked work.
A matched full price needs screening, preparation,
checkpoint conversion, retries, proof generation and
independent verification. These tests give no campaign
timing credit.

## Checks and reproduction

The [integer replay](gfn_family_four_sign_rotate.py)
checked 160 octet filters at lengths 32 and 64 on the
eight host geometries and all five variable fields for
both signs. At $q=7681$, $(x,y)=(5868,5054)$ and $m=64$,
only the minus denominator was singular. The plus filter
passed the defining equation. All 80 target field and
sign checks on the host geometries passed as well.

For each orientation and lengths 8 and 16 the replay ran
eight connected steps from the rotated initial state
with bits 10110010. It used scalar field roots at those
short lengths and compared every projected result with
the ordinary power in the quadratic ideal. All 256 steps
and 33,792 modular output checks passed. All 32 omitted
final rotations failed the ideal comparison. The suffix
formula passed 80 checks at $m=8,16,32,64,128$.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_rotate.py
~~~

The replay used 1.04 CPU / 1.06 wall seconds on one
low-priority M4 thread, peak RSS 79,626,240 bytes.
