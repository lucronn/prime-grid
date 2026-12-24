# How many independent signs fit the same eleven fields?

## Protocol · December 23, 2026

The [paired calculation](gfn_family_four_paired_power.md)
keeps both sign projections together. Test the same two
Euler powers using independent sign coordinates. A joint
escape probability of $2\cdot10^{-11}$ per attempt covers
both signs and $2^{20}+683$ states. The Gaussian comparison
suggests a sufficient normalized width of 5,413 per sign
at argument .0204. Require interval verification, including
the 16-bit midpoint, carry error and predecessor terms.
Check both sign actions on short rings by direct convolution.

* Retain the [original certificate](gfn_family_four_dual_norm.md)
  on primitive positive pairs and the exact minimum height.
  Replace the former operator norm cutoff by the independent
  sufficient guard. Also evaluate the paired guard at width
  7,695 throughout the enlarged range. Bound the largest
  positive embedding, the denominator and all endpoints
  with integer or interval arithmetic.
* Enumerate by primitive pair and exact intervals in the
  common scalar. Recheck the previous spectral and integral
  inventories, grouped small powers and 36-bit survivor
  counts. Include signed entries and complete pairs.
  Check a fixed subset of 257 rows against direct norm
  evaluation at every eligible progression prime. Seek
  independent reproduction by a separate enumeration.
* Compare the 36-bit stocks with the earlier 1,522,712
  job scenario. Grant all later survival and equal prices
  before assessing any scope for paired savings. Count
  shared work only on pairs that pass both screens.
  These screens supply no target primality labels.
  Use one low-priority CPU thread and no device sessions.

## Result

The independent sign test covers **1,368,070** survivors
through 36 bits, 655,073 more than the previous spectral
inventory. The new sufficient bound follows the actual
randomized square in the same eleven fields. It replaces
the uniform operator constraint used for the earlier
geometry. There are also **141,351 complete pairs** under
the [coupled guard](gfn_family_four_paired_power.md#joint-exponential-moment)
when the earlier constraint is dropped. Each remains
eligible for further screening.

## Why the independent guard works

Let $m=2^{22}$, $n=m/2$, $j=n/4$, $J^n=-1$ and
$W=J^j-J^{3j}$ so that $W^2=2$. Write
$\alpha=s(a+b\sqrt2)$, $\alpha^8=A+B\sqrt2$,
$r=s(a+b\sqrt2)$ in the positive embedding,
$v=s|a-b\sqrt2|$ and $H=rv$.
In the quotient for sign $\sigma$ use
$\Delta=A-\sigma BW$ with $J=\Delta$.
This realizes $\sqrt2=-\sigma W$ in the
[sign projection](gfn_family_four_paired_power.md#keeping-the-signs-together).
Define

$$
R=A+2B,\quad c=A^2+2B^2,\quad d=2AB,\quad
D^2=c^2+2d^2=(r^{32}+v^{32})/2.
$$

The reciprocal is $(A+\sigma BW)/H^8$ and
$\Delta^2=c-\sigma d W$. Use the original field product Q
and assume exact recovery in the centered interval of
period $2Q$ from the field residues and coefficient parity.
In characteristic two only the diagonal terms determine
parity. Require all raw square coefficients below $.995Q$
in absolute value before the multiplier 1 or 3.

Use one independent uniform 16-bit midpoint per
coordinate per sign and reuse those tables within
an attempt. For x after the multiplier, with
$\|x\|_\infty\le3Q$, use

$$
z=\lfloor\Delta^{-1}x+\Delta^{-2}Jx+U+e\rfloor,
\qquad y=x-(\Delta-J)z .
$$

Require exact emission given z and $\|e\|_\infty\le2^{-19}$.
Below we bound $L=R/H^8$ and the truncation error
$3QL^3/(1-L)$ by $6.895\cdot10^{-48}$ and
$2.416\cdot10^{-42}$ respectively. The total argument
error is below half the midpoint spacing.
The initial input 1 also admits this projection.

Fix the ideal trajectory independently of the table.
At one state, changing representatives of x changes
$(\Delta-J)^{-1}x$ by an integer vector. Its fractional
part thus depends only on the true residue. Write Y for
the coordinate residual after rounding this vector,
so $y=(\Delta-J)Y$. Each ideal coordinate has span at
most one, absolute value at most one and mean of magnitude
at most $p/2$ with $p=2^{-16}$. A perturbation can change
the decision for at most one midpoint per coordinate.
Bound the worst choices there for each fixed state. A
first failure implies one such event, so use a union
bound on those unconditional events.
No time independence is required.

The leading part of $y^2$ is $(c-\sigma dW)Y^2$. The
omitted two terms have total infinity norm at most
$n(2R+1)$ from $|Y_i|\le1$. Divide the leading term by D.
For each target coefficient k, group positions by
their residue modulo j. The reflection $i\mapsto k-i$
permutes these groups. At most two groups are fixed.
Each fixed group contributes at most $4\sqrt3$ in
absolute value by the sum of the three absolute
normalized weights. The at most $n/8$ two-group
orbits each contribute a bilinear form $x^\top F y$
on two disjoint four-coordinate vectors. Multiplying
by the three shifts induces three disjoint signed
permutation matrices weighted by $c,-\sigma d,\sigma d$,
divided by D and doubled. Thus $\|F\|_F^2=16$ and the
maximum absolute row and column sums are at most
$K=2\sqrt3$. The [integer replay](gfn_family_four_sign_range.py)
checks all 248 outputs at $j=1,2,4,8,16$, both signs,
with 248 fixed and 1,240 paired orbits.

### Exponential moment

Charge the fixed groups their full deterministic bound
$8\sqrt3=4K$. In every remaining group, changing one
ambiguous choice changes the normalized form by at most K.
At argument t the larger exponential
is at most $B_*=2/(1+\exp(-tK))$ times the average over
both alternatives. Average successively at each ambiguous
coordinate and tilt that coordinate's draw by $B_*$ on
the ambiguity event. The log normalization cost is
at most $np(B_*-1)$ for each sign. The independent
tilted variables have mean bounded in magnitude by
$p B_*$ from the ideal $p/2$, averaging change at most
$p/2$ and reweighting change at most $p(B_*-1)$.

Conditioning on each side in turn and applying Hoeffding's
lemma bounds the moment by that of independent Gaussian
variables with those means and variance $1/4$. With C the
symmetric matrix with F and its transpose off diagonal
and zero diagonal blocks, its log moment is

$$
-\tfrac12\log\det(I-tC/4)
+\tfrac t2\mu^\top C(I-tC/4)^{-1}\mu .
$$

The eigenvalues are paired signed singular values of F,
of magnitude at most K. Their positive squared sum is
16. Bound $-\log(1-u)$ by $u/(1-u)$, and use
$\|\mu\|^2\le8(pB_*)^2$. The resulting bound per orbit is

$$
G(t)=\frac{t^2/2}{1-3t^2/4}
+\frac{4Kt(pB_*)^2}{1-tK/4}.
$$

For threshold h the union over both tails, n coefficients,
both signs and all states costs at most

$$
4n(2^{20}+683)
\exp\{t(4K-h)+np(B_*-1)+(n/8)G(t)\}.
$$

At $t=.0204$ the bound crosses the budget at
$h\approx5412.6531740136$. Interval arithmetic gives
a loss below $1.985900\cdot10^{-11}$ at $h=5413$.
Consequently the two sufficient tests are

$$
\begin{aligned}
5413D+n(2R+1)&<.995Q &&\text{independent},\\
7695D+n(4R+2)&<.995Q &&\text{coupled}.
\end{aligned}
$$

Both include the cost of all predecessor terms in the
range. The smaller row has slack for every previous
spectral entry since $D\le r^{16}$,
$5450 r^{16}\le Q$ there and $.995\cdot5450=5422.75$.

## Exact inventory

Either test implies $5413r^{16}<.995\sqrt2 Q$, forcing
$r<973000$ by direct squaring. In particular
$R<2\cdot973000^8$. If $v<2$, even
$16(2\cdot973000)^{2m}$ falls below the target.
Otherwise the [height and Hasse bounds](gfn_family_four_dual_norm.md#which-100-million-digit-inputs-fit)
hold up to the earlier proof limit $H\le992960^2$.
They give $H\ge H_0=833544587590$ and
$G=|a^2-2b^2|<\delta^2s^2$, where $\delta=2$
for even a and 1 otherwise. These bounds certify the
reciprocal estimates above. Use positive primitive
$(a,b)$ with even $sa$. The old disjoint-height and
fixed-height monotonicity arguments still apply.
All signed entries are distinct.

Put $h=973000$. From $H<4s^4$ and $r-v\ge2s$ take

$$
(H_0/4)^{1/4}<s\le(h^2-H_0)/(2h).
$$

Enumerate a and b within the outer triangle for the
smallest such s. At fixed pair intersect the exact lower
bounds for s from height and Hasse with the upper bound
from $r<h$, rationalizing the latter before flooring.
D and R are homogeneous of degrees 16 and 8 in s.
Dropping the positive predecessor debit gives an upper
endpoint by five integer square roots of the squared
inequality. Test that endpoint and its predecessor as
needed, asserting that the final endpoint fits and the
next fails for every interval. Restrict s to even values
on odd a. Recompute the previous boundaries separately.

The [grouped screen](gfn_family_four_dual_norm.md#shared-powers-and-selection-tests)
gave the following counts through the 167 progression
primes below $2^{36}$. At every prime the two sign masks
on 257 fixed rows agreed with direct integer norm evaluation.

| Grid | Raw signed | Minus | Plus | Signed survivors | Complete pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous spectral | 1,001,974 | 356,826 | 356,171 | 712,997 | 251,768 |
| Previous integral | 733,650 | 261,382 | 260,680 | 522,062 | 184,305 |
| Previous coupled | 499,728 | 178,282 | 177,504 | 355,786 | 125,683 |
| Independent | 1,922,496 | 684,328 | 683,742 | 1,368,070 | 483,233 |
| Coupled | 561,296 | 200,325 | 199,476 | 399,801 | 141,351 |
| Beyond previous spectral | 920,522 | 327,502 | 327,571 | 655,073 | 231,465 |

A separate implementation reproduced **1,368,070 signed
survivors** and **141,351 coupled pairs**. It solved for s by
exact 32nd roots and screened by direct scalar indexing.
For a primitive eighth root z modulo q, put $\rho=z+z^{-1}$.
For each embedding $\epsilon=\pm1$, compare $s^m$ with

$$
-\sigma\epsilon\{z,z^{-1}\}
(a+\epsilon\rho b)^{q-1-m}\pmod q.
$$

Indeed the two roots of $X^2+\sigma\epsilon\rho X+1$
are $-\sigma\epsilon z$ and $-\sigma\epsilon z^{-1}$.
A zero direction gives zero on the right and cannot match
since $s<q$. The independent screen split products into
18- and 16-bit parts. It used 4.04 CPU / 4.06 wall seconds,
peak RSS 189,087,744 bytes.

## Matched odds sensitivity

Grant independent outcomes, equal heights and the
[85 to 86 bit log-rate model](gfn_family_four_dual_norm.md#matched-gross-odds)
with 1,540,626 original jobs. Even if all 36-bit survivors
pass every subsequent screen, the independent pool falls
154,642 short of 1,522,712 new jobs. Its projected gross
chance alone is 46.3535%. Actual delivery still requires
a deep screen, arithmetic, proof and independent verification.

Supplement the old jobs with b new entries, saving
$\lfloor b/85\rfloor$ jobs at equal prices. If k complete
pairs run together at price g per pair in single-job units,
the additional saving is $k(2-g)$. Use at most 141,351
coupled pairs in either scenario.

| New entries used | Old jobs | Jobs saved at g = 2 | Saving | Speedup | Maximum g for 1% |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,368,070 | 156,462 | 16,094 | 1.04464% | 1.010557× | 2.004865 |
| 282,702 | 1,254,599 | 3,325 | .21582% | 1.002163× | 1.914530 |

At equal prices the first row needs 1,309,595 entries
or 95.73% survival after 36 bits to keep a 1% saving.
The second row uses only complete pairs. Keep the current
93,490.705158 conditional T4-years at .500089126765061
modeled delivery until yield and costs have matched support.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).
All inputs are regenerated.

~~~sh
probe gfn_family_four_sign_range.py
~~~

The full replay used 3.63 CPU / 3.66 wall seconds on
one low-priority M4 thread, peak RSS 180,944,896 bytes.
All measurements used local CPU arithmetic.
