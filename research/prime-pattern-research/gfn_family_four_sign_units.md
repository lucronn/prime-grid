# Unit weights for a wider quadratic prime grid

## Protocol before the new screens · December 23, 2026

The [independent signs](gfn_family_four_sign_range.md) have
unequal real embeddings. Multiply every raw square by a
power of the unit $\lambda=\sqrt2-1$ before coefficient
recovery. Maintain one fixed inverse scale throughout each
Euler trajectory. Test $k=0,1,2$ for the weight $\lambda^k$.
A geometry pilot predicted 1,922,496, 4,493,462 and 7,064,788
signed entries for cumulative independent guards. The paired
predictions are 561,296, 1,611,232 and 2,660,730.
The pilot used the largest predecessor allowance available
at each cumulative limit. Recompute each k separately with
its own allowance.

* Use the [two-curve certificate](gfn_family_four_dual_norm.md)
  with the same height, primitive normalization, parity and
  Hasse criteria. Prove the stationary scale identities,
  the revised range condition and the uniform bound on
  truncation in the two-term carry. Check the weighted square,
  parity and mixed-bit trajectories at reduced lengths against
  independent integer powers. Include omitted-weight controls.
* Count the first sufficient k for each sign representation.
  Rebuild the unweighted controls. Apply the complete screen
  through 36 bits on each distinct input, with direct checks.
  Report both signs, complete pairs, distinct surviving heights
  and the new entries added at each k. Require independent
  reproduction before crediting any supply gain.
* Use the existing 1,522,712-job proxy and hypothetical
  36/86 retention after the observed screen. Compare against
  the old 85-bit price at equal modeled gross odds. Quantify
  the maximum price and extra overhead per job, and the
  minimum later survival needed. For pair-only work report
  separate joint-retention and independent-sign sensitivities.
  The experiment tests supply and arithmetic. It assigns no
  measured timing or delivery credit.

Use one low-priority CPU thread with the archived offline
environment. Stop at 36 bits and use no device session.

## Result

With the same eleven fields, the weighted guards admit
**5,026,918** independent signed survivors through 36 bits,
including **669,232** complete pairs under the coupled guard.
The new entries enlarge candidate supply. In the specified
price model the potential saving at equal job prices is
**1.16277%**. A realized saving depends on later retention,
prime density and the price of weighted arithmetic.

## Stationary scaling

The [arithmetic replay](gfn_family_four_sign_units.py)
uses $m=2^{22}$ at target size, $n=m/2$, $j=n/4$,
$J^n=-1$, $W=J^j-J^{3j}$ and $W^2=2$.
Set $S=-\sigma W$ in sign $\sigma$ or $S=WT$ with
$T^2=1$ in the coupled ring, where $T$ projects to
$-\sigma$. For $\alpha=x+yS$, keep the original radix
$\Delta=\alpha^8=A+BS$ and relation $J=\Delta$.
Let $\lambda=S-1$ and $\eta=1+S$, so $\lambda\eta=1$.

For a fixed k, start with $\eta^k$. If the stored value is
$\eta^k z$, the next raw square represents

$$
\lambda^k(\eta^k z)^2=\eta^k z^2 .
$$

Use the Euler multiplier 1 or 3 in each independent ring.
In the coupled ring use
$1+b_-+b_++(b_--b_+)T$ for the two bits.
Carry by the same relation $\Delta-J$, and restore the
true answer by multiplying by $\lambda^k$ at the end.
This identity holds before and after quotienting.
The [two-curve proof](gfn_family_four_dual_norm.md)
uses the original candidates. The scaling changes the
arithmetic for their Euler filter.

Apply the unit **before** centered reconstruction in
each of the eleven fields. For coefficient parity, square
by doubling indices modulo n and taking the XOR of
collisions. In the coupled case combine both input planes
on that diagonal, setting the other output plane to zero.
Apply the same unit to these parity planes, reduced modulo
two. The three units have coefficient pairs $(1,0)$,
$(-1,1)$ and $(3,-2)$. At a degree-eight transform terminal
$J^8=z$, $W=z^{j/8}-z^{3j/8}$ since $8\mid j$ at target
size. The weight there is a scalar per projected channel.
Costing it requires the field operations, parity, carries,
checkpoints and endpoint work of a concrete implementation.

## Revised sufficient guards

Write $r=x+y\sqrt2$, $v=|x-y\sqrt2|$, $H=rv$, $R=A+2B$
and write $\eta$ for its positive embedding in the next formula.
Put $c_k+d_k S=\lambda^k\Delta^2$. Multiplying by the next
unit takes $(c,d)$ to $(2d-c,c-d)$. Hence

$$
D_k^2=c_k^2+2d_k^2
=\tfrac12(\eta^{-2k}r^{32}+\eta^{2k}v^{32})\ge H^{16}.
$$

The larger embedding shrinks while the smaller one grows.
For fixed r and v, the continuous minimum occurs at
$k=8\log(r/v)/\log\eta$. An integer weight can therefore
recover range that the unweighted direction loses.

In the [independent](gfn_family_four_sign_range.md#exponential-moment)
and [coupled](gfn_family_four_paired_power.md#joint-exponential-moment)
moment proofs, the leading term now has the same three
disjoint shifts weighted by $c_k,\pm d_k,\mp d_k$. Dividing
by $D_k$ preserves the squared weight sum of one and the
absolute weight sum bound $\sqrt3$ for either sign of
each coefficient. This keeps the fixed-orbit bounds,
Frobenius norms and ambiguity costs. The absolute row sum
of $\lambda^k$ is $L_k=1,3,7$ respectively. Apply that
factor to the omitted terms $(-2J\Delta+J^2)Y^2$.
For field product Q the sufficient tests become

$$
\begin{aligned}
5413D_k+L_k n(2R+1)&<.995Q &&\text{independent},\\
7695D_k+L_k n(4R+2)&<.995Q &&\text{coupled}.
\end{aligned}
$$

Each implies $r<1,087,000$ by the first embedding at
$k\le2$, and $H<992960^2$ by $D_k\ge H^8$.
The [height argument](gfn_family_four_dual_norm.md#which-100-million-digit-inputs-fit)
still excludes $v<2$ by $16(2\cdot1087000)^{2m}<10^{99999999}$.
It gives $H\ge833544587590$, disjoint heights and
uniqueness within a height, including both norm orientations.

After the bit multiplier the infinity norm is at most $3Q$.
For the old inverse radix, $L=R/H^8<1.673\cdot10^{-47}$,
so $3QL^3/(1-L)<3.451\cdot10^{-41}$.
The initial $\eta^k$ has norm at most 7 and its reciprocal
correction rounds to zero. Assume exact emission, argument
error at most $2^{-19}$ beyond that truncation, a centered
lift of period $2Q$, and one independent uniform 16-bit
midpoint per coordinate reused within the attempt.
The scaled trajectory is fixed independently of the draws.
The previous first-failure union bounds thus apply over both
signs and at most $2^{20}+683$ states. The resulting bound
below $2\cdot10^{-11}$ per attempt concerns range escape
under these assumptions.

## Exact census through 36 bits

Count $x=sa,y=sb$ with positive coprime $(a,b)$ and even x.
For $G=|a^2-2b^2|$ and $\delta=2$ on even a, 1 otherwise,
the Hasse condition is $G<\delta^2s^2$. Intersect it with
$H=s^2G\ge833544587590$ and $r<1087000$. As in the
[unweighted enumeration](gfn_family_four_sign_range.md#exact-inventory),
$H<4s^4$ and $r-v\ge2s$ bound the scalar search.
For fixed $(a,b)$, $D_k$ scales as $s^{16}$ and R as $s^8$.
Take the integer 32nd root of the squared leading budget,
then check the full debit at the endpoint, lowering it if
necessary. Check that the next scalar fails. Take the first
admitting k separately for each guard. This counts a union
even when a particular k excludes an earlier row.

Apply all 167 progression primes below $2^{36}$ to the
3,532,394 distinct geometries, with direct norm checks on
257 rows per block at every prime. A complete pair has both
signs surviving. Heights count distinct H with at least one
survivor. The coupled rows form a subset of the independent
rows. The k=0 controls reproduce the earlier totals.

| Guard up to k | Raw signed | Minus | Plus | Surviving | Complete pairs | Heights |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Independent 0 | 1,922,496 | 684,328 | 683,742 | 1,368,070 | 483,233 | 862,807 |
| Independent 1 | 4,493,462 | 1,598,810 | 1,598,623 | 3,197,433 | 1,129,338 | 1,906,284 |
| Independent 2 | 7,064,788 | 2,512,846 | 2,514,072 | 5,026,918 | 1,775,663 | 2,813,223 |
| Coupled 0 | 561,296 | 200,325 | 199,476 | 399,801 | 141,351 | 254,239 |
| Coupled 1 | 1,611,232 | 574,274 | 573,505 | 1,147,779 | 405,727 | 701,493 |
| Coupled 2 | 2,660,730 | 946,934 | 947,142 | 1,894,076 | 669,232 | 1,087,990 |

Each newly admitted strip includes both orientations of
$x^2-2y^2$, independently of the candidate sign $\sigma$.
The last two columns split the surviving signed entries
by the sign of this norm.

| First k | Raw signed | Minus | Plus | Surviving | Complete pairs | Positive norm | Negative norm |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Independent 1 | 2,570,966 | 914,482 | 914,881 | 1,829,363 | 646,105 | 914,702 | 914,661 |
| Independent 2 | 2,571,326 | 914,036 | 915,449 | 1,829,485 | 646,325 | 914,667 | 914,818 |
| Coupled 1 | 1,049,936 | 373,949 | 374,029 | 747,978 | 264,376 | 373,894 | 374,084 |
| Coupled 2 | 1,049,498 | 372,660 | 373,637 | 746,297 | 263,505 | 373,412 | 372,885 |

## Reduced arithmetic

Take both orientations of the first intact examples in
enumeration order and an unweighted control at (924000,5000).

| First independent k | First coupled k | Positive norm $(x,y)$ | Negative norm $(x,y)$ |
| ---: | ---: | --- | --- |
| 1 | 1 | (916592,57287) | (81020,648160) |
| 2 | 2 | (922270,92227) | (130428,652140) |
| 2 | Outside 0–2 | (924480,102720) | (131094,655470) |

For $m=8,16$, exact negacyclic convolution, diagonal parity,
weighted coefficient range and two-term carries agreed with
integer modular powers at **45,608 projections** including
3,549 mixed-bit steps. All 28 reference powers agreed with
direct exponentiation. Omitting the final unit failed all
40 weighted endpoint comparisons. These are reduced-ring
tests of the identities. A target-size implementation still
needs rounding, recovery and throughput checks.

## Price and retention sensitivity

For a comparison at the [earlier proxy scale](gfn_family_four_dual_norm.md#matched-gross-odds),
take $B=1540626$, $p_0=1-2^{-1/B}$ and $p_1=(86/85)p_0$.
This scales probability directly with depth. The earlier
log-rate convention gives the same integer quota.
Assume equal heights and independent outcomes. Then
$p_1\approx4.5520567322\cdot10^{-7}$ and
$1-(1-p_1)^n$ first reaches one half at **1,522,712** jobs.

Let $N_s$ count independent signed survivors. Project
$n=\lfloor N_s(36/86)\rfloor$ available jobs for sensitivity.
For C complete coupled pairs count $2\lfloor C(36/86)\rfloor$
signed jobs under joint later retention or
$2\lfloor C(36/86)^2\rfloor$ under independent later retention.
The minimum probability for the whole projected pool to
reach one half is $p_* = 1-2^{-1/n}$.

| Up to k | Retention needed | Projected n | Gross for all n | $p_*/p_1$ | Joint jobs | Independent pair jobs |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 111.304% | 572,680 | 22.948% | 2.65892 | 118,340 | 49,536 |
| 1 | 47.623% | 1,338,460 | 45.625% | 1.13766 | 339,678 | 142,190 |
| 2 | 30.291% | 2,104,291 | 61.630% | .72362 | 560,286 | 234,538 |

Only the second extension clears the quota under this
retention scenario. At matched gross probability that
allows 17,914 fewer jobs, saving **1.16277%** at equal
all-in prices. The price per job can rise at most
**1.17645%** to break even or **.16469%** to preserve
a 1% saving. If every job already costs one old job,
the same margins must absorb all extra work per job,
including deeper screening and weighted arithmetic.
The enumeration measures candidate supply through 36 bits.
Later retention, prime density, joint behavior, hardware
cost and proof delivery remain assumptions or open costs.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_units.py
~~~

The full replay used 17.00 CPU / 17.34 wall seconds on one
low-priority M4 thread, peak RSS 285,376,512 bytes.

### Independent count

The [second enumeration](gfn_family_four_sign_recount.py)
reproduced all six rows of the cumulative table, including
surviving heights. It rebuilds Q from progression primes.
Write $h=1087000$. Since $v/r\ge H_{\min}/h^2$, the ratio of
the smaller to the larger of $a,b\sqrt2$ is at most
$(h^2-H_{\min})/(h^2+H_{\min})$. This confines the primitive
directions to two cones. If $C+D\sqrt2=(a+b\sqrt2)^{32}$,
the squared leading terms for unit scalar are $C,3C-4D,
17C-24D$. Bracket each scalar cutoff with exact integer
checks on both sides. The census gives 92,951 directions,
3,532,394 geometries and maximum scalar 134,004.

For a primitive eighth root z modulo q, put $i=z^2$,
$\rho=z+z^{-1}$. Compare $t=(a\pm\rho b)^m$ and
$u=z s^{-m}$ after reducing each modulo multiplication by
$\{1,-1,i,-i\}$. A match determines the sign from
$t\in\{u,-iu\}$ or $t\in\{-u,iu\}$ with opposite conventions
in the two embeddings. Direct integer arithmetic agreed on
79 sampled cumulative masks per sign after each prime,
26,386 comparisons. One low-priority M4 thread used 9.42
CPU / 9.58 wall seconds and 241,090,560 peak resident bytes.

~~~sh
probe gfn_family_four_sign_recount.py
~~~

See the [subsequent two windows](gfn_family_four_sign_window.md)
for actual 38-bit retention, the [joint host timing](gfn_family_four_sign_host.md)
for coupled signs, and the [deferred inverse](gfn_family_four_sign_fold.md)
for a target-length implementation of the scale.
