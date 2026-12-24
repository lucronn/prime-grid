# One retained quarter and a real estimate of the raw square

## Protocol before the integer replay · December 23, 2026

Try dropping three quarters of **one** of the six fixed
fields on the [parity grid](gfn_discovery_parity_grid.md).
Keep the other ten transforms, every square parity, the
original $.995Q$ guard, and a prediction of each $c_i/C^2$.
This changes the omission from the [full field plus quarter](gfn_discovery_real_lift.md).
Use no new candidate outcomes or accelerator work.

* For every fixed prime q and each of its four possible retained
  roots, find the minimum nonzero maximum coefficient of a
  quartic integer polynomial vanishing there. Use the balanced
  [branch factor](gfn_discovery_quarter_mask.py) and its adjoint
  to certify a finite search. Cross-check by a direct count on
  two pairs of coefficients. Compare sharp radii with separate
  component rounding, on both public parameter sets and at
  the uniform ratio $Q/C^2=5450$.
* Construct opposite compatible integer lifts at the first
  ambiguous radius, and check that the available observations
  agree and the required modular results differ. Separate
  raw integer ambiguity from a claim about actual squares.
* Try translating each prediction interval to a fixed box of
  consecutive integers. Use the one remaining root and four
  small modular products to choose among a fixed list of
  offsets. Bound the number of checks and compare a simpler
  first rounding. Verify independent direct integer residuals
  at both signs of the rounding boundary, including corners,
  mixed signs, interior samples with seed 20261223079,
  and a damaged observation. Exercise both public plans,
  both multipliers, all six fixed fields and all four roots.
* Compare the error thresholds with the previous physical
  predictor bounds and observed errors, and price gross
  headroom only. Use one low-priority offline CPU thread,
  limited memory and no campaign repricing.

## Result

Keep any one root in **1,102,053,377**. With parity and the
other ten fields, the sharp uniform prediction error for
$c/C^2$ at $Q/C^2=5450$ is **strictly below
0.0008951018349812652** to the displayed precision. The exact
threshold is $181Q/(1102053377 C^2)$. Equality can be ambiguous.
The 16-way decoder below gives 30.2156% more radius than
rounding the four adjoint coordinates separately. One
retained root is 884,896,390, with

$$
F=(-181,-46,-5,-5),\qquad G=(-6007071,1525611,-216841,178906).
$$

All four roots in a given field give the same minimum m. The
figures are absolute normalized errors, rounded for display.
The two public grids have $Q/C^2$ about 6742.3652 and 5655.2629.

| Fixed q | m | Separate rounding at 5450 | Sharp at 5450 | Sharp at d = 484 | Sharp at d = 538 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,091,043,329 | 155 | .000543627 | .000774259 | .000957860 | .000803420 |
| 1,092,616,193 | 168 | .000646061 | .000837989 | .001036702 | .000869550 |
| 1,095,761,921 | 148 | .000458218 | .000736109 | .000910663 | .000763833 |
| 1,099,431,937 | 155 | .000461991 | .000768351 | .000950551 | .000797290 |
| **1,102,053,377** | **181** | **.000687400** | **.000895102** | **.001107358** | **.000928814** |
| 1,103,626,241 | 161 | .000642979 | .000795061 | .000983595 | .000825005 |

### Why the threshold is sharp

Write $n=2^{21}$, $Y=X^{n/4}$, $Y^4=-1$, and let $\rho$
be the retained root modulo q. Use $Q=ST$, $C=dS$,
$U=T/q$ and $P=SU$. On one four-coordinate block the ten
complete fields and parity force the difference of two
possible raw squares to be $2P w$ for an integral quartic
vector w. Keeping the last root says $w(\rho)=0\bmod q$.
Put

$$
m=\min_{w\ne0,\ w(\rho)=0\bmod q}\|w\|_\infty .
$$

A common estimate with error strictly less than $mP/C^2$
therefore leaves at most one raw lift. Conversely the lifts
$\pm P w$ for a minimizing w share all observations and admit
the zero prediction at equality. Both satisfy $.995Q$ because
$m<.995q$. They give different modular answers. Remove the
unit $2P$ from the difference, then evaluate at C. A nonzero
polynomial of degree below n with coefficients bounded by
$181<C-1$ gives a nonzero value of magnitude below $C^n+1$.
Each S prime divides C and each T prime lacks an element
of order $2n$, as in the [interval argument](gfn_discovery_interval_repair.md#what-an-interval-can-certify).
The stored scale and both multipliers are units. These are
integer alternatives within the raw guard. Requiring an actual
square of a specified starting state imposes extra conditions.

The elementary quartic norm bound only gives $q\le16m^4$.
For the exact comparison take the [balanced branch factor](gfn_discovery_quarter_mask.md#arithmetic-replay)
F with $F(\rho)=0$, norm q and adjoint $FG=q$. Modulo q, G
vanishes at all three other roots. Hence $Gw=qz$ for every
permitted w and $w=Fz$. Conversely every $Fz$ vanishes at
the retained root. Since F itself is a candidate, it suffices
to check

$$
\|z\|_\infty\le\left\lfloor\|G\|_1\|F\|_\infty/q\right\rfloor.
$$

Independently, the [replay](gfn_discovery_lift_geometry.py)
forms all $a+b\rho\bmod q$ with $|a|,|b|<m$, checks that
zero comes only from the zero pair, and rejects a match with
$-\rho^2(c+d\rho)$ from every nonzero pair in the same range.
Both comparisons agree for all 24 choices. Substituting
$Y\mapsto Y^j$ for odd j signed-permutes the four coordinates
and takes any root to any other, explaining the ties.

### Using the ten intact fields

Retain the [existing shift and projection](gfn_discovery_real_lift.md#recovering-the-high-part).
Let J denote negacyclic multiplication by X and let r be the
five-word S reconstruction. Set

$$
D=dr+J((c-r)/S),\qquad
W=\sum_{t\mid U,\ t\text{ prime}}v_t k_t U/t,\qquad
A=(D-W)/U .
$$

Choose the five centered $v_t$ to represent D in their
respective fields. With the original cofactor $k_t T/t$,
multiplying the old projected word by q modulo t and centering
gives the required word. Thus A is integral. Since d is even
and S and U odd, its low bit is $J(c-r)-W$ modulo two.
At the remaining root use

$$
A_\rho=U^{-1}\left(dr_\rho-W_\rho+
J_\rho((c_\rho-r_\rho)S^{-1})\right)\bmod q .
$$

Here $J_\rho$ shifts the folded coefficients and multiplies
the preceding word by $\rho$ at offset zero. This step needs
the retained observation and a projection of the intact
words into the q field.

Compute the level prediction by the earlier binary64 dot,

$$
\widehat A=(dC J\widehat y+dr-W)/U,\qquad
\widehat y\simeq c/C^2 .
$$

The formula drops $-Jr/(SU)$. For all six choices
$C/U\le q/(5450\cdot344)<600$. With $|r|/S<65$ and
the centered v words, the absolute dot mass is below
$q+40000$ under the guard for the tested radii. For binary64
input estimates and $u=2^{-53}$ the projection contributes
at most $((1+u)^{12}-1)(q+40000)+65/U<2\cdot10^{-6}$.
Thus it suffices that

$$
\frac{qC^2}{Q}\|\widehat y-c/C^2\|_\infty+2\cdot10^{-6}<m .
$$

This leaves a conservative uniform allowance of .0008951018
for the winning field. Separate adjoint rounding applies G to
the estimate of the half-level after subtracting parity. Its
componentwise error must be below $q/2$, giving the simpler
raw radius $Q/(C^2\|G\|_1)$ before the dot allowance.

### A fixed table decoder

Let $\beta=A\bmod2$, $l=-\lfloor m/2\rfloor$ and
$h=\lfloor(m-1)/2\rfloor$. Translate each coordinate by

$$
s=\beta+2\left(\left\lfloor(\widehat A-\beta-m)/2\right\rfloor
+1-l\right).
$$

If $|\widehat A-A|<m$, the integer $x=(A-s)/2$ lies in
$[l,h]$. This box has m choices per coordinate. Compute
$t=(A_\rho-s(\rho))/2\bmod q$. No two vectors in the box
can have the same t, since their difference would have
maximum magnitude below m. To find x use

$$
a_i=G_i t\bmod q\text{ in }[0,q),\qquad b=Fa/q .
$$

Since $Gx\equiv Gt\bmod q$ and
$\lfloor m/2\rfloor\|G\|_1<q$ in all 24 cases,
$Gx=a-q\chi$ with $\chi\in\{0,1\}^4$. Hence
$x=b-F\chi$. The vector b is integral and bounded in
magnitude by $\|F\|_1$. Compute it using just the low
32 bits of a quartic product by $Fq^{-1}\bmod2^{32}$.
Here $q^{-1}\equiv2-q$ since $q\equiv1\bmod2^{19}$.

For each row i, the possible $b_i$ are between the minimum
and maximum of $(F\chi)_i$ over the 16 corners. For every
integer in that range precompute a 16-bit mask of corners
giving $l\le b_i-(F\chi)_i\le h$. Intersect the four masks
and read the sole set bit. A zero mask identifies an empty
box. For the winning field $\|F\|_1=237$, so packed tables
need $4\cdot238\cdot2=1904$ bytes, plus 64 bytes for the
four offset-corrected bytes per corner. The replay uses
integer lists and verifies the low-word products directly.

The winning box covers exactly $181^4=1,073,283,121$ of
the $1,102,053,377$ possible t values, or 97.3894%.
An empty mask alone cannot certify errors in the prediction.
Among 3,072 random tests with the observed target then
increased by one, 3,058 damaged targets still gave a different
valid box answer. This experiment measures a specific mutation.
The probability of a prediction failure on a real trajectory
remains open.

### Controls and cost

The replay checked all 384 box corners. At 374 of them at
least one adjoint coordinate exceeds half q in magnitude.
For both public d values and all roots it checked guard
endpoints and dense 32-word squares. Synthetic prediction
errors reached both signs of $(m-1/4096)P/C^2$. The winning
field also received displacements of both signs at .000855.
The [packed native transform](gfn_discovery_real_lift.cpp)
ran in binary32 on 48 short dense panels, with peak error
$6.298\cdot10^{-7}$ rounded up. Binary64 fused projections,
2,944 recovered blocks and 736 integer evaluations at the
two multipliers agreed with the independent integer reference.
The replay uses exact rational input for the floor of the
stored binary64 estimate. It models the modular field
interface and the final carry by integers.

The [prior physical signed panel](gfn_discovery_real_lift.md#checks-and-cost)
had binary32 peak error .000855, within the new allowance.
The constant panels reached .1875 and .75 and also exceeded
the raw guard in some positions. The signed panel supplies
one example. A uniform binary32 guarantee or a reliable
cheaper fallback test is still needed.

Three quarter branches have a proportional ceiling of
7,735,296 warp visits, or 118.03125 lane instructions per
coefficient, using the [binary prices](gfn_discovery_trit_wings.md#comparison-per-trit).
The original packed real network alone uses 83 scalar
floating-point results per coefficient. The nominal gap
leaves out projection, conversion, the retained-root
calculation, table access, corrections, feedback and shared
stages, with different throughputs for the two precisions.
No device or campaign saving is assigned.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_geometry.py
~~~

The final single-thread Apple M4 run including compilation
used 2.33 CPU seconds, 2.37 elapsed seconds and 115,081,216
bytes peak resident memory. The pilot and earlier replay
used another 2.48 CPU seconds in total.
