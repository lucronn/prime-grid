# Can a certified fallback skip just one quarter branch?

## Protocol before the interval replay · December 23, 2026

The [two-branch result](gfn_discovery_quarter_mask.md) used
actual squares and a choice of mask independent of the input.
Try a less expensive omission, with one of 44 branches missing.
Allow an input-dependent decision and replay the missing branch
if the retained residues, parity and a proved interval leave
more than one possible value. First grant the decision and
intervals for free. Use the existing parity grid, physical
field cap and two public arithmetic fixtures.

* Quantify how many raw lifts from a retained observation fit
  the current $.995Q$ guard, including the possibility that
  the target is near either endpoint. Prove whether their
  results can remain distinct modulo the large integer after
  carry. Check if the count survives a different omitted
  branch at every offset or narrower branches. Test the effect
  of additional low bits, limited queries, a checksum and
  a verified fallback. State what information each result uses.
* Try a tighter interval. Construct signed perturbations using
  products of three of the four [quarter factors](gfn_discovery_quarter_mask.py)
  for every prime. Check all signs, independent branch reduction,
  parity, physical scale and both multipliers. Use the
  [published exact warmup energy](gfn_discovery_plane_capacity.md#a-required-input-after-28-warmup-steps)
  to test the smallest possible common centered interval for
  the first timed input at d = 484. Reuse the previous integer
  certificate. Avoid allocating the large power again.
* Check an independent small case by exhausting the full set
  of raw lifts. Include an interval with a unique answer,
  wrong wrap or wrong parity, and a control showing what a
  test of actual square structure can add. Distinguish the
  set of integer coefficients within an interval from true
  squares on a primality test.
* Price savings using the binary instruction counts, including
  both late repair of the omitted data and full recomputation.
  Require a feasible net saving before any device experiment or
  change to the conditional discovery budget. Keep candidate
  labels sealed and run on one low-priority CPU thread.

## Follow-up before the reconstruction replay

In a pilot, products of a single quarter factor and its
adjoint supplied an interval test. The coefficient sum of
absolute values was 251 for field 1,092,616,193. Both public
fixtures give it cofactor multiplier one. This suggests a
direct repair using the lowest nine bits of every true square
coefficient, eight more bits than the original parity.

* Check all roots at every field, using exact integer
  comparisons to establish ambiguity or uniqueness across
  the $.995Q$ box for continuous use of 7, 8 or 9 additional
  bits. For six additional bits try to find distinct legal
  lifts for every observation. Verify both the centered
  perturbation and its signed branch reductions. Use
  exhaustive checks against a small field.
* Implement the recovery in the six output fields using
  the original projection and 32-bit wrap for the final
  product. The decoder receives the retained field data,
  square tags and configuration. Check every reconstructed
  word and the full emitted update against direct integers,
  with both multipliers, every possible missing root in
  this field, two inverse conventions, dense random signed
  squares, raw guard endpoints and seeded wrap damage.
  Use physical constants at reduced lengths. Charge for the
  tags separately and require the chain to keep the existing
  guard and parity conventions.

### Extension after the first successful carry replay

The two original fixtures have multiplier one at the erased
field. The only alternative multiplier in this field is three.
Include the five earlier [range fixtures](gfn_discovery_parity_check.py)
in the connected replay. Check the range of a two-shift
approximation to the missing contribution. Recover the centered
word with one modular multiplication by the inverse of three
modulo $2^{32}$ and an adjustment. Require the reconstructed
level to obey the original cap. Repeat the damaged wrap,
damaged tag and direct modular controls for both multipliers.

### Independent tag check before the full-length test

The reduced carry replay passed on seven fixtures. Connect
the [signed byte recoding](gfn_discovery_parity_lift.md#getting-nine-or-ten-output-bits)
to all its dense inputs and replace the exact tags by the
reconstructed tags. Check the auxiliary field at full length
on the synthetic sequence $i+101$ with 73 added to the first
word and 3 subtracted from the last. Compare all recovered
tags with an exact independent progression sum, with wrap
and parity damage controls. Use a single FLINT thread,
modulus 469,762,049 and seed 20261223018. This tests the
arithmetic at the physical size. Its host runtime supplies
no price for a specialized GPU transform.

## Result

**One missing quarter can be recovered from the lowest nine
bits of every square coefficient** at field 1,092,616,193 on
the [parity grid](gfn_discovery_parity_grid.md). The repair uses
two four-term products, the existing quotient estimate and the
small output residues of the carry. Packing the two inputs of
the first product together saves a third product. Both possible
cofactor multipliers work.

The [replay](gfn_discovery_interval_repair.py) checked 58,240
repaired words in 1,680 complete carry updates. At full length
all 2,097,152 tags of a synthetic input matched an independent
integer formula. A conventional extra scalar transform for
those tags already spends more instructions than this omission
saves. The opportunity depends on reducing tag cost.

## What an interval can certify

Let $n=2^{21}$, $C=dS$, $M=C^n+1$, $Q=ST$. Use the raw square
$c=x^2$ modulo $X^n+1$. For one of the eleven fields q put
$P=Q/q$. Split each field into k branches at $Y=X^{n/k}$.
The coefficient indices $i+j(n/k)$ for $0\le j<k$ form one
block. In q omit one evaluation at a root of $Y^k+1$ and
retain all others. Also keep c modulo two.

Vary the missing value through all q choices. Each coordinate
varies through q equally spaced residues modulo $2Q$, because
every entry of the corresponding inverse evaluation column
is nonzero. Its spacing is $2P$. At most $\lceil q/200\rceil$
choices miss the interval $[-.995Q,.995Q]$ in that coordinate.
By a union bound at least $q-k\lceil q/200\rceil$ choices
fit every coordinate of a block. Taking the smallest q and
using the monotone bound $(1-k/200)q-k$ also gives the bit
floors below. The exact minimum on the 64 primes occurs at
810,024,961 for the displayed k.

| k | Minimum guaranteed lifts per block | Side bits for the whole raw vector, at least |
| ---: | ---: | ---: |
| 4 | 793,824,461 | 15,204,352 |
| 8 | 777,623,961 | 7,602,176 |
| 16 | 745,222,961 | 3,801,088 |
| 32 | 680,420,961 | 1,900,544 |
| 64 | 550,816,961 | 950,272 |
| 128 | 291,608,961 | 458,752 |

The blocks are independent choices for the **interval test**.
The bit floors use $(n/k)\lfloor\log_2(\text{count})\rfloor$.
Even their evaluations modulo M are distinct. Any nonzero
difference is $2P$ times a polynomial of degree below n with
coefficients smaller than q in magnitude. The value of that
polynomial at C is nonzero and smaller than M in magnitude.
Each S prime divides C and each T prime lacks an element of
order $2n$, so $2P$ is a unit modulo M. Multiplying by either
update factor and the stored scale preserves the distinction.

Choosing the mask after seeing the input leaves this test
ambiguous for every choice. Varying the root by block still
gives the same bound within one field. Allowing different
fields in different blocks leaves at least one field with
$\lceil n/(11k)\rceil$ blocks. Varying only those blocks gives
the corresponding smaller bound. Reading the missing value
on a subset of blocks leaves the other blocks free. A
fixed-width message or bounded binary query transcript
distinguishing all the lifts must pay for the remaining choices.

These are integer lifts satisfying the intervals, retained
observations and parity. Additional information such as a
constraint on the possible inputs, or a test for actual squares,
can reduce that set. Even at $q=17,k=4,P=1$ one lift of the
observation for zero evaluates to the nonsquare 3 at the
missing root. Exhausting $33^4$ signed vectors gave between
13 and 17 lifts per observation. The [two-quarter proof](gfn_discovery_quarter_mask.md)
instead uses actual pairs of squares.

## Tighter intervals and exact side-bit thresholds

Take $k=4$ and require c modulo $2m$ for $m=2^b$. Thus b is
the number of bits **in addition to parity**. Use a factor F
of norm q vanishing at just the omitted root. Its integral
adjoint G satisfies $FG=q$ modulo $Y^4+1$. Construct them by
the [quartic replay](gfn_discovery_quarter_mask.md#arithmetic-replay).

Two compatible lifts have difference $2mP v$. At all three
retained roots v vanishes modulo q. Therefore $Fv=qz$ for
an integer vector z, and $v=Gz$. Conversely every $Gz$ vanishes
at the three retained roots. With $R=.995Q$, a pair exists
somewhere in the interval exactly when there is a nonzero z
with

$$
 m\|Gz\|_\infty\le.995q,\qquad
 \|z\|_\infty\le .995\|F\|_1/m.
$$

The second bound follows by multiplying by F. For sufficiency
take the opposite lifts $\pm mP Gz$. The finite check uses all
four roots at each of 64 primes. The simple sufficient rule
$m>.995\|F\|_1$ is the case where the second bound forces zero.

| Extra bits b | Full tag modulus | Roots admitting a pair | Roots passing simple rule |
| ---: | ---: | ---: | ---: |
| 7 | 256 | 256 | 0 |
| 8 | 512 | 20 | 44 |
| 9 | 1,024 | 0 | 256 |

At b = 8, 59 of 64 primes have unique interval recovery at
all their roots. The simple rule alone proves it at 11 primes.
The test at b = 7 concerns existence of a pair somewhere.
At **b at most 6** a stronger statement holds. For every
choice of signs the replay finds a nonzero ternary z with
$Gz$ pointing in those directions and
$2\|Gz\|_\infty/q\le.014020238$. To move an arbitrary lift,
choose all four directions toward the center of their respective
intervals. A displacement no larger than the half-width keeps
it inside, even when crossing the center. Since
$64\cdot.014020238<.995$, this gives another compatible lift
in **every** block of every passing vector.

With parity alone the required half-widths for this argument
are at most $87.523 C^2$ for d = 484 and $71.690 C^2$ for
d = 538. At the [first timed d = 484 residue](gfn_discovery_plane_capacity.md#a-required-input-after-28-warmup-steps)
every common centered interval containing the true raw square
has radius at least $120.767 C^2$. Thus even an oracle supplying
the smallest such interval cannot certify omission by interval
uniqueness at that square. A more selective constraint could.

## Recovering the carry from nine bits

Use $q=1092616193$ in T. Its four factors all have
$\|F\|_1=251$. One orientation gives
$F=(17,8,-41,-185)$ and
$G=(-1417431,6096711,-378607,-542984)$.
Set the missing square branch to zero in the inverse transform.
Apply the [usual transport](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks).
Write J for a signed shift by one. Use its five S words to
compute r and let

$$
 b=(c-r)/S,\qquad D=dr+Jb,\qquad
 W=\sum_j v_j k_j(T/q_j),
$$

where $v_j$ are the six provisional projection words. Here b
denotes an integer vector. All S observations are complete.
In each T field, W represents D wherever the square was
retained. The shift commutes with F. Modulo q the difference
can only occupy the missing root, so

$$
 K=F(D-W)/T
$$

is integral blockwise. Every field prime is 1 modulo 512.
Therefore $D\bmod512$ follows from $dr+J(c-r)$ using the
nine-bit tags and the low bits of r. The low bits of W use
only the six small multipliers $k_j$ in a dot product.
This supplies $K\bmod512$.

Let s be the old fixed-point projection of $W/T$ truncated
to ten fractional bits, in units of $1/1024$. The
[projection bound](gfn_discovery_parity_check.py) includes the
lift and projection error before that truncation. Hence

$$
 \|K+Fs/1024\|_\infty
 \le251(.995087204+1/1024)<251<256 .
$$

Recover each integer K as the representative of its low nine
bits nearest $-Fs/1024$. One product by F suffices. Pack
$s+2^{23}(D-W)$ modulo $2^{32}$, multiply, then take the
signed low 23 bits for $Fs$ and the rounded high nine bits
for $K\bmod512$. The bound $251(14\cdot1024+2)<2^{22}$
keeps the packed parts separate.

### Returning to the original representation

Let $v=v_q$, $\kappa=k_q\in\{1,3\}$ and
$W_0=W-\kappa v T/q$. Compute

$$
 t=\left\lfloor
 \frac{v-\lfloor v/64\rfloor-\lfloor v/512\rfloor}{2^{20}}
 \right\rfloor,\qquad
 z=\operatorname{round}((s-\kappa t)/1024).
$$

This estimates $W_0/T$ before rounding. By $FG=q$,

$$
 A=GK+\kappa v+qz=q((D-W_0)/T+z).
$$

Only the low 32 bits of the intermediate products are needed.
Writing $\epsilon=|1-(503/512)q/2^{30}|$, the [integer check](gfn_discovery_interval_repair.py)
gives

$$
 |A|/q < .995087204+1/2+4/1024+3\epsilon+6/2^{30}
 <1.499921<1.5.
$$

The four units of truncation allow one for the projection
and three for the missing word. The last term covers the
two inner shifts. Since $1.5q<2^{31}$, signed reinterpretation
recovers A exactly. Center by $y=A-jq$ with $j\in\{-1,0,1\}$.
For $\kappa=1$ use y and level $j-z$.

For $\kappa=3$, $q\equiv-1\bmod3$. Write w for the signed
low word of $y\cdot 2863311531$. This is division by three
modulo $2^{32}$. Then $3w=y-e2^{32}$ for $e=0,\pm1$.
The zero case has $|w|<2^{30}$. The other cases have
$|w|>2^{30}$ and sign opposite e. Recover e by signed shifts.
The replacement word is

$$
 w+e(2^{32}+q)/3=(y+eq)/3.
$$

Its magnitude is at most $q/2$. Use level $j-z-e$. These
choices give the exact old identity $W_{\rm repaired}+\ell T=D$,
so the original projection, rounding and emission bounds apply.
The implementation must keep each provisional inverse word
within the existing signed range. The replay synthesizes both
permitted inverse conventions at that interface.

## Replay and price

Seven physical parameter sets at lengths 8, 32 and 64 passed
both update multipliers, four root choices, two inverse
conventions and both ends of the guard. Each length used
one synthetic coefficient array at the guard and four
seeded dense signed inputs. For all dense cases the
[nine-bit auxiliary square](gfn_discovery_parity_lift.md#getting-nine-or-ten-output-bits)
provided the tags from the low input bytes. The endpoint
arrays used the exact low bits. The replay checked the
packed arithmetic against separate integer products, D against
its full signed predecessor, the projection error, all scaled
emissions and the final modular integer against direct powering.
All 420 altered high tag bits changed the repair. Changing the
wrap changed 416 answers. In the other four cases both signs
gave the same residue modulo 512.

A separate full-length replay used FLINT polynomial arithmetic
modulo 469,762,049. The progression $x_i=i+101$ gives a
negacyclic square coefficient modulo 512 equal to

$$
 2\left((i+1)101(i+101)+(i-1)i(i+1)/6\right).
$$

Indeed the total ordinary periodic sum over n positions
vanishes modulo 512 by repetition. Add the two endpoint
perturbations by direct signed shifts and their sparse square.
All 2,097,152 tags agreed. A positive wrap changed 2,093,055
tags. Omitting parity changed 1,048,990. This full-size check
covers tag generation. Physical-length integration of a
pruned transform with the new carry remains open.

The [instruction model](gfn_discovery_trit_dispatch.md) gives
a proportional saving of 2,578,432 warp visits, at most
1.8766% or 1.8775% of the [two complete step prices](gfn_discovery_trit_wings.md#comparison-per-trit)
before shared work. Let B be that gross saving, A the cost of
checking and correction, p the fallback fraction and L the
incremental retry cost. The expected saving is $B-A-pL$.
A late restoration at $L=B$ requires $p<1-A/B$. For a full
rerun at zero check cost, p must be below 1.8775% even on
the cheaper baseline. Interval-only uniqueness with six or
fewer extra bits at the original guard gives $p=1$.

A full scalar radix-two tag transform emitting every layer
uses at least 42 lane instructions per coefficient, already
2,752,512 visits. As a second proxy, place the four words of
a block in neighboring lanes. Charge four multiply-adds and
three shuffles each for F and G. This adds 917,504 visits.
Together the two charges exceed the saving by **1,091,584**
visits before low-bit extraction, packing, corrections,
rescaling or traffic. Even granting everything else for free,
this lane layout leaves only **25.34375** instructions per
coefficient for producing the tags. A different implementation
could share work, fuse layers or change the data layout.

Retire the ordinary auxiliary transform at this price. A
useful next test would have to obtain the tags inside an
existing computation or amortize their cost over a larger
omission. These host results and instruction counts supply
no measured GPU or campaign saving.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_interval_repair.py
~~~

The final single-thread M4 run used 8.59 CPU / 8.80 wall
seconds with 199,639,040 bytes peak RSS. Earlier trials
and the independent checks were additional.
