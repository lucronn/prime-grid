# Exact paired rotations for prime-test squares

## Protocol · December 24, 2026

Use the [twisted split-radix recursion](gfn_discovery_lift_squeeze.md)
for exact modular squaring. The speculative saving comes from replacing
the ordinary 18-layer binary transform and two octets per 16 field
words by paired three-shear rotations and quartic squares. The
[shifted comparison](gfn_discovery_five_exchange_price.py) charges
(504 + 512 + 83 + 72w)/16 + 18 units per word, where ordinary products
cost one, wide products w and scalar additions one half. The carry
is common. The initial estimate leaves about 9.44 products per word
for all repairs, assuming 36 wide terms per quartic, two three-shear
wraps and two reduction products per output.

* Check the two proposed primes 1,063,780,351 and 1,061,683,199.
  Include a norm-one control in the same congruence family. Also try
  the existing fields with 2^20 dividing q − 1 by working in a split
  algebra. Require the same prime candidates and carry scale there.
* Test direct signed convolution, inverse scaling, the twisted seam,
  both rotation norms, the terminal and deterministic mutations on
  short rings. Check full-order roots and worst-case signed widths.
  Reuse the physical d = 484 carry in a short connected replay with
  multipliers one and three. Use seed 2026122417. No candidate labels.
* Price both plain and guarded rotations, including a favorable
  relaxation with a half-unit fused correction. First bound costs
  using independent scalar intervals. Check the bound by a separate
  enumeration. Account for the effect of cheaper terminals, additions,
  and extra shifts before considering hardware. A failure of an
  interval model leaves joint range proofs and alternate representations
  open. Stop this design if the cost exceeds the matched reference.
* Use one low-priority CPU thread, no cloud compute and no new
  screening. Preserve the [existing budget](gfn_family_intervals.md#recount-of-the-existing-schedule)
  pending a measured end-to-end comparison with verification.

## Result

Both orders of the rotations reproduced all **41,328** short-ring
coefficients per order. The paired order pays at least **12.208547**
extra units per word for range control on the two proposed primes
against **9.437504** available. The best allowance left by a more
flexible placement on the existing grid is **0.009608%** of nominal
primary square arithmetic, or **0.016948%** in a more generous
sensitivity. These are upper bounds within the price model. The
[working campaign](gfn_family_intervals.md#recount-of-the-existing-schedule)
gets zero credit for this route.

## Keeping the same candidates

Write $N=2^{21}$, $L=N/8$, $R=2^{32}$, $K=R/4$. Pack a real
polynomial modulo $X^N+1$ by imposing $X^{N/2}=i$, where $i^2=-1$.
Coefficient $j$ becomes $x_j+i x_{j+N/2}$. The two real coordinates
can always be unpacked. Group by degree modulo four. Each of the
four polynomials is in $Y=X^4$ with $Y^L=i$.

For $2^{19}\mid q+1$, a primitive $4L$-th root $z$ exists in
$\mathbb F_{q^2}$. Choose the sign of its exponent so $z^L=i$.
Its norm is $z^{q+1}=\pm1$. The first two proposed fields give
$-1$ at full order. The control 1,038,090,239 gives $+1$.
Changing fixed primes changes the product needed by the parity
guard. The inert primes are arithmetic probes only.

For **37 of 64** existing primes, $4L\mid q-1$. The algebra
$\mathbb F_q[i]$ is then a product of two copies of the base
field. With a primitive $4L$-th root u and $j=u^L$, choose

$$
 c=(u+u^{-1})/2,\qquad s=(u-u^{-1})/(2j),\qquad z=c+si.
$$

The two projections of z are $u,u^{-1}$. Its norm is one, its
L-th power is i, and both projections have full order. Each
projection has the ordinary invertible evaluation map. This
proves the packed identity even when the algebra has zero divisors.
Six fields on the [d = 484 control](gfn_discovery_parity_kernel.py)
qualify with their original scales and primes. This keeps its
candidate radix, proof, parity rule and 11-field carry.

## Exact square

For a transform of length $n=4r$, evaluate
$E(Y^2)+Y P(Y^4)+Y^{-1}Q(Y^4)$, putting $i x_{n-1}$ at
the start of Q. For each child index use a root $z=c+si$
with $z^n=i$ and the four branches $z,-z,iz,-iz$.
Let $\nu=c^2+s^2=\pm1$, $A=P(z^4)$, $B=Q(z^4)$, and

$$
 S=A+\nu B,\qquad D=i(A-\nu B),\qquad
 (U,V)=(cS+sD,cD-sS).
$$

Then $U=zA+z^{-1}B$, $V=i(zA-z^{-1}B)$. Combine these with
$E(\pm z^2)$ by sums and differences. The alternative rotates
A and B separately before combining them. The inverse reverses
these steps using reciprocal roots, undoes the seam with $-i$
and omits division by the length. The even branch gets a factor
two and the odd branches get four, exactly compensating their
different lengths. The two-point base uses a single rotation
and one complex sum and difference.

For multiplication by $c+si$ use three shears. Start with
$(x,y)=(a,\nu b)$ and perform in order

$$
 x\gets x+(\nu c-1)y/s,\quad y\gets y+sx,\quad
 x\gets x+(c-1)y/s.
$$

Substitution gives $(ca-sb,sa+cb)$. For norm one, zero s or
$c=\pm1$ would contradict the root order. For norm minus one
at physical length, $c=\pm1$ requires $s^2=-2$, impossible
when $q\equiv7\bmod8$. The norm-minus-one root cannot be real
since $-1$ is a nonsquare. All three weights are nonzero.

For the four transformed values $a,b,c,d$ at $Y=t$, put
$e=td$, $f=tc$. The square modulo $X^4-t$ gives

$$
 (a^2+fc+2be,\quad 2(ab+ce),\quad b^2+2ac+de,\quad 2(ad+bc)).
$$

Each complex square takes two wide products via
$(u+v)(u-v), (2u)v$. Eight complex products take four each.
Each of eight real outputs receives one signed Montgomery
finish. Thus the output is the original real negacyclic square
times $L/R$ in its field. This is exactly the [inverse scale](gfn_discovery_parity_check.py)
consumed by the current carry. Only the short harness multiplies
by the ratio of physical to simulated transform lengths.

## Signed bounds and replay

Write $h=(q-1)/2$. For centered weight w let $t=[Rw/q]$ with
nearest rounding and ties up. One plain update is
$x+wy-q[ty/R]$. In the other two updates use
$x+wy-q[(ty+4x)/R]$. Low arithmetic can wrap modulo R.
The integer quotient uses a signed 64-bit numerator including
the half-unit bias. From $|Rw-qt|\le h$, bounds for the
three output magnitudes in order are the floors of

$$
 B_1=h+q/2+h^2/R,\qquad
 B_2=q/2+B_1 h/R+h|1-q/K|,\qquad
 B_3=q/2+B_2 h/R+B_1|1-q/K|.
$$

Over all 40 physical fields these peak at 1,172,747,840,
716,014,450 and 673,810,468. The last two are below q in
each field. One conditional correction suffices to restore
each centered component. Centered butterfly inputs bound
either result by $2h$. Each expanded quartic dot is bounded
by $8h^2$, including all signed partial products. Its largest
bound is 2,429,043,287,105,994,752. With the signed Montgomery
correction the numerator stays below $2^{63}$ in magnitude.
Use $q^{-1}=2-q$ modulo R for split fields and $-2-q$ for
inert ones, by squaring $q-1$ or $q+1$ respectively. The
largest finish bound is 1,116,582,400, at most $q+h$ in each
case. Centering again closes the induction.

The [exact implementation](gfn_family_packed_quartic.py)
used real lengths 16 through 512. Shortening the physical
roots erases the negative norm, so each length adds a prime
with precisely the required valuation of $q+1$. Both rotation
orders matched direct ordered convolution. All 23 deliberate
changes of norm, seam, wrap or output scale changed the result.
Full-order probes checked 200 paired rotations against separate
products and 240 terminals against ordered multiplication.
The connected 64-position test ran 12 consecutive squares with
multipliers one and three, checking 4,608 packed field words,
the other five planes by direct convolution, the diagonal
parity and the exact modular integer after each step. The
full transform length enters the range and cost calculations.
Device scheduling and full-size timing remain unmeasured.

## How much do signed ranges cost?

The [integer certificate](gfn_family_packed_quartic_check.py)
concerns independent intervals for signed 32-bit wires and
the specified three-product shears. Define a width index

$$
 b=\left\lfloor\frac{\max x-\min x}{q-1}\right\rfloor,
 \qquad 1\le b\le m=\left\lfloor\frac{R-1}{q-1}\right\rfloor .
$$

The lower bound uses unrestricted field inputs. Every scalar
forward wire is a nonzero linear functional because each stage
is invertible. An inverse wire is a nonzero linear functional
of the square supported on one class of original indices
modulo four. Choose a nonzero coefficient at index j in that
functional. For $4\mid j$ take monomials of degrees 1 and
$j-1\bmod N$, otherwise use 0 and j. The two self-squares
miss the class and the cross term can realize every scalar,
including the signed wrap at zero. This also covers linear
intermediate wires in the inverse shears. Consequently a
nonzero fixed product on any such wire needs at least q
distinct integer representatives.

Use these optimistic rules for an independent interval proof.

* Each raw sum and difference has index at least the sum
  of its two input indices. An ordinary fold of either
  result to 1 costs one. Permit folding an oversized sum
  immediately before storage.
* In a shear $x\gets x+wy$ the independent product interval
  adds at least 1 to the index of x. Allow instead a fused
  reset to 1 for just half a unit. This grants an ideal
  quotient correction with a single added operand. Charge
  zero for preparing its shifted addend. Require the inputs
  to each shear to fit before using it.
* A separate index reduction costs at least one. Every
  potential below is increasing in the weak sense and has
  range below one, so such a reduction can always pay for
  its own potential drop. The bound grants a free start
  of index 1 in each direction and the largest possible
  forward exit. The existing inverse output limit is strictly
  below $q-1$ on every split field, forcing index 1 there.
  Use centered exits on inert probes.

At a four-complex block regroup the real wires by their original
sum and difference, accounting for the permutation by i. One
scalar group starts with A,B and two even inputs. It forms
the odd sum and difference, applies k and j updates on the
two resulting wires, then pairs each with its own even input.
The inverse traverses the stages in reverse. A rotation updates
one coordinate once and the other twice. Because the update
rule has discarded the magnitude of the multiplier input,
the two groups can be priced independently even when a shear
uses a wire in the other group. Allow both choices of update
order. The two groups have counts (1,2) twice or (1,1) and
(2,2). The mixed calculation also permits rotations before
the odd butterfly in the forward direction and after it in
the inverse, separately at every block.

For a nondecreasing potential P on the indices minimize
$C+\sum P(\text{out})-\sum P(\text{in})$ locally, where C
is the cost of corrections. One calculation enumerates all
input tuples and reset choices. The other groups by the sum
of the inputs and propagates minimum costs by branch. Their
integer minima agree. For example with $m=4$, in units of
$1/52$ forward and $1/10$ inverse, the paired potentials
are $(0,24,36,42)$ and $(0,4,8,8)$. The three group minima
are $(100,112,124)$ and $(18,22,26)$ respectively. The
two-point minima for one and two updates are $(26,38)$ and
$(5,9)$. All tables are in the checker.

There are $G=757305$ complex groups of four and $H=87381$
two-point bases per length L. The recurrence on log length e
is $G_e=G_{e-1}+2G_{e-2}+2^{e-2}$ with zero starts.
For H the starts are 0,1 and the additive term vanishes.
A breadth-first census gives the same counts. For minima
$g_{11},g_{12},g_{22}$ and $h_1,h_2$, sum

$$
 \frac{G\min(g_{11}+g_{22},2g_{12})+H(h_1+h_2)}{2L}
$$

in ordinary units over both directions. Internal potentials
cancel. Subtract the largest forward potential once.

| Capacity | Existing fields | Paired guard floor | Mixed guard floor |
| ---: | ---: | ---: | ---: |
| 3 | 4 | 15.819445 | 14.064328 |
| 4 | 29 | 12.208547 | 10.564214 |
| 5 | 4 | 10.120370 | 8.783015 |

All three inert fields have capacity four. The proof assumes
independent intervals, the stated 32-bit storage points and
the correction prices. Correlated bounds, a different
representation, or a truly free quotient adjustment would
require a new calculation.

## Matched comparison

Per real field word across both directions the recursion uses
$(6G+3H)/L$ shears and 36 sums. Each shear gets two low products
and one high product. The two terminal rotations take 18 ordinary
products per eight words and the signed finishes take 16. Give
the packed design free terminal corrections, signs, constants,
loads and scaling. Use the [shifted tariff](gfn_discovery_five_exchange_price.py)
with the same omission of terminal operand preparation on both
sides. The two complex squares also need four sums and the
literal code doubles six inputs. Including these ten operations
per eight against 14 doubles per 16 ordinary full-scale words
would add 0.1875 to the packed deficit at half price per sum.

| Wide price | Ordinary | Packed before guards | Room | Paired at capacity four, minimum |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 91.187500 | 81.749996 | 9.437504 | 93.958543 |
| 2 | 95.687500 | 86.249996 | 9.437504 | 98.458543 |

Keeping six compatible planes packed on the d = 484 control
adds at least 31.069850 units per digit. With the common direct
carry this is 2.682916% or 2.416829% extra arithmetic. Even
crediting the ordinary side an additional 0.5 cost for the
[fold increments](gfn_discovery_five_exchange_price.py),
the paired design loses at every capacity. At capacities three
and four, giving it either free terminal rotations or a one-wide
saving on every mixed complex product still leaves a deficit.
The competing order leaves only capacity five unresolved.

## How often can the remaining case occur?

The [grid replay](gfn_family_packed_quartic_grid.py) rebuilt
the [released census](gfn_discovery_field_forecast.md) through
42 bits. The four eligible primes are 850,395,137, 833,617,921,
824,180,737 and 818,937,857. The geometry digest and both
released 41- and 42-bit masks matched. Row and column marginals
independently reproduce the sum of the masked multiplicities.

| Grid | No eligible field | One | Two | Total uses |
| --- | ---: | ---: | ---: | ---: |
| Distinct before screening | 5,373,840 | 423,644 | 4,330 | 432,304 |
| Released through 42 bits | 3,338,165 | 262,854 | 2,696 | 268,246 |

At most 265,550 of 3,603,715 survivors use such a field.
Allow every one of those occurrences into the 1,582,313
distinct primaries, even through later screening. Allow a
gain of $9.437504-8.783015$ on each eligible field word.
Charge all savings at the largest step count 332,824,911
and the baseline at the smallest 332,192,429. For baseline
price B per digit across all eleven fields and the cheaper
carry, the fractional ceiling is

$$
 \frac{268246\cdot332824911\cdot
       (151/16+1/L-156564201/17825792)}
      {1582313\cdot332192429\cdot B}.
$$

The two wide tariffs give **0.009608%** and **0.008681%**.
Adding 0.5 to the allowed saving per occurrence increases
the ceilings to **0.016948%** and **0.015313%**. This counts
modeled primary square arithmetic only. Retries, proof,
device time and total GPU-years receive no inferred benefit.
No prime-ranking signal is used in the count.

## Reproduction and decision

Run the three scripts in order with the [offline environment](gfn_discovery_full_trits.md#reproduction).
The grid rebuild also uses the existing Clang and GMP census
helper. A low-priority M4 thread took 2.85, 1.08 and 8.36 CPU
seconds, 3.07, 1.10 and 8.75 elapsed, peak 164,167,680 bytes.
Exploratory calculations and public replay are separate.
No GPU or cloud resources were used. The released mask is
the endpoint of the data replay.

Retire this fixed three-product shear design. A further
rotation experiment should first demonstrate a way to
normalize at lower cost. For example, at capacity four the
paired route needs to pay under 77.303% of the modeled
guard floor just to break even. A different near-term
test is to count how many operations can be shared across
two successive squares while accounting for the intervening
carry and independent verification.
