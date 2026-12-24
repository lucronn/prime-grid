# Detecting and repairing sparse errors after one retained quarter

## Protocol · December 23, 2026

Use the [real lift](gfn_discovery_real_lift.md) with a quarter
branch retained in the fixed prime q. Suppose a faster predictor
may miss the centered quartic correction by one or more integer
units. Measure the error in those units, before multiplication
by the quartic factor. Aim to certify the final answer against
bounded errors using one or more small additional subbranches.

* Work at q = 1,092,616,193 with root 239,571,712 and at
  q = 1,102,053,377. Verify the available root orders.
  With $w$ power-of-two groups, use $X^{n/w}=t$ where
  $t^{w/4}$ differs from the retained root. Derive the exact
  syndrome including the cofactor scales, signed predecessor,
  and lost factor. Test directly at small and physical lengths
  without forming any candidate modulus.
* A single error of either sign is a signed power of t.
  For two errors test whether raising their sum to $2w$
  determines their relative displacement. Find the largest
  collision-free power of two by exact tests of all relative
  positions. Include doubled errors, wrap, a fabricated
  collision and a deliberate failure for an overfull block.
  Independently compare a decoder with exhaustive small cases.
* Try extra odd moments at $t^3$ and $t^5$ to certify higher
  weights. Require all branches to avoid the retained quarter.
  Give deterministic support limits and state the additional
  model needed to infer a failure rate. Price tiny branches,
  the algebraic check, optional correction and late exact
  fallback against the published 10,313,728 visits per field.
  Include the order limit of the base field and the cost
  of entering a larger extension. Distinguish an observation
  price from an implementation speedup.
* Use one low-priority thread, under ten CPU seconds, synthetic
  arithmetic only. Keep all hardware work, new labels, release
  decisions and campaign pricing outside the experiment.

### Follow-up to the two-error check

Test whether a wider retained fraction at w = 32 or 64 gives
three-error correction using a single projection. Normalize
each triple by cyclic translation of its exponents. Compare all
orbit keys, including repeated indices, against each other,
pairs and singletons. Find a concrete collision for the next
width. Price the larger branch and the stricter occupancy
threshold separately. Also check the three-moment inversion
against the exhaustive width-eight examples.

## Result

One additional projection of length 1,024 at q = 1,092,616,193
corrects up to **two integer wrap units per group of 2,048**.
It detects every nonzero group of weight at most four.
A length-32,768 projection at that prime instead corrects
three units per group of 64 and detects six. Group weight
means the sum of absolute integer errors, so a double error
at one position counts twice.

| q | Quarter root | Largest two-unit width w | Root t at that width | Largest three-unit w |
| ---: | ---: | ---: | ---: | ---: |
| 1,092,616,193 | 239,571,712 | 2,048 | 709,935,240 | 64 |
| 1,102,053,377 | 884,896,390 | 1,024 | 851,174,549 | 128 |
| 1,091,043,329 | 861,542,253 | 1,024 | 346,701,716 | 64 |

These are exact correction guarantees **conditional on the
group weight**. An unconditional decoder needs a certified
upper bound or an exact fallback. A zero check by itself can
miss five units on every two-unit row of the table. The
experiment gives no measured speedup or trajectory error rate.

## Projecting the wrap error

Use $Q=ST$, $C=dS$, $U=T/q$, $J=X$ with $X^n=-1$,
$n=2^{21}$. In the [real predictor](gfn_discovery_real_lift.md#recovering-the-high-part)
write $c=x^2$, $r=\sum_i u_i P_i$, $D=dr+J(c-r)/S$,
$W=\sum_i v_i V_i$ and $A=(D-W)/U$. The full fixed field q
would recover A unambiguously inside the original guard.
Choose an integer prediction H with the parity of A and set
$z=(A-H)/2$. The exact identity is

$$
2SUz=Jc+(C-J)r-SW-SUH .
$$

Retain the quarter at $Y=X^{n/4}=\rho$. Use the
[quartic factors](gfn_discovery_quarter_mask.md#arithmetic-replay)
$F(\rho)=0$, $FG=q$ in $\mathbb Z[Y]/(Y^4+1)$. At the other
three roots G vanishes modulo q. Thus the four centered words
$v=\operatorname{center}_q(Gz)$ are obtained by multiplying
the single projected value $z(\rho)$ by the four coefficients
of G modulo q. Define

$$
e=(Gz-v)/q,\qquad z_0=Fv/q,\qquad A_0=H+2z_0.
$$

These are integers because $Fv=q(z-Fe)$. The omitted error
in the preliminary lift is $A-A_0=2Fe$.

For a power of two w put $L=n/w$, $P_t x=x\bmod(X^L-t,q)$,
and choose t of order $2w$ with $\mu=t^{w/4}\ne\rho$.
At $X^L=t$ the quarter variable equals $\mu$. The folded
error, one scalar per length-L position, is

$$
P_t e=\frac{J P_t c+(C-J)P_t r-SP_t W-SU P_t A_0}
{2SU F(\mu)}\pmod q .
$$

Every denominator is a unit. In this expression J shifts
the length-L vector and multiplies its crossing word by t.
The extra transform computes $P_t c=(P_t x)^2$ in the same
ring. Known nonzero forward scales need their squared inverse
before use. The next input can be propagated directly using
$P_t x'=aP_t D+(J-C)P_t h$ with the corrected carry h.
This saves materializing an entire next q plane on a successful
check. A late exact rerun still needs the original inputs.

## A scalar identifying two or three signed units

Encode a positive error at group index j as $t^j$ and a
negative one as $t^{j+w}$. Repeated indices give multiplicity.
After cancellation there are no antipodal pairs. Two units
give $s=t^i(1+t^j)$, with cyclic displacement $0\le j<w$
after exchanging the two terms if necessary. For a nonzero
sum use the key $s^{2w}$. It removes the common rotation and
is equal on two sums precisely when their ratio is a power
of t. Reserve key 1 for a single term. The [replay](gfn_discovery_lift_syndrome.py)
checks every pair key for uniqueness and nonvanishing.
Store the offsets and the inverse of the representative sum.
One multiplication by the inverse recovers the rotation as
a power of t. A table of $2w$ powers gives i.

For triples, subtract each of the three exponents in turn
modulo $2w$, sort, and keep the lexicographically least result.
Enumerating $(0,i,j)$ with $i\le j$ covers every orbit. The
first-prime table at width 64 holds 2,796 nonzero keys through
weight three. The second prime at width 128 uses 11,052.

| q in table order | First failed pair width | Equal pair sums $(a,b,r)$ | First failed triple width |
| ---: | ---: | ---: | ---: |
| 1 | 4,096 | (442, 871, 7723) | 128 |
| 2 | 2,048 | (3, 1814, 4000) | 256 |
| 3 | 2,048 | (424, 945, 3365) | 128 |

The collision is $1+t^b=t^r(1+t^a)$ at the larger width,
using t with $t^{7w/4}=\rho$. At the first failed triple
width the two sides at the first prime are
$1+t^8+t^{92}=t^{185}(1+t^7+t^{140})$. Every larger
power-of-two group contains the smaller subgroup, and
changing the generator permutes signed positions. Thus a
collision persists at all larger widths in the base field.

If all sums of weight at most R are distinct, every nonzero
error of weight at most $2R$ has nonzero syndrome. Otherwise
split the terms into two groups of at most R, negate the second
and obtain a collision. The two-unit bound is sharp. At the
three respective maximum widths the following signed positions
have zero syndrome. A leading minus denotes a negative error.

| q | Undetectable weight-five error |
| ---: | --- |
| 1,092,616,193 | 0, 1, 19, 1399, −1660 |
| 1,102,053,377 | 0, 3, 243, 623, −185 |
| 1,091,043,329 | 0, 1, 54, 246, 878 |

### A deterministic fallback rule

Suppose an independent bound gives $|z_j|\le b_j$.
Within each quartic block use the componentwise cap

$$
m_i=\left\lfloor\frac{|v_i|+\sum_j |G_{ij}|b_j}{q}\right\rfloor
$$

where $G_{ij}$ is the signed multiplication matrix. Sum the
caps on each tiny projection group to obtain B. For a table
returning a candidate of weight h, accept only when $h\le B$
and $B+h\le2R$. Indeed two distinct possible answers would
have nonzero difference of weight at most $2R$ with zero
syndrome. This includes accepting zero for $B\le2R$ and
guarantees recovery whenever $B\le R$. If any group fails
the check or lookup, restore the omitted arithmetic before
using any carry. A cap inferred from measured error frequencies
alone would lack this deterministic guarantee.

### Three independent small projections

At a common width choose $t^{7w/4}=\rho$. Then $t,t^3,t^5$
all project outside the retained quarter. These give odd
moments $p_1,p_3,p_5$ of the signed nodes. A nonzero error
of weight at most six cannot have all three moments zero.
Newton's identities would force every odd elementary
symmetric coefficient to vanish. The monic polynomial with
these nodes as roots would either contain a zero root or
pair every root with its negative. Both contradict the
reduced signed representation.

To reconstruct up to three terms pad with zeros. Put
$s=p_1$ and $h=(p_3-s^3)/3$. For two or three nonzero nodes
h is minus the product of the three pair sums, hence nonzero.
Their second and third elementary coefficients are
$e_2=s^2-(p_5-s^5)/(5h)$ and $e_3=h+s e_2$.
For zero or one node both coefficients vanish. This specifies
the cubic whose nonzero roots encode the errors. The replay
tests the coefficients. Root extraction and the two extra
projections are additional costs.

### Extension fields

The three primes have $v_2(q-1)=21,20,19$. For depth v the
largest base-field width is $w_0=2^{v-1}$. At larger width w
the extension degree is $a=w/w_0$ by successive squaring
of q modulo $2w$. If t has order $2w$, then $t^a=t_0$ has
order $2w_0$. In the basis $1,t,\ldots,t^{a-1}$,
grouping by the exponent modulo a decomposes the projection
into the interleaved coefficients of $P_{t_0}$. Thus the
length $n/w$ over the extension occupies $n/w_0$ base
scalars, exactly the original subbranch. At full width this
takes two, four or eight scalars respectively.

## Price and fallback frequency

The [binary schedule](gfn_discovery_real_lift.md#checks-and-cost)
prices a field at $V=10,313,728$ warp visits. Retaining
one quarter leaves $D=3V/4=7,735,296$ visits available.
The proportional charge for a tiny branch is $V/w$.
Include a sensitivity of 128 scalar operations per folded
position for the syndrome arithmetic and table lookups.
For projection charge either two weighted products per
original word if x and the predicted residual are already
available, or twelve if forming the five r contributions,
five W contributions, one level and the next carry directly.
In the latter case $P_t x$ is supplied by the previous step.
The price is $A=V/w+(n/32)(c+128/w)$ at c = 2 or 12.
These are optimistic source prices. Modular reductions,
the certification gate, memory, work on active error groups,
conversion and primary quarter decoding need separate charges.

| w | R | Branch visits | A at 2 | A at 12 | Remaining lane allowance at 12 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2,048 | 2 | 5,036 | 140,204 | 795,564 | 105.8919 |
| 1,024 | 2 | 10,072 | 149,336 | 804,696 | 105.7526 |
| 128 | 3 | 80,576 | 277,184 | 932,544 | 103.8018 |
| 64 | 3 | 161,152 | 423,296 | 1,078,656 | 101.5723 |

At fallback cost L the check beats an existing exact
replay rule only if it reduces the fallback rate by more
than $A/L$. At $L=D$ and $w=2048$, that is 1.813 or 10.285
percentage points. If the other added work costs 104 lane
operations per word at unit price, the largest tolerable
fallback rate is $(D-A-104n/32)/L$. At c = 12 and $w=2048$
this gives 1.603% for restoring three quarters or 0.09028%
for a 137,338,550-visit rerun. At width 1,024 the respective
limits are 1.485% and 0.08363%. The two three-unit variants
already exceed that particular price before fallback.

If the certified caps are independent Bernoulli indicators
of mean at most p, a union bound on needing fallback is
$(n/w)\binom{w}{R+1}p^{R+1}$. For example at $p=10^{-5}$
it gives .001464 at width 2,048 and .000366 at width 1,024.
Clustering or multi-unit errors can invalidate this model.
Only the certified weight check supplies the exact decision.

## Replay

At width eight, each prime passed direct checks of 1, 16,
128, 688, 2,816, 9,424 and 27,008 distinct reduced error
classes at weights zero through six. All largest-width pair
displacements, rotations of singletons and the first failed
widths were checked. Twelve connected sparse tests used both
archived radices, all three primes, lengths $4w$ and $2^{21}$,
and direct signed integer squares. Representatives of r and W
were chosen by ordinary integer reduction. The tests checked
both projected squares, a planted double error, signed wraps,
exact final A, and a damaged crossing coefficient. These tests
exercise the lift identities with injected errors. They do
not estimate the frequency of predictor errors.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_syndrome.py
~~~

The final M4 run used 1.33 CPU seconds, 1.36 elapsed
seconds and 81,494,016 peak resident bytes. Pilots and
the earlier pair replay were additional. No GPU, Colab
or new candidate outcomes.
