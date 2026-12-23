# How many residues must a fourth-power prime-test square retain?

## Protocol for the second calculation · December 23, 2026

The [Miller comparison](mersenne_miller_depth.md) left the ordinary
power depth intact. Test whether the repeated squares can instead
use ten transform primes. Keep the [40-bit inventory](gfn_family_four_even_census.md),
$C=4z^4$, $n=2^{21}$, negacyclic square, fresh independent
[13-bit midpoints](gfn_midpoint_guard.md), and the uniform
$2\cdot10^{-11}$ per-attempt bound on guard loss. Keep every
released deeper holdout closed. Use one low-priority host thread
per run. No candidate verdicts, device sessions or timing credits.

An exploratory [integer calculation](gfn_family_four_guard_check.py)
found a threshold between 8785 and 8786 for twice the peak of
the normalized ideal sign square, and suggested a drop from
3,160,834 to 806,230 candidates with ten native fields, free
parity and 29 extra bits. This is a claim about a **centered
range** on a fixed input. Verify it before using it for a
decision.

* Independently enclose the tails with directed log-gamma and a
  decreasing-ratio remainder. Include the single no-wrap coefficient,
  both parities across the entire ring and both adjacent thresholds.
  Use joint bounds that allow dependence. Check the actual redraw
  mapping, the size of its error and the role of the parity plane.
* Enumerate the eligible field primes independently. Test caps
  1,103,626,241, 1,174,929,409, $2^{31}-1$, $2^{32}-1$ and a free
  product of $2^{320}$, with parity. Use the sharp half-unit
  threshold, subtract a whole $C^2$ as a sensitivity, and compare
  with the existing 5,450 design rule. Include the eleven-field
  control with and without parity. Derive the minimum integral
  extra precision at the nominal quota and the smallest field
  cap that can restore geometric supply at 29 bits.
* For the native subset grant every shallow survivor the shortest
  admissible height, the 85-bit rate, independent outcomes, no loss
  at depth and zero debits. Compare with the strict delivery target,
  and give the union bound under the same marginal ceiling. Test
  a mixed list at the existing 84.375-bit quota under equal work
  per job. Distinguish these sensitivities from statements about
  actual prime density, timings and the funded proof budget.

### Follow-up after the uniform calculation

The sharp test left 805,381 candidates under the native cap and
29 extra bits. At shallow rank 1,548,532 the corresponding radius
is about 4,037, still above the one-position threshold. Test
nonuniform **integer** bit allocations fixed before the draw.
At the most favorable radix check whether any position can keep
only 28 extra bits. At ranks 1,521,343 and 1,548,532 bound how
many positions can stay at 29 bits. For eleven native fields,
give every odd position its known parity for free and apply
the obstruction to even indices only. Bound both the resulting
pool and how many even outputs at each rank can omit parity.
Use joint bounds in both implementations. These experiments
leave adaptive post-draw decoding and state-specific repair open.

## Result

Under the specified uniform guarantee, ten native fields plus
parity and 29 extra bits can cover **at most 805,381** of
4,093,353 public survivors. The nominal width scenario asks
for 1,548,532 jobs **after** deeper screening. Even a fixed
choice of different precisions by position needs at least
29.99697 extra bits on average for any candidate at or beyond
that shallow rank. A conventional eleventh field with parity
meets the design ratio on the entire list.

### An admissible first square

Use a [compact checkpoint](gfn_discovery_rotated_checkpoint.cuh)
with every digit $Y_i=C/2$. Its digits are bounded by C, with
zero parity. In the ring modulo $C^n+1$ its value is
$-C/(C-1)$ by the geometric sum, a unit since C is even.
The [scale comparison](gfn_family_four_connected.md) allows the
ordinary residue $X=CY/S$, where S is the invertible scale
product. This is a valid input to the general redraw operation.
Whether the base-three proof ever visits it is a separate issue.

Each draw $u_i=8j_i+4$ for uniform $0\le j_i<8192$ gives
$h_i=\lfloor 1/2+u_i/65536\rfloor$ equal to the top draw bit.
There is no tie. After redraw

$$
 x_i=C s_i/2 + (Jh)_i,\qquad s_i=1-2h_i ,
$$

where J shifts by one with a negative wrap. The signs are
independent and fair. The predecessor changes each digit by
at most one. Every normalized coefficient of the negacyclic
square differs from the coefficient of the sign square divided
by four by at most $n(C+1)/C^2<2^{-100}$.

### Probability of exceeding the guard anywhere

Put $m=n/2$. At output k, pair every i with $k-i\bmod n$.
At odd k there are m disjoint pairs. At even k there are
$m-1$ pairs and two self-pairs with opposite wrap signs,
so the two diagonal terms cancel in the sign square.
Let $Z_k$ be the signed sum of products of signs over the
unordered off-diagonal pairs, including their wrap signs.
The normalized ideal coefficient is $Z_k/2$. Each $Z_k$ has
the law of a sum of m or $m-1$ independent fair signs.
For one no-wrap output the two-sided tails at 6,866 and
6,868 are respectively $2.026168$ and $1.999247$ in units
of $10^{-11}$. This recovers the [earlier single-position
obstruction](gfn_skip_ten_check.md).

For different k the two matchings have no common edge. Their
union consists of alternating paths and cycles. Each cycle
has at least four edges and there are at most $m/2$ cycles.
For any sign choices on the two sums, expand their joint
exponential moment at $0<t<1$ by factoring out one $\cosh(t)$
per edge. Each remaining factor is $1+\epsilon s_i s_j\tanh(t)$.
Independence leaves precisely those edge subsets with even
degree everywhere, which are unions of whole cycles. Each
cycle gives a factor at most $1+t^4$, and the hyperbolic
cosines contribute at most $\exp(mt^2)$. Hence, at $t=d/m$,

$$
 \Pr(|Z_k|\ge d,\ |Z_l|\ge d)\le
 B_d=4\exp(-d^2/m+d^4/(2m^3)).
$$

For $S_d=\sum_k\Pr(|Z_k|\ge d)$, the probability of any
exceedance is between $S_d-\binom n2 B_d$ and $S_d$.
Here are outward bounds on that probability times $10^{11}$.

| d | Lower | Upper |
| ---: | ---: | ---: |
| 8,785 | 2.0128791735 | 2.0128791832 |
| 8,786 | 1.9958641476 | 1.9958641571 |

Already the first row exhausts the per-attempt allowance of 2
on one fixed square. The centered half-width divided by $C^2$
must exceed $R=4392.5-2^{-100}$. The second row locates the
crossing for the ideal signs on this input. The full span
includes other states.

### Inventory and precision

Use the product P of the largest ten eligible primes congruent
to one modulo $2^{19}$ up to the given cap. Grant exact parity
and b more bits as an ideal centered interval of period
$2^{b+1}P$. The necessary condition is $16R z^8<2^b P$.
The table gives the first integral b meeting the **shallow**
quota by this necessary condition. The last column also shows
how many meet the current 5,450 ratio at b.

| Field cap | b | Count at b−1 | Count at b | Design ratio at b |
| ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | 30 | 805,381 | 4,093,353 | 4,093,353 |
| 1,174,929,409 | 29 | 347,905 | 4,093,353 | 4,025,143 |
| 2³¹−1 | 20 | 0 | 4,031,991 | 2,683,896 |
| 2³²−1 | 10 | 0 | 4,093,353 | 3,257,626 |
| Ideal product 2³²⁰ | 10 | 93,701 | 4,093,353 | 3,788,716 |

At the native cap and 29 bits the older 3,432 bound leaves
3,160,834, the rounded 4,392 leaves 806,230 and R leaves
805,381. Even reducing R by a full unit only raises the last
count to 807,084. At 29 bits the first field cap meeting the
nominal shallow quota is 1,116,209,153, with 1,557,450 versus
1,194,171 at the preceding eligible cap. The 5,450 design
ratio instead requires 1,143,472,129, with 1,827,648 versus
1,451,127. Both exceed the [current signed inventory](gfn_discovery_parity_check.py).
These larger products grant all extra precision and any wider
arithmetic for free.

Eleven native primes without any parity would leave at most
669,469. Odd coefficients are automatically even, so allow
their parity at no cost. On even indices alone the two tail
thresholds are 8,703 and 8,705 with $m$ positions. The resulting
bound is 736,019 when no even index receives a parity bit.

### Nonuniform allocation before the draw

At 28 extra bits even the first entry in the sorted list fails
on **one** position of either type. For a position receiving
29 bits set $d=\lfloor 2^{30}P/C^2\rfloor+1$. At the two
ranks below the integer check includes the small perturbation
from redraw. Use the smaller single-position tail u of the
two possible parities. Any fixed group of j such positions
fails with probability at least $ju-\binom j2 B_d$. Check this
at $j=\lfloor 2\cdot10^{-11}/u\rfloor+1$. Larger groups
contain this many positions. Repeat using just the even-index
law at period equal to the eleven-field product without parity.

| Rank | d at 29 bits | Maximum positions at 29 | Minimum average bits | Maximum even positions without parity on eleven fields |
| ---: | ---: | ---: | ---: | ---: |
| 1,521,343 | 8,096 | 7,542 | 29.996403 | 2,351 |
| 1,548,532 | 8,074 | 6,348 | 29.996973 | 1,985 |

The widths decrease with rank, so each row also applies to
all later entries. These statements concern fixed integer
widths per raw coefficient on the specified input. The
[parity rule](gfn_skip_layers.md#reconstructing-coefficients-with-parity)
itself reveals a possible escape. Because four divides C, the
full post-redraw parity vector here gives every incoming h bit
and hence all signs. A nonlocal decoder, an explicit fallback,
another draw law or a reachability proof would require its own
analysis. No lower bound on arbitrary compressed representations
or actual proof failures follows.

### Search consequences

Grant the [inverse-height model](gfn_family_join_height.md)
at 85 bits, shortest actual height 332,193,014, unit terminal
yield, no sign-product debit, no deeper losses and no incident
cost. The **assumed** per-job ceiling is then
$r=e^\gamma 85/332193014=4.55732508\cdot10^{-7}$.
Independent jobs would require 1,521,343 to reach
0.500089126765061. For 805,381 entries the independent
probability is 30.721695%, with a union bound of 36.703831%
under the same marginals even allowing dependence. Independent
success at the target with only these jobs would require about
1.889 times that assumed rate. This is a sensitivity of the
model, with no empirical estimate of the actual prime yield.

In a mixed list of 1,548,532 equal-work jobs at least 743,151
would still require the other path. Even allowing all 805,381
to survive, a 1% saving in total primary work would need at
least a 1.92273% cut on that subset. Removing exactly one
eleventh of its work for free would save at most 4.72813% of
primary work in that illustration. No such implementation is
established. Retain the existing conditional T4 estimate.

## Reproduction

Use the [public 40-bit array](gfn_family_four_even_census.md#replay)
and Python with python-flint 0.9.0 for the first command.
The second uses only the standard library.

~~~sh
nice -n 19 python3 -B gfn_family_four_guard.py live.bin
nice -n 19 python3 -B gfn_family_four_guard_check.py live.bin
~~~

The [interval calculation](gfn_family_four_guard.py) started
at the first included binomial mass by log-gamma, summed
2,048 terms with a geometric remainder, and checked 73,728
redraw cases. The [integer replay](gfn_family_four_guard_check.py)
used a rounded 128-bit central recurrence and a positive Taylor
lower bound on the reciprocal of the exponential factor.
Trial division and FLINT agreed on the tested capacity
boundaries. Exhausting 4,368 short sign vectors checked 51,264
ordered coefficients and 400 joint moments. In 180 cases a
product of independent moments would be wrong.

The interval and integer runs used 0.13 and 0.35 CPU seconds
on one Apple M4 thread, 0.15 and 0.38 wall seconds, with
peak resident sizes below 67 MB. No GPU work or new prime labels.
