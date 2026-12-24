# Which neighbors can the prime search actually see?

## Protocol before the power-image census · December 24, 2026

The [saved line](prime_line_13.md) and [square](prime_squares.md)
use row spacing 30,030. Keep that spacing on the **output**
$P=(4z^4)^N+1$, $N=2^{21}$, in the
[fourth-power inventory](gfn_family_four_even_census.md).
The [moving-line score](prime_thirteen_four_grid.md) failed at
reduced powers. Test a stronger observer. Give it the complete
set of divisibility flags for neighbors at every prime q that
could divide some center. A given q cannot divide both a center
and its neighbor when their distance is smaller than q.

* Take $h=30030i+j$ and omit the center. Use the centered
  and moving vertical line, the centered square, a square
  with the center anywhere on the middle column and every
  13 by 13 square containing the center. Remove neighbors
  forced composite by two or three, keeping all remaining
  sites even if an earlier screen would eliminate them.
* Count feasible $(q,h)$ **over every possible residue of z**
  for all progression primes below $2^{44}$. Report before
  32 bits, 32 to 40, and 40 to 44. Count separately the
  shifts compatible with the sign class in which the center
  can fail. Verify the power-image test by complete small
  examples and independently repeat the progression and
  membership computations. Keep distinct shifts separate.
  This requires no z from the inventory or any held-out
  candidate outcome.
* Bound the relative improvement in later screen survival
  for arbitrary functions of these flags on one candidate,
  using the [independent-residue likelihood](prime_thirteen_survival.md#arbitrary-rankings-and-adaptive-queries).
  Use either uniform units or a fixed sign at each q.
  Sum a variance bound for the exact head and use a wheel
  integral for the remaining tail. Compare the illustrative
  retained fraction $1548532/4093353$ and one in twenty.
  Check the effect after 84.375 bits as well. Check small
  likelihood distributions exactly against their variance
  formulas and all selections on a small example. Round
  bounds upward. Each estimate gives away the observations.
* Treat a modeled gain of at least 0.1% at the larger quota
  as a reason to investigate this source of information
  further. A screen-survival result alone earns zero credit
  on final primality or discovery time. Use one low-priority
  thread offline.

## Follow-up fixed after seeing the sole feasible pair

The two computations found just $q=9856144637953$ and
$h=-60048=-2\cdot30030+12$. The required sign is opposite
to that for a center hit. Check how many of the public
4,093,353 rows could actually show this neighbor flag.
Use both $(2z^2)^{2N}$ and $4^N z^{4N}$ against the required
value 60,047, with different libraries. Require identical
lists. For those hits only, check the neighbor through
719 and one million, the earlier line cutoffs. Report the
number of exceptions to an all-blank record under each
cutoff. With k informative rows and a fixed quota, bound
the count of additional selections of any desired label
over a uniform list if the rule sees only the new flag.
Keep all actual center outcomes above 40 bits sealed.

## The entire line gives a blank record through 44 bits

There are **71,571** primes below $2^{44}$ that could divide
a center for some z. At every one, divisibility of every
other admissible cell on the vertical line is impossible,
even if P occupies an end. This also holds for the centered
square and every placement on its middle column. The result
covers the whole inventory without randomness assumptions.

Let P occupy **any** cell of a 13 by 13 square. The union of
the resulting windows gives 224 admissible noncentral shifts.
Across all **16,031,904** pairs of a possible divisor and a
shift, exactly one pair can occur. Its coordinates are
$i=-2,\ j=12$. It requires putting P in an edge column.

| Possible divisor q | Shift h | t | Required value of $(4z^4)^N$ modulo q |
| ---: | ---: | ---: | ---: |
| 9,856,144,637,953 | −60,048 | 587,472 | 60,047 |

Here $60047^t\equiv-1\pmod q$ and t is even. A neighbor
hit requires the opposite quadratic sign from a center
hit. With signs already fixed it gives no additional
warning about the center at this q. Primes outside the
progression can also divide neighbors.

| Range for q | Progression primes | Feasible pairs across 224 shifts | Compatible with center sign |
| --- | ---: | ---: | ---: |
| Below $2^{32}$ | 24 | 0 | 0 |
| $[2^{32},2^{40})$ | 4,858 | 0 | 0 |
| $[2^{40},2^{44})$ | 66,689 | 1 | 0 |

### Check on the published candidates

The [replay](prime_thirteen_four_images.py) reduces a direct
survey of 292,965,367,563 candidate and modulus pairs to
a power-image census and one pass over the candidates for a
single modulus. Two implementations of that pass identified
the same five rows. The divisors apply to $P-60048$. The
primality of P remains open.

| z | Smallest divisor of this neighbor through one million |
| ---: | ---: |
| 600,640,685,000 | None found |
| 603,240,798,290 | 13 |
| 609,593,312,944 | None found |
| 609,948,250,450 | 81,371 |
| 614,302,892,476 | 13 |

Only two rows acquire a new removal of a neighbor that
survived one million. For any fixed binary outcome let the
hit rates among k flagged and the remaining rows be
$p_1,p_0$. With only this flag and uniform ties, at an
expected quota fraction f write s for the expected number
of flagged picks. The change in expected hits from uniform
is $(s-fk)(p_1-p_0)$. Its absolute value is at most
$k\max(f,1-f)$. At 1,548,532 of 4,093,353 slots the bounds
are 3.109, 1.866 and 1.244 hits rounded up for k = 5, 3
and 2. These allow extreme label rates. A ranking within
each flag class needs a separate argument.

## Why almost all cells disappear

Every [inventory z](gfn_family_four_even.py) is coprime to
three and $P\equiv5\bmod6$. A prime neighbor therefore
requires $j\equiv0,2\bmod6$. At each remaining shift
$1+h$ is nonzero with magnitude below the smallest possible q.

| Position of P | Maximum absolute i | Maximum absolute j | Other sites | After 2 and 3 |
| --- | ---: | ---: | ---: | ---: |
| Middle of line | 6 | 0 | 12 | 12 |
| Anywhere in line | 12 | 0 | 24 | 24 |
| Middle of square | 6 | 6 | 168 | 64 |
| Middle column | 12 | 6 | 324 | 124 |
| Anywhere in square | 12 | 12 | 624 | 224 |

Put $b=4N$ and $c=4^N$. By the
[fourth-power divisor criterion](gfn_family_four_twist.md#why-the-divisor-progression-works),
the center can be divisible only at a prime $q=2bt+1$.
Conversely there are b center roots at each such prime.
A hit on the neighbor requires

$$
z^b=-(1+h)/c \pmod q.
$$

The bth powers of units form a subgroup of size $2t$.
Since $c^{2t}=2^{(q-1)/2}=1$ by $q\equiv1\bmod8$,
the equation has b roots exactly when $(1+h)^{2t}=1$
modulo q. Otherwise it has none. The zero residue of z
cannot solve this equation either.

At a root the quadratic character of z is $(-(1+h)/c)^t$.
Divide by the character at a center root to get $(1+h)^t$.
A value of $+1$ allows the center's sign, $-1$ requires
the other sign and every other value rules out both signs.
Distinct shifts give disjoint root sets at a given q.

## Beyond the finite census

Use one candidate with independent random coordinates at
each later q, conditional on an earlier screen. In the unit
model z is uniform over units. In the sign model fix a
sign sequence in advance and use uniform residues within
each sign. Compare within that sequence. An incompatible
sign at q gives no center risk there. For an upper bound
allow every q to be active. Give a rule all the specified
flags for that row, including their interactions and missing
hits. This model addresses single-row information. Joint
learning across related rows, changes to z, the actual
finite inventory and final primality require further evidence.

For $d=2$ on units or $d=1$ at an active sign there are
$n=dt$ equiprobable output values. The center occupies one.
Suppose m others trigger neighbor flags. Conditional on a
center pass, the likelihood ratio of a particular hit is
$n/(n-1)$. For a blank record it is $n(n-m-1)/[(n-1)(n-m)]$.
Under the ordinary law this ratio has mean one and variance

$$
v_q=\frac{m}{(n-1)^2(n-m)}.
$$

Above the 40-bit screen use the exact counts below $2^{44}$.
For the tail bound m by the number H of sites after 2 and 3.
Each variance is at most $H/[d^3(t-H/d)^3]$. At most 480
out of every $W=1155$ successive t avoid 3, 5, 7 and 11 as
divisors of q. Use the first term in each block to bound
all 480. Convexity bounds that first value by the average
over an interval of width W centered there. Integrating the
adjacent intervals from the first block starting at T gives

$$
\sum_{t\ge T}v_q\le
\frac{480H}{2Wd^3(T-H/d-W/2)^2}.
$$

Use $T=2^{20}$ following the census. For a fresh start beyond
84.375 bits use $T=2^{60}$ conservatively. Write V for the
head sum and tail bound together. The likelihood ratios
multiply by independence. Their product has variance at most
$V/(1-V)$ by expanding $\prod_q(1+v_q)$ and comparing with
the geometric series. Cauchy–Schwarz against an indicator of
selection of mean f gives a relative gain of at most
$\sqrt{(1-f)V/[f(1-V)]}$ for any finite extension.

Upper bounds in **parts per million** at 40 bits, rounded
upward. The large quota is 1,548,532 / 4,093,353. Use
fractional selection in expectation for the 5% comparison.

| Footprint | Units, large quota | Fixed signs, large quota | Units, 5% | Fixed signs, 5% |
| --- | ---: | ---: | ---: | ---: |
| Centered line | 0.683 | 1.932 | 2.323 | 6.568 |
| Moving line | 0.966 | 2.732 | 3.284 | 9.289 |
| Centered square | 1.578 | 4.462 | 5.363 | 15.169 |
| Moving row | 2.196 | 6.210 | 7.465 | 21.116 |
| Any position | 2.951 | 8.348 | 10.034 | 28.383 |

Even the widest footprint at the large quota gives less
than **0.000835%** relative gain in modeled screen survival.
Starting after 84.375 bits its fixed-sign bound is below
$7.59\cdot10^{-18}$ as a fraction. Retire this particular
neighbor information source. Keep the direct center screen
and the existing discovery estimate.

## Reproduction

Use the [single-thread environment](gfn_family_four_flags.md#reproduction)
and either [public 40-bit file](gfn_family_four_even_census.md#replay).
Omit the argument for the mathematical census alone.

~~~sh
probe prime_thirteen_four_images.py live.bin
~~~

The first pass sieves the progression and evaluates 174
distinct absolute bases by GMP. It restores signs and
individual shifts. The second uses FLINT primality for
every progression position and evaluates the original
right side with modular words at each of 224 shifts.
They agree on every q, shift and sign. At 97 and 193 with
$N=2$ the code checked all shifts, both laws and every
nonempty policy on two neighbor flags. The exact product
variances were 1285/704099 and 1457/166375 over 511 and 15
policies. The initial census took 6.47 CPU / 6.51 wall seconds.
The full follow-up including the census used 9.22 CPU /
9.25 wall seconds, peak RSS 169,869,312 bytes on one
low-priority M4 thread. No GPU time or Colab spending.
