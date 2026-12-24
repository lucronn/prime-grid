# How many branches can one square tag replace?

## Protocol before the grouped checks · December 23, 2026

Keep the [interval repair](gfn_discovery_interval_repair.md)
with $n=2^{21}$, the original eleven physical fields of product
Q, all retained square images and $|c_i|\le .995Q$. Let b
count **all** low bits of each square coefficient, including
parity. The existing [byte recoding](gfn_discovery_parity_lift.md#getting-nine-or-ten-output-bits)
supplies nine or ten bits. Try to amortize it by erasing two
quarters or one quarter together with a disjoint eighth or
sixteenth. Permit any eligible field and root, including two
different roots in one field. Keep all other information fixed.

* For two quarters use the product of the two omitted quartic
  factors, with the unit balancing from the earlier replay.
  Check its adjoint and every retained and erased root over all
  pairs in the 64-field inventory. Try rounding toward the
  center with a second distinct rounding to prove ambiguity
  at every observation through 14 total bits, then measure the
  minimum number of alternatives certified at nine and ten.
* Find the first width allowing a unique lift of at least
  one observation, and the first guaranteeing uniqueness
  throughout the interval. Check the zero observation and
  opposite signed pairs by a finite integer test at the
  transition. Compare the simple coefficient-sum guard.
  Include both public grids as controls. Exhaust reduced
  examples independently, including same-field and cross-field
  omissions.
* Use eight- and sixteen-coordinate blocks to count all raw
  interval inputs and observations. Include the number of
  possible whole-vector masks if the choice itself conveys
  information. For eight coordinates also try a direct count
  of bounded integer tuples with a clipped sum of magnitudes,
  followed by a signed rotation argument. Separate a bound
  for every observation from a count over the whole interval.
* Work only with these fixed arithmetic fields, without new
  candidate outcomes, device work or repricing. Use one
  low-priority host thread. An interval ambiguity alone
  supplies no pair of actual squares.

## Result

With two quarter branches missing, **no interval observation
has a unique lift through 14 total bits**. At nine bits every
four-coordinate block has at least 4,879,681 lifts. At ten bits
it still has at least 279,841. This holds for every choice of
two roots, even if the choice varies by block. A quarter plus
an eighth also leaves at least two lifts at ten bits.

At 15 bits some two-quarter observations first become unique.
At 16 bits 18 of the 946 masks in each public grid work
throughout the interval. Every such mask erases a branch in
at least one variable field S. If both omissions stay in the
six output fields T, a fixed mask first works at **17 bits**,
eight beyond the existing nine or seven beyond ten. A quarter
plus a sixteenth needs at least 11 bits for a uniform guarantee.
The latter is a counting bound, with individual records open.

These are results for the raw interval certificate. An
input-aware rule that uses the mask itself to signal additional
information has a separate whole-vector bound below. The
[earlier actual square pairs](gfn_discovery_parity_lift.md)
apply at smaller side moduli.

## Two quarters

Set $Y=X^{n/4}$, $Y^4=-1$. Work on the four coefficients
with one common index modulo $n/4$. The two missing slots
are $(q_1,\rho_1),(q_2,\rho_2)$, where each $\rho_i^4=-1$.
Let $P=q_1q_2$ and let U be the product of the **distinct**
affected fields. For two roots of one field, $P=q^2$ and
$U=q$. Use the [quartic factors](gfn_discovery_quarter_mask.md#arithmetic-replay)
for the two omitted slots, multiply and balance by an integral
unit to get F of norm P. Put $G=U/F$. The [integer replay](gfn_discovery_tag_volume.py)
checks that G is integral, $FG=U$, and F and G vanish precisely
on the erased and retained roots respectively in the affected
fields. It checks the norms on all 32,640 unordered pairs.

Given any lift c of an observation, its full set of compatible
integer blocks before the interval check is

$$
c+2^b(Q/U)Gz,\qquad z\in\mathbb Z^4 .
$$

Indeed the tags and intact fields force a difference
$2^b(Q/U)v$. On the affected fields v vanishes at all retained
roots, so $Fv$ vanishes at every root. The distinct roots
split $Y^4+1$, hence $U\mid Fv$ coefficientwise and $v=Gz$.
The converse follows from the zeros of G.

These choices also give distinct values after evaluation at
the radix C modulo $M=C^n+1$. For a fixed mask divide any
difference by $2^bQ/U$. Each coefficient of the remaining
polynomial has magnitude below $2U<C-1$, so a nonzero
polynomial has nonzero value of magnitude below M. The
removed factor is a unit. Every S prime divides C and the
six T primes have no element of order $2n$. The argument
also applies to one differing block if other masks vary.

### Every observation

Over the reals choose $z_*$ taking the displayed block to
zero. For all z satisfying

$$
\|z-z_*\|_\infty\le .995U/(2^b\|G\|_1)
$$

the resulting block lies in the interval. Multiplication by
G has signed permutations of its coefficients in every row.
An interval of length t contains at least $\lfloor t\rfloor$
integers, independently in each coordinate. The largest
$\|G\|_1/U$ measured by exact comparison is
$55745747673485/684169737648734209$.

| Total bits | Per-coordinate choices, at least | Lifts per block, at least |
| ---: | ---: | ---: |
| 9 | 47 | 4,879,681 |
| 10 | 23 | 279,841 |
| 11 | 11 | 14,641 |
| 12 | 5 | 625 |
| 13 | 2 | 16 |

For 14 bits round $z_*$ to the nearest integer vector. Let
$u\in[0,1/2]$ be the largest absolute rounding error. Also try
the other adjacent integer at a coordinate attaining u, moving
one step in either direction for $u=0$. The first error has
squared Euclidean norm at most $4u^2$. The second has at most
$3u^2+(1-u)^2\le1$. Every row of G has Euclidean norm
$\|G\|_2$. All pairs satisfy

$$
2^{14}\|G\|_2<.995U .
$$

Thus both vectors work by Cauchy–Schwarz. They are distinct
because $FG=U$. This proof holds at endpoints as well.

### Sharp transitions

A nonzero lift of the all-zero observation at b bits exists
exactly when a nonzero z satisfies

$$
2^b\|Gz\|_\infty\le .995U,\qquad
2^b\|z\|_\infty\le .995\|F\|_1 .
$$

The second inequality follows from the first by multiplying
by F. This is also exactly the condition for **some pair**
at $b+1$ bits. Halve the difference of such a pair to get a
nonzero lift of zero at b bits. Conversely take that lift and
its negative. The finite test enumerates the bounded z up to
the eight sign rotations generated by Y. For the simple rule
at 16 bits, require $.995\|F\|_1<2^{15}$.

| Grid | Erasures | Masks | Zero unique at 15, all unique at 16 | Simple rule at 16 |
| --- | --- | ---: | ---: | ---: |
| All 64 fields | Same field | 384 | 98 | 48 |
| All 64 fields | Different fields | 32,256 | 3,308 | 4 |
| d = 484 | Same field | 66 | 6 | 0 |
| d = 484 | Different fields | 880 | 12 | 0 |
| d = 538 | Same field | 66 | 6 | 2 |
| d = 538 | Different fields | 880 | 12 | 0 |

No pair has a nonzero lift of zero at 16 bits, proving
universal interval uniqueness at 17 bits. No passing 16-bit
mask on either public grid includes the existing repair field
1,092,616,193. Uniqueness does not price a decoder.

## A quarter plus an eighth

Use $Y=X^{n/8}$. The quarter omission accounts for two
eighth roots in its field, and the extra omission removes
a third slot. Write $P=q_1^2q_2$ including multiplicities.
There are at most $Q^8/P$ retained records per block before
tags. Set $R=\lfloor .995Q/1024\rfloor$. Count signed integer
eight-tuples with all coordinates nonzero, sum of magnitudes
at most R and each magnitude at most $\lfloor R/2\rfloor$.
Positive compositions and a union bound give at least

$$
2^8\left[\binom R8-8\binom{R-\lfloor R/2\rfloor}8\right].
$$

For $q_-=810024961$ and $Q\ge q_-^{11}$,
$R-7>Q/1030$ and $R-\lfloor R/2\rfloor<Q/2050$.
Dividing the count by $Q^8/P$ gives a lower bound above
$2^8 q_-^3(1030^{-8}-8\cdot2050^{-8})/8!>2.577$.
Two tuples therefore have the same retained record. Their
nonzero difference v satisfies $\|v\|_1\le2R$ and
$\|v\|_\infty\le R$.

All signed rotations of v also vanish on the retained slots.
Their matrix V is invertible over the rationals because
$Y^8+1$ is irreducible by Eisenstein after translation by one.
For any lift c, solve $c+1024Vz_*=0$ over the reals and use
the two roundings above. The first produces a block of
magnitude at most $1024\|v\|_1/2$. For the second, the
coordinate of error $1-u$ contributes at most an additional
$(1-2u)\|v\|_\infty$ beyond $u\|v\|_1$ before scaling.
The total is at most $1024R$. Both blocks pass, have identical
tags and differ. The same argument works at every smaller b.

## Whole-vector counting with mask selection

For block widths $k=4,8,16$ the number of missing slots is
$j=k/4+1$. The field inventory supplies all $2k$-th roots.
The quarter branch comprises the $k/4$ roots whose $k/4$-th
powers equal its quarter root. Choose the remaining slot
outside that branch. For a fixed mask each block gives at
most $2^{bk}Q^k/q_-^j$ observations. Each coordinate in the
raw interval has more than $1.989999Q$ integer choices.
The count ratio of inputs to possible records therefore
exceeds

$$
A=q_-^j(1.989999/2^b)^k .
$$

Allow an input-dependent mask to convey information. For one
mask per whole vector there are $J=\binom{44}2$ choices at
$k=4$, otherwise $J=44(11k-k/4)$. The ratio still exceeds
$A^{n/k}/J$. The deficits below are conservative additional
bits for guaranteed recovery of every raw vector, using
$(n/k)\lfloor\log_2 A\rfloor-\lceil\log_2 J\rceil$.

| Erasures | Masks | Deficit at 9 | Deficit at 10 | Necessary uniform bits per coefficient |
| --- | ---: | ---: | ---: | ---: |
| Two quarters | 946 | 14,155,766 | 12,058,614 | 16 |
| Quarter and eighth | 3,784 | 6,291,444 | 4,194,292 | 13 |
| Quarter and sixteenth | 7,568 | 2,490,355 | 393,203 | 11 |

At one bit below each necessary width, $A^2>2$ and
$2^{n/(2k)}>J$. At ten bits with the sixteenth, A exceeds
14.43. This gives an average multiplicity over records for a
fixed mask. It leaves open whether a particular observation
can pass there. For a new mask signaled independently on every
block, the selection cost in the ratio becomes $J^{n/k}$.
The every-observation results for four and eight coordinates
apply whenever uniqueness is tested using the selected slots,
tags and interval alone.

## Controls and cost

On fields 17 and 41 the inverse four-point columns generated
22,972 images across all same-field and cross-field masks.
The direct image count and finite test agreed in 140 checks
at widths one through five. The physical comparisons used
no candidate labels. This rules out funding the ordinary
[tag square](gfn_discovery_interval_repair.md#replay-and-price)
by doubling the omission under this interval rule. Using
additional square structure or a smaller certified interval
would change the inputs to the argument.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_tag_volume.py
~~~

The final single-thread Apple M4 replay used 1.40 CPU seconds,
1.44 elapsed seconds and 80,248,832 bytes peak resident memory.
Exploratory passes were additional.
