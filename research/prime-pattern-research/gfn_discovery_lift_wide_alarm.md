# Widening the folded carry alarm

## Scope · December 23, 2026

For the [quarter correction](gfn_discovery_lift_folded.md) widen
the alarm until one group covers a whole column of the 32-column
carry tile. Keep the original sibling on restricting the larger
root to the old positions. Determine the least nonzero signed
error weight that can pass at each power of two. Test joint
checks at consecutive compatible roots and a second root chosen
to reuse the [compact column](gfn_discovery_lift_column.md)
partials. Work with integer errors and public transform
parameters, independent of the connected arithmetic and pricing.

At width 65,536, **one root misses three units on A or four
on B**. Two adjacent compatible roots detect every nonzero error
of weight at most four per widened group. A different second
root, $t^{129}$, achieves the same four-unit guarantee, detects
the archived five-unit misses and shares both sibling partials
per lane. The last pair admits an eight-unit miss. These are
statements about specified error classes. The
[independent endpoint check](gfn_discovery_lift_blocks.md)
still has to cover unrestricted errors.

## How the old groups combine

Let $N=2^{21}$, $w_0$ the original width and $t_0$ the selected
sibling of the retained quarter $\rho$. The
[original roots](gfn_discovery_lift_strips.md#neighboring-runs-in-each-quarter)
include the ninth-power choice at B.

| Field q | $\rho$ | $w_0$ | $t_0$ |
| ---: | ---: | ---: | ---: |
| A, 1,102,053,377 | 884,896,390 | 1,024 | 1,094,777,230 |
| B, 1,092,616,193 | 239,571,712 | 2,048 | 739,683,781 |

Write $w=mw_0$, $L=N/w$ and $D=2w_0$. The
[integer replay](gfn_discovery_lift_wide_alarm.py) checks both
primes by trial division. Put $\omega=3^{(q-1)/(2w)}\bmod q$.
Since $\omega^w=-1$ and w is a power of two, its order is
$2w$. Then $\omega^m$ generates the order-D subgroup. Choose
the least positive odd a with $\omega^{ma}=t_0$. Our first
root is $t=\omega^a$, and the compatible variants are

$$
 t_j=t^{1+Dj},\qquad 0\le j<m.
$$

Each satisfies $t_j^m=t_0$, $t_j^{w/4}=t_0^{w_0/4}=-\rho$
and $t_j^w=-1$. These m roots are distinct because $t^D$
has order m, so this lists every lift of $t_0$.

For the error e, the old syndrome at offset h is
$E_h=\sum_{i=0}^{w_0-1}e_{h+imL}t_0^i\bmod q$.
Writing the new group index as $mi+r$ gives

$$
 E'_c(t_j)=\sum_{r=0}^{m-1} t_j^r E_{c+rL},\qquad 0\le c<L.
$$

Thus every error invisible to the original root passes *all*
compatible variants. Extra misses can arise from cancellation
between old offsets. At $w=65,536$, $L=32$ and the physical
index $4096r+32k+c$ contributes with exponent $128r+k$.
A fixed carry lane can accumulate over k with one row factor
applied at the end. Width 65,536 gives 64 old offsets per
group on A and 32 on B.

## Exact single-root distances

The weight of a group is the sum of absolute integer coefficients
after combining opposite signs. The last column gives a missed
group as unsigned exponents. An entry $i<w$ adds one at i.
An entry $i\ge w$ subtracts one at $i-w$. Repeated entries add.

| Field | Width | Root t | First missed weight | Exponents |
| --- | ---: | ---: | ---: | --- |
| A | 1,024 | 1094777230 | 5 | 0, 1233, 1569, 53, 1283 |
| A | 2,048 | 460164670 | 4 | 0, 815, 1359, 1441 |
| A | 4,096 | 945741527 | 4 | 0, 321, 3420, 3564 |
| A | 8,192 | 502751262 | 4 | 0, 642, 6840, 7128 |
| A | 16,384 | 568961244 | 4 | 0, 457, 19360, 19707 |
| A | 32,768 | 338380526 | 4 | 0, 88, 1679, 1688 |
| A | 65,536 | 932741400 | 3 | 0, 343, 76607 |
| B | 2,048 | 739683781 | 5 | 0, 3459, 185, 1765, 1396 |
| B | 4,096 | 157641365 | 4 | 0, 467, 5358, 5768 |
| B | 8,192 | 554081192 | 4 | 0, 164, 2893, 3028 |
| B | 16,384 | 559635955 | 4 | 0, 165, 1406, 1448 |
| B | 32,768 | 679638991 | 4 | 0, 147, 21629, 21737 |
| B | 65,536 | 1065997093 | 4 | 0, 39, 36834, 36858 |

The A triple at the largest width is $1+t^{343}-t^{11071}=0$.
At B all four displayed terms have positive sign. Any other
primitive root of the same order permutes the signed positions
by an odd multiplier. This preserves the single-root minimum.

### Exhausting all errors through weight four

There are no single-unit zeros. A two-unit zero requires
opposite exponents, which cancel in the error. For any
noncancelling pair, exchange the terms if necessary so the
cyclic distance i lies in $[0,w)$. Its sum is a rotation of
$u_i=1+t^i$. The case $i=0$ includes a doubled term.

For a simultaneous check at t and $t^k$, k odd, form the key

$$
 \left(u_i^{2w},\ (1+t^{ki})u_i^{-k}\right).
$$

Omit the second entry for a single root. Equality of the first
entries means the ratio of the two sums is $t^h$ for some h.
Equality of the second entries means the corresponding ratio
in the other projection is $t^{kh}$. Thus the same shift aligns
both sums. The key of a singleton is all ones. A pair matching
it gives a three-unit miss. Distinct pair distances matching
each other give a four-unit miss. For equal distances the first
coordinate's nonzero pair sum fixes the rotation uniquely, so
coincident pairs cancel completely.

Conversely any three- or four-unit miss rearranges into one of
these equalities by moving one or two terms to the other side.
Negating a term adds w to its exponent at both odd powers.
The scan keeps looking for triples after a pair collision.
At the base widths a [published five-term relation](gfn_discovery_lift_syndrome.md#a-scalar-identifying-two-or-three-signed-units)
transported by an odd power supplies the matching upper bound.
All displayed misses were checked by combining signed positions
and evaluating directly.

## Multiple compatible variants

For every widened row, the two-coordinate key with $k=1+D$
had no collision through four units. Any consecutive variants
give the same distance. Indeed $2w$ divides $D^2$ here, so
$(1+Dj)(1+D)\equiv1+D(j+1)\pmod{2w}$. Multiplication of all
exponents by $1+Dj$ is a signed permutation. The original
five-unit miss survives both checks, making the distance
exactly five.

For a fixed nonzero error of weight at most four in a widened
group, **at most half of the compatible variants can miss it**.
Two consecutive zero results would contradict the joint distance,
including at the cyclic boundary. This bound is sharp at each
widened width. Take a four-unit miss at width $2w_0$ for root
$t^{m/2}$, then multiply its positions by $m/2$. Every even j
has $t_j^{m/2}=t^{m/2}$. All odd variants detect the error.
The replay verifies the entire zero set. This count applies to
a fixed pattern and gives no measured error rate.

For arbitrary old syndrome values suppose exactly s are nonzero
among $E_{c+rL}$. Any s consecutive variants detect the group.
The resulting matrix has columns proportional to the first s
powers of the distinct nodes $(t^D)^r$ and is Vandermonde.
This is sharp for that support count. The polynomial
$\prod_{j=0}^{s-2}(X-t_j)$ vanishes at the first $s-1$ variants
and has s nonzero coefficients. If any coefficient vanished, the
same Vandermonde bound for the smaller support would contradict
the zeros. These examples concern unrestricted field values.
The replay checks every s at the largest width on both fields.

## A second check sharing the original forward partials

At $w=65,536$ put $\lambda=t^{128}$, of order 1,024, and use
$z=t^{129}=\lambda t$. This companion keeps the quarter sibling
since $\lambda^{w/4}=1$. It changes the old restricted root, so
the five-term obstruction for compatible lifts need not persist.

In the [q packet](gfn_discovery_lift_column.cuh), width 65,536
requires the weight index to start at
$f=128\,\mathrm{row}+2\,\mathrm{pair}+\lfloor\mathrm{column}/32\rfloor$.
The old quotient using $64/\mathrm{stride}$ breaks at stride 128.
Successive register positions have exponent $f+1024i$. Thus

$$
 z^{f+1024i}=\lambda^f t^{f+1024i}.
$$

For each of the two eight-term sums, reduce the original signed
partial modulo q before applying the scalar $\lambda^f$. Both
checks can consume one stored partial. The second projected
square, the second b calculation and their reductions still
need pricing. The b exponents change by one on successive tiles.

| Field | Companion z | Residue of old five-unit miss | Common missed exponents divided by 1,024 |
| --- | ---: | ---: | --- |
| A | 407034661 | 70561385 | 0, 1, 24, 28, 17, 17, 53, 76 |
| B | 774072761 | 380154071 | 0, 1, 13, 30, 61, 61, 79, 100 |

The old misses use the base rows of the table multiplied by m.
Both joint key scans exclude weights through four. Since
$z^{1024}=t^{1024}$, a collision between two rotated quadruples
at width 64 supplies an eight-unit common miss. The repeated
terms above have multiplicity two. The joint minimum lies
between **five and eight** inclusive. Whether a five-, six- or
seven-unit error passes this pair remains open.

## Reproduction and controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_lift_wide_alarm.py
~~~

The standard-library replay compared all signed pair sums
directly at widths 8, 16 and 32 for 15 small controls. Four
first missed a triple, two a quartet and nine passed through
four. Seed $20261223135+q+w$ generates sparse signed terms
at physical indices including both sides of the negacyclic
boundary. Every compatible variant matched direct grouping.
Each displayed single-root miss was planted at both extreme
offsets. Adding one unit at either sign changed the alarm.
Both companion calculations matched all 16,384 sibling weight
indices per field. The final one-thread M4 run took 1.33 user
and .02 system seconds, 1.38 elapsed and 50,577,408 peak
resident bytes. Earlier pilots were extra. No device work or
new candidate labels.
