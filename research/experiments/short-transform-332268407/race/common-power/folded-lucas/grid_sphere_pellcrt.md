# How far sparse residue tables can replace the full Pell count

On the [Prime Grid strip](grid_sphere_pellfilter.md), 46 separate
residue tables recover every prime in the **double-width panel**
if it contains at most eight. The replay recovered seven primes on
the viewer example, including all six on the odd-offset strip.
The inputs are 12,570 parities at full binary precision in z.

When reducing that precision, even **two marks versus two** can give
identical integer counts for all odd moduli through 4,096. At a much
coarser precision the ambiguity persists for **four versus four**
through \(2^{28}\) and **32 versus 32** through \(2^{29}\). This uses
screened positions at the prize-size exponent. It concerns information
in supplied tables. An arithmetic identity constraining the marks
themselves could still help. [Replay](grid_sphere_pellcrt.py)

## A real rectangle in Prime Grid

Take the same \(K=2^{14},\ r=10\) as the
[Pell example](grid_sphere_pellfilter.md), \(n=2K^2-z^2\). From
the selected label 19,457 move by −8,064 and −3,840 in z.

| z | Upper pixel | n | Primitive points |
|---:|---|---|---:|
| 19,457 | (17698, 11552) | 158,296,063 prime | 1 |
| 11,393 | (10362, 3960) | \(2111\cdot192833\) | 2 |
| 15,617 | (5908, 7442) | \(937\cdot312679\) | 2 |
| 7,553 | (462, 1740) | 479,823,103 prime | 1 |

All four equal 1 modulo 128. For each odd modulus through nine one
of the two displacements vanishes. Consequently replacing the four
point counts \((1,2,2,1)\) by \((2,1,1,2)\) gives exactly the same
histograms in every separate table. Only the first position belongs
to the requested strip. The alternative is a hypothetical assignment
of the unknown counts. The viewer and direct enumeration establish
the first assignment. The four joint residues are distinct, so this
ambiguity needs no pair of identical signatures.

## Recovery when the panel is already isolated

Put \(r=166096393,\ T=2^r,\ K=2^{27}T,\ J=189812531\).
Use **all** \(z=1+Tj,\ |j|\le J,\ 3\nmid z\), including even j.
As on the odd strip, \(2T\mid n+1\), hence primitive point parity is
primality. A power must have odd exponent and base at least \(2T-1\),
whose cube exceeds \(2K^2\).

For every prime \(149\le p\le409\), request the odd bins of j modulo p.
They can be read from the [Pell differences](grid_sphere_pellfilter.md)
at \(h=r+1\), filtering each horizontal count by \(z=1+Ta\bmod p\)
for bin a. The difference divided by \(2^{\lfloor h/2\rfloor-1}\)
modulo two adds both lifts of \(1\bmod T\). There are 46 tables with
12,570 bins. The inputs still require **83,048,197 bits** per horizontal
count at this exponent, and the method requires computing those counts.

For any j its vote is the number of tables where its bin is odd. Since
\(2J<149^4\), a pair of different positions coincides in at most
three tables. With at most eight primes in the panel,

* an actual prime loses at most \(7\cdot3=21\) votes and receives at
  least 25,
* every other index receives at most \(8\cdot3=24\) votes.

Partition the moduli into six groups of six and two groups of five.
Every actual prime gets at least four votes in one group. Choose four
tables in the group and one odd bin per table. The Chinese remainder
theorem gives at most one index in the interval. Keep it if its vote
is at least 25 and finally retain only odd offsets. This checks at most
\[
             (6\binom64+2\binom54)8^4=409600
\]
tuples. There is no search through the entire candidate list.
The support bound matters. For larger supports the votes can fail.

The [earlier short-period method](grid_record_ternary_sparse.md) used
tables without any collisions to reconstruct the integer polynomial
of the positions. This vote method tolerates collisions in every table.
The replay checks full-interval examples with eight marks attaining
both vote thresholds. On the viewer sphere it computes primitive counts
by factorization for all signed labels, sums the two horizontal counts
per bin and recovers
\[
                       -21,-15,-11,-6,1,13,19.
\]
Direct point enumeration checks the panel. Both halves of the viewer
check the visible labels. FLINT also checks the single offscreen value
at \(j=0\).

## What happens before reaching the panel

Suppose the available data are exact histograms, separately for each
odd \(m\le M\), grouped by the sign of z, its residue modulo \(2^h\),
its residue modulo m and its mark. A mark can be a prime bit or a point
multiplicity. These tables include all functions of the listed fields,
such as reduced square-complement tables and full-period horizontal
counts through h with an extra \(z\bmod m\) condition. Allow arbitrary
postprocessing and adaptive choices among the tables. The construction
also preserves every trial cutoff through \(Z=4J=759250124\) and the
exact ideal order. A table that groups simultaneously by several odd
levels is included whenever their least common multiple is at most M.

For **each** of the 12,266,645 [surviving targets](grid_sphere_orbitsigns.md)
the following bounds hold. Each row gives two sets of s marked labels
with identical observations. Exactly one set includes the target.
No other target occurs in either set.

| M | h | Dimension d | \(s=2^{d-1}\) | Disjoint sets of companions per target |
|---:|---:|---:|---:|---:|
| 4,096 | 166,092,297 | 2 | 2 | \(2^{1018}\) |
| 268,435,456 | 33,554,432 | 3 | 4 | \(2^{1138}\) |
| 536,870,912 | 33,554,432 | 6 | 32 | \(2^{2818}\) |

These are worst-case ambiguities for unknown marks on admissible labels.
The [previous identical-signature test](grid_sphere_tracelevels.md)
allowed *all* joint combinations of moduli through 4,096 with 6,144
bits omitted. The first row omits only 4,096 bits, where the joint
modulus already exceeds the trace interval. Two different positions
cannot have identical joint signatures there.

### Opposite halves of a cube

For a target \(z_0\) choose d positive strides
\[
        u_i=2^{h+i}L_i(2k_i+1),\qquad
        0\le i<d,\quad u_i<2^{r-d-1}
\]
with odd \(L_i\) such that every odd \(m\le M\) divides some \(L_i\).
Use all vertices
\[
        z_A=z_0-\operatorname{sign}(z_0)\sum_{i\in A}u_i.
\]
The strides sum to less than \(T/2\) and \( |z_0|\ge T-1\).
All vertices have the same sign and their n values remain above
the prize-size threshold. Distinct 2-adic valuations make the vertices
distinct, and no other vertex is 1 modulo T. Toggling i bijects even
and odd subsets and preserves the two observed residues whenever
\(m\mid L_i\). Put the marked symbol on one half and the unmarked
symbol on the other. Interchanging them preserves each whole table.

Choose \(a=\log_2 M,\ B=2^{\lceil a/2\rceil}\), and write \(U_x\)
for the least common multiple of odd integers through x.
Begin each \(L_i\) at \(U_B\). For every odd prime assign its extra
power in \(U_M/U_B\) to a currently smallest \(L_i\), all of that
prime's extra exponent together. At most one prime power dividing m
can exceed B. Hence the divisibility requirement holds. The last
increase at each index adds at most a bits to a value no larger than
the final mean log, so
\[
 \log_2 L_i \le a+
    (\log_2 U_M+(d-1)\log_2 U_B)/d.
\]
For the first case the replay uses exact least common multiples. For
the larger two let \(\pi_j=\pi(2^j)\). The bounds used are
\[
 \log_2 U_M \le \sum_{j=1}^a j(\pi_j-\pi_{j-1})
                           +a\pi_{\lceil a/2\rceil},\qquad
 \log_2 U_B\le B\lceil a/2\rceil .
\]
The sum bounds the first occurrence of each prime. All further powers
come from primes at most B. The replay sieves \(\pi(x)\) at the
distinct quotients of \(2^{29}\) by integers, subtracting for prime p
the earlier survivors from p through \(\lfloor x/p\rfloor\) whenever
\(p^2\le x\), in descending x. The last two prime counts are
14,630,843 and 28,192,750.

### Screening all vertices

The three upper bounds W for \(\log_2 L_i\) are 3,011, 131,427,360
and 131,604,162. At each step the first
\(2^f,\ f=r-h-2d-1-W\), nonnegative choices of \(k_i\) satisfy the
size restriction. One step doubles the existing vertices, whose n
values already passed the screen. Primes dividing the stride factor
\(L_i\) pass automatically. Each remaining prime \(B<p\le Z\)
excludes at most \(2^{i+1}\le 2^d\) residues of \(k_i\) by its two
possible roots at each translated vertex. Three divides all strides.

Set \(D=2^d,\ A(x)=\prod_{p\le x}(1-1/p)^{-1}\) and take
\(S=D\log(A(2^{30})/A(B))\). The sum of the excluded fractions
is at most S. As in the [screened interval bound](grid_sphere_tracelevels.md),
use \(A(2^{30})\le e^\gamma y(1+1/(5y^2))\), \(y=30\log 2\).
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

For odd l, inclusion-exclusion through l gives at least
\[
  2^f\left(\exp(-S/(1-D/B))-S^{l+1}/(l+1)!\right)
             -(l+1)2^{(30+d)l}
\]
good choices. The exponential bounds the independent product from
below, the next term bounds the Bonferroni gap, and each simultaneous
choice of forbidden residues costs at most one in interval rounding.
The replay uses outward interval bounds.

| d | f | l | Upper bound on S | Lower bound on parenthesis |
|---:|---:|---:|---:|---:|
| 2 | 1,080 | 21 | 6.338 | 0.000769 |
| 3 | 1,114,594 | 19 | 6.094 | 0.000204 |
| 6 | 937,786 | 157 | 44.367 | \(4.01\cdot10^{-20}\) |

For \(e=30(D-1)+928\) each lower bound exceeds \(2^{e+2d}\).
If fewer than \(2^e\) prior cubes share the target, avoiding all their
other vertices removes fewer than \(2^{e+2d}\) choices, since matching
one old and one new vertex determines the stride. This proves the
claimed supply of disjoint companions.

All these vertices have [ideal order](grid_sphere_tracelevels.md)
\(332192839=11\cdot2389\cdot12641\). Indeed h exceeds every proper
divisor by at least two. Order one would require the factor seven.
For any other proper order b the smaller odd trace would be 1 modulo
\(2^b\), hence 1 by its size. Its odd powered trace then equals
\(1-2^b\bmod 2^{b+1}\), contradicting the fixed h digits.

## Statistical consequence under an independent model

Assume independent symbols outside the target strip, with each of two
specified symbols having probability at least \(2^{-30}\) at every
companion position. Examples are prime and
composite bits, or primitive counts one and two if using such a
multiplicity model. Other symbols may occur. The background law is
independent of the target configuration and can differ by label.
This assumption is a model for testing selection strategies.

The joint distribution of all table outputs changes by at most
**\(2^{-440}\) in total variation** between any two assignments of
these symbols to the target strip. Consequently under this model the
gain in the chance of selecting one prime from the tables alone over
the best selection using just the prior is at most \(2^{-440}\).

For one changed target fix \(N=2^e\) disjoint companion sets.
For target symbol b let \(E_{i,b}\) be the event that the companions
of set i complete the alternating assignment starting with b.
It has probability \(p_{i,b}\ge2^{-30(D-1)}\).
Condition on this event for an index i chosen uniformly in advance.
The resulting mixture has the same table law for both target symbols,
since each completed cube has the same tables and the rest is
independent. Relative to the original background its density is
\[
       N^{-1}\sum_i [E_{i,b}]/p_{i,b}.
\]
This has mean one and variance at most \(2^{30(D-1)}/N=2^{-928}\)
by disjointness. Half the expected absolute deviation bounds the
total variation by \(2^{-465}\). Comparing both target choices to
the same mixture costs at most \(2^{-464}\). Change the fewer than
\(2^{24}\) target positions one at a time. For the selection bound
one may simulate the tables at a fixed dummy assignment independent
of the true targets. This changes the probability of success by at
most the uniform distance bound.

These estimates apply to separate residue observations, including
adaptive reuse. Deductions using additional arithmetic relations
among unknown labels or individual point phases require separate
analysis.

The replay used about 0.36 CPU seconds excluding Node on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_pellcrt.py
~~~
