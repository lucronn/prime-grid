# Reusing powers in the Mersenne shift sum

The [Gauss sum test](grid_census_gauss.md#a-second-prediction-from-the-same-shift-symbols)
can omit at least half its modular powers. Across 52 small inputs the
count fell from 6,328 to 2,965. The reduced calculation still took
about 16 times as long as Lucas–Lehmer in the timed sample.

Even the cheapest of the 2,329,806 archived inputs needs **166,105,576
powered entries** with this formula. In a model that grants arbitrary
products of the entries, a correct yes/no answer still requires at
least **83,052,789 product queries** on the predicted transcript for
every archived exponent. The model allows variation beyond the actual
fixed bases. It bounds deductions from the listed identities alone.

[Offline replay](grid_census_orbit.py) · [Candidate archive](grid_census.md)

## The reduction

For a prime exponent \(p\ge7\), write \(h=(p-1)/2,\ M=2^p-1\),
\(E=(M-1)/2,\ y_d=(1+2^d)^E\bmod M\).
Every base is a unit since two has odd order p at each prime divisor
of M. Also \(p\mid E\), so \(y_0=1\) and \(y_{p-d}=y_d\). For a
prime M the required comparison is
\[
 1+2\sum_{d=1}^h y_d=(-1)^h\bmod M.
\]
The Jacobi signs \(\gamma_d=((1+2^d)/M)\) in place of the powers
give this equality over the integers for every p in the range.

Group the indices \(1,\ldots,h\) by repeatedly doubling modulo p
and identifying the two signs. All cycles have length
\(s=\min\{j>0:2^j=\pm1\bmod p\}\). Write \(c=h/s\) and let
\(\delta\) be that final sign. For any orbit O,
\[
 \prod_{d\in O}y_d=\delta\bmod M,\qquad
 \prod_{d\in O}\gamma_d=\delta.
\]
Indeed, from a starting \(x=2^d\) the unfurled product of the bases
telescopes to \((1-x^{2^s})/(1-x)\). This equals one or \(-x^{-1}\).
Here \(1-x\) is a unit, \(x^E=1\) and E is odd. Reflection of an index
preserves both its power and Jacobi symbol because 2 is a square.
The Jacobi symbol of −1 is negative.

There is a further exact relation \(y_3=y_1^2\) from \(9=3^2\).
It is the only rational multiplicative dependence up to sign and
powers of two among the positive integer bases. Indeed, after
eliminating 9, take the largest index d with a nonzero exponent in
such a relation. Zsigmondy's theorem supplies a primitive prime divisor
of \(2^{2d}-1\), since the exceptional index here is \(d=3\).
Its order is \(2d\), so it divides \(1+2^d\) and none of the smaller
bases. This argument concerns ordinary integer identities. Reduction
modulo M can introduce more relations. The [short product bound](grid_census_products.md)
extends the classification to signed rotations with at most 14
factors in total at prize size.

Evaluate \(y_1\), square it for \(y_3\), and exclude a different
index on each orbit. Such an index exists since \(s\ge3\). Recover
each omitted entry by dividing \(\delta\) by the other entries'
product. This uses \(h-c-1\) full powers, plus multiplications and
inversions. The formula holds on prime and composite parents alike.

## What a completed calculation would contribute

A full type-4 base-three residue is \(3^{E+1}\), so division by three
gives \(y_1\) and saves another power. A normalized type-1 residue
is \(3^{M-1}=y_3\). Its value already costs one square given \(y_1\).
A visible type-1 word incompatible with 1 rules out a prime parent
directly. The 2,091 verified negative type-1 controls in the December
19 export had zero overlap with the open census. The timing uses
computed powers, and the supplied type-4 experiment simulates a full
residue. A reported low word by itself supplies only part of that
residue.

## Tests on actual inputs

For all 52 prime exponents from 7 through 257, the recovered entries
matched direct powering at all 6,276 nonzero indices. The aggregate
and Lucas–Lehmer retained the same nine primes and rejected 43
composites. With a supplied full type-4 value the count fell further
to 2,913 powers across all cases. These controls give no general
false-positive guarantee for the aggregate.

On the 12 exponents from 127 through 181 the median CPU times for
the whole batch were 9.0625 ms for the original sum, 4.9500 ms for
the reduced sum and 0.3105 ms for Lucas–Lehmer. Each of the six
execution orders ran once. These times include the Python loops and
native FLINT arithmetic.

On a repeat the reduced and Lucas–Lehmer batches took 6.5595 and
0.3880 ms. A larger check used p equal to 263, 293, 317, 347, 389,
431, 461, 499, 521 and 607. Python integer powering reproduced the
2,059 folded entries returned by FLINT. The aggregate and Lucas–Lehmer
retained 521 and 607 and rejected the other eight inputs. At the last
three exponents the six-order median times for the batch were 87.307
ms direct, 43.2285 ms reduced and 0.4255 ms for Lucas–Lehmer.
These measurements compare small CPU implementations.

The replay reconstructed the archived exponents and verified the
sorted input digest. Starting at h, it removes a prime divisor of
the current period whenever the smaller exponent still gives either
sign modulo p. A separate enumeration of divisors of h confirmed
the selected minima and every 10,007th label. Of 2,329,806 inputs,
1,288,688 have one orbit. The shortest orbit has length 165 at
\(p=415365721\), with 1,258,684 orbits. The sums of h and c are
455,932,673,610,634 and 30,467,321 respectively. This leaves
455,932,640,813,507 powers over the whole archive.

| p | s | c | Powers by reduction | Decision lower bound below |
|---:|---:|---:|---:|---:|
| 332,211,157 | 166,105,578 | 1 | 166,105,576 | 83,052,789 |
| 332,268,407 | 166,134,203 | 1 | 166,134,201 | 83,067,102 |
| 337,223,773 | 168,611,886 | 1 | 168,611,884 | 84,305,943 |

The first row minimizes both count columns across the archive.

## How far the identities alone can take us

Grant the orbit products, inverse pairing, Jacobi signs and
\(y_3=y_1^2\). To test deductions from these facts, consider possible
tables
\[
 y_i=\gamma_i 2^{v_i}\bmod M,\qquad
 v\in V=\{v\in\mathbf F_p^h:\sum_{i\in O}v_i=0\text{ for every O},
 \quad v_3=2v_1\}.
\]
These satisfy all the granted facts since \(\gamma_1=-1,\ \gamma_3=1\)
and 2 is a square. The table at \(v=0\) is the prime prediction.
The free dimension is \(h-c-1\), as the last equation is independent
of the orbit equations. Each query grants any monomial
\(\prod_i y_i^{a_i}\) and its variable exponent \(\sum_i a_iv_i\bmod p\).
Queries may be adaptive and all further processing is free.
This is an information model. The tables need satisfy only the stated
facts, which allow possibilities beyond actual E-th powers. A method
exploiting the fixed integer bases in a different way could evade
these counts.

### Exact computation

Exactly \(h-c-1\) queries suffice and are necessary in the worst case.
The orbit algorithm gives the upper bound. For the lower bound choose
a table with distinct bit positions \(v_i\). Every nonempty signed
subsum is nonzero modulo M since its largest bit dominates and the
total absolute weight is below M.

Such positions always exist. For \(p=7\) take \((1,4,2)\).
For one orbit and \(p\ge11\), use pairs \(\pm j\) starting at one,
adding zero if h is odd. Assign 1 to index 1 and 2 to index 3.
For several even-length orbits, use the same pairs within each orbit,
reserving the two specified pairs for their required orbits. For
several odd-length orbits, put the triple
\[
 (a,\ a+c,\ -2a-c),\qquad a=3,\ldots,c+2
\]
in successive orbits. The two positive ranges are disjoint and
the negative entries are distinct. All absolute values avoid 1
and 2 and are at most \(3c+4\le h\), since \(s\ge5\) and \(c\ge2\).
Thus all entries are distinct modulo p. At most \(3c\) absolute values
are used, leaving enough for \((h-3c)/2\) pairs.
Fill the remaining slots in pairs of unused opposite values, again
reserving the two required pairs. Each orbit has room for both
pairs when \(s\ge7\). At \(s=5\) the only multi-orbit case is
\(p=31\), and 1 and 3 lie on different orbits.

On the chosen table's transcript, fewer than \(\dim V\) queries leave
a nonzero direction \(w\in V\) invisible to every query. All tables
at \(v+tw\) follow the same transcript. A constant answer for every
t requires the signed subsum at each nonzero common value of \(w_i\)
to vanish. This follows by summing against \(2^{-kt}\) over t, as
\(2^j-1\) for \(p\nmid j\) and p itself are units modulo M. The
distinct bits exclude such a subsum.

### Testing just the predicted equality

Follow the transcript at \(v=0\). For m queries the remaining subspace
K has dimension at least \(h-c-1-m\). Group the nonzero coordinate
linear forms on K by equality. Each group must have equally many
positive and negative signs. Indeed choose a direction in K separating
one given nonzero form from zero and all other distinct forms. At most
h proper hyperplanes are forbidden and \(h<p\). The same summation
over all multiples of this direction forces that group's signed count
to vanish modulo M and hence as an integer.

Let there be r groups of sizes \(k_j\ge2\), and let A count their
intersections with the c orbits. The group values determine the input
and obey the orbit equations, so \(\dim K\le r-\operatorname{rank} A\).
Basis columns cover all \(c'\) orbits with nonzero forms. Thus
\(c'\le2\operatorname{rank} A+\sum_j(k_j-2)\), giving
\[
 \dim K\le(\sum_j k_j-c')/2\le(h-c)/2,\qquad
 m\ge\lceil(h-c)/2\rceil-1 .
\]

For \(c=1,\ p\ge11\) the sharp bound along this transcript is
\(m\ge\lceil h/2\rceil\). If \(v_1=v_3=0\) on K, at most
\(\lfloor h/2\rfloor-1\) groups remain, and the orbit equation
removes a dimension whenever there is a group. Otherwise indices
1 and 3 belong to different groups. Their proportionality equation
is independent of the single orbit equation. With just two groups
this uses \(0<2k_1+k_3\le2h<p\), indexing the two group sizes by
their respective members. In either case
\(\dim K\le\lfloor h/2\rfloor-2\). To reach the bound check index
1, which also fixes 3. Pair remaining opposite signs, checking one
ratio per pair, then check a leftover singleton if present. Passing
these checks gives the exact required sum. On a mismatch an algorithm
could fall back to computing the full sum.

For p from 7 through 23 the replay enumerates the opposite-sign
matchings and computes the minimum additional rank on the predicted
transcript. It gives 1, 3, 3, 3, 5 and 6 queries respectively at
7, 11, 13, 17, 19 and 23. Pairing covers every admissible subspace
since each balanced group can be split into pairs and all remaining
zero coordinates can be paired up to one leftover. Direct evaluation
of every multiple of all 29,899 directions at 7, 11 and 13 agreed
with the balanced-group condition.

## Offline replay

Run from this directory with the cached packages and archive.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_orbit.py
~~~
