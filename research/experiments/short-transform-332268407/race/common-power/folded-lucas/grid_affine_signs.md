# Grouping signs in the two-square calculation

Two short linear projections let us search all the sign choices at
once by matching two lists. In one 273-bit test with 20 signs, the
lists had 2,048 entries in total. The search inspected 16,169 of
1,048,576 combinations and reproduced every result of the full scan
in 9.56 ms versus 84.17 ms. That timing covers one group.

The complete search is still much slower than direct primality tests.
On 1,024 small labels it took 232.86 ms versus 0.34 ms for FLINT.
At prize size the list lengths summed over one row exceed
\(2^{109250418}\). Even processing one entry per clock cycle would be
infeasible. The calculation lowers the work exponent for the
[representation method](grid_affine_parity.md). It provides no
measured savings over the [GPU search](grid_census.md).

[Scaled implementation and comparisons](grid_affine_signs.py) ·
[Full-size wheel, probability and work checks](grid_affine_sign_bounds.py)

## The progression

Put \(N=332192810,\ X=2^N,\ W=9699690\). Draw one
[certified product q](grid_radial_seed.md) of 216,697 distinct
512-bit primes. Let Q be the product of its first 4,159 factors,
P the product of all primes in \((19,75800000]\), and set
\[
 R=QP,\qquad B=QP^2,\qquad S=4Wq,\qquad K=\lceil X/S\rceil .
\]
On each row draw A uniformly from \([K,2K)\) and use
\[
 n_i=1+2Wq+S(A+iB),\qquad 0\le i<M .
\]
Retry if \((n_0,P)>1\), with 256 attempts per row. The step
\(SB=4W(q/Q)R^2\) makes the entire row constant modulo \(R^2\).
Every accepted label avoids all prime divisors through 75,800,000.

Two independent products agreed on P. It has 4,438,490 primes and
109,346,497 bits. The recorded certificate file gives Q, R, B of
2,127,559, 111,474,055 and 220,820,551 bits. For **any** permitted
q the bounds are
\[
 2^{111471745}<R<2^{111475905},\quad
 B<2^{220822402},\quad K>2^{221243920}.
\]
Thus \(MB<K/2^{18}\) even for \(M=2^{26}\). The labels are 5 modulo
8 and lie in \((X,3X)\), with 100,000,001 digits and \(n_i<q^3\).
The probability calculations below use a fresh q.

## Projecting all lifts of one local direction

The desired bit at i is the parity of positive coprime pairs
\(b=(x,y)\) with x odd and \(x^2+y^2=n_i\). Here y is even.
This gives exactly the [prime and prime-power marks](grid_affine_parity.md#prime-signal).

For each \(p\mid R\), list the points of squared norm \(n_0\bmod p\).
The number is \(p-\chi_4(p)\), where \(\chi_4(p)=(-1/p)\).
Indeed the sum of the quadratic character of \(x^2-n_0\) over x is
\(-1\), by counting the \(p-1\) ways to write
\((x-y)(x+y)=n_0\) modulo p. Pair opposite points, taking one
representative each. Lift that representative to the same squared
norm modulo \(p^2\) by correcting a nonzero coordinate by a multiple
of p. Take one such choice at each prime. This defines a class.
Let \(v_p\) be that lifted pair multiplied by the CRT projector for
\(p^2\) in modulus \(R^2\). Write \(v=\sum v_p\) and
\(v_\epsilon=\sum\epsilon_p v_p\) for the independent signs
\(\epsilon_p\in\{-1,1\}\).

Take the lattice of row vectors parallel to v modulo every p.
Writing \(v=(r,s)\bmod R,\ g=\gcd(r,R),\ D=R/g\), one basis is
\[
 (g,\,s(r/g)^{-1}\bmod D),\qquad (0,D).
\]
Use slope zero if \(D=1\). Reduce the basis by Gauss reduction and
orient the rows \(h_1,h_2\) to give a matrix H of determinant R.
The rows are the same for every sign choice. The key equivalence is
\[
 b=v_\epsilon\bmod R,\quad \|b\|^2=n_0\bmod R^2
 \quad\Longleftrightarrow\quad
 Hb=Hv_\epsilon\bmod R^2 .
\]
On the left, writing \(b=v_\epsilon+Ru\) gives
\(v_\epsilon\cdot u=0\bmod R\) because R is odd. Both rows then
annihilate u modulo R. Conversely, for any integer vector t with
\(t=Hv_\epsilon\bmod R^2\),
\[
             H^{-1}t=v_\epsilon+R\,\operatorname{adj}(H)z
\]
for an integer vector z. This is integral, and each column of the
adjugate is perpendicular to \(v_\epsilon\) modulo R. Its norm thus
has the correct residue. This works even if neither coordinate of v
is a unit modulo R.

## Joining two lists

Set \(L_j=\lfloor\sqrt{n_{M-1}\|h_j\|^2}\rfloor\). Split the primes
into equal halves up to one prime. In each half add the signed terms
\(Hv_p\bmod R^2\). For a right sum c, query left sums in the two
intervals \([-L_j-c_j,L_j-c_j]\bmod R^2\). Partition each periodic
axis into cells of \(2L_j+1\) consecutive residues with a possibly
shorter last cell. A query meets at most three cells per axis. Use
a dictionary as in the replay or sort the cells for binary searches.

Check both exact ranges before enumerating any translates by \(R^2\).
For a fixed first projection, each increment of the second by
\(R^2\) moves b by \(R(-h_{1,y},h_{1,x})\). Its squared norm is
quadratic in that increment. Completing the square gives at most
two index intervals with \(n_0\le\|b\|^2\le n_{M-1}\). This step
retains all valid translates even in very skewed rectangles.
Finally require positive x,y, x odd, the correct step, and
\(\gcd(x,y)=1\). Toggle the corresponding bit. Every b determines
its class, signs and both unwrapped projections uniquely.

## How many combinations are visited?

Put \(k=\omega(R)=4442649\) and
\(F=\prod_{p\mid R}(1-\chi_4(p)/p)\). With \(C(t)=t/\varphi(t)\),
we have \(1/6<1/C(R)\le F\le C(R)<6\).
There are \(RF/2^k\) classes. The total number of list entries per row is
\[
 \frac{RF}{2^k}\big(2^{\lfloor k/2\rfloor}+2^{\lceil k/2\rceil}\big),
 \qquad 2^{109250418}<\text{entries}<2^{109254585}.
\]
One larger half-list alone has \(2^{2221325}\) entries.

The following bound includes even the combinations rejected after
cell lookup. Each inspected sum admits some translates with
\(|t_j|\le3L_j\) since the cell intersects the permitted interval.
The two normalized rows have absolute inner product at most
\(1/2\) by reduction. Thus
\(\|H^{-1}t\|^2\le2\sum_j(t_j/\|h_j\|)^2\le36n_{M-1}<108X\).
Different inspected sign combinations map to different integer points.
The same disk bounds all actual translates of matched sums.

Condition on A modulo P and fix q. This determines the norm modulo R
and whether the row is accepted. In the disk, there are at most
\(RF(3\sqrt{108X}/R)^2\) points with the correct norm modulo R,
by counting lifts of each of the RF residue pairs in the enclosing
square. Increasing A by P changes \(n_0\) by \(R\cdot4W(q/Q)\),
whose multiplier is a unit modulo R. At least \(\lfloor K/P\rfloor>R\)
choices remain, so each point has probability at most \(2/R\)
of the right norm modulo \(R^2\).
The expected inspections and the expected unwrapped visits are each
bounded by \(2^{14}X/R^2<2^{109249334}\).

This gives a smaller exponent than \(X^{1/3}=2^{110730936.66\ldots}\)
for the list and candidate counts. The balance comes from
\(R^3\) near \(X2^{k/2}\). Arithmetic on the large integers, sorting,
generating the local tables and proof costs are additional. For example,
local point generation can scan each x modulo p once using the
known prime fields. The replay stores these tables only at reduced sizes.

## Probability with completed arithmetic

Use either one 79-bit [decoder](grid_affine_parity.md#computing-and-decoding-the-sum)
per row or a bitmap retaining one bit per label. On a successful
decode or a nonempty bitmap choose the first indicated position.
Use one independently drawn base for its
[order and discriminant certificate](grid_radial_order_tree.md).
A rejected proof permits trying the next row. With a fresh q and
independent rows given q, the following bounds include retries and
witness losses.

| Output per row | M | Rows | Lower bound per row before losses | Overall lower bound |
|---|---:|---:|---:|---:|
| 79 bits | 590,000 | 22 | 0.03118790 | 50.1953% |
| 8 MiB | 67,108,864 | 13 | 0.05512164 | 52.1494% |

For a good q use the [uniform first-moment estimate](grid_affine_depth.md#prime-count-on-one-attempt)
with small modulus \(4W\), as in the earlier parity calculation.
For the number Z of primes on an unconditioned row, put
\(a=C(W)/\log X\). Then
\[
 Ma(1-2^{-26})\le E Z\le Ma(1+2^{-58}).
\]
The acceptance probability J differs from \(1/C(P)\) by at most
\(P/K\) by complete periods. Here \(C(P)=5.52669757366805\ldots\).
Every rejected row has zero primes.

For a pair of positions the forbidden residues of A number zero
at primes dividing \(qW\), one at primes dividing P and two elsewhere.
All gap primes are below the wheel cutoff. The
[Selberg square and harmonic sum](grid_radial_common_density.md#correlation-between-two-scales)
with \(z=2^{110621850}\) give the following bound before acceptance.
\[
 E[Z(Z-1)]\le M(M-1)\left(
 \frac{2 C(qW)^2 C(P)}{\log^2 z}
 +\frac{z^2(1+\log z)^2}{K}\right).
\]
For the harmonic lower bound sum \(1/(uv)\) over \(uv\le z\)
with \((u,qWP)=(v,qW)=1\). Grouping by the radical of uv gives
the one-root factor \(1/(p-1)\) at primes in P. Restoring omitted
prime powers costs at most \(C(qW)^2 C(P)\). This gives the stated
estimate also when some factors of q are below z.

Divide all three moments by J. For the decoder use
\([1\le Z\le3]\ge (3Z-Z(Z-1))/4\). For the bitmap use
\(\Pr(Z>0)\ge(EZ)^2/E[Z^2]\) in the accepted law. Each label's K
possible values are distinct. The chance of any composite prime-power
mark is at most \(M(N+2)2^{(N+2)/3}/(KJ)\) per accepted row.
The inherited sampler loss, 256 rejected draws in any row, composite
marks and missed witnesses together cost less than \(2^{-52}\).
These success probabilities require completion of the entire search
and a valid proof. They supply no one-year probability.

## Experimental checks

On 70 small rows an independent exhaustive loop agreed at all 502
positions and all 445 primitive coordinate pairs. The projected lists
also agreed with explicitly expanding the signs on all 1,560 classes.

| Bits | Labels | Primes | Classes | Rectangular visits | After quadratic clipping | Grouped ms | FLINT ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 28 | 8 | 0 | 96 | 776 | 304 | 1.613 | 0.005 |
| 39 | 64 | 12 | 576 | 6,976 | 1,720 | 14.700 | 0.030 |
| 51 | 1,024 | 166 | 4,608 | 112,520 | 30,248 | 232.864 | 0.341 |
| 50 | 12 | 2 | 576 | 20,126,196 | 72,272 | 545.135 | 0.011 |

These are single-thread CPU times for the full parity generation
and separate direct prime checks. For the last case the decoder and
independent order checks then certified 907,679,374,856,101 and
908,821,054,795,501. The same parity generation took 6,311 ms
before adding the quadratic clipping.

For the sign join alone, each control plants one primitive point in
one class. Both algorithms build the same half lists. The reference
tests every pair of list entries. These are three-run medians.

| Signs | Label bits | List entries | Combinations inspected | Output pairs | Grouped ms | Reference ms |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 77 | 32 | 29 | 100 | 0.039 | 0.032 |
| 12 | 136 | 128 | 980 | 264 | 0.603 | 0.500 |
| 16 | 202 | 512 | 3,944 | 1,054 | 2.251 | 5.435 |
| 20 | 273 | 2,048 | 16,169 | 3,986 | 9.564 | 84.168 |

## Replay

Run here with either grid_affine_signs.py or grid_affine_sign_bounds.py.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_signs.py
~~~
