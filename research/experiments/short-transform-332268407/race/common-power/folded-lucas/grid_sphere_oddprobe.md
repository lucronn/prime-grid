# A second sphere tree recovers all 91 withheld marks

Combining new rows modulo five and fifteen with the earlier tables
determined all **91 divisor-pair parities** just above
[Prime Grid](<../../../../../../Explore Prime Grid.html>).
All 91 entered the linear system as unknown bits. The calculation
predicted 16 ones. Checking just the ones for square factors left
**14 primes**. Direct factorization and FLINT confirmed every answer.
This reuses the [previously studied edge](grid_sphere_tracegroup.md).
The earlier reconstruction screened it with trial primes through 193.
[Executable replay](grid_sphere_oddprobe.py)

At the 100-million-digit exponent, a joint table modulo 105 raises
the [earlier system's](grid_sphere_holdout.md) rank on the surviving
candidate columns from **5 to 35**. There are 38 different columns,
and the smallest group still contains **244,508** candidates. The
actual tables include traces outside the candidate strip. Even
granting their contributions, none of these groups gives an
individual decision.

## A different quadratic form

Write \(E=2m+3,\ N=2^E-t^2>0\). Choose the signed odd representative
\(t=1\bmod4\). Mark it if \(\tau(N)/2\) is odd, with \(\tau\) the
positive divisor count. Since \(N=7\bmod8\), a mark means
\(N=p c^2\) where p is prime and \(v_p(c)\) is even.

For \(N=2,3\bmod5\), the parity of the number of positive solutions
of \(x^2+5y^2=2N\) equals the mark. This includes multiples of three
among the traces. To prove it, work in \(\mathbf Z[\sqrt{-5}]\).
Its discriminant is \(-20\) and the Minkowski bound
\(2\sqrt{20}/\pi<3\) leaves just the unit ideal and the single
ramified prime over two to represent ideal classes. The latter is
nonprincipal since no element has norm two. Every ideal of norm N
is nonprincipal because \(N=3\bmod4\) cannot be an element norm.
Multiplication by the ideal over two therefore bijects the ideals
of norm N with principal ideals of norm \(2N\). There are only the
units \(\pm1\) and neither coordinate can vanish. Each positive
pair accounts for two principal ideals related by conjugation.

If all inert-prime exponents are even, the ideal count is
\(\prod_{p\ {\rm split}}(v_p(N)+1)\). It differs from the
divisor count by odd factors only. An odd inert exponent gives no
ideals, and a mark would require its prime \(p\) to satisfy
\(p=7\bmod8,\ (p\mid5)=-1\). Then \((-5\mid p)=+1\), a contradiction.
No power of five divides N, since two is a nonsquare modulo five
and E is odd. For the other two possible residues \(N=1,4\bmod5\)
there are no solutions, by \(x^2=2N\bmod5\).

## Two branches and a unique inverse

All coordinates are odd by the equation modulo eight. Choose their
signs independently to give 1 modulo four. Start from \((-3,1,1)\)
and for each \(s=\pm1\) take
\[
 (x',y',t')=\tfrac12
    (-3sx-5sy-2t,\ sx-sy-2t,\ sx-5sy+2t).
\]
These steps multiply \(x^2+5y^2+2t^2\) by four, giving
\(2^{2m+4}\) at depth m. The input equation modulo 16 implies
\(x-y=4\bmod8\), so all three outputs are 1 modulo four.
The start is the unique normalized solution of norm 16.

Given a normalized output \((X,Y,Z)\) at any positive depth, use
\[
 sx=(-3X+5Y+2Z)/8,\qquad sy=(-X-Y-2Z)/8,\qquad
 t=(-X-5Y+2Z)/8 .
\]
Put \(X=Y+4u,\ Z=Y+4v\), so u is odd. Divide the norm equation
by eight and reduce modulo eight to get
\(Y^2+uY+2u^2+2vY+4v^2=0\bmod8\). It gives
\(u=-3Y-2v-4v^2\bmod8\). Thus
\(t=(-Y-u+2v)/2=1\bmod4\), \(sy=t-2v\) is odd and
\(sx-sy=Y-u+2v=0\bmod4\). Exactly one s gives both required signs.
This proves that every normalized solution occurs once.

## Repeating signed rows

Let \(z=2^{-m}t\bmod p\) and \(C=(t-1)/4\). We use the following
tables of mark parities. In each, only \(z=0,1,4\bmod5\) enters,
since \(4^{-m}N=8-z^2\bmod5\).

| Odd modulus p | Columns \(C\bmod P\) | Repeats after depth increment | From depth |
|---:|---:|---:|---:|
| 5 | 8 | 4 | 8 |
| 15 | 4 | 4 | 8 |
| 15 | 8 | 8 | 16 |

A finite-state calculation proves these periods. Carry the normalized
triple \(2^{-m}(x,y,t)\bmod15\) using the branch numerators divided
by four. Also carry the original \(y,t\bmod32\). For a fixed choice
of representatives Y and Z of those residues compute the unique
\(X=1\bmod4\) modulo 64 with
\[
                 X^2=2^{2m+4}-5Y^2-2Z^2\bmod128.
\]
Changing Y by 32 changes X by 32 modulo 64, since Y is odd.
Changing Z by 32 leaves X fixed. Consequently the next two
coordinates modulo 32 are independent of the representatives.
The low-bit update is stationary from depth two.

Toggle each reached state, keeping just those of odd multiplicity.
The replay compares the **entire state** at depths 18 and 66
for equality. By determinism this proves repetition for all later
depths. It projects to the three tables and checks the displayed
shorter periods over the transient and one full cycle. Direct
divisor counts checked 5,791 labels through depth 11 against both
the literal tree and its modular projections.

## Viewer reconstruction before testing any edge label

For \(E=29\), all positive odd \(|t|\le181\) give values above
536,838,145 and are withheld. Use visible labels to build the
tables, counting primes from the viewer on both halves and adding
marks detected by divisor counts on the visible composites.

| E | Visible labels used | Composite marks added |
|---:|---:|---:|
| 13 | 45 | 2 |
| 21 | 724 | 22 |
| 29 | 11,494 | 216 |

The complete and split tables transfer from 13 by the
[dyadic repetition proof](grid_sphere_tracegroup.md).
The [three rows modulo seven](grid_record_level7_rotation.md)
and both new tables transfer from 21. The
[signed bit at three](grid_sphere_traceodd.md) for \(t=-1\bmod3\)
is zero on the whole sphere at 21 and 29. XOR with the visible
part at 29 gives one right-hand side per row on the 91 hidden
marks. Each column is determined from its trace alone.

| Cumulative equations | Rank | Individual marks fixed |
|---|---:|---:|
| Complete, split and three rows modulo seven | 68 | 25 |
| Add the signed bit modulo three | 69 | 25 |
| Add the new 5-by-8 table | 87 | 67 |
| Add the new 15-by-4 table | 91 | 91 |

Every prime is marked. For the 16 predicted marks check only for
a square divisor \(q^2\) with \(q\le\sqrt{N/7}\). The two exceptions
are \(536869823=7^2\cdot10956527\) and
\(536869231=17^2\cdot1857679\). All remaining marks are prime.

## Joint rows and exact orders

For \(E=332192841,\ D=E-2=11\cdot2389\cdot12641\) use
\(m=(D-1)/2\). Besides the 15-by-8 table, carry only
\(2^{-m}(x,y,t)\bmod105\) without any binary columns. There are
10,080 reachable triples and the orbit of the initial parity vector
under the binary update has recurrence of degree 204. The
[elimination routine](grid_sphere_traceodd.py) constructs the
first linear dependence on all coordinates. Its polynomial
in hexadecimal, least significant bit for the constant term, is
~~~text
1414115111454445100011101111114041041100504401110500
~~~
Reducing \(X^m\) by this polynomial gives the entire 105-row answer.

Remove proper ideal orders as in the
[level-seven calculation](grid_record_level7_order.md). For each
\(k\mid D\) take the marks at degree \(d=D/k\). Raise their
traces by \(V_0=2,\ V_1=t,\ V_{i+2}=t V_{i+1}-2^d V_i\).
Use \(V_k\) with the sign giving 1 modulo four, then renormalize
at the final depth. This computation only needs \(t\bmod4Pp\).
At degree one it uses the single label 7. No degree prime divisor
is 7 modulo eight, so none can equal the marked prime core.
Consequently powering preserves its exponent in the square part.
It also preserves the nonsquare test modulo five, since
\(4\cdot2^D-V_k^2=(4\cdot2^d-t^2)U_k^2\) and both complements
are nonzero modulo five. By uniqueness of the signed trace for
each core prime, XOR over these eight divisors retains exactly
order D. Direct checks at six reduced degrees, including 25,
removed lower orders by matching the actual prime cores.

For each table the bit position is \(Pz+(C\bmod P)\). The raw
and the exact-order words are

| \(p,P\) | Raw | Exact order |
|---|---|---|
| 15, 8 | 55000055430e00004755430000435f | df0000dd1dec0000d2f8b7000017bd |
| 105, 1 | 84c0200040000210000000000 | 1280252804008826198e2314062 |

Among rows populated by the [current trial survivors](grid_sphere_orbitsigns.md),
the 15-by-8 table has odd exact-order parity at column zero in rows
1, 4, 10, 11, 14. They cover 6,135,238 survivors. The 105-row table
has odd exact-order parity in rows
5, 14, 16, 25, 31, 35, 40, 46, 49, 59, 70, 79, 86, 89, 101.
They cover 3,680,205 survivors. Each of these fifteen disjoint groups
forces a different prime above \(2^{53}\) somewhere in the whole
sphere by the [class-number bound](grid_sphere_order.md). Their
sizes, positions and square multipliers remain unknown.

On the 12,266,645 surviving columns, all C values are zero at this
precision. Grouping them modulo 105 and appending the earlier
indicators gives rank 35, with 38 distinct columns of multiplicities
244,508 through 981,675. A pair of equal columns can be flipped
together in an arbitrary-bit model. Also, one would need to account
for the other traces in these full-sphere totals before using them
as actual candidate equations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_oddprobe.py
~~~
