# Lifting the signed cell from 27 to 81

For the [joint grid](grid_parallel_sqjointmarks.md) put
\(J=201326595,\ E=3^J\). Its signed class \(t=1\bmod 27\cdot2^{28}\)
contains an odd number of marks. Its three children at modulus
\(81\cdot2^{28}\) have **four possible odd parity patterns**.
Both immediate parent tables of all three coordinates, the complete
source t histogram at the higher precision, and the exchange symmetry
together still admit all four patterns in the modular walk. The
particular integer walk from the root picks one of them. Computing
that pattern remains open.

At a coarser binary precision I evaluated all three children at E.
Their pattern changes from 001 to 100 when transferring the
\(t=1\bmod16\) row from exponent 27 to E. At a different, much larger
exponent constructed below, I isolated three source primes whose
transfers guarantee a prime-times-square mark in each child.

[One-thread replay](grid_parallel_sqjointternary.py) · [Ternary walk](grid_parallel_sqphase.md) · [Elliptic trace check](grid_parallel_sqbranch.md)

## The fourth ternary digit

Use signed \(t,x,y=1\bmod3\) on \(t^2+x^2+y^2=2\cdot3^e\), with
\(t,x\) odd and y even. At depth \(m=(e-1)/2\) a mark records odd
representation parity at t. It means \(2\cdot3^e-t^2=p s^2\) for
a prime p and \(v_p(s)\) even. For e a power of three greater than
three, **every mark at \(t=1\bmod9\) has full class order \(2e\)**.
Indeed all lower orders come from the cubing map at \(d=e/3\).
Signing the resulting t to be one modulo three gives
\(t'=3^{d+1}u-2u^3=7\bmod9\), since \(u=1\bmod3\).
Thus none of the cells studied here require a cubing correction.

From depth two onward the ternary states modulo 81 lie on the
zero-norm cone of 729 triples with all coordinates one modulo three.
Let \(M_i\) act on its points by flipping coordinate i and then
applying \(3I-2\mathbf1\mathbf1^\top\). Work over the binary field.
Let \(M=\sum_i M_i\), let R scale by 28, and put \(P=R+R^2\).
R has order three and P projects onto the differences between lifts.
The complementary projection repeats the coarser t histogram at each
of the three lifts after summing out x and y.

The minimal polynomial f for M on the image of P has degree **307**.
The table gives all irreducible factors, with each root order taken
before including the multiplicity.

| Degree | Multiplicity | Root order | Number of factors |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 |
| 18 | 1 | 27 | 1 |
| 18 | 1 | 513 | 1 |
| 18 | 2 | 513 | 2 |
| 18 | 2 | 262,143 | 2 |
| 36 | 1 | 68,719,476,735 | 2 |
| 54 | 1 | 134,217,729 | 1 |

The replay fits f on 32 simultaneous probes, checks \(f(M)P=0\)
on all 729 columns, and verifies a nonzero action when removing
one copy of each irreducible factor. The exact period is
\(L=35,958,565,713,216,510\). The replay verifies
\(X^L=1\bmod f\) and failure at \(L/q\) for each prime \(q\mid L\).
Since \(81\mid L\) and \(v_3(E-27)=3\), full return on P fails.

## Computing the change in the physical cells

Take \(B\le28\), \(D=2^{B-1}\), \(\Delta=(E-27)/2\). Then \(D\mid\Delta\).
Let T be the joint branch sum at binary width B, using the same affine
substitutions on the binary variables as in the joint grid. Its part
preserving total degree is \(M\otimes I\). Since P commutes with T,
\(f(T)\) raises degree by at least one on the projected space. Thus
\(f(T)^D P=0\) when discarding total degrees at least D. In characteristic
two the change on this space is
\[
   (T^\Delta+I)P = w(T^D)P,\qquad
   w(X)=(X^{\Delta/D}\bmod f)+1 .
\]
The exponent of X need only be read modulo L using
\(3^J\bmod2DL\). At B=28 the correction w has **150 terms** and
degree 305. The largest required depth increment in this expression
is 40,936,407,040. The lower levels already repeat by the joint grid
period, so the projected change gives the entire t change after
summing out x and y.

At B=4 the replay computes the actual starting distribution at
depth 13 by the three branches, then uses this formula. Each bit
string below lists the signed t residues **1, 28, 55 modulo 81**, in
that order.

| t modulo 16 | At e=27 | At E |
|---:|:---:|:---:|
| 1 | 001 | 100 |
| 3 | 101 | 000 |
| 5 | 111 | 001 |
| 7 | 100 | 111 |
| 9 | 010 | 100 |
| 11 | 100 | 010 |
| 13 | 110 | 000 |
| 15 | 011 | 110 |
| All | 100 | 010 |

The row at 7 rules out a permutation of the three child bits.
The [elliptic calculation](grid_parallel_sqbranch.md) independently
reproduced both totals, using the period reduction to exponent
\(E\bmod 2L=63,263,425,174,496,847\) for the second total.

## Two undetermined bits at the target cell

Work on modular triples at exponent 27 with each coordinate
known modulo \(2^{28}\) and 81. For every odd binary t choose y=2
and the single 2-adic root \(x(t)=1\bmod4\) of
\[
                    x(t)^2=2\cdot3^{27}-4-t^2 .
\]
The right side is one modulo eight. Since \(x(t)+x(u)=2\bmod4\),
subtracting the equations gives
\[
  v_2(x(t)-x(u))\ \ge\ v_2(t-u),
\]
with equality when \(t=u\bmod4\). This makes the construction
well-defined at each finite binary precision.

Hold the ternary triple fixed at one of the three directions below,
written as \((t,x,y)\bmod81\). These choices obey the norm condition
and agree modulo 27. They lift to the exact 3-adic norm by adjusting y
since its derivative is a unit. Combine with every binary point above
by CRT. Add the exchanged copy \(t\leftrightarrow x\) of the resulting
family, reducing multiplicities modulo two. Denote these three
symmetric distributions by \(F_i\).

For **every** word of length \(\Delta\), the first row of its integer
matrix has a odd and b,c even because all branches reduce to the
identity modulo two. Its binary output \(at+bx(t)+2c\) is an isometry
on odd t and hence a bijection at finite precision. Exactly one point
hits \(t'=1\bmod2^{28}\). The exchanged copy gives
\(ax(t)+bt+2c\), an isometry on each odd class modulo four.
The two classes map onto the same class modulo four, since \(2b=0\bmod4\).
Their outputs therefore cancel in pairs, with identical ternary
coordinates for that word. This argument applies also to the empty word.

Consequently the target binary reading on each \(F_i\) is just the
ternary action on its one starting direction. Evaluating w at B=1
gives the following outputs, also checked by the full joint calculation
at B=4.

| Distribution | Starting ternary direction | Source children | Target children |
|---|---|:---:|:---:|
| \(F_1\) | (1, 1, 22) | 100 | 001 |
| \(F_2\) | (1, 28, 76) | 100 | 100 |
| \(F_3\) | (1, 55, 49) | 100 | 111 |

Add \(F_1+F_2\), \(F_1+F_3\), or both to the true starting table.
These corrections have all the following properties.

* The full source t histogram at \(81\cdot2^{28}\) is unchanged.
  The three \(F_i\) have identical t histograms by the empty word.
* The full triple table at \(27\cdot2^{28}\) is unchanged because the
  ternary directions agree modulo 27. At \(81\cdot2^{27}\) each
  \(F_i\) vanishes individually by pairing t with \(t+2^{27}\).
  These equalities propagate to every subsequent depth.
* Each correction is exchange symmetric, has zero diagonal, and
  preserves the y histogram. These properties persist as the branch
  sum commutes with exchange and a correction is a sum of exchanged pairs.

The target child vector changes by 101 or 110, spanning all even
differences. The coarser reading is odd, so all four odd refinements
occur among the resulting modular distributions. This explicitly
locates information lost by using the two parent tables, the t
histogram and the fixed-point identities. The alternate distributions
need not arise from the depth-13 integer tree. Evaluating the
correction on that particular tree remains the unresolved step.

## A separate exponent that permits all three transfers

Put \(J'=4+8721\cdot2^{59},\ E'=3^{J'}\). Modular powering gives
\[
 E'=81\bmod L2^{60},\qquad E'=81\bmod126\cdot2^{59}.
\]
The first equality gives full return on the projected space at B=60
by \(f(T)^{2^{59}}P=0\). The second returns the lower levels.
Thus every signed t histogram at \(81\cdot2^{60}\) transfers from
exponent 81. The modulus exceeds \(2\sqrt{2\cdot3^{81}}\), separating
each source label. For \(t=1+2^{28}k\) FLINT proved primality of
each exact source value.

| k | t modulo 81 | \(2\cdot3^{81}-t^2\) |
|---:|---:|---:|
| 6,156 | 1 | 886852976486072809177704245019516008837 |
| 3,672 | 28 | 886852976486074568301877210966398794117 |
| 3,051 | 55 | 886852976486074869141107340550283655557 |

At this **different exponent** each of the three children therefore
contains a full-order prime-times-square mark. The primes are distinct
by the [ideal-class argument](grid_parallel_sqfamily.md).
For \(k_0=4\cdot10^{21}\), a prime \(p\le10^{k_0}\) would give
\(X=\sqrt{4p/3}<2\cdot3^{11k_0/10}\) since \(10^5<3^{11}\).
Then \(1+\log X<2k_0\), so
\(h(-4p)\le X(1+\log X)<2\cdot3^{J'}\) using \(2k_0<3^{50}\).
This contradicts the class order. The size bound concerns the
guaranteed underlying primes at \(E'\). Their values remain unknown.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointternary.py
~~~
