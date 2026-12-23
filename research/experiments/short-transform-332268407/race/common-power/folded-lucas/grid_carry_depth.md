# How far a change in sphere depth can take the projector

Write \(f_{P,m}(A)\) for the parity on the [integer sphere](grid_sphere_tree.md)
at depth \(m\) with \(Z=(z-1)/4=A\bmod P\), where \(P\) is a power
of two. At depth \(166096419\), the first accessible projector in
the [carry window](grid_carry_window.md) is \(f_{2^{28},m}(0)\).
There is an exact reduction for **64 of these classes at a time**.
For every integer \(A\),
\[
 \boxed{\quad
 \bigoplus_{i\subseteq s} f_{2^{28},166096419}(A+i)
       =f_{8192,3619}(A\bmod8192),\qquad
 s=2^{15}+2^{16}+2^{19}+2^{20}+2^{25}+2^{26}.
 \quad}                                                        \tag{1}
\]
Here \(i\subseteq s\) means that each set bit of \(i\) occurs in \(s\).
The [cubic trace computation](grid_cube_pole.md) evaluated the right
side for all 8,192 offsets, finding 4,042 ones including offset zero.
For a partition into disjoint groups take \(A\) with all six of these
bits zero. Addition of \(i\) then sets just the prescribed bits.
Each of the 8,192 right-side offsets occurs for 512 such groups.

The exact threshold to force an odd group of at most 64 classes
from a prefix of normalized moments is **4,573 coefficients**.
A single class needs **102,339,037** in this model, and the
depth reduction returns to the original instance there.
[Replay](grid_carry_depth.py)

## Grouping by shifts

Let \(S_m(X)=\sum(1+X)^Z\) over the sphere words. Work over
\(\mathbf F_2\). The [period theorem](grid_sphere_sections.md)
gives order exactly \(m\) and
\[
 X^{-m-Q}S_{m+Q}=X^{-m}S_m\bmod X^Q
 \qquad(m\ge\lfloor Q/2\rfloor,\ Q\text{ a power of two}).
\]
Binary binomial coefficients give
\[
 f_{P,m}(A)=[X^{P-1}](1+X)^{-1-A}S_m .
\]
Suppose \(P/2\le m<P\). Start at \(d=P-1-m\), take \(s\) to be the
sum of any number of its highest set bits, and put
\[
 K=P-m-s,\qquad Q=\text{least power of two at least }K.
\]
Thus \(s=0\bmod Q\), since \(K-1\) consists of the remaining
low bits of \(d\). The sum of the shift multipliers is
\[
 \sum_{i\subseteq s}(1+X)^{-i}
          =X^s(1+X)^{-s}=X^s(1+O(X^Q)).
\]
At the target coefficient the error vanishes since \(m+s+Q\ge P\).
The normalized period theorem replaces \(X^s S_m\) by \(S_{m+s}\)
to the same precision. Therefore
\[
              \bigoplus_{i\subseteq s} f_{P,m}(A+i)=f_{P,P-K}(A).
                                                                    \tag{2}
\]

The same theorem replaces \(P,P-K\) on the right by \(2Q,2Q-K\)
since both depths are congruent modulo \(Q\) and are at least \(Q\).
Only the multiplier through degree \(K-1\) is used. In particular
the answer repeats with period \(Q\) in \(A\). The improvement from
\(2Q\) to \(Q\) in (1) uses the next result.

## A two-by-two determinant suffices for a sharper reduction

Take \(Q\ge2\) dyadic, \(n=Q-K\) with \(1\le K\le Q\), and
\(2n+1\ge\log_2 Q+2\). For any power of two \(P\ge Q\),
\[
 f_{P,P-K}(A)=f_{Q,n}(A\bmod Q)
                      \quad\text{if } K\le 2n+1.                 \tag{3}
\]
At \(Q=3n+2\), the first excess \(K=2n+2\) instead **flips every
class** when \(P>Q\).

Use the [filtered unit-root transfer](grid_igusa_witt.md).
Its series \(T_j(W)\) has order \(j\), and the two-by-two
Hankel determinant has exact order
\[
                v(T_jT_{j+2}+T_{j+1}^2)=4j+3 .
\]
Put \(U_j=T_{j+1}/(WT_j)\), a unit. The displayed identity gives
\(v(U_{j+1}+U_j)=2j+1\), so \(U_j\) tends to a unit \(U\) with
\(v(U_j+U)=2j+1\). For \(t=P-Q>0\),
\[
 \frac{T_{n+t}}{W^t T_n}
    =U^t\prod_{j=n}^{n+t-1} (U_j/U)
    =1+O(W^{\min(Q,2n+1)}).
\]
The first factor is one modulo \(W^Q\) by Frobenius, and the first
term of the product has the unique smallest error order \(2n+1\).
The error therefore has that exact order when \(2n+1<Q\).

Write \(X=\mathcal E(W)-1=W+\cdots\), with \(\mathcal E\) the binary
Artin–Hasse series. The series \(T_j(W(X))\) counts the same traces
in powers of \(1+X\) with index \(\ell=-\log(\alpha)/4\). At either
depth the trace \(z\) agrees with \(\alpha\) modulo four times the
relevant modulus. Thus class \(A\) is read at
\(-\log(1+4A)/4\) modulo that modulus. This transformation preserves
residues and commutes with reduction from \(P\) to \(Q\).
Since \(W(X)^t=X^t(1+O(X^Q))\), the ratio identity shifts the
coefficient extraction from \(P-1\) to \(Q-1\) when \(K\le2n+1\).
At \(K=2n+2\) the discrepancy starts exactly at \(X^{P-1}\),
contributing one for every shift. This proves (3) and its boundary.

For (1), \(K=4573,\ Q=8192,\ n=3619\) and \(2n+1=7239\).
Equation (2) followed by (3) proves the claim.

## Smallest forced odd group from a given prefix

Suppose only the moments
\[
 M_i=\sum_{A=0}^{P-1}\binom Ai f_{P,m}(A),\qquad 0\le i\le k
\]
are supplied, with \(m\le k<P=2^r\). Thus \(M_m=1\) and all
earlier moments are zero. Treat every completion of the remaining
binary moments as admissible. Then the smallest number of classes
whose sum is forced to be odd is exactly
\[
        2^{r-\max_{m\le j\le k}\operatorname{popcount}(j)} .       \tag{4}
\]
This follows even if the choice of group depends on all supplied bits.

For the lower bound, any forced group indicator lies in the span
of the supplied rows, since it annihilates their common kernel.
In a combination with odd answer the highest nonzero row \(j\)
must be at least \(m\). Each row \(\binom Aj\) is the monomial in
the bits of \(A\) selected by \(j\). A polynomial with highest
numeric mask \(j\) has support at least \(2^{r-\operatorname{popcount}(j)}\).
Indeed split at the top bit. If that bit is absent in \(j\), the
two halves are equal. If present, their XOR is a polynomial with
that bit stripped from its leading mask, and the support of the
two halves together is at least the support of their XOR. Induction
gives the bound.

For the upper bound, starting from \(m\) fill its lowest zero bits
in order until the next addition would exceed \(k\). This maximizes
the bit count on \([m,k]\). To gain \(b\) bits, the cheapest choice
uses the lowest \(b\) missing ones. If the highest changed bit is the
\(b\)-th missing one there is no room to drop any set bit. If higher,
even dropping every lower set bit costs more than the greedy increase.
Call the resulting index \(u\). For any exact assignment to the
bits of \(u\) all its indicator monomials are available. Among the
assignments that fix every bit of \(m\) to one, at least one has
odd response since their sum is \(M_m\). This attains (4).

The thresholds below use \(k=m+K-1\). At the threshold \(u=k\) and
the missing bits of \(u\) are exactly the shift bits \(s\) from (2).
The last column is the smaller depth used for the whole collection
of groups, with (3) applied when available.

| Classes per group | First prefix length \(K\) | Reduced modulus | Depth |
|---:|---:|---:|---:|
| 8,192 | 1 | 2 | 1 |
| 4,096 | 5 | 8 | 3 |
| 2,048 | 13 | 32 | 19 |
| 1,024 | 29 | 64 | 35 |
| 512 | 93 | 256 | 163 |
| 256 | 221 | 512 | 291 |
| 128 | 477 | 1,024 | 547 |
| 64 | 4,573 | 8,192 | 3,619 |
| 32 | 37,341 | 65,536 | 28,195 |
| 16 | 102,877 | 262,144 | 159,267 |
| 8 | 627,165 | 1,048,576 | 421,411 |
| 4 | 1,675,741 | 4,194,304 | 2,518,563 |
| 2 | 35,230,173 | 67,108,864 | 31,878,691 |
| 1 | 102,339,037 | 268,435,456 | 166,096,419 |

At the zero offset the 128-class group and its 64-class child
containing zero are both odd. The four-class
threshold occurs one term after the first uncovered **deficit**
of 1,675,740 in the [weighted carry analysis](grid_carry_window.md),
since the leading moment has deficit zero. A shorter prefix leaves
every individual class ambiguous. Flipping all \(P\) entries changes
only \(M_{P-1}\). A method asking directly for a non-prefix high
coefficient can use different information.

## Choosing a different depth

One sweep at \(Q=1024\) determines the entire rows at all depths
\(P-K\) for \(1\le K\le683\), using (3). Of these, 356 have
\(f_{P,P-K}(0)=1\). At \(P=2^{28}\), 42 of those depths have
prime \(D=2(P-K)+1\), including \(K=677\).
At \(P=2^{29}\), 28 have prime \(D\). For example take
\[
 K=681,\quad m=536870231,\quad D=1073740463,\quad E=D+2.
\]
The small row at depth 343 has 260 odd groups with even offset.
They repeat \(2^{19}\) times, giving 136,314,880 disjoint odd groups
with \(z=1\bmod8\). Each supplies a distinct prime factor in a
value \(2^E-z^2=p s^2\) by the
[uniqueness argument](grid_sphere_sections.md).
Because \(D\) is prime, the [class order](grid_sphere_order.md)
is either one or \(D\). Order one would give \(p=7\) and trace
\(3\) or \(-3\bmod8\), excluded here. The form bound at
\(p\le2^{56}\) is \(988204455<D\), so every such \(p\) exceeds
\(2^{56}\).

All but at most one group contain only candidate values above
\(10^{100000000}\). For \(|z|\le2^m\) the difference is at least
\(7\cdot2^{2m}\). Beyond that point consecutive absolute squares
differ by more than \(2^m>10^{100000000}\). The square cofactors
remain uncontrolled. These alternative depths give exact broad
groups while leaving the prize-size prime and the original
individual projector unresolved.

## Checks

The replay compares 165 lifted rows and three boundary flips,
and checks 764 group shifts at smaller depths. It independently
tests primality of the indicated degrees by trial division.
One low-priority thread used about 1.1 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_carry_depth.py
~~~
