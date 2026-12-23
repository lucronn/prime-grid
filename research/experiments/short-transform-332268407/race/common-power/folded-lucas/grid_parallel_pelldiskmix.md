# Combining the low scales by a binary butterfly

One layer of the normalized series can be computed with two shifts per
row, \(h2^{h-1}\) polynomial XORs and one even/odd split per row.
The literal interval expansion has \(3^h\) incidences. The butterfly
also gives a [reverse rule for individual prize labels](grid_parallel_pelldisklead.md).
At prize size, even the rank of the full table at the earlier cutoff
exceeds \(2^{166096301}\). The remaining task is to compute only the
requested entries. [Rank and coefficient proof](grid_parallel_pelldisklowrank.md)

## A basis without field division

Use the [scalar multipliers](grid_parallel_pelldisklowlog.md).
For a finite set S of scales, write
\[
 f_S=\sum_{j\in S}t^{4^j},\qquad
 R_0=f_S,\qquad R_{h+1}=\Lambda_0 R_h+B_h\Lambda_1 R_h .
\]
Here \(\Lambda_e\) takes the coefficients at \(2a+e\) to a.
For \(N=1+8\cdot2^h n\), the scale sum is
\([z^n](P_hR_h)(\Delta(z))\). In particular the
[prize progression](grid_parallel_pelldisk.md) admits this reading for
\(h\le330095653\). A different formula below uses higher levels.

The scalar tower satisfies
\[
 B_0=t+B_0^2,\qquad B_i=t^{2^{i-1}}B_{i-1}(1+B_i^2/t).
\]
The monomials \(\mathcal B_s=\prod_{i:s_i=1} B_i\), for
\(0\le s<2^h\), form a basis over \(k(t)\) for
\(k=\overline{\mathbf F}_2\). Indeed the multipliers satisfy at most
quadratic equations at each step. The recurrence, or the explicit
calculation below, expresses the scale-zero \(R_h\) in their field.
Its [exact degree](grid_parallel_pelldisklowlog.md#normalization-retains-the-degree)
is \(2^h\) for \(h\ge2\), and \(B_0\) has degree two.
Each successive quadratic must therefore be irreducible.
Write \(R_h=\sum_s C_s(t)\mathcal B_s\). Every \(C_s\) is a
polynomial, as the following calculation shows.

## Half powers and Gray indices

Let \(r^2=t\). Telescoping the scalar tower gives
\[
 \sqrt{B_i}=r^{2^i}\prod_{j=0}^i(1+B_j/r).
\]
For each mask s define I by \(s=g(I)=I\mathbin{\rm XOR}(I\gg1)\).
Thus bit \(I_j\) is the parity of all bits of s from j upwards.
Let d have precisely the bits of s absent in I. Pair the set bits of s
from the high end. For a pair \(a>b\), remove the common prefix
through b by \(\sqrt{B_a B_b}=B_b\sqrt{B_a/B_b}\). The surviving
interval is \(b<j\le a\). A final unpaired bit a contributes all
\(0\le j\le a\). The union is I, with d the lower endpoints.
Writing \(w(s)\) for popcount, this gives
\[
 \sqrt{t^a\mathcal B_s}
   =r^{a+s-2d}\mathcal B_d\prod_{j\in I}(1+B_j/r).
\]
The same letter a in this equation denotes the polynomial exponent.
A chosen subset \(T\subseteq I\) gives the output mask \(J=d+T\).
The r exponent is \(a+s-2d-w(T)\). Bitwise subtraction gives
\(s-2d=\lceil I/2\rceil\) and \(w(s)=2w(d)+(I\bmod2)\).
Since \(\lceil I/2\rceil\ge w(I)\), all exponents are nonnegative.

Shift input polynomial s left by \((I+w(s))/2\) and apply the matrix
\[
 M_h[J,s]=[\,J\mathbin{\rm AND}(\mathbin{\rm NOT}I)=d\,].
\]
Shift each result right by \(w(J)\). Even coefficients give the new
polynomial at J, odd coefficients the one at \(J+2^h\), both after
halving their indices. This is precisely the split
\(\sqrt{R_h}=(\Lambda_0 R_h)(t)+r(\Lambda_1 R_h)(t)\) in the
series field, followed by replacing the outer r by \(B_h\).
With \(A=2a+w(s)\) at input, the output weight satisfies
\[
                         \boxed{2A'=A+I.}
\]
A scale j needs no processing before level \(2j\), since its first
\(2j\) sections just halve an even power of t. Inject t at that level
in row zero. Add back any still-delayed powers in row zero at the
requested depth. This avoids materializing \(f_S\).

## Computing the matrix

At bit i, let c be the parity of the as yet unprocessed higher input
bits. If the current bit of s is c then \(I_i=0\), forcing output
bit c. Otherwise \(I_i=1\), permitting both outputs. Thus add the
block with bit \(1-c\) to the block with bit c and keep the former
block. Process bits from low to high so that c is still available.
Each stage makes \(2^{h-1}\) XORs. The matrix is invertible, and
its number of nonzeros is \(\sum_I2^{w(I)}=3^h\).

For the unweighted matrix the exact order is \(2^h\), with one
Jordan block. Specialize t to one and start with \(b_0^2+b_0=1\).
Over the preceding field at each i adjoin a root
\(b_i^2+b_i/b_{i-1}+1=0\). The absolute trace of \(b_0\) is one.
If the preceding absolute trace is one, the new quadratic after
scaling is \(y^2+y=b_{i-1}^2\), irreducible by the trace test.
The relative trace of \(b_i\) is \(1/b_{i-1}\), which has absolute
trace one since \(b_{i-1}\) and its inverse are conjugate.
The field after h levels has dimension \(2^h\) over the binary field.
In its monomial basis the same half-power calculation with \(r=1\)
identifies \(M_h\) with inverse Frobenius. The fixed subspace is
one-dimensional and the order is \(2^h\), proving the claim.
The actual recurrence includes the shifts and changes dimension.

A bound also applies to the polynomial width. For any finite S
containing zero, some occupied mask s at level \(h\ge2\) must have
its high bit set, by the degree result. Then \(I\ge2^{h-1}\), so
an input coefficient shifts to degree at least \(2^{h-2}\).
The invertible matrix preserves a nonzero vector there. Its output
has \(2a'+w(s')\ge2^{h-2}\), hence some next polynomial has
degree at least \(2^{h-3}-(h+1)/2\). This limits full rectangular
tables, independently of the [stronger rank bound](grid_parallel_pelldisklowrank.md).

## Measurements

The [replay](grid_parallel_pelldiskmix.py) checked every interval
entry, the order and the fixed subspace through dimension 512.
It assembled all scales injected before the indicated depth.
The times below are median CPU milliseconds over three runs.

| Depth | Occupied rows | Nonzero bits | Rank | Butterfly ms | Literal ms |
|---:|---:|---:|---:|---:|---:|
| 5 | 22 | 29 | 5 | 0.025 | 0.054 |
| 8 | 256 | 2,218 | 42 | 0.293 | 3.020 |
| 10 | 1,024 | 36,712 | 170 | 1.494 | 35.009 |
| 12 | 4,096 | 598,470 | 682 | 9.357 | — |
| 13 | 8,192 | 2,418,163 | 1,365 | 26.027 | — |

The resulting full polynomial tables matched at every tested literal
depth. The 23.4-fold improvement at depth ten covers this internal
operation. The full calculation below includes substituting all
multipliers, applying \(\Delta\), restoring \(P_h\) and selecting the
same labels as in the [direct scale products](grid_parallel_pelldiskprune.md).
The ordinary sieve remained fastest.

| B | K | Labels | h | Marks | Primes | Basis ms | Direct ms | Sieve ms |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 1 | 64 | 5 | 24 | 22 | 2.540 | 0.104 | 0.066 |
| 4,096 | 1 | 64 | 9 | 23 | 21 | 8.252 | 0.813 | 0.232 |
| 65,536 | 61,441 | 16 | 9 | 4 | 4 | 33.995 | 4.810 | 0.448 |

Every mark matched an independent circle count. Removing labels
with a square divisor recovered the FLINT primality flags. Those
checks are outside the timings.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmix.py
~~~
