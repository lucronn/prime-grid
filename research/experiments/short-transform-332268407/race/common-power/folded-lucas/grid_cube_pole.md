# Computing the 64-class sums at the prize exponent

The group containing the target has **odd parity**. Of the two
64-class halves of the previously known 128-class group, the
one containing zero has parity one and its partner has parity
zero. Two solutions of the eigenvalue equations agreed on
9,145 coefficients. A separate calculation reproduced every
one of the 8,192 table entries.

[Full-resolution overlay](<../../../../../figures/Overlapping parity groups in Prime Grid.png>) ·
[Plot code](grid_cube_picture.py) · [8,192-bit answer table](grid_cube_classes.bits) ·
[Normalized eigenvalue](grid_cube_pole.bits) · [Reader](grid_cube_pole.py) ·
[Native solver](grid_cube_pole.cpp) · [Independent reader](grid_cube_verify.py) ·
[Cubic character proof](grid_cube_trace.md) · [Half-precision recovery](grid_cube_half.md)

The [companion table](grid_cube_axes.md) uses the same coefficients
to read the other axis of the [paired grid](grid_cube_cross.md).

## What a table entry says

Set \(m=166096419,\ e=2m+3=332192841\). For signed
\(z=1\bmod4,\ 3\nmid z,\ z^2<2^e\), write \(C=(z-1)/4\).
A hit means that the number of divisor pairs of \(2^e-z^2\)
is odd. This occurs at every prime and some values \(p t^2\)
with prime \(p\). Use the residue \(C\bmod 2^{28}\).

For a base \(A\) take all 64 classes \(A+i\bmod 2^{28}\) where
\(i\) selects any subset of the six bits **15, 16, 19, 20, 25, 26**.
The [depth reduction](grid_carry_depth.md) shows that their total
hit parity is bit \(A\bmod8192\) of the attached table, packed
least significant bit first. Every entry applies to the actual
exponent \(e\). The first 16 are
\[
                 1,1,0,1,0,1,1,0,\quad 0,0,1,1,1,0,0,1 .
\]

Choosing the six base bits zero partitions the \(2^{28}\) classes
into \(2^{22}\) disjoint groups. Each of the 8,192 offsets occurs
512 times. **4,042** offsets have parity one, so at least
**2,069,504** disjoint groups contain a hit. Each supplies a
distinct prime factor by the [uniqueness argument](grid_sphere_sections.md).
The earlier bound was 1,168,384. Both the size of the prime factor
and the square cofactor matter in a prize search.

The previous 128-class groups pair offsets \(A,A+4096\). Across
the first 4,096 offsets the counts for bit pairs 00, 01, 10, 11
were 1,059, 972, 1,060, 1,005. The XOR of the two halves exactly
reproduces four copies of the previous 1,024-position calculation.
An even half can contain multiple hits. In particular, this split
does not authorize discarding any of the 15,797,851 remaining
[trial candidates](grid_strip_lift.md). Both final target classes
are inside the single intermediate class \(C=0\bmod2^{28}\).

## One eigenvalue for the whole row

Let \(d=2n+1\) be an odd field degree. Write
\(V_d=\operatorname{tr}((MN)^d)\) for the
[cubic character series](grid_cube_trace.md). The
[successive spectral orders](grid_igusa_witt.md#exact-spectral-orders)
of \(MN\) are \(1,3,5,\ldots\). Call the first eigenvalue \(W U(W)\),
where \(U(0)=1\). At finite truncation each simple root has leading
coefficient one. Thus
\[
                   V_d=W^d U^d\bmod W^{3d}.
\]
One can pass to the limit at each fixed precision since positive
row indices cost at least their index in degree and the leading
normalized root is simple. From the cubic identity,
\[
  T_n^2=V_d+(1+\tau)V_d',\qquad
  [W^P]\tau T_n\mathcal E^k=[W^{2P}]\tau V_d\mathcal E^{2k}
\]
for \(P\) a power of two. The second expression reads the parity
at exponent \(\ell=-k\bmod P\) in the Artin–Hasse basis. More
explicitly \(\ell=-\log(1+4A)/4\) at offset \(A\) if
\(d\ge\log_2 P+2\). The multipliers start at degree one because
of \(\tau\). For \(2P\le3d\), it suffices to know \(U\bmod W^{2P-d}\).

At the reduced \(P=8192,n=3619,d=7239\), \(2P-d=9145\).
Equivalently at the original \(P=2^{28}\), the first
\(2(P-m)-1=204678073\) coefficients of \(U\) suffice for the
single zero class. The group of 64 requires only 9,145 because
the six high shifts fill the other missing bits. For any of the
[successive groups](grid_carry_depth.md#smallest-forced-odd-group-from-a-given-prefix)
of width parameter \(K\), the zero-offset parity equals the
same coefficient
\[
                 \boxed{\ [W^{2K-1}]\tau(W)U(W)^{1-2K}.\ }
\]
Indeed work at \(n=P-K,\ d=2P-2K+1\) with \(P=2^{28}\).
Then \(2P\le3d\), and \(U^{2P}=1\bmod W^{2P}\) by Frobenius.

## Computing the series without the full matrices

Use \(G(W,t)\) from the [Witt source](grid_igusa_witt.md#two-transfer-matrices)
and put \(H(W,t)=G(W,t/W)=\sum h_k(W)t^k\).
The bound on the order of \(g_k\) makes \(H\) integral. Its
zero-delay part is \(\mathcal E(t)\). All other factors are
\(\mathcal E(W^{2^s-j}t^j)\), of positive delay \(2^s-j\ge j\).
The individual entries of \(A=M,\ B=N/W\) are now
\[
             A_{ij}=W^i h_{2i-j},\qquad B_{ij}=W^i h_{2i+1-j}.
\]
Use zero entries at negative indices. With the right eigenvector
\(v_0=1,\ Y=Bv,\ A Y=U v\), write \(v(t)=\sum_i v_i t^i\)
and similarly for \(Y\). Then
\[
 Y_i=W^i[t^{2i+1}]Hv,\quad
 Uv_i=W^i[t^{2i}]H Y,\quad U=Y_0=h_1+v_1.
\]
At each power of \(W\), every \(i>0\) uses earlier coefficients.
The equation for \(Uv_i\) is triangular since \(U_0=1\).
The formula for \(U\) then finishes that degree. This solves the
right eigenvector equation exactly with a single forward sweep.

The check instead solves the **left** equations
\(L A=J,\ J B=U L,\ L_0=1\). In degree \(n\), compute
\(J\) by correlating \(\sum_i W^i L_i t^{2i}\) with \(H\),
and \(UL\) by correlating \(\sum_i W^i J_i t^{2i+1}\) with \(H\).
Keep nonnegative powers after multiplying by \(H(W,1/t)\).
The constant index of \(UL\) gives \(U\). Here \(L(0,t)=1+t\).
At degree \(n\) the largest required index is at most
\(n+1+\operatorname{bitlength}(n)\). For a source at \(i\le n/2\)
the output index is at most \(2i+1\le n+1\). Otherwise the
source comes from a degree below \(n/2\), and the induction bound
at \(n-i\) gives the claim. Reversing a row about degree
\(n+\text{padding}\) makes a correlation of delay \(r\) and
index \(j\) an ordinary shift by \(r+j\). Thus both checks can
share the binary multiplication kernel. They use different sparse
groupings and different eigenvector recurrences.

The implementation packs rows in 64-bit words. It multiplies by
the zero-delay series via carryless polynomial products and applies
the remaining sparse factors by shifted XORs. The table reader
recursively separates even and odd character exponents. The
independent reader uses the differential recurrence for \(\mathcal E\),
FLINT powering, a \(128\times64\) table of scalar products and the
powers of five modulo 32,768.

## Checks and limits

The right and left sweeps at precision 9,145 used 3.76 and 2.38
CPU seconds on single low-priority threads run sequentially.
At small precisions the direct matrix computation matched 25 trace
powers. The integer sphere recurrence agreed at 3,024 offsets.
All 1,024 previously known normalized moments matched. The
independent reader took 0.19 CPU seconds and found zero differences.

| Classes in a group | Required coefficients of \(U\) for this sweep |
|---:|---:|
| 128 | 953 |
| 64 | 9,145 |
| 32 | 74,681 |
| 4 | 3,351,481 |
| 1 | 204,678,073 |

This is a reduction in how much of the intermediate calculation
must be performed. The current right solver stores at least two
triangular bit arrays. At the single-class precision those alone
would take over 5.2 decimal petabytes. Even that class only asks
for a residue modulo \(2^{28}\). The final signed-label queries
require \(2^{166096393}\), where the one-eigenvalue precision
condition fails. The new counts give no end-to-end discovery time.

The two stored files are packed in increasing coefficient or
offset order with low bits first. Their SHA-256 digests, eigenvalue
then table, are

~~~text
c5bd971f7f6836edd687de905ce48a10bc2321d858d40d371e4653c301a1b7dd
f8585a8e952a08a8b9d2fd1ab2501b60f082e5f4774508898076376b0755d1c3
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_cube_pole.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_cube_verify.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_carry_depth.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib==3.11.2 --python 3.12 python -B -u grid_cube_picture.py
~~~
