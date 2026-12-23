# The screened 42-bit reading as a function of one start

Even one residue of the [two-bucket calculation](grid_affine_two_buckets.md#which-aggregate)
has two-block matrix rank greater than **\(2^{4104652}\)** over
\(\mathbf F_{127}\) in the setting below. This is after summing all
positions and applying the actual survivor packing. The sieve bitmap
can be given in advance. For the 32,768-position version, even
restricting the aggregate to inputs with at most one marked position
gives a rank greater than **\(2^{4071887}\)** for a suitable stride.

The rank rules out a small explicit linear digit recurrence or a
low-degree rational generating function for the exact reading. It
also bounds multivariate rational diagonals in characteristic 127.
The result bounds worst-case dimension. Runtime for general
algorithms and accuracy on typical inputs remain open.

[Segmented sieve, interval checks and explicit minors](grid_affine_trace_read.py)

## What the input and output are

Use any of the three [grid sizes](grid_affine_two_buckets.md).
Let L be its line length, g the number of survivors per group,
\(N=332192810,\ X=2^N,\ S=1241560320q,\ K=\lceil X/S\rceil\),
and \(n(A)=r+SA\) with the original affine offset. Fix q satisfying
the [simultaneous prime bounds](grid_affine_depth.md#prime-count-on-one-attempt).
This costs less than \(2^{-53}\) in probability under the prescribed
fresh product draw. Fix **any** last stride
\(1\le B\le K/(2^{18}L)\). The last line starts at A and uses
\(n(A+iB)\), \(0\le i<L\). Only A varies in the final rank matrix.

Use the scalar obtained by reducing the packed answer modulo 127.
It is the constant coordinate of the first field moment. A surviving
position contributes its group number modulo 127 times its root
count modulo 127. The count is one for a mark and zero otherwise.
Write \(f(A)\) for the count after the screen, taking zero for
discarded positions.

Choose either digit split
\[
 A=Ch+c,\quad 0\le c<C,\qquad
 C=127^{15828722}\ \text{or}\ C=2^{110621950}.
\]
For each split there exist fixed other lines and a fixed bitmap of
the entire sieve such that the matrix of scalar answers, indexed by
h and c, has rank greater than \(2^{4104652}\). This holds on a
rectangle of valid inputs with that bitmap, without overflow.
The two splits may use different rectangles. The proof adapts the
[prime diagonal argument](grid_affine_rank.md) to the actual
screened moment.

## Cancelling arbitrary interior marks

Keep the last line free. In the preceding lines toggle g lines from
completely discarded to completely surviving. Let \(P_0\)
be the product of primes in \((19,2^{22}]\). Take stride
\(P_0\) and a start giving \(n(A)=0\) or \(1\bmod P_0\), respectively.
Both the start interval and stride limit exceed \(P_0\).
The other preceding lines can be fixed arbitrarily with room for
\((g+1)L\) survivors. For instance, 60 full lines plus the toggle
and last line fit in all three capacity limits.

Denote the two scalar readings by \(F_0(A),F_1(A)\). The toggle adds
gL survivors before the last line. Every surviving group number in
the last line therefore increases by L, including across base-127
carries. All prefix contributions are constant in A. Thus
\[
 F_1(A)-F_0(A)=b+L\sum_{i=0}^{L-1}f(A+iB).
\]
For \(K\le A<2K-B\) this gives
\[
 \frac{F_1(A)-F_0(A)-F_1(A+B)+F_0(A+B)}{L}
      = f(A)-f(A+LB).                                             \tag{1}
\]
The division is valid since L is a power of two. This linear identity
uses only the returned readings. It imposes no requirement to output
the flags or to store them individually.

## Moduli and columns

Use as tags all primes \(2^{22}<p_j\le75700000\) outside residue one
modulo 256. Divisibility by a tag kills the root count. The segmented
sieve gives the following integer bounds.

| Set | Number of primes | Sum of bit lengths |
|---|---:|---:|
| Screen above 19 | 295,939 | 6,180,279 |
| Tags | 4,104,682 | 104,397,285 |

Write \(t=4104682,\ P=\prod_j p_j\). Choose another unsplit prime
\(\ell\in(2^{28},2^{29}]\) not dividing B, avoiding the one possible
[exceptional conductor](grid_radial_smooth_pnt.md) at \(1241560320\ell\).
The [theta estimate](grid_reciprocal_flat.md#smallest-sufficient-primorial)
gives more than 13,348,837 primes in this interval. At most \(2^{20}\)
are one modulo 256 and fewer than \(N/28\) divide B. At most one
choice creates an exceptional multiple since the common wheel is
below 25878772920. Also
\(1241560320\ell<9699690\cdot2^{36}<2^{60}\), within the simultaneous
estimate including q.

Put \(T=P_0P\ell\). For both splits
\[
 K>2^{221243915},\qquad C/T>2^{44000},\qquad K/(CT)>2^{44000}.
\]
Restrict h to the complete blocks \([Ch,C(h+1))\) inside
\([K,2K-B)\). Their total length is at least
\(K-B-2C>K(1-2^{-32})\).

Choose a uniform residue z modulo T, a uniform integer
\(0\le k<\lfloor C/T\rfloor\), and for every tag an independent
uniform nonzero multiple \(d_j\) of \(T/p_j\) modulo T. Independently
choose \(h_0\) uniformly modulo \(P_0\). For each binary word u of
length t set
\[
 c_u=kT+\left(z+\sum_j u_j d_j\bmod T\right).
\]
The columns are distinct. For any one u, \(c_u\) is uniform on the
complete low periods, independently of all increments. All columns
agree modulo \(P_0\ell\). Use only rows \(h=h_0\bmod P_0\). This fixes
\(A\bmod P_0\) on every crossing, so the sieve masks at A and at
\(A+B\) are each fixed. In particular the proof works for the
base-127 split even though \(127\mid P_0\). It never inverts C
modulo \(P_0\).

## A diagonal with exponentially many entries

For a given u, look for a row h with \(A_u=Ch+c_u\) satisfying
\[
 \begin{split}
 n(A_u)&\text{ prime},\qquad n(A_u+LB)=0\bmod\ell,\\
 n(A_u)&=(2u_j-1)S d_j\bmod p_j\quad\text{for every j}.
 \end{split}
\]
The first line selects primes in a single reduced class modulo
\(S\ell\), since \(\ell\nmid SLB\). Write
\(a=(9699690/\varphi(9699690))/\log X\).
Before imposing the row residue or the tags, the simultaneous prime
estimate over the complete blocks gives at least
\(0.99Ka/(\ell-1)\) choices. Omitting the incomplete low periods
costs at most \(KT/C\). Averaging over the low column and \(h_0\)
therefore gives at least \(Ka/(2C\ell P_0)\) expected rows. For
each such prime the tag requirements have probability
\(1/\varphi(P)\ge1/P\), by independence of the increments from its
column. The expected row count is at least \(Ka/(2CT)\).

For fixed draws the tag, endpoint and row conditions specify one
residue of h modulo T. The upper count is \(K/(CT)+1\le2K/(CT)\).
Thus each u has probability at least \(a/4\) of a usable row. Some
single draw has at least \(2^t a/4\) usable columns.

Take one usable row per such column. For a different column v with
\(v_j\ne u_j\), the crossed label in row u is divisible by \(p_j\)
because \(2u_j-1+v_j-u_j=0\). The rows must be distinct. Every
crossed shifted endpoint is divisible by \(\ell\). Consequently
the right side of (1) is exactly an identity matrix.

Let R bound the ranks of the actual scalar readings for each fixed
prefix and bitmap. On the left of (1) each unshifted reading has rank
at most R. Adding B produces at most two possible carries from the low
block. On each set of columns with the same carry, the shifted matrix
is a submatrix of one reading at the shifted bitmap. Its rank is at
most R, so each shifted reading costs at most \(2R\). Therefore
\[
             6R\ge2^t a/4,\qquad R>2^{4104652}.
\]

## Even with at most one mark

For this version choose the last stride after constructing the
rectangle. Reserve \(L-1\) of the unsplit tags as guards
\(s_1,\ldots,s_{L-1}\), with product G. Omit the auxiliary prime
and shifted endpoint. Use \(T=P_0G\prod p_j\) over the remaining
tags, and choose \(h_0\) modulo \(P_0G\). The same averaging proof,
using prime labels modulo S alone, gives at least
\(2^{t-L+1}a/4\) usable columns. Throughout the rectangle the
unshifted label has a common residue w modulo \(P_0G\). It is a
unit there because the diagonal is prime.

Choose the positive stride B by CRT with
\[
 B=0\bmod P_0,\qquad B=-w(Si)^{-1}\bmod s_i\quad(1\le i<L).
\]
The inverses exist since \(s_i>L\), and \(P_0G\) fits in the stride
range. Every position survives the ordinary screen. At positive i
the guard forces a zero root count. At index zero only the diagonal
has a mark.

Use 60 completely surviving prefix lines on which every label is
divisible by \(s_1\). Take stride \(P_0s_1\) and starts one modulo
\(P_0\) and zero modulo \(s_1\) in label coordinates. Discard every
position in the remaining prefix lines via the earlier construction.
Thus every crossing has at most one mark. The scalar answer equals
the identity times \(60L/g+1\bmod127\), nonzero in all three cases.
Since \(a/4>2^{-28}\), the rank exceeds \(2^{4071887}\) at length
32,768 and \(2^{3973583}\) at length 131,072. These are bounds for
the exact reading. The location of a possible mark in this particular
rectangle is already fixed.

## Consequences for computation in characteristic 127

A sum of d products of a high-block function and a low-block function
has rank at most d. A linear digit algorithm with d state coordinates
and linear readout has this factorization by splitting the matrix
product at the block boundary. A deterministic digit automaton with
d states can use one-hot vectors, in either digit order with fixed
length. The count bounds the size of explicit state tables. A compact
description may represent many states with a shorter string.

For a fixed sieve bitmap, suppose the scalar output is the diagonal
coefficient \([x_1^A\cdots x_s^A]P/Q\) over \(\mathbf F_{127}\),
with \(Q(0)\ne0\). Write \(d_i=\max(\deg_i P,\deg_i Q)\). Let
\(\Lambda_j\) retain coefficients with every exponent congruent to
j modulo 127 and divide the adjusted exponents by 127. Then
\[
 \Lambda_j(P/Q)=\Lambda_j(PQ^{126})/Q
\]
by \(Q(x)^{127}=Q(x^{127})\). The numerator stays within the
same partial degree bounds. Reading the digits of A from the low
end, these maps are linear on at most \(\prod_i(d_i+1)\) coordinates.
Hence this product must exceed \(2^{4104652}\) for some context.
The univariate case includes ordinary rational series. A fixed
homogeneous recurrence of order d valid on the whole start interval
likewise has rank at most d, by applying its state transition in
two powers at the split. The argument permits a different formula
for each fixed bitmap, with the coefficient or transition indexed
by the original start A.

## Small checks

The replay uses \(n(A)=257+768A,\ X=2^{40}\), trial primes through
five and \(C=127^2\). On four rows and columns both low-block carries
occur at stride 512. Each of the two shifted grids has the same
screen mask at every crossing. The prefix shifts the group numbers
from 125 and 126 to 133 and 134, crossing the base-127 carry.
Using the actual packing function yielded 14 distinct readings and
the identity in (1). With length two and stride 40, the guard 13
gave the promised minor \(31I_4\). A direct sieve through the square
root checked support, and FLINT verified all prime diagonals.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_trace_read.py
~~~
