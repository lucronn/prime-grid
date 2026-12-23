# Affine lattice lifts of a single quadratic target

Fix **any individual j** in the [quadratic family](grid_parallel_pelldiskmidnine.md).
At the 221,461,868-bit congruence cut, more than five sevenths of
the \(2^{110730933}\) affine bands below contain points. Fewer than
a \(2^{-12303293}\) fraction of the bands contain two points with the
same exact carry. Even after all such pairs cancel, the binary matrix
of bands against higher carries has rank above \(2^{90625658}\).

These bounds concern keeping the full continuation of one congruence.
Reading one final carry, discarding other carries early by size, or
summing different bands implicitly could cost less.
[Replay](grid_parallel_pelldiskmidliftgeom.py) ·
[Cyclic tests](grid_parallel_pelldiskmidwrap.md)

## Changing the lattice

Use \(q=166096406,\ Q=2^q,\ U=Q/64\) and the
[rectangle](grid_parallel_pelldiskmidpowers.md#a-single-rectangle-and-its-weights)
\[
 g(u)=16u^2+11u,\quad h(v)=2v^2+v,\quad
 -U\le u<U,\quad -4U\le v<4U,\quad I=(N_j-129)/64.
\]
Both g and h permute residues modulo each power of two, since
differences factor as the argument difference times an odd number.

Suppose \(g+h\) is affine modulo \(2^k\) on an entire translate of
an integral lattice before intersecting the rectangle. For any
lattice vector \((a,b)\), the second difference is
\(32a^2+4b^2\). The two valuations have opposite parity. Thus
\[
 v_2(a)\ge\lceil(k-5)/2\rceil,\qquad
 v_2(b)\ge\lceil(k-2)/2\rceil.                                 \tag{1}
\]
This also applies if a primitive character of the phase agrees with
a constant times a lattice character. A change of basis cannot cancel
the two quadratic parts.

At \(k=2q-8\), differences in v must therefore be multiples of \(Q/32\).
All \(I_j\) agree modulo \(Q/8\). Subtracting two hits in one
translate forces their u difference to be divisible by \(Q/32\)
too. The entire u range has that length, so u agrees, and then v
agrees modulo \(Q/8\) and hence exactly. Each translate can contain
at most one matching point across all labels. On the individually
clipped rectangle \(g,h\le I\), this cut already tests equality
since \(0\le g+h\le2I\) and \(I<Q^2/256\).

## An earlier cut with many occupied bands

Take
\[
 r=(2q-13)/3=110730933,\quad D=2^r,\quad
 k=2r+2,\quad M=4D,\quad n=Q/(32D),\quad K=M/n.
\]
Then \(n^2=8D,\ n=2K,\ K^2=2D\).
For each \(0\le a<D\) take the unique \(0\le b<D\) with
\(g(a)+h(b)=I\bmod D\). This is a band. By (1), every affine
translate meeting the congruence has fixed v modulo D, which in
turn fixes u modulo D. All its hits lie in one band.

With \(u=a+Di,\ v=b+Dj\), using j locally as a coordinate, the
test modulo \(2^k=MD\) is exactly
\[
 (32a+11)i+(4b+1+2D)j=(I-g(a)-h(b))/D\bmod M .
\]
Indeed \(2Dj^2=2Dj\bmod4D\). The i and j intervals have lengths
n and \(4n\). The slope
\(s=-(32a+11)/(4b+1+2D)\bmod M\) runs once through all residues
one modulo four. For two distinct bands the b difference has the
same valuation as the a difference. In subtracting the slopes the
denominator change has valuation two above this, while the numerator
change has valuation five above, proving the claim.

For an empty band, the n successive multiples of s on the circle
modulo M must leave a gap exceeding \(4n\). Among the first \(n+1\)
multiples, two have circular separation at most \(M/(n+1)<K\).
Write \(ps=Mh+e\) with \(1\le p\le n,\ |e|<K\), reducing h and
p to coprime values. The first p multiples lie within K on the
same side of a regular p-point grid, so every gap is at most
\(M/p+K\). Thus \(p<M/(4n-K)=2K/7\).

For fixed p put \(\delta=2^{v_2(p)}\). We need \(e=p\bmod4\delta\).
Since \(\delta\le K/4\), exactly \(K/(2\delta)\) such e lie in
\((-K,K)\), with \(\delta\) choices of slope each. Hence fewer
than \(K^2/7=2D/7\) slopes can have empty bands.

## Equal carries force a second short congruence

For each point at this cut, store the integer \((g+h-I)/(4D^2)\).
Suppose two distinct points in one band have the same carry.
Write their coordinate difference as \(D m(\alpha,\beta)\) with
\(m>0,\ \alpha>0,\ \gcd(\alpha,\beta)=1\). In the original norm
\(x=32u+11,\ y=4v+1\), let \(x_0,y_0\) be the averages of the
two x and y coordinates. Equal norms give
\[
 \alpha x_0+\beta y_0=0,\qquad (x_0,y_0)=(\beta w,-\alpha w).
\]
Both averages are odd, so w and both direction coordinates are
odd integers. Also
\(\beta=\alpha s\bmod 2D\) by reducing the first equation. Thus
each primitive direction can account for at most two bands.
Writing \(L=\beta^2+8\alpha^2\), the common norm gives
\[
 x^2+8y^2=L(w^2+32D^2m^2),\qquad Lw^2=N_j\bmod32D^2.          \tag{2}
\]
Here \(N_j\) refers again to the fixed target.

Put \(C=2^{\lfloor r/18\rfloor}\). The directions with
\(\max(\alpha,|\beta|)<n/C\) account for at most
\(4n^2/C^2\le128D^{8/9}\) bands. For the rest,
\[
 1\le |w|<16CD,\qquad 1\le L<24n^2=192D.
\]
These follow from the bounds \( |x_0|,|y_0|<Q/2\) and
\(\alpha<n,\ |\beta|<4n\).

For a count of the remaining pairs \((|w|,L)\), take \(D=R^3,\ S=R^2\)
and weaken (2) to modulus \(S^2\). Write
\(|w|=a+Si,\ L=b+Sj\) with low residues in \([0,S)\).
Each odd a fixes \(b=N_j/a^2\bmod S\). The remaining line for j
as a function of i has slope \(-2N_j/a^3\bmod S\). Each residue
two modulo four occurs twice since cubing permutes the odd units.

Count one point of least i for each occupied a, at most \(S/2\).
The other points have differences \(0<p<16CR,\ |e|<192R\)
from it. At fixed p put \(g_0=2^{1+v_2(p)}<S\). Then e is a
nonzero multiple of \(g_0\), giving fewer than \(384R/g_0\)
possibilities. Each allows at most \(g_0/2\) slopes and hence at
most \(g_0\) low residues a. This bounds all pairs by
\[
 S/2+16CR\cdot384R<2^{13}CD^{2/3}.
\]

There are at most \(2\tau(L)\) directions for L, by counting
elements of norm L in the norm-Euclidean ring
\(\mathbb Z[\sqrt{-2}]\). Here \(\tau\) counts positive divisors.
For any positive integer s, primes \(p\ge2^s\) satisfy
\(a+1\le p^{a/s}\), and smaller primes satisfy
\(a+1\le s(1+\lfloor a/s\rfloor)\le s p^{a/s}\).
With \(s=6\) and just 18 primes below 64 this gives the loose
bound \(\tau(L)<2^{128}D^{1/6}\). Multiplying by the two bands
per direction and adding the small directions bounds all bands
with any equal carries by
\[
 128D^{8/9}+2^{143}CD^{5/6}<2^{144}D^{8/9}.
\]

## Rank and checks

Form one binary row per band by toggling the column of each exact
carry. More than \(D/2\) rows remain nonzero. A column has fixed
positive norm \(m<Q^2\), so at most \(2\tau(m)\) nonzero rows.
Using the same divisor estimate with \(s=19\) bounds this by
\(2^{1+5\cdot2^{19}+2q/19}\).
Any column basis must cover all nonzero rows by its supports.
The rank therefore exceeds
\(2^{r-2-5\cdot2^{19}-\lceil2q/19\rceil}=2^{90625658}\).

The replay used the first odd \(\ell\) yielding an integral label
at each q. It identified the exact carry zero and eliminated all
rows over the binary field. All hit coordinates were independently
checked by direct inversion at the first two widths, and literal
positive norm counts agreed there. Twelve reduced tests of the
second split matched direct inversion on all 2,609 hits.

| q | D | Hits | Occupied | Bands with a repeated carry | Nonzero rows | Rank | Carry-zero parity |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 32 | 268 | 32 | 0 | 32 | 32 | 0 |
| 20 | 512 | 4,126 | 495 | 3 | 495 | 495 | 1 |
| 26 | 8,192 | 65,094 | 7,959 | 1 | 7,959 | 7,958 | 0 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidliftgeom.py
~~~
