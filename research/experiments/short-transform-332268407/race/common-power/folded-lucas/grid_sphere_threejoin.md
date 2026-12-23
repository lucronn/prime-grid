# A direct query for a ternary prime class

The [ternary grid](grid_sphere_three.md) can be searched without
visiting every leaf. At level 19 the new calculation checked **531,913**
pairs among 387,420,489 leaves. At depth seven the screen plus prime
confirmation took 43.068 ms compared with 108.620 ms for testing the
same 672,226 candidates directly. At depth nine direct testing won.
For the earlier 307-candidate depth-eight test at level 13, the new
calculation took 62 microseconds versus 38 for direct testing.

The work bound falls from \(3^k\) to
\(3^{2k/3}\operatorname{poly}(k)\) for a narrow target. At the actual
exponent, filling and probing the outer tables alone would take more than
\(2^{110730966}\) visits. This rules out this implementation for a
prize search. The [run calculation](grid_sphere_threestay.md) avoids
individual visits in one special case.

[Native join](grid_sphere_threejoin.cpp) · [Checks and timing](grid_sphere_threejoin.py) ·
[Binary predecessor](grid_sphere_rare.md)

## One product of two keys

Start at \((5,1,3)\) and use these sign choices for the three children,
always ordered \(x,t,y\),
\[
 (4t-x,-2x-t,3y),\qquad (x\mp4y,2x\pm y,\pm3t).
\]
These give the same positive triples as the original rotations by sign
equivalence. They keep \(t=1\bmod3\). For a folded target, choose the
signed odd representative r of the desired class with \(r=1\bmod3\)
and \(|r|<3^d\). A signed endpoint Z matches exactly at
\(Z=r+2\cdot3^d j\).

Divide the \(k-1\) letters into a prefix of length a, a middle of length c
and a suffix of length b. Write P for the prefix point, M for the middle
matrix and L for the row obtained by pulling the t coordinate back
through the suffix. Put \(e=(-1,1,0)^t,\ l=(0,1,0)\) and
\[
      C=lMe,\quad U=lMP,\quad V=LMe,\quad Z=LMP.
\]
All four are 1 modulo three since \(P=e\bmod3\) and each normalized
matrix fixes e modulo three. With \(D=\mathrm{diag}(1,2,2)\),
\(M^tDM=9^cD,\ \det M=\pm27^c\). Therefore
\[
 CZ-UV=(e\times P)^t\operatorname{adj}(M)(l^t\times L^t),
 \qquad \operatorname{adj}(M)=\pm3^c D^{-1}M^tD.
\]
The first cross product is divisible by three, so for \(d\ge c+1\)
the exact first test is
\[
           Z=r\bmod3^{c+1}
 \quad\Longleftrightarrow\quad
           U=r C/V\bmod3^{c+1}.
\]
For each M store all mapped prefixes under U, including repeated keys.
For every suffix retrieve all matches and check Z at full precision d.
The reduced replay tabulates \(r/V\) using successive powers of four
and their inverses, since \(\nu_3(4^{3^j}-1)=j+1\) by cubing.
The final count at each address supplies the original parity. The
screen confirms every odd entry individually with FLINT.

## Exactly how much precision the product carries

Number branches by ternary digits, with the digit next to M least
significant on each side. Write \(Z_{ij}\) for endpoint (prefix i,
suffix j). For any two distinct prefixes and two distinct suffixes,
\[
 \nu_3(Z_{ij}Z_{i'j'}-Z_{ij'}Z_{i'j})
       =1+c+\nu_3(i-i')+\nu_3(j-j').                            \tag{1}
\]
Move all common letters adjacent to the middle into M. This increases
its length by the two index valuations. The remaining prefixes differ
on their last letter. Normalize both points by t. Their first coordinate
is fixed modulo nine by \(t=2x\bmod9\), and their third coordinates
are different among \(0,3,-3\bmod9\) by the displayed maps.
Their cross product divided by three thus reduces to a nonzero multiple
of \((1,1,0)^t\bmod3\).

Modulo three each child matrix has the form \(e f\) with f one of
\((1,-1,0),(-1,0,1),(-1,0,-1)\) and \(fe=1\).
Consequently the two remaining suffix rows reduce to distinct f's,
determined by their first letter. The sum of the first two components
of their cross product is nonzero modulo three in all three cases.
The row \((1,1,0)D^{-1}\) reduces to \(-e^t\), so multiplying
\((1,1,0)\) by \(D^{-1}M^tD\) preserves it modulo three.
Applying the minor identity to the two actual prefixes and suffixes
proves (1). The replay checked 163,305 determinants.

When the closest letters already differ on both sides, (1) precludes
a rank-one product for all endpoints one trit further. There is also
a limit on representing the entire histogram by sums of separated
prefix and suffix terms. Take \(a=b=n\) and a faithful multiplicative
character of \(1+3\mathbb Z\bmod3^{c+n+1}\) over an extension of
the binary field containing a primitive \(3^n\)-th root of unity.
The matrix \(\chi(Z_{ij})\) has rank \(3^n\). Indeed, for distinct
rows, group columns into triples varying digit \(n-1-\nu_3(i-i')\).
By (1) the three ratios of the row entries in each triple are one
scalar times the three cube roots of unity. Their sum is zero.
For equal rows the sum of ratios is \(3^n=1\) in characteristic two.
The transposed matrix of entrywise inverses is therefore an inverse.

At \(k=104795193\), even the empty middle gives \(n=52397596\)
and a rank above \(2^{83048224}\). Any separated representation of
the full finer distribution with arbitrary outer weights also supplies
this character by projection. A method specific to one bin and the
actual fixed weights could avoid this requirement.

## Bounding the work

Take \(c=\lfloor(k-1)/3\rfloor\) and balance the two remaining blocks.
The number of key visits is \(3^c(3^a+3^b)\). Every joined pair is
a real endpoint in the coarser folded class. To count hits before the
final check, put \(H=4\cdot3^{k-c-1}\). The signed odd values of Z
in the coarser class lie in an arithmetic progression of step
\(2\cdot3^{c+1}\) with fewer than H entries in the sphere.
For each one,
\[
        0<N_Z=5\cdot9^k-2Z^2 < H^3 .
\]
The [representation count](grid_sphere_three.md#what-a-mark-means)
bounds its multiplicity by the divisor count \(\tau(N_Z)\).
The [short-divisor inequality](grid_sphere_rare.md#bounding-the-number-of-matching-pairs)
bounds this by \(4\sum_{d\mid N_Z,\ d\le H}\tau(d)^5\).

For any contributing d there are at most \(2^{\omega(d)}\) roots per
period in the progression. Two and three do not divide these values.
At five there is one root and it cannot lift modulo 25. At all other
odd primes there are at most two roots and each is simple.
Since \(d\le H\), summing over d bounds the total collisions by
\(8H(1+\log H)^{64}\) by the same divisor moment argument.
This is a counting bound only. Sorted keys and streamed outputs for
a fixed number of fine bins therefore use
\(3^{2k/3}\operatorname{poly}(k)\) work and
\(3^{k/3}\operatorname{poly}(k)\) space. A dense output for a wider
query also costs its length.

For the actual k one gets \(a=b=34931731,\ c=34931730\).
This costs \(2\cdot3^{69863461}\) key visits before collision checks.
The key space and the time to probe it both remain exponential.

## Actual reduced prime searches

Each arm enumerates the same signed progression, drops multiples of
five and checks positive candidates using the same native FLINT
function. The joined arm first computes the entire count array for
the requested class. Each reported time includes filling the output
flags and all prime checks. The common root, buffer allocation, Python
comparisons and native compilation are outside the timed calls.
Medians use 11, 7 and 5 alternating trials on one low-priority Apple M4
thread at levels 13, 16 and 19 respectively. Timings are in microseconds.

| k | d | Eligible | Pair checks | Class triples | Marks | Primes | Direct | Joined | Direct / joined |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 13 | 5 | 8,298 | 6,540 | 6,540 | 1,474 | 1,432 | 1,030 | 469 | 2.196 |
| 13 | 6 | 2,767 | 6,540 | 2,195 | 489 | 475 | 343 | 195 | 1.759 |
| 13 | 7 | 922 | 6,540 | 748 | 170 | 166 | 113 | 92 | 1.228 |
| 13 | 8 | 307 | 6,540 | 263 | 47 | 45 | 38 | 62 | 0.613 |
| 13 | 11 | 11 | 6,540 | 10 | 2 | 2 | 4 | 43 | 0.093 |
| 16 | 6 | 74,692 | 59,501 | 59,501 | 10,639 | 10,341 | 10,622 | 4,759 | 2.232 |
| 16 | 7 | 24,898 | 59,501 | 19,875 | 3,597 | 3,486 | 3,904 | 2,768 | 1.410 |
| 16 | 8 | 8,299 | 59,501 | 6,768 | 1,216 | 1,174 | 1,302 | 1,597 | 0.815 |
| 16 | 10 | 922 | 59,501 | 786 | 136 | 131 | 146 | 955 | 0.153 |
| 16 | 14 | 11 | 59,501 | 8 | 2 | 2 | 5 | 729 | 0.007 |
| 19 | 7 | 672,226 | 531,913 | 531,913 | 81,421 | 79,296 | 108,620 | 43,068 | 2.522 |
| 19 | 8 | 224,075 | 531,913 | 177,889 | 27,031 | 26,337 | 35,942 | 22,971 | 1.565 |
| 19 | 9 | 74,692 | 531,913 | 59,329 | 8,951 | 8,712 | 12,382 | 13,334 | 0.929 |
| 19 | 10 | 24,898 | 531,913 | 19,998 | 2,970 | 2,885 | 4,582 | 11,410 | 0.402 |
| 19 | 15 | 103 | 531,913 | 70 | 12 | 12 | 36 | 9,948 | 0.004 |
| 19 | 18 | 4 | 531,913 | 4 | 0 | 0 | 11 | 10,012 | 0.001 |

The flags agreed at every timed position. The replay also compared
3,414 histograms with independent full counts. These used direct
positive square enumeration at levels 4 and 7, and full signed tree
sweeps at levels 10 and 13. Python FLINT agreed at 19,498 eligible
positions. The entire replay including compilation took 3.92 elapsed
seconds with 135,348,224 peak Python resident bytes. The reduced native
test uses 64-bit arithmetic through level 19. The timing ratios concern
small integers. The [165,480 T4-year reference](grid_inspector.md)
before confirmation still applies to the direct search.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_threejoin.py
~~~
