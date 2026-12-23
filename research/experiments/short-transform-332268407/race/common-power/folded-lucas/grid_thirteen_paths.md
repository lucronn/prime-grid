# Repeating paths on the 13-square grid

At \(E=332192833\) the [representation tree](grid_twist_thirteen.md)
has **1,938,722 distinct paths** that end in direction \(B\) and can be
described by a prefix and a repeating block of combined length at most
18. None gives \(n=2^E-13x^2=1\bmod3^{15}\). The
[fixed certificate](grid_thirteen_certificate.md) needs
\(n=1\bmod3^{104795152}\). Both paths reaching the fourteenth digit
give verified composite numbers. Other paths and other prime tests
remain open.

[Replay](grid_thirteen_paths.py) · [Full-grid counts](grid_thirteen_bands.md)

## The two deepest matches

Use \(A,B,C\) in the order the moves are performed. Both paths
start at the \(B\) seed \((1,-2,0)\). After the prefix, take the
indicated last letters of the block, then repeat the complete block.

| Prefix | Last letters | Block | Repetitions | Prime divisor |
|---|---|---|---:|---:|
| ACBACBACBCB | ABAB | CBCABAB | 23,728,057 | 1,609 |
| CB | AB | CACBABCACBABCAB | 11,073,094 | 3,929 |

For the first path, \(x=433022\bmod1609^2\) and
\(n=1028151\bmod1609^2\). For the second, \(x=3139637\bmod3929^2\)
and \(n=9500322\bmod3929^2\). Each divisor occurs once.
A separate FLINT matrix product recovers these residues and confirms
the original two outputs modulo \(3^{16}\).

## Exhaustive check

A path takes \(k=(E-5)/2=166096414\) moves from one of the two
norm-eight seeds. Consecutive directions, including the seed and
first move, must differ. Only paths ending at \(B\) are counted.
Paths can share \(x\).

For each prefix length \(s\) and block length \(l\ge2\) with
\(s+l\le18\), write \(k-s=ml+r\) with \(0\le r<l\). Every description
has the form in the table. Fix the block's last letter to \(B\) and
require its first and last letters to differ. The count of such
blocks is \((2^l+2(-1)^l)/3\), the \(B,B\) entry of the \(l\)-th
power of the adjacency matrix on three mutually adjacent directions.

There are 3,810,746 legal descriptions. Drop blocks that repeat a
shorter block. For nonempty prefixes, also drop a description when
the prefix's last letter agrees with the preceding letter of the
periodic continuation. These two rules leave one description per
path. Indeed two descriptions have a common periodic suffix at
least as long as the sum of their periods. The Fine–Wilf theorem
makes the greatest common divisor a period there, so both minimal
periods coincide. Extending it fully to the left fixes the prefix.

For a block matrix \(Q\), compute the first row of \(Q^m\) modulo
\(3^{16}\) by binary powering. Multiply by the matrix of the last
\(r\) letters and then by every eligible prefix vector. The first
coordinate is \(x\), sufficient to evaluate \(n\bmod3^{16}\).
The following counts include both seeds.

~~~text
r        0       1       2       3      4      5     6     7
paths  1938722 1260226  418202  139735  46606  15784  5245  1740

r        8     9    10    11    12    13    14    15    16
paths  579   197    65    22     9     5     2     0     0
~~~

The replay independently expands every path at \(e=29\) and checks
periodicity on the literal words. With the length limit six, all
17 counts agree, from 261 descriptions and 143 distinct paths.

## Trapped directions

Repeating \(A,C,B\) from \((1,-2,0)\) gives
\[
 Q=BCA=\begin{pmatrix}1&6&-2\\-10&-4&4\\4&0&8\end{pmatrix}.
\]
The left eigenvector \((2,1,6)\) with eigenvalue eight annihilates
the seed. In the original coordinates this means \(z=-3y\).
Thus at \(e=5+6j\), the entire sequence gives \(n=19y_j^2\).
The values \(1,5,-79,-83,5305,\ldots\) satisfy
\(y_{j+2}=-3y_{j+1}-64y_j\) since \(Q^2+3Q+64I\) kills the seed.

In fact at \(E\) **no squarefree part of \(n\) can occur at any
smaller exponent \(e\ge4\)**. Write \(n=d t^2\) with \(d\) squarefree.
Then \(d=3\bmod8,\ 13\nmid d\). The
[ideal argument](grid_thirteen_certificate.md#how-large-a-prime-can-support-an-odd-hit)
applies in \(\mathbf Q(\sqrt{-13d})\) even for composite \(d\).
The prime \(\mathfrak q\) above two satisfies
\([\mathfrak q]^{E-2}=[\mathfrak r]\), where \(\mathfrak r\) is
the prime above 13. Norms 13 and 26 are impossible for \(d\ge11\)
by size, and for \(d=3\) by checking \(a^2+39b^2=52,104\).
Thus the class of \(\mathfrak r\) has order two, while that of
\(\mathfrak q\) has order \(2(E-2)\) since \(E-2\) is prime.
The other prime above two has the inverse class, with the same
power relation. Any smaller exponent giving \(d\) would force
\([\mathfrak q]^{e-2}=[\mathfrak r]\), impossible. This rules out
reusing a fixed ratio \(y:z\) from a smaller grid.

## Can the largest possible x force a unique representation?

At \(e=33\) the largest admissible odd \(x\) is 25,705. It gives
\[
 223267=11\cdot20297=295^2+2\cdot261^2=97^2+2\cdot327^2.
\]
Both pairs are coprime. Among all 48 odd exponents from 33 through
127, the largest odd \(x\) gave zero primes. Scanning downwards to
the first represented value gave eight primes, and scanning to the
first with a coprime representation gave nine. The replay found a
coprime pair within 32 positions every time, by factoring the small
complements and checking for inert factors.

There is a size restriction on using a short repeating block to
reach that edge of the grid. Allow even an arbitrary suffix of
length \(r\) after a prefix of length \(s\) and repetitions of a
block of length \(l\). Put \(L=l+\max(s,r)\). For any odd \(e\ge5\),
a coprime pair giving \(n>10^{100000000}\) at one of the \(2^{26}\)
largest admissible odd \(x\) requires
\[
                            L\ge83048172 .
\]

To see this, divide each tree move by two. The normalized moves are
rational isometries of the Gram matrix \(G\), whose eigenvalues lie
in \([1,6]\) by the row sums. Any product and its inverse therefore
have Euclidean operator norm at most \(\sqrt6\). For normalized
block \(U\), the integer skew matrix
\(26\cdot2^l(UG^{-1}-G^{-1}U^t)\) has norm below \(130\cdot2^l\).
When nonzero its axial vector \(w\) has the same norm, and spans
the kernel, which equals \(\ker((U^t)^2-I)\). Hence \(U^tw=\pm w\).
If the skew matrix vanishes then \(U^2=I\), and any nonzero row of
\(2^l(U\pm I)\) gives such a vector with the same bound.

For normalized prefix \(P\), suffix \(F\), seed \(v_0\) and endpoint
\(v\), this implies \(w^tF^{-1}v=\pm w^tPv_0\). Write
\(v=(x',(z'-x')/2,(y'-x')/4)\) where primes denote division by
\(2^{(e-5)/2}\). Clear denominators by \(4\cdot2^{\max(s,r)}\),
using the involutory normalized moves. The resulting plane
\(A x'+B y'+C z'=b\) has integer coefficients bounded by
\(H=2^{11+L}\), since \(\|Pv_0\|\le\sqrt8\) and
\(\|F^{-1}\|\le\sqrt6\).

If \(A=b=0\), coprimality fixes \(|y|,|z|\le H\), giving
\(n\le3H^2\). Otherwise let \(u=\pm\sqrt{32/13}\) have the same
sign as \(x'\). The nonzero integer \(13b^2-32A^2\) gives
\[
 (39H)^{-1}\le |b-Au|
 \le H(|x'-u|+|y'|+|z'|)\le12H\sqrt{n/2^e}.
\]
The last inequality uses \(13x'^2+y'^2+2z'^2=32\). Therefore
\(n/2^e>2^{-62-4L}\). At the \(K\) largest odd positions,
\(n<16K\cdot2^{e/2}\) by subtracting squares. With \(K=2^{26}\),
the size threshold forces \(e/2>332192779\). Combining these
bounds gives the stated minimum \(L\), with a stronger restriction
in the fixed-ratio case.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_thirteen_paths.py
~~~
