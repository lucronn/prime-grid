# A shared rotation count for all 23 questions

On the [ordinary prime grid](grid_sphere_plain.md), a single rotation
calculation gives the mark at every index. The two largest reduced
examples took **19.272 and 21.116 ms** for the whole table. The earlier
Euler calculation took 27.924 and 30.581 ms for the first bit alone.
Testing all 16 small integers with FLINT took 0.023 and 0.018 ms.

This method requires \(O(Q\,\mathrm{poly}(\log Q))\) bit operations
for the whole table. The original Euler loop already exceeded
\(2^{166096428}\) iterations for the first bit. The new method still
requires \(Q>2^{110730964}\) suffix probes. Even a different rectangular
split has a prohibitive minimum. The [direction bound](grid_sphere_plainlimit.md)
quantifies how much of the unrestricted tree can be discarded using
one projected coordinate.

[Rotation replay](grid_sphere_plainjoin.py) ·
[Earlier three-part calculation](grid_sphere_threejoin.md)

## An exact tree with arbitrary starting height

Use \(s=69863460,\ Q=3^s,\ T=3\bmod18\) as in the construction.
Count odd triples in the order \((t,y,x)\) satisfying
\[
       t^2+2y^2+x^2=4T\cdot9^\ell,\qquad 3\nmid t.
\]
There is one representative per absolute triple. Normalize
\(t=1,\ y=-1\bmod3\) and start with \(x>0\) at level zero. The norm
forces \(3\mid x,\ 3\nmid y\). Use the following signed children,
retaining the sign they give to x.
\[
 A=(-t+4y,-2t-y,3x),\qquad
 B_\sigma=(\sigma x-4y,2\sigma x+y,3\sigma t),\quad \sigma=\pm1.
\]
Each child has nine times the norm and the same normalization.

Given an absolute child, take the normalized signs of \(t',y'\).
The norm modulo nine forces \(y'=2t'\bmod9\) because the other square
root has the wrong sign modulo three. Set
\[
    a=(t'+4y')/9,\quad b=(y'-2t')/9,\quad d=|x'|/3 .
\]
Then \(t'=a-4b,\ y'=2a+b\). The three odd integers \(a,b,d\)
have the parent norm with weight two on b. Modulo three, b and
exactly one of a,d are units. If a is a unit, \(a=-1,\ b=1\bmod3\),
so this was A with parent \((-a,-b,\pm d)\). Otherwise \(b=-1\bmod3\)
and the parent has \(t=\pm d,\ y=b,\ |x|=|a|\). The normalization
fixes t. The earlier path fixes the sign of x and then \(\sigma=a/x\).
Induction gives one visit per absolute triple.

A seed always exists. By Legendre's three-square theorem write
\(2T=u^2+v^2+w^2\). This integer is two modulo four, so exactly two
coordinates are odd. Also each coordinate is a unit modulo three,
since \(3\parallel2T\). Put the odd w last, leaving u and v of opposite
parity. Take \(t=u+v,\ x=u-v,\ y=w\), interchanging t and x if
necessary to make t a unit. The same symmetry count gives exactly
\(B=r_3(2T)/24\) seeds with \(r_3\) counting ordered signed triples.
The odd w condition keeps two thirds, the unit t condition keeps half,
and precisely one of the eight sign choices is the seed.

At level s, select signed
\(t=1+2Q(c+Li)\). Each hit counts one positive pair for
\(N_i=4Q^2T-t^2\). The choice \(t=1\bmod3\) fixes its sign.
Thus the table gives every ordinary mark directly by parity. It
still needs the [Lucas decision](grid_sphere_plain.md#one-starting-trace-and-a-short-independent-check)
on the selected integer.

## One product shared by all addresses

Put \(h=s/2,\ D=\mathrm{diag}(1,2,1),\ e=(1,-1,0)^t,\ f=(1,0,0)\).
Let P be a seed, M a product of h letters and W the first row
of a suffix product of h letters. Define
\[
 C=fMe,\quad U=fMP,\quad V=WMe,\quad Z=WMP .
\]
Each value is one modulo three. Since \(M^tDM=9^hD\), its adjugate
is \(\pm3^hD^{-1}M^tD\). Every two-row minor is divisible by
\(3^h\), and the two input columns agree modulo three. Expanding
the determinant of the projected two-by-two matrix gives
\[
                   CZ-UV=0\bmod 3^{h+1}.
\]
For each M, store the images MP by key U, keeping multiplicities.
For each W retrieve key \(C/V\bmod3^{h+1}\). The pairs found are
exactly the tree endpoints satisfying \(Z=1\bmod3^{h+1}\).
An integer division of \(Z-1-2Qc\) by \(2QL\) then gives the address
if the remainder vanishes. Odd reduced depths use \(h=\lfloor s/2\rfloor\)
and one more suffix letter.

## Work and limits

The balanced split costs \(\sqrt Q(B+\sqrt Q)\) key visits.
More generally suppose u letters are attached to the seeds, v are
in the middle and w are in the suffix. Any such enumeration visiting
both complete outer lists for every middle has at least
\[
  3^v(B3^u+3^w)\ge 2\sqrt{B3^{s+v}}\ge2\sqrt Q>2^{55365483}
\]
key visits. This includes the empty middle and uses only \(B\ge1\).

For upper bounds allow arbitrary square divisors of T. For odd
\(d=b^2f\) with f squarefree, any square congruence has at most
\(b\,2^{\omega(f)}\) roots. At a prime power of exponent \(2e\)
the zero residue has \(p^e\) roots and any nonzero square has at
most \(2p^{e-1}\). For exponent \(2e+1\) the bound is \(2p^e\).

With \(J=\lceil2\sqrt T\rceil\), enumerate odd positive t,y up to J
and test the remaining square. This costs \(O(Q)\) tests. For a fixed
t the positive pair count is at most \(\tau(4T-t^2)\) by the
[binary norm count](grid_sphere_three.md#what-a-mark-means).
This divisor count is bounded by twice the number of divisors up to J.
Each odd d up to J divides at most \(2J b\,2^{\omega(f)}/d\)
of these values. Summing over b and f gives
\(B\le4J(1+\log J)^3\), using \(2^{\omega(f)}\le\tau(f)\).
Only one middle list is needed at a time.

For the matched pairs Z varies in a progression with difference
\(2\cdot3^{h+1}\) and fewer than Q terms by \(T<Q/9\).
Write \(n=4Q^2T-Z^2\), so \(0<n<Q^3\). Use the
[short divisor inequality](grid_sphere_rare.md#bounding-the-number-of-matching-pairs)
\(\tau(n)\le4\sum_{d\mid n,\ d\le Q}\tau(d)^5\).
Every such d is coprime to six, so the progression runs through
all residues in each period. The total number of pair checks is at most
\[
 8Q\sum_{b^2 f\le Q,\ f\ {\rm squarefree}}
       \frac{\tau(b^2)^5\tau(f)^5\,2^{\omega(f)}}{bf}
 \ \le\ 8Q(1+\log Q)^{243+64}<2^{110739257}.
\]
Indeed \(\tau(f)^5\,2^{\omega(f)}=\tau_{64}(f)\) on squarefree f.
For a prime power \(p^m\parallel b\), encode five exponents from 0
through \(2m\) by assigning the j-th copy of p to a box with five
coordinates. In each coordinate record whether that exponent is
below, equal to or above \(2j-1\). The box counts recover all five
exponents, so \(\tau(b^2)^5\le\tau_{243}(b)\).
Sum the ordered factorizations by harmonic sums and use
\(1+\log Q<2^{27}\). Sorted lists and streaming give the stated
time bound and \(O(\sqrt Q\,\mathrm{poly}(\log Q))\) bits of space
plus the output. The reduced replay uses dictionaries.

## Counting directions exactly

For each seed the \(3^s\) leaves visit every multiple of three
modulo \(3^{s+1}\) exactly once as \(x/y\). Write \(u=t/y,\ v=x/y\).
At level l we have \(u^2+2+v^2=0\bmod3^{2l+1}\) and \(u=-1\bmod3\).
Two paths differing at the last letter have distinct \(v\bmod9\),
namely \(0,-3,3\) for A and the two B letters. If a pair at level l
has \(v_3(v-v')=m\le l\), the norm difference gives
\(v_3(u-u')\ge m+1\). Under the same next letter the new v is
\[
             3v/(-2u-1),\qquad 3\sigma u/(2\sigma v+1).
\]
The difference therefore has valuation exactly \(m+1\) in either
case. Induct on the length of the common suffix. Each slope class
modulo \(3^g\), for \(1\le g\le s\), covers exactly \(3^{s-g+1}\)
paths per seed before selecting the candidate addresses.

## Reduced validation

All **112** class parities on eight grids matched the Euler product.
Six grids through level eight also matched direct integer square
counts. Checking every signed endpoint, coarse collision and slope
on these six grids covered **245,673** leaves. FLINT found six primes
among 60 indices. All six were marked, and the two nonempty grids
both returned primes with independent Lucas checks.

| s | T | Seeds | Leaves | Keys | Matched pairs | Selected index |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 2811 | 16 | 944,784 | 62,937 | 3,859 | 1 |
| 10 | 2883 | 31 | 1,830,519 | 66,582 | 7,477 | 7 |

Timings at the top are single-thread CPU observations including seed
generation for the join. FLINT tested the same reduced positions.
The cyclic address table, the first parity and a speedup over
direct prime testing at prize size remain uncomputed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_plainjoin.py
~~~
