# The first two square corrections on the large prime grid

The two full signed trace tables contain **at least 119 composite marks**
from factors of 17 or 23 in their square parts. Each gives a different
prime above \(2^{53}\) after stripping its full square part.
On the [trial strip](grid_record_normscan.md), all **13,075,787**
survivors avoid both factors. Even granting the joint correction and
the strip restriction, every occupied group still contains **1,945 to
2,192** possible primes when split by \(j\bmod12\).

[Replay and binary recurrence certificates](grid_record_primitive7.py) ·
[Original rows](grid_record_level7_sphere.md) ·
[Order proof](grid_record_level7_order.md)

## A square correction using only one digit modulo an odd prime

Use \(D=2m+1\) and \(N=2^{D+2}-z^2>0\) with \(z=1\bmod4\),
\(3\nmid z,\ 7\nmid N\). The five rows \(2^{-m}z\bmod7=0,2,5,3,4\)
and eight columns \(z\bmod32\) give 40 groups. An odd number of
positive divisor pairs marks \(N=p s^2\), where \(p=7\bmod24\)
is prime and \(v_p(s)\) is even.

For \(q=17,23\), normalize the [sphere tree](grid_sphere_tree.md)
by \(2^{-m}\) modulo \(q\). A leaf has color \((x,y,w)\) with
\[
4x^2+3y^2+w^2=8,\qquad w=2^{-m}z\pmod q.
\]
Since \(-3\) is a nonsquare, \(w^2=8\) forces \(x=y=0\).
The two resulting colors are called poles. Their last coordinates
are \(5,12\bmod17\) and \(10,13\bmod23\). Every leaf there has
a common factor \(q\) in its first two integer coordinates.
On marks, \(q\ne p\), so
\[
 q\mid s \iff q\mid N \iff w^2=8\bmod q.
\]
Thus deleting both poles gives exactly the parity of marks with
\(q\nmid s\). Both \(q\) are \(2\bmod3\). The proof works at
any such odd prime with two a quadratic residue. This uses the
mark weighting to detect the square with trace precision \(q\).

## Finite computation

Track these extra colors alongside the 56 colors modulo seven.
With the signed branches \(\sigma=\pm1\), each color maps to
\((w/2,\sigma x-y/2,\sigma x+3y/2)\).
The four binary slopes and eight log columns of the
[packed transfer](grid_record_level7_sphere.md#computing-the-higher-resolution-tables)
use four bytes per color pair from depth two onward. The 272 or
506 extra colors give states of 60,928 or 113,344 bytes.

Write \(A\) for the binary update and \(v\) for the complete depth-two
state. To find short relations I ran Berlekamp–Massey on three
binary projections of \(A^jv\) and took their least common multiple.
The replay checks \(F(A)v=0\) on **every bit** for the supplied
polynomials of degree 660 and 1,204. Therefore replacing \(X^{m-2}\)
by its remainder modulo \(F\) computes the state at depth \(m\)
exactly. The two transfers for all requested depths took 0.42 CPU
seconds together on one low-priority thread in a sample run.

Remove lower orders by the [same trace powers](grid_record_level7_order.md).
Map all auxiliary residues through the trace power before selecting
poles. At \(q=23\), the factor 11 of the first degree shares a
factor with 22, so different starting residues may merge. Every
preimage contributes to the XOR.

| Degree \(D\) | Removed \(q\) | Odd entries at the two poles | Odd groups before | Groups flipped | Odd groups after |
|---:|---:|---:|---:|---:|---:|
| 332192839 | 17 | 47 | 20 | 19 | 23 |
| 332192839 | 23 | 34 | 20 | 18 | 12 |
| 332192849 | 17 | 46 | 18 | 24 | 22 |
| 332192849 | 23 | 43 | 18 | 19 | 21 |

Each correction starts from the same 40 groups at its degree.
In a group, the number of odd entries among the two poles gives
a lower bound on the composite marks. Take the larger of the two
bounds in each group and sum. This gives 58 and 61. A prime \(p\)
can give just one signed trace per degree and its exact ideal order
distinguishes the two degrees. The [class-number bound](grid_sphere_order.md)
gives \(p>2^{53}\). These primes may already contribute to other
lower bounds on the mark counts.

## Why the two corrections can overlap

In [Prime Grid](<../../../../../../Explore Prime Grid.html>)
the unlit pixel at zero-based \((1427,5713)\), reflected at
\((31339,27053)\), has the value
\[
 2^{31}-42401^2=349638847=2287(17\cdot23)^2.
\]
The replay calls the viewer's coordinate and primality routines
on this value and the three prime factors. XORing both corrections
would leave this composite mark in place. The joint correction
requires an intersection term.

Independent factorization at degrees 5, 7, 11, 13, 19, 23, 25, 29
and 35 checked both complete auxiliary tables after order removal.
Of 23,066 marks, 611 were composite. Square parts contained 17 on
238 occasions, 23 on 117, and both twice. Together these two filters
would catch 353 of those 611 composites.

## Separation on the real candidates

On the first strip \(z=1+2^{166096393}j\), every \(z\) shares its
binary column. Each odd modulus below partitions the signed indices
and the traces identically up to relabeling. The replay checks every
admissible residue against the [saved mask](grid_record_normscan.md).

| Modulus | Occupied groups | Survivors per group | After splitting by \(j\bmod12\) |
|---:|---:|---:|---:|
| \(7\cdot17\) | 75 | 173,666–175,030 | 43,040–43,996 |
| \(7\cdot23\) | 105 | 123,804–125,180 | 30,765–31,574 |
| \(7\cdot17\cdot23\) | 1,575 | 8,071–8,534 | 1,945–2,192 |

The last line measures occupancy only. Even if we knew the exact
prime parity confined to each of its 6,300 subgroups, toggling any
site and one companion in the same subgroup preserves every such
parity. Hence these observations alone decide zero individual sites
in the arbitrary-bit model. The poles remove known types of
contamination from the wider tables. Selecting an individual prime
still requires finer information.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_primitive7.py
~~~
