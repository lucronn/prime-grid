# A run formula for the alternating carry count

Write \(D=2m+1,\ N=2^D-1,\ K=(N-1)/3\).
Count ordered masks \(0<A,B'<N\) of binary weights \(a,b\)
satisfying \(A+B'=K\bmod N\). The [code projector](grid_igusa_code.md)
uses this alternating index. At \(m=166096419,\ B=2^{27}\), the
rectangle \(a<B,\ b\le B\) has exactly **32,326,677,622** weight
pairs with odd counts. Relative to the top corner \(a=B-1,b=B\),
every pair of total deficit less than **1,675,740** has even count.
At that deficit the pair \((132541987,134217728)\) has odd count.

A separate argument below also handles marks on short blocks of
digits. The integer formula and rectangle count use weights alone.
[Replay](grid_carry_symmetry.py)

## Exact counts from runs

For \(a,b>0,\ a+b<2m\) the answer over the integers is
\[
 \sum_{\substack{0\le d<m\\p=a+b-m-d,\ 0\le p\le d}}
 \left(\binom d p+\binom{d-1}{p-2}\right)
 \binom{m-p}{m-d}\binom{a+b-2d}{a-d}.                         \tag{1}
\]
Use zero when either binomial index is negative or the lower exceeds
the upper. At \(a=0\) or \(b=0\) the formula also includes the zero
mask paired with \(K\), which lies outside the prize rectangle.

Let \(c_i\) be the incoming carry at bit \(i\), cyclically indexed.
It is unique since the ordinary sum is either \(K\) or \(K+N\).
It satisfies
\[
 A_i+B'_i=K_i+2c_{i+1}-c_i.
\]
The alternating ones of \(K\) are at the \(m\) odd indices. Let
\(d\) count their incoming ones, and \(p\) the incoming ones at
the \(m+1\) even indices. Summing the equations gives
\(a+b=m+d+p\). Where \(K_i\ne c_i\), the carry is forced to stay
fixed and there is exactly one input one. There are
\(u=m-d+p\) such positions. Everywhere else there are either zero
or two input ones. Thus precisely \(d\) positions have two and the
orientation count is \(\binom u{a-d}\).

Fix the length-\(m\) word of odd carries. An interior even carry
may be one only between two ones, where either choice is possible.
For the two even carries at the seam the possibilities, marked by
\(t\) per one, are
\[
          1+t r_1+t^2r_1r_m
\]
with \(r_1,r_m\) the first and last odd carries. For a word with
\(d>0\) ones in \(k\) linear runs, the interior contribution is
\((1+t)^{d-k}\). The number of choices of the run lengths is
\(\binom{d-1}{k-1}\). The number of placements, with no endpoint
forced, with the first forced, or with both forced, is respectively
\[
       \binom{m-d+1}{k},\qquad \binom{m-d}{k-1},\qquad
       \binom{m-d-1}{k-2}.
\]
Here \(d<m\) because \(d\le\min(a,b)\), so \(p\le d\).
For seam weight \(j=0,1,2\), use
\[
 \binom{d-1}{k-1}\binom{d-k}{p-j}
 =\binom{d-1}{p-j}\binom{d-1-p+j}{k-1}.
\]
Vandermonde summation over \(k\) supplies the same factor
\(\binom{m-p}{m-d}\) in all three cases. Pascal's identity combines
the first two terms. This proves (1), with the all-zero carry word
handled directly when \(d=0\).

## Digit tests and the full rectangle

A binomial \(\binom{u+v}u\) is odd precisely when \(u,v\) have
disjoint one bits. For the two summands in (1) use \(\delta=0,1\)
and a nonnegative digit variable \(p'=p-2\delta\). Define
\[
 x=a-d,\quad y=b-d,\quad h=m-d,\quad e=d-p'-2\delta.
\]
All four differences must be nonnegative. The balance is
\(m+d+p'+2\delta=a+b\), and the disjoint pairs are
\[
                  (x,y),\qquad(h,e),\qquad(p',e+\delta).
\]
Read digits from the least significant end, storing the balance
carry, four subtraction borrows and the carry for the last addition.
For each fixed input prefix, equal states of the guesses \(d,p'\)
cancel in pairs. Prefixes with the same set of surviving states
can be counted together. The replay also keeps their largest
\((a+b,a,b)\) in lexicographic order because every future suffix
is available equally to all these prefixes.

| Weight range | Odd pairs | Largest total | One maximizing pair |
|---|---:|---:|---|
| \(a,b<B\) | 32,326,650,670 | 266,759,713 | 134,217,727 and 132,541,986 |
| \(a<B,\ b=B\) | 26,952 | 266,759,715 | 132,541,987 and 134,217,728 |

## Independent diagonals

At \((a,b)=(B-1,B)\), orientation requires that \(B-1-d\) and
\(B-d\) have disjoint bits. Consecutive integers do so only if the
larger is a power of two. With \(0\le p\le d\) the possible values
are therefore \(d=B-2^{25},B-2^{26}\). In both cases \(m-d\) has
a bit missing from \(m-p\), killing the third binomial in (1).

For a fixed total \(s=a+b\), the entire binary answer by \(a\)
is the polynomial
\[
       \sum_d Z^d(1+Z)^{s-2d}
\]
over the surviving run factors of (1). To find them directly take
\(d=s-m-p\) and append bits to \(p\), discarding a prefix when
\(h,e\) overlap or when both of the last disjointness alternatives
already fail. The replay counts the support by stripping even and
odd powers of \(Z\), canceling duplicate terms before recursing.
These three diagonals all have \(s>m\), so zero input masks are
absent automatically.

| \(2B-1-s\) | Surviving \(d\) | Odd pairs on whole diagonal | Largest \(\min(a,b)\) |
|---:|---:|---:|---:|
| 0 | 144 | 36,864 | 83,048,208 |
| 1 | 0 | 0 | — |
| 1,675,740 | 1 | 65,536 | 132,541,987 |

The last diagonal polynomial is
\(Z^{2^{26}}(1+Z)^{132541987}\).

## A vanishing region with marked blocks

Pair each even digit with the following odd digit, leaving the
final even digit at the seam. Use \(x,y\) for the two weights,
\(S=x+y,\ P=xy\), over the binary field. One free pair uses
\[
 M=\begin{pmatrix}1&P\\0&S\end{pmatrix}
   \begin{pmatrix}S&0\\1&P\end{pmatrix},\qquad
 H=\det(I-zM)=1+z(S+P+SP)+z^2 PS^2.
\]
The replay separately expands \(1/H=\sum F_n z^n\) by
\(F_n=(S+P+SP)F_{n-1}+PS^2F_{n-2}\) with \(F_0=1,F_{-1}=0\).
Packing the coefficients in \(y\) as a bitset per \(x\)-degree
allows a direct calculation. For \(Q\) below, inspect the cube
\[
 [z^{\lfloor m/Q\rfloor-u}x^{B/Q-v}y^{B/Q-w}]\,1/H,\qquad
                          0\le u,v,w\le r .
\]
In each row the **only** nonzero triples are \((0,1,r),(0,r,1)\).

| \(Q\) | \(\lfloor m/Q\rfloor\) | \(B/Q\) | \(r\) |
|---|---:|---:|---:|
| \(2^{17}\) | 1,267 | 1,024 | 14 |
| \(2^{18}\) | 633 | 512 | 8 |
| \(2^{19}\) | 316 | 256 | 5 |
| \(2^{20}\) | 158 | 128 | 3 |

This also proves cancellations when prescribed blocks are marked.
Take \(k\) nonempty marked intervals of paired sites in fixed order
with total length \(t\). Sum over all placements with independent
nonnegative gaps, allowing any weight on the joint marked digits
and the seam digit, independent of the gap lengths. To see this,
fix those marked symbols including the boundary carries and use
linearity. Each of the \(g=k+1\) free gaps contributes
\((I-zM)^{-1}\). Each numerator entry has \(z\)-degree at most one
and each of its \(x,y\)-degrees is at most two. A marked paired
site contributes one \(z\) and up to two of each weight.

For any power of two \(Q\ge g\), multiply the numerator by
\(H^{Q-g}\) to put the denominator in the form
\(H(z^Q,x^Q,y^Q)\). The numerator has degree at most \(2Q+t-g\)
in \(z\), and at most \(3Q+2t+1-g\) in each of \(x,y\), including
the seam. For \(t\le Q-1\) these bounds are strictly below \(3Q,5Q\).
Therefore the cube check implies exact zero in each of these cases.

* \(Q=2^{18}\), \(t\le262143\), \(B-3Q\le a,b\le B\). The numerator
  shifts the coarse indices by at most \(2,7,7\), respectively.
* \(Q=2^{19}\), \(t\le524287\), \(a=B-1,\ b=B\). The shifts are
  at most \(2,4,4\), since the weight-degree bound is at most
  \(5Q-2\).

The statement sums over the available placements. Fixed arbitrary
gap lengths and statistics involving unmarked digits need further
analysis.

## Replay

Literal mask enumeration through \(D=19\) matched all 444 tested
integer counts, their digit parities and the corresponding diagonal
and rectangle checks. The full run including all four coarse cubes
used about 0.55 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_carry_symmetry.py
~~~
