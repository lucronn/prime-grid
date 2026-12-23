# Three more empty layers at the prize exponent

For the [dense fifth power](grid_parallel_pelldiskmiddenseimplicit.md#isolating-the-high-part)
at \(q=332192812\) and all \(2^{27}\) labels the split can be lowered to
**83,048,208**. The next three layers below the original cutoff contain
zero representations. The high part still has exactly 8,461 square
labels. The lower contribution and the full 216-bit answer remain open.

A single run of the [replay](grid_parallel_pelldiskmiddensebelow.py)
also excluded 14 signed square classes across the entire interval
\(82\,048\,203\le a\le83\,048\,210\). Other classes appear immediately
below the three empty layers.

## Project the two odd coordinates

Write \(u=q/4,\ m=q/2,\ Q=2^q,\ k=1+30j,\ 0\le j<2^{27}\).
In equation (3) of the linked derivation,
\(x=1+2^{a+2}r,\ y=1+2^a t\) with odd r and t. For
\(2\le a\le u+7\), set
\[
 w=(r+t)/2^{a-1},\qquad z=4r-t .
\]
The equation makes w integral and gives
\[
 5\cdot2^{2m-2a-2} k=w+4r^2+t^2,\qquad
 25\cdot2^{2m-2a-2} k=z^2+5w+2^{2a}w^2 .                 \tag{1}
\]
The second equality uses \(5(4r^2+t^2)=z^2+4(r+t)^2\).
The first gives \(w=3\bmod8\). Also
\(x+4y=5+2^{2a+1}w\). Since \(x,y=\pm1\bmod5\), we have
\(w=0,\pm1\bmod5\). Exactly one coordinate is zero modulo three
by \(x^2+y^2=1\bmod3\), so \(w\ne2\bmod3\).

As \(2^{2a}w^2+5w>2^{2a-1}w^2\), equation (1) and \(k<2^{32}\) give
\[
 |w|<2^{m-2a+18},\qquad |z|<2^{m-a+18}.
\]
In particular \(5|w|<2^{2m-2a-2}\). At \(a=u+d,\ d\ge0\), divide
the second equality of (1) by \(2^{2m-2a-2}\). The integer
\(2^{4d+2}w^2\) is strictly below \(25k+1\), giving the following
bounds and counts after the three residue tests.

| d | Maximum allowed magnitude of w | Values passing | Signed square classes |
|---:|---:|---:|---:|
| 7 | 9 | 1 | 1 |
| 6 | 38 | 4 | 4 |
| 5 | 154 | 16 | 14 |
| 4 | 619 | 62 | 51 |
| 3 | 2,478 | 248 | 202 |

All w at offsets 5 through 7 occur in the following list.

~~~text
-149 -141 -125 -101 -69 -45 -29 -21 -5 19 51 75 91 99 115 139
~~~

## Exclude each square class throughout the interval

Write \(w=c s^2\) with c signed squarefree and s positive odd.
Equation (1) requires
\[
 z^2\equiv D s^2\pmod{2^n},\qquad
 D=-5c\equiv1\bmod8,\qquad n=\min(2a,2m-2a-2).
\]
For \(u-10^6\le a\le u+7\) we have \(n\ge164096406\), and
\[
 s<2^S,\quad |z|<2^B,\quad
 S=1000009,\quad B=84048221,\quad L=B+S+100=85048330<n .
\]

For \(c=-5\), one of \(z\pm5s\) has valuation one. The other
is divisible by \(2^{n-1}\), hence zero by size. Substitution into
(1) gives \(Qk=2^{4a+2}s^4\), impossible since q is a multiple
of four and k and s are odd.

For each remaining c, lift \(\rho^2=D\bmod2^{L+1}\) with
\(\rho=1\bmod4,\ 0\le\rho<2^L\). Again, one of \(z\pm s\rho\)
has valuation one. Thus \(z=\pm s\rho\bmod2^L\), requiring
an integer b satisfying
\[
           |s\rho/2^L-b|<2^{B-L}.
\]
For a prefix length \(J\le2S+96\), put
\(M=2^J,\ p=\lfloor M\rho/2^L\rfloor\).
The replay uses [rational reconstruction](proth_eta_decode.py)
to find e and v, then checks the following conditions directly.
\[
 vp=e\bmod M,\qquad \gcd(e,v)=1,\qquad
 v>2^S,\qquad 2^S(|e|+2v)<M.
\]
Then \(P=(vp-e)/M\) is an integer coprime to v. Since
\(M2^{B-L}\le2^S\), the hypothetical b would satisfy
\[
 M|sP-bv|\le s(|e|+v)+vM2^{B-L}<2^S(|e|+2v)<M .
\]
This forces \(v\mid s\), contradicting \(s<2^S<v\).
The last column below counts whole bits of slack in the final
certificate inequality.

~~~text
c, prefix bits, abs(e) bits, v bits, slack bits
-149 2000114 1000057 1000057 47
-141 2000106 1000052 1000052 43
-101 2000100 1000050 1000048 41
-69 2000112 1000056 1000055 46
-29 2000111 1000055 1000052 47
-21 2000112 1000056 1000054 46
3 2000114 1000055 1000057 47
11 2000112 1000056 1000056 46
19 2000106 1000053 1000052 43
51 2000114 1000056 1000056 47
91 2000112 1000056 1000052 47
115 2000114 1000053 1000056 48
139 2000113 1000056 1000056 47
~~~

This exhausts the list at offsets 5 through 7. The remaining high
pairs have valuations \(m-1,m-3\) for the two unary exponents,
and every lower pair has both valuations below \(u+5\).
Thus the mixed products still vanish at the new split.

## Verification and limits

To lift the root from n bits to \(n+\ell\) bits with
\(\ell\le n-2\), write \(r'=r+2^{n-1}h\). The square of the
correction vanishes modulo \(2^{n+\ell}\). The replay checks
\(hr=(D-r^2)/2^n\bmod2^\ell\) at each step, starting with
\(r=1\bmod4\) at three bits. It computes h using the inverse
\(r/D\bmod2^\ell\), which only requires division by a small odd
constant after adding a multiple of \(2^\ell\).

A reduced check squared the roots directly at 123 bits and compared
the modular condition against all 64 positive odd \(s<2^7\) and
16,384 positive odd \(z<2^{15}\). Only the algebraic class gave
matches, one for every s. A separate scan at \(q=44,\ j<2^{21}\)
tested 198,645 signed x coordinates at offsets 5, 6 and 7. It solved
for y by inverse square root lifting and checked the projected
identity and w filters on all 134 hits.

The next two offsets require 37 and 188 additional classes,
respectively, relative to the 14 already checked. For offsets
\(d<0\) the preliminary magnitude bound \(W=2^{18-2d}\)
quadruples at each step down. Even restricting to positive
\(w=19\bmod120\) leaves a number of distinct classes proportional
to W. Among these values below W, those divisible by the square of
a prime are bounded in number by
\[
 (W/120)\sum_{i\ge7}i^{-2}+O(\sqrt W),
\]
since 2, 3 and 5 are absent and each remaining prime square
selects one progression. The sum is below \(1/6\), leaving a
positive fraction squarefree. These are counts before the root
condition. A separate certificate per class therefore scales
exponentially with additional layers under these preliminary filters.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensebelow.py
~~~
