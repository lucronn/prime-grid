# A whole section of the inverse series reduces to two square tests

For any power of two \(m\ge2\), choose any residue
\(r=1\bmod4\) modulo \(4m\). Take all positive odd v and z
and signed \(\xi=r\bmod4m\). For any positive integer h,
the parity of the number of solutions of
\[
             \xi^2+v^2+6z^2=2^{2m+1}h
\]
is one exactly when **h is an odd square or three times an odd
square**. This holds separately at each of the m residues. Replacing
m in the exponent alone by any larger integer gives parity zero.

Just below this exponent, all the above counts reduce to a smaller
problem with the same h. For \(m>m'\) powers of two,
\(d\ge0,\ m'\ge3d+4\), replace simultaneously
\[
        (\,2^{2(m-d)+1}h,\ r\bmod4m\,)
       \longrightarrow (\,2^{2(m'-d)+1}h,\ r\bmod4m'\,).
\]
The parity is identical. In particular, \(m=2^{28}\), \(m'=256\)
works for every \(0\le d\le84\). This reduces a 30-bit coordinate
condition to ten bits across all multipliers. The [Mersenne application](grid_inspector_mersenne_sphere.md)
uses \(h=1\) and ultimately needs the individual coordinate \(\xi=1\).

[Replay](grid_inspector_mersenne_lift.py) · [Inverse table](grid_inspector_mersenne_bins.md) · [Two linear sums](grid_inspector_mersenne_cubic.md)

## The repeated row

Use the [normalized sphere walk](grid_inspector_mersenne_sphere.md#the-linear-update)
for \(x^2+y^2+3z^2=4^k h\). Its two moves remain bijective for
\(k\ge2\), since all parity and sign choices in the inverse only
need divisibility of the preceding norm by 16. Start at \(k=2\)
with the full set of normalized triples of norm \(16h\).
Call the parity of the set \(c(h)\) and the output polynomial
\(D_{k,h}(w)\). The constant part of the starting multivariate
polynomial at \(A=B=C=1\) is \(c(h)\). The same degree argument gives
\[
     D_{k,h}(1+t)=t^{k-1}(c(h)+O(t)).
\]
Reducing modulo \(w^m-1=t^m\) gives zero for \(k>m\).
At \(k=m\) the polynomial is \(c(h)(1+w+\cdots+w^{m-1})\).

For \(k=m-d\) and \(k'=m'-d\) as above, the first \(d+1\)
normalized coefficients agree. The proof of the
[period bound](grid_inspector_mersenne_sphere.md#reducing-a-block-to-a-small-height)
works from an arbitrary initial polynomial. Both heights are at
least \(2d+4\), and their difference is divisible by \(m'>d\).
Hence
\[
 D_{k,h}(w)=
 (1+w^{m'}+\cdots+w^{m-m'})D_{k',h}(w)\pmod{w^m-1},
\]
since the parenthesis equals \((1+w)^{m-m'}\).
This is the claimed reduction of every residue.

## Evaluating the starting parity

Let \(\Lambda\) keep the even coefficients of a series and halve
their indices. Use
\[
 t=\Delta(q),\qquad A=q E(q^3)^8,\qquad Z=E(q)^3/E(q^3),
 \qquad A=Z+Z^4,\quad t=A Z^8,\quad \Delta(q^3)=A^3 .
\]
These two symbols A and Z now use the
[level-three identities](grid_inspector_mersenne_cubic.md#from-the-merged-product-to-level-three).
At \(k=2\) each positive magnitude of x has twice an odd number
as its value. Each of y and z is odd. Each sign convention selects
one of the two signs independently, so
\[
  \sum_{h>0}c(h)q^h
   =\Lambda^4(t^5\Delta(q^3))
   =\Lambda(A Z^5)=\Lambda(Z^6+Z^9).
\]
The second equality uses \(t^5 A^3=(A Z^5)^8\).
The odd part of Z is A and the even part is \(Z^4\).
Consequently the last expression equals
\[
              Z^3+Z^6=A Z^2=A(Z^8+A^2)=t+\Delta(q^3).
\]
The two square supports are disjoint and consist solely of odd
indices. This proves the parity rule for every h, including even h.

## Consequences for approximating the inverse

Let Q invert \(\Delta\) under composition, \(Q(X)=X B(X)^8\),
and \(U=1+X U^4\). For a signed class define
\[
 B_{m,r}(X)=B(X)\sum_{\xi=r\bmod4m} Q(X)^{(\xi^2-1)/8},
 \qquad G_{m,r}(X)=X B_{m,r}(X) U(X)^2 .
\]
Then
\[
 G_{m,r}(\Delta(q))^8=
 \left(\sum_{\xi=r\bmod4m} q^{\xi^2}\right)t\Delta(q^6)
\]
by \(t^7 U(t)^{16}=t\Delta(q^6)\). The left side and right
side have only exponents divisible by eight. The substitution
of \(\Delta\) commutes with \(\Lambda\) and is invertible. Thus
the preceding identities are equalities of entire formal series,
\[
 \begin{aligned}
    \Lambda^{2m-2}G_{m,r}&=XU(X)^2,\\
    \Lambda^{2m-1}G_{m,r}&=0,\\
    \Lambda^{2(m-d)-2}G_{m,r}&=\Lambda^{2(m'-d)-2}G_{m',r}
            &&(m'\ge3d+4).
 \end{aligned}
\]
For the first line use \(tU(t)^2=A Z^2\). It also holds for
\(m=1\) directly since \(B_{1,1}=1\).

For \(r=1\), \(B_{m,1}\) agrees with B in every degree below
\(2m^2-m\), and differs at exactly that degree from the next
coordinate \(1-4m\). At the first eligible prime exponent
332,192,831 one may set \(m=2^{27}\), giving agreement for
**36,028,796,884,746,240** entries. Yet the entire requested
section at that p vanishes for the approximation, as it does for
every mask that depends only on \(\xi\bmod 2^{29}\). The exact
inverse may have a different answer. For example at the known
Mersenne prime \(p=521\), \(m=256\) agrees for 130,816 entries
and also returns zero. Increasing precision in just this range
cannot provide a necessary test for prime acceptance.

## Independent checks

The replay formed Q by binary composition, built the signed classes
separately and compared 204,864 section coefficients at widths
1, 2, 4 and 8. For a separate check it generated 310 starting
triples for \(1\le h\le64\). At the first height with
\(2^{2k-3}=0\bmod m\), the norm determines the third coordinate
from the first two independently of h. From there a single table
walk processes all 64 multipliers packed in each word.

At widths 8 through 128 the exact threshold mask in every residue
was 0x0001000005000105, with bits at \(h=1,3,9,25,27,49\)
using bit \(h-1\). The next two heights gave zero. The replay
also checked 397,312 individual residue and multiplier comparisons
for the reduction between widths. All checks passed in 0.212 CPU
seconds on one low-priority M4 thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_mersenne_lift.py
~~~
