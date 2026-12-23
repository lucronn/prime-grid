# Which Proth checkpoints can be recognized directly?

The million-label grid contains exactly one square multiplier. Its
known square root of minus one gives an exact test **one square early**.
The [extended screen](grid_parallel_traces.md) found that 685,169
divides this candidate. A related generalized Fermat family has a test **21 squares
early** at 100 million digits. The terminal check was faster on
small controls, while the full test showed no measured improvement.
[Single-threaded replay](grid_parallel_roottower.py)

## The square on the grid

Use \(m=332192810,\ h=(1+6x)(402653185+6y)\) for
\(0\le x,y<1024\), \(n=1+2^mh\). Checking integer square roots of all
1,048,576 multipliers gave
\[
 (x,y)=(148,116),\qquad h=357959300209=598297^2.
\]
The gcd with the primorial through 16,381 is one. At the larger
prime \(p=685169\), direct substitution gives \(n=0\bmod p\).
The two sides of the quarter-power test below reduce to 569,847 and
448,702 modulo p. Put \(B=598297\cdot 2^{166096405}\). Then
\(B^2=-1\bmod n\) and
\[
              n\ \text{prime}\ \Longleftrightarrow\
              3^{(n-1)/4}=B\bmod n .
\]
Squaring the right side gives the ordinary Proth certificate.
Accepting either sign of B is already exact, since a prime field has
at most two square roots of minus one.

To determine the sign, take any \(B\) divisible by four, coprime to
three, with \(n=1+B^2\) prime. In the Gaussian integers
\(\pi=1+Bi\) and \(-3\) are primary primes, of norms n and 9.
The sign factor in quartic reciprocity is one since \((9-1)/4\)
is even. Also \((n-1)/4\) is even. Thus
\[
       (3/\pi)_4=(-3/\pi)_4=(\pi/(-3))_4
                          \equiv(1+Bi)^2\equiv-Bi\bmod3 .
\]
The four Gaussian units are distinct modulo three, and \(i\equiv B\)
modulo \(\pi\). The forced target is \(+B\) for \(B\equiv2\bmod3\),
as here, and \(-B\) for \(B\equiv1\bmod3\).
[Quartic reciprocity](https://en.wikipedia.org/wiki/Quartic_reciprocity)

The replay checked \(B=2^l s\) for \(2\le l\le12\) and all positive odd
\(s<2^l\) coprime to three. The known sign and either-sign tests agreed
with FLINT on 2,729 labels, including 282 primes, 146 with the positive sign.

## Limits of the algebraic root construction on this grid

Let d be any divisor of m and T an algebraic root of \(1+hT^d=0\).
Since \(m=2\bmod4\), write \(d=o\) or \(d=2o\) with o odd.
Over \(F=\mathbf Q(\sqrt{-h},\zeta_o)\), \(T^o\) is already known,
either \(-1/h\) or \(\pm1/\sqrt{-h}\). The extension \(F(T)/F\)
has odd degree since its Galois group embeds into the o-th roots of
unity. Here F contains all o-th roots, so all conjugates lie in the
extension. The quadratic field has discriminant dividing \(4h\).
Thus \(F\subseteq\mathbf Q(\zeta_{4ho})\), which lacks a primitive
eighth root because h and o are odd and adjoining one doubles the
cyclotomic degree. The odd extension cannot supply one either.

Consequently a rational function of the formal shift \(2^{m/d}\)
cannot give a primitive eighth root by an identity in that field.
For \(d=2\) the quadratic field contains a primitive fourth root
exactly when h is a square.

There is also a coefficient bound for a single integer specialization.
Set \(U=2^{m/2}\). Suppose \(A(U)/C(U)\) is a primitive eighth root
at a prime label n. Take integer polynomials of degree at most l,
coefficients of magnitude below \(2^b\), and \(C(U)\) a unit.
The primitive irreducible polynomial \(1+hT^2\) cannot divide C over
the rationals, since by Gauss's lemma it would then make \(C(U)\)
a multiple of n. Therefore
\[
            0\ne R=\operatorname{Res}(1+hT^2,A^4+C^4),\qquad n\mid R .
\]
The two complex roots of the first polynomial have magnitude
\(h^{-1/2}<2^{-14}\), so both evaluated polynomials A and C are
smaller than \(2^{b+1}\) in absolute value. The leading coefficient
contribution is at most \(h^{4l}\). This gives
\[
                    2^m<n\le |R|<2^{2+4(42l+2b+2)} .
\]
For \(l=1\) the coefficient bit bound must be at least **41,524,080**.
This restriction concerns the stated linear representation of a
root, with no claim on general modular computations.

## A deeper directly recognizable checkpoint

Take \(K=2^k\) with \(k\ge2\), odd \(a\ge3\) and positive odd v
coprime to three satisfying \(v^4<2^a\). Define
\[
 B=2^a v^4=2t^2,\qquad t=2^{(a-1)/2}v^2,\qquad
 N=B^K+1,\qquad L=B^{K/2}.
\]
The odd multiplier \(v^{4K}\) is smaller than \(2^{aK}\), and
\(N=17\bmod24\). The [known cyclotomic lift](gfn_reciprocity.md#an-explicit-lift-of-the-forced-order)
with \(X=B^{K/4}\) gives \(H=t(X-X^3)\). Since \(X^4=-1\bmod N\),
one has \(H^2=B\) and \(H^{2K}=-1\bmod N\).

Calculate
\[
            Y=3^{(N-1)/(4K)}\bmod N,\qquad Z=\min(Y,N-Y)
\]
using the least nonnegative residue. Then
\[
 N\ \text{prime}\quad\Longleftrightarrow\quad
 Z=t B^r(L\pm1)\quad\text{for some }0\le r<K/2 .
\]
At a prime, \(Y^{2K}=-1\), and the \(2K\) distinct odd powers of H
exhaust the roots of this equation. Conversely every such match
implies the full base-three Proth congruence. Write the odd powers as
\(H B^i=t B^{i+K/4}(1-L)\). The four rotations of \(1-L\) by L
give both signs of \(L-1,L+1\). All positive representatives are
below \(N/2\) since \(t/B=1/(2t)\le1/4\) and \(L>1\).

There is no search over r. A nonzero Z must satisfy
\[
 \nu_2(Z)=(a-1)/2+ar,\qquad
 \left|\,Z/2^{\nu_2(Z)}-v^{4r+2}L\,\right|=v^{4r+2}.
\]
Read the trailing zero count first and reject an invalid index.
The final comparison needs the smaller integer power and one product,
with L available from constructing N. This replaces \(k+1\) terminal
modular squares. The binary prefix up to Y still has to be generated.

## Why this explicit tower stops

Take a complex root w of \(2^{aK}w^{4K}+1=0\). In \(\mathbf Q(w)\)
the same formulas with \(v=w\) give H of order \(4K\). Moreover
\(B=H^2\) and
\[
               w^2=H/\big(2^{(a-1)/2}(X-X^3)\big)
                     \in\mathbf Q(H).
\]
Thus \([\mathbf Q(w):\mathbf Q]\le4K\). If a primitive \(8K\)-th root
were present, its field already has degree \(4K\), forcing
\(\mathbf Q(w)=\mathbf Q(\zeta_{8K})\). But \(2^{a/4}w\) is itself an
\(8K\)-th root of unity, so this would put \(2^{a/4}\) in the
cyclotomic field. Since a is odd this also puts \(2^{1/4}\) there.
That real quartic field is non-Galois by Eisenstein's criterion and
its nonreal conjugate roots, whereas every subfield of an abelian
extension is Galois. This excludes a further formal lift in the same
field. Individual integer specializations can have extra roots.

## Numerical checks

The replay compared 3,048 root values against the sparse formula
for \(2\le k\le8\) at \((a,v)=(3,1),(11,5),(17,13)\).
For complete tests the ordered catalogue uses odd \(3\le a\le43\),
then positive odd \(v<448\) with the restrictions above.

| k | Initial catalogue entries tested | Primes |
|---:|---:|---:|
| 2 | 1,000 | 4 |
| 3 | 500 | 17 |
| 4 | 250 | 1 |
| 5 | 125 | 0 |
| 6 | 62 | 0 |

All 1,937 classifications matched FLINT. One low-priority CPU thread
gave the following medians over four rotations of the execution order.
The same precomputed labels and exponents were used throughout.

| Operation over all cases | CPU ms |
|---|---:|
| Final modular power given Y | 1.7095 |
| Sparse recognition given Y | 0.6055 |
| Full Euler power | 198.578 |
| Full power with early recognition | 203.582 |

A second replay gave 1.9350 and 0.7325 ms on the terminal operations,
then 232.2615 and 232.8855 ms for the two complete tests.

For an illustrative member of the earlier family, \(k=20,\ a=223\)
and \(v=2^{24}+1\), interval arithmetic gives
\(\log_{10}(N-1)=100693252.4745\ldots\). The reduction is 21 out of
334,495,743 ordinary binary squarings, a share below
\(6.28\cdot10^{-8}\). The prize-size calculation used only shape and
bit-length estimates for this family.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_roottower.py
~~~
