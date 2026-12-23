# Reusing archives to construct one folded polynomial

The [folded degree-four test](grid_parallel_pelldiskmiddensejointtest.md)
needs a starting polynomial. I checked direct transfer from the
Mersenne archive and a broader model that grants arbitrary constants
before a fresh random seed arrives. With this seed, even matching the
specified root at one prime takes **at least 249,126,384 variable
field products or divisions** for appreciable success in the model
below. Ordinary binary powering is within 30 operations of the
per-label bound. If a different root works at substantially lower
cost, one can usually remove the seed from the successful formula
by taking a polynomial gcd of two evaluations.

This is a restriction on one way of forming the polynomial. A fixed
base such as three, precomputed witnesses, and methods that inspect
many bits of the seed remain open. The operation count covers a
single field projection. It gives no lower bound on a parallel
hardware implementation or on the number of separate candidate tests.

[Offline replay](grid_parallel_pelldiskmiddenseinherit.py) ·
[Dense survivor list](grid_parallel_pelldiskmiddensereuse.md) ·
[Prior common-denominator argument](grid_reuse_shortcut.md)

## Which archive residues transfer directly?

Write \(q=332192812,\ k=1+30j,\ N=1+k2^q\). The 15,202,085
unresolved labels have \(721\le k<2^{32}\).
For **every** such N and both signs,
\[
 N\nmid 2^m\pm1\qquad(0<m<q\lfloor q/32\rfloor
     =3{,}448{,}501{,}886{,}192{,}300).
\]
Indeed write \(m=aq+d,\ 0\le d<q\). Multiplying a proposed
congruence \(2^m=\pm1\bmod N\) by \(k^a\) yields
\((-1)^a2^d=\pm k^a\bmod N\).
Its two sides differ by less than N in magnitude, since
\(32a<q,\ d<q\). Equality would require \(d=0\) and \(a=0\)
by parity and \(k>1\).

The [archived census](grid_census.py) gives 3,536 odd prime
exponents with sum 1,269,611,234,012. Even their sum is below the
cutoff. For a prime label p the order of two modulo p divides
\(k2^q\). Since the cutoff exceeds \(2^{19}2^{32}\), that order
must be divisible by \(2^{20}\). Thus even arbitrary products of
the odd exponents multiplied by up to \(2^{18}\) fail both signs,
as either sign would force the order to divide \(2m\).
In particular, a prime label divides none of these moduli or their
products. This rules out reducing a stored residue directly to that
prime by modulus containment. Archive records can still
[remove known composites](grid_parallel_pelldiskmiddensereuse.md).

## Matching the prescribed root

Set \(r=83{,}066{,}438\), the number of root squarings in the
degree-four readout. At a prime label \(p=N\), the target is
\[
  Y=(3u^2)^{k2^{q-1-r}}=c u^E,\qquad
  E=k2^{q-r},\qquad c=3^{E/2}\bmod p.
\]
Here \(p=5\bmod12\), so three is a nonsquare. Every nonzero seed
gives \(Y^{2^r}=-1\). As in the original construction, treat
\(u=0\bmod p\) separately. A draw of \(4(q+32)+128\) uniform bits
adds less than \(2^{-q}\) to any one local probability by splitting
the sampling range into complete periods modulo p and a remainder.

Grant all previously computed data and arbitrary constants in each
field for free. Begin with u and allow affine combinations for free.
Charge each variable product or division, including squaring.
Allow b bits of arbitrary seed-dependent decisions, or equivalently
at most \(2^b\) fixed arithmetic formulas. Fix all other randomness
independently of u. A valid result is a polynomial in X of degree
at most four, nonzero modulo p, with all divisions defined.

On any fixed formula using t charged operations, all live values
can be written with one common denominator and numerators of degree
at most \(B=2^t\) in the seed variable U. Initially use denominator
one. For a product, square the denominator and rescale all other
numerators. For the quotient of \(A/D\) by \(C/D\), replace D by
\(DC\), use numerator \(AD\), and multiply other numerators by C.
Each step at most doubles the degree bound.

Clear this common denominator to obtain
\(F(U,X)=\sum_{i=0}^4 f_i(U)X^i\). Discard formulas with no valid
outputs. If \(B<E\), the five terms in \(F(U,cU^E)\) occupy
disjoint degree intervals \([iE,iE+B]\). Hence the polynomial is
nonzero and has at most \(4E+B\) roots. The uniform-field probability
of hitting Y is at most \((4E+B)/p<5/2^r\).

For \(t\le q-r+9=249{,}126{,}383\), the inequality holds even at
\(k=721\). Grant \(2^{78}\) formulas or attempts in addition to the
\(2^b\) branches per attempt, and sum over fewer than \(2^{24}\)
positions. Including the sampling error, the chance of any hit is
below \(2^{b-83{,}066{,}333}\). No independence between positions
is needed. Each fresh draw must be independent of prior constants.
For a given k, the threshold is \(\lceil\log_2 E\rceil\).
Forming \(3u^2\), powering by k, and performing \(q-1-r\) final
squarings costs \(q-r+\lfloor\log_2 k\rfloor+\operatorname{popcount}(k)-1\).
This is at most 30 above that threshold.

## Accepting any root

All \(2^r\) roots of \(X^{2^r}+1\) lie in the prime field. For each
such \(\alpha\), either \(F(U,\alpha)\) vanishes identically, so
\(X-\alpha\) is a factor independent of U, or at most B seeds make
it zero. Thus the probability of a hit from any of the latter roots
is at most \(2^rB/p\) for a uniform seed. With the same attempts,
branches, labels and sampling allowance as above, this becomes
\[
 \Pr(\text{any hit from a nonidentical evaluation})
 < 2^{t+b-249{,}126{,}280}.
\]
It is below \(2^{-128}\) when \(t+b\le249{,}126{,}152\).

For a factor independent of U, freeze the formula on the successful
branch, ignoring its decision conditions. The factor survives every
defined specialization with nonzero polynomial. For two independent
uniform field draws the gcd of the two specialized polynomials has
**exactly the seed-independent roots**, ignoring multiplicities,
except with probability at most \(8B/p\). Each draw loses at most
\(2B/p\) for a zero denominator or a zero of one fixed nonzero
coefficient. After the first valid draw, each of its at most four
roots in the algebraic closure that varies with U survives the second
with probability at most \(B/p\). This calculation assumes access
to the particular formula and field. It gives no method for finding
the successful branch or a prime position in advance.

## Reduced controls

The replay checked 78,854 signed comparisons, then compared the
power formula with the existing root-squaring code on 308 inputs at
44 small prime labels. An exhaustive check at \(p=257,\ r=4\)
gave eight nonzero prescribed-root matches for \(X-U^8\) and
128 matches to any allowed root, attaining \(2^r B\) in the second
case. The exact relation \(X-cU^{16}\) held at all 257 seeds.

For the rational polynomial
\((U-1)(X-\alpha)(X-U)/U\) with \(\alpha=3^8\bmod257\),
64,770 of 66,049 ordered pairs returned exactly \(X-\alpha\)
as monic gcd. The remaining pairs used a pole, a zero polynomial,
or the same valid seed twice.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenseinherit.py
~~~
