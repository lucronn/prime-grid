# How much of the unit count can cancel by multiplication?

For the [26-factor family](proth_divisor_order.md), let
\(n=1+2^m h\), \(m=332192816\). An exact prime test is the parity
of the units in the first third of the nonzero residues. One proposed
shortcut is to cancel large groups of terms by multiplying their
indices by units, and check just the exceptions.

I found an explicit obstruction. Suppose all the cancellation rules
use multipliers from \(\{\pm1,\pm2,\pm3\}\) and can inspect **all
but the same five consecutive bits** in the low \(m\) bits of a
residue. Four points suffice to contradict exact cancellation, for
every choice of the five positions. If the rules share a gap of 256
bits, even using arbitrary nonzero signed multipliers of magnitude at
most \(2^{64}\) leaves **more than \(2^{117}\) exceptions** on a hit.

A different bound below treats arbitrary full-width multipliers
with interval tests. Both arguments concern an explicit reduction of
the parity to a list of exceptions. They leave algorithms that sum
the exceptions implicitly, or compute a scalar directly, open.
[Replay](proth_divisor_tiles.py)

## What a successful cancellation would give

Write \(F(x)=[3x<n]\) on the representatives \(1\le x<n\), and
\([z]_n\) for the canonical residue. For functions with binary
values, consider
\[
 E(x)= F(x)+C+
 \sum_i \big(g_i([a_i x]_n)+g_i([b_i x]_n)\big)\pmod 2,            \tag{1}
\]
where all multipliers are units. The functions, multipliers and
constant may depend on the input. The terms in parentheses cancel
on summation over the units. This is also true on every fixed gcd
class, whose size is even.

Put \(d=n/\gcd(x,n)>1\). On this class the ordinary sum of \(F\)
is \(C_d=\#\{0<y<d/3:\gcd(y,d)=1\}\). Let \(\chi\) be the
nontrivial character modulo 3. Inclusion-exclusion using
\(6\lfloor v/3\rfloor=2v-3+\chi(v)\) for \(3\nmid v\) gives
\[
 6C_d=2\varphi(d)+\chi(d)\prod_{r\mid d,\ r\ {\rm prime}}(1-\chi(r)).
\]
Consequently \(C_d\) is odd precisely when \(d\) is a positive
power of a prime \(r\equiv2\bmod3\). In particular the unit class
\(d=n\) is odd exactly at primes. Indeed \(n\equiv2\bmod3\) forces
any prime-power exponent to be odd. Then the prime is one modulo
\(2^m\), which precludes a proper power since \(h<2^m\).
This gives the [previous parity](proth_unit.md) using one endpoint.

With unrestricted functions the minimum support of \(E\) is **exactly**
the sum of the multiplicities of the primes \(r\equiv2\bmod3\)
in \(n\). Within each class, pair off points where \(F=1\).
Any pair in that class is related by a unit multiplier, since a
unit modulo \(d\) lifts to a unit modulo \(n\) by CRT. A singleton
function in (1) toggles exactly that pair. The lower bound is the
class parity. In particular **any explicit list** of residual points
for a composite in this family would reveal a proper factor by gcd.
There is at least one such \(r\), and the class \(d=r\) is required.
This argument uses (1) on all nonzero residues.

## A grid that tests arbitrary functions with missing bits

Let \(\ell\equiv5\bmod6\) be prime, coprime to \(nh\) and to every
multiplier. Let \(H\) bound their magnitudes and include the
multiplier 1. Delete bit positions \(e,\ldots,e+w-1\), counting from
zero, with \(e+w\le m\). Take \(t>0\) coprime to \(\ell\) with
\[
 (\ell-1)(1+Ht)<2^w,\qquad 3(\ell-1)t<2^w .
\]
For \(1\le j<\ell\) form \(x_j=[jt2^e/\ell]_n\) by modular division.
For each signed multiplier \(a\), choose \(1\le c<\ell\) by
\(c=-ajt2^e/n\bmod\ell\). The values \(c\) run over a permutation
of the nonzero residues. The bounds imply
\[
 y=[a x_j]_n=\frac{cn+ajt2^e}{\ell},\quad
 y\bmod 2^e=[c/\ell]_{2^e},\quad
 \left\lfloor\frac{y}{2^{e+w}}\right\rfloor
 =\left\lfloor\frac{ch2^{m-e-w}}{\ell}\right\rfloor .           \tag{2}
\]
The low part is empty at \(e=0\). For the high part the fractional
distance of \(ch2^{m-e-w}/\ell\) from an integer is at least
\(1/\ell\). The correction \((c+ajt2^e)/(\ell 2^{e+w})\) is smaller
in absolute value. This handles negative multipliers too.

The two retained parts therefore have the **same joint multiset**
at every multiplier. Even arbitrary functions of both parts cancel
in pairs on this grid. The constant also cancels. At \(a=1\),
\(x_j/n\) is within \(1/(3\ell)\) of \(c/\ell\). Thus the sum of
\(F\) is \(\lfloor\ell/3\rfloor\), odd. Every grid forces an error.

* For \(H=3,\ell=5,w=5,t=1\) this uses four points. For \(w\ge5\),
  all \(1\le t\le 2^{w-4}\) with \(t\equiv1\bmod5\) also work.
  At fixed \(e\) the grids are disjoint. Equality of labels implies
  equality of the ordinary products \(jt\), hence of \(j\) modulo 5
  and then of \(t\). This gives more than \(2^{w-7}\) exceptions.
* For \(H=2^{64}\), take \(\ell=18446744073709551629=2^{64}+13\),
  \(w=256\), and every prime \(\ell<t\le X=2^{125}\). Again \(jt\)
  is below \(n\). Its unique prime factor above \(\ell\) identifies
  \(t\), so the grids are disjoint at fixed \(e\). The bounds
  \(2^X/(X+1)\le\binom{X}{X/2}\le X^{\pi(X)}\) give more than
  \((X-126)/125-\ell>2^{117}\) grids. The upper bound follows
  because every prime power through \(X\) contributes at most one
  to the corresponding valuation by the factorial formula.

Both grid primes are coprime to every \(nh\) in the full family.
The check for 5 uses \(h\equiv1\bmod5,\ n\equiv2\bmod5\). For the
larger prime I checked all 26 multiplier primes and searched for
subset products equal to \(-2^{-m}\bmod\ell=14197566276033150947\)
using two disjoint tables of 8,192 residues. Independent splits
of sizes 10+16 and 15+11 also found no matches. The argument
requires only (1) on the units when \(n\) is prime, since then
every grid point is a unit.

## Full-width jumps with interval tests

Suppose now that \(p=n\) is a prime in the family and \(g_i(y)\)
tests \(y/p\) against a collection of arcs on the unit circle.
Allow arbitrary endpoints, inclusion of single points and
complements. Include the endpoints of \(F\) in a limit of \(2^{78}\)
distinct endpoints. Allow up to \(2^{48}\) distinct slopes, including
1. Suppose they are linear combinations modulo \(p\) of at most
\(d=10^6\) arbitrary residues with integer coefficient vectors of
absolute sum at most \(2^{32}\). In particular **one million
unrelated full-width slopes** are covered, by using the slopes as
the basis. Then (1) leaves more than \(2^{42192686}\) errors.

Let \(A=2^{290}, Y=2^{128}\). Multiply the basis vector by each
residue modulo \(p\), divide its coordinates by \(p\), and put
the resulting points in \(A^d\) equal boxes. Subtract one point
from all others in a largest box. This gives at least
\(K=\lceil p/A^d\rceil-1\) distinct nonzero residues \(k\) with
\[
       k a\equiv u_a\bmod p,\qquad 0<|u_a|<2^{32}p/A
\]
simultaneously for all slopes \(a\). The lifts are signed sums
of the coordinate differences in the box.

For each such \(k\) consider the primes \(\ell\equiv5\bmod6\)
between \(2^{88}\) and \(Y\). There are more than \(2^{81}\),
as shown below. Discard those dividing some \(u_a\), at most
\(2^{48}(m+3225)\) primes. Discard also grids having a point
\(c/\ell,\ 0<c<\ell\) within \(2^{32}/A\) of any endpoint.
On the circle, points from different primes are separated by
at least \(1/Y^2>2\cdot 2^{32}/A\). Thus each endpoint excludes
at most one prime. Together fewer than \(2^{80}\) primes are lost.

For each remaining \(\ell\), use \(x_j=[j k/\ell]_p\). Then
\([a x_j]_p/p\) is within \(2^{32}/A\) of \(c/\ell\), where
\(c=-j u_a/p\bmod\ell\). Every slope permutes the grid, with
no endpoint crossings. Again \(F\) has odd sum and all other
terms cancel. By averaging, some \(\ell\) works for at least
\(K/2\) different \(k\). Any one error serves at most \(\ell-1\)
of them, since for fixed \(j\) the map from \(k\) to \(x_j\) is
injective. The resulting error count exceeds
\(2^{m-290d-2-128}\).

### Elementary supply of grid primes

Let \(\Lambda\) be the von Mangoldt function and
\(S(x)=\sum_{b\le x,\ b\equiv2\bmod3}\Lambda(b)/b\) at integer
\(x\ge2\). We use
\[
 \tfrac12\log x-5<S(x)<\tfrac12\log x+5.5 .
\]
Indeed \(\psi(x)=\sum_{b\le x}\Lambda(b)<3x\) by the
[dyadic binomial bound](proth_divisor_group.md). Expanding
\(\log(x!)\) gives \(\log x-1<\sum_{b\le x}\Lambda(b)/b<\log x+3\).
The sum weighted by \(\chi(b)\) has magnitude below 8. To see this,
expand
\[
 \sum_{j\le x}\frac{\chi(j)\log j}{j}
 =\sum_{b\le x}\frac{\chi(b)\Lambda(b)}{b}
                  \sum_{a\le x/b}\frac{\chi(a)}{a}.
\]
The left side has magnitude below one by partial summation, since
\(\log t/t\) increases then decreases with maximum \(1/\exp(1)\)
and character sums are bounded by one. Replacing the inner sum by
\(L(1,\chi)>1/2\) costs at most \(\psi(x)/x\), since its tail has
magnitude at most \(b/x\). Removing the powers of 3 costs less
than one in the unweighted sum. These estimates give the stated
bounds for \(S\).

The difference \(S(Y)-S(2^{88})\) exceeds \(20\log 2-10.5\).
Higher odd powers contribute less than one, since
\(\sum_{j\ge2}\log j/(j(j^2-1))<1\) by \(\log j\le j/2\).
The remaining primes contribute more than one in total and
each contributes less than \(128/2^{88}=2^{-81}\).

## Reproduction

The code compared 1,000 complete gcd partitions with the formula,
including 1,198 odd classes. It verified 80,592 projected labels on
1,299 grids. A separate implementation checked 17,212 combinations
of \(m,h,e\) at width five and 3,888 boundaries for the larger
grid. A three-slope experiment at a 47-bit prime verified all 581
interval comparisons away from endpoints. The bounds at prize size
use integer inequalities and the subset checks above.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_tiles.py
