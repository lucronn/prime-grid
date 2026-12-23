# How many square classes can the grid skip?

On the [nine-prime grid](grid_circle_nine.md), **all 117 possible
residues of \(x^2\bmod1057\)** occur among the 988 primes represented
by \(x^2+y^2\) with x odd and both coordinates positive. Even after
seeing every prime pixel, retaining half requires 37 of those classes.
A second visible grid with a single prime modulus 1,051 requires 82.

A bound at prize size rules out an attempt to simplify the
[circle calculation](grid_circle_certified.md) by first imposing its
large modulus through a small sum of separate x and y products.
It also applies to screens that only keep a subset of the classes
in hopes of retaining a prime. The bound uses a count of integer
pairs. It needs no prime equidistribution theorem.

[Proof checks and replay](grid_circle_classes.py)

## Scope and quantitative result

Use the parameters \(X=2^{332192810},\,m=38798760,\,
c=277238417,\,L=44695552\). Write \(q\) for a squarefree product
of K primes, coprime to m, and \(S=mq\). The two cases are

* \(K=221184\) primes in \([2^{511},2^{512})\), as in the
  [order certificate](grid_circle_certified.md).
* \(K=1\) and a single prime in \([2^{110730937},2^{110730938})\),
  as at the top of the [recursive proof](grid_circle_recursive.md).

Each of L sampled labels is marginally uniform in a set of M distinct
progression values in \([X,2X)\), congruent to 1 modulo q and c
modulo m, with \(SM\ge(1-2^{-512})X\). The cyclic construction meets
these requirements. The result holds separately for every such q.
It permits dependence among the L draws.

Consider a filter on the positive integer coordinate pairs in
\(X\le x^2+y^2<2X\). The completed filter must vanish pointwise
unless \(x^2+y^2=1\bmod q\). Optionally it must also enforce the
residue c modulo m with odd x. A reusable table contains r products
\(U_j(x)V_j(y)\) over an arbitrary field. After seeing all draws, the
procedure may reweight these products by arbitrary scalar coefficients,
including coefficients designed to cancel extraneous entries. It may
also choose among \(2^b\) precomputed tables using b bits of
draw-dependent information. The tables may depend on q. They are
fixed before the draws. Several passes can be combined by counting
all their products and the total number of possible table choices.

For probability at least 1/2 of **retaining the representation of at
least one sampled prime**, r must strictly exceed \(2^e\), where

| q | Conditions on completed filter | e for one table | e for a choice using 31 bits |
|---|---|---:|---:|
| Product | q only | 112,582,629 | 112,582,598 |
| Product | m and q | 112,582,638 | 112,582,607 |
| Single prime | q only | 110,730,908 | 110,730,877 |
| Single prime | m and q | 110,730,917 | 110,730,886 |

The q-only bound also applies directly to selecting r residues of
\(x^2\bmod q\) per table, with no restriction on work within them.
The 31-bit case permits even the two locator answers to be used in
choosing a table. It requires every retained prime to be reached
through its actual coordinate pair. Generating new products from
the full draw, multiplying filters together pointwise, canceling
only after summing all pairs of a given norm, or bypassing the
coordinate pairs entirely are outside this bound.

## Local count and rank

For an odd prime p and \(a\ne0\bmod p\), let \(\epsilon_p=(-1)^{(p-1)/2}\).
The number of ordered pairs with \(x^2+y^2=a\bmod p\) is
\(p-\epsilon_p\). Indeed, writing \(\chi\) for the quadratic character,
the count is \(p+\epsilon_p\sum_x\chi(x^2-a)\).
Counting solutions to \((x-t)(x+t)=a\) gives
\(p+\sum_x\chi(x^2-a)=p-1\). Each admissible value of \(x^2\)
gives four pairs, except that \(x^2=0,a\) give two apiece when
a is a square. Thus the number of distinct classes is
\[
 D_p(a)=\frac{p-\epsilon_p+4[\,a\text{ is square modulo }p\,]}4 .
\]

For the indicator matrix of the large-modulus condition on a complete
residue cell, rows with a common \(x^2\bmod q\) are identical. Distinct
admissible classes have nonempty disjoint column supports, since each
fixes \(y^2=1-x^2\bmod q\). Its rank over every field is therefore
\[
 D_q=\prod_{p\mid q}D_p(1)>q/4^K.
\]
Adding the fixed conditions gives rank \(960D_q\) on a complete
\(S\times S\) cell. In fact at modulus 120, odd x forces
\(x^2=1,\ y^2=16\bmod120\), with 16 roots and 8 roots respectively.
For \(p=7,11,13,17,19\), the five counts \(D_p(c)\) are \(3,4,4,4,5\).
Multiplying uses the Chinese remainder theorem. The number of
admissible pairs modulo m and the maximum per fixed \(x^2\bmod m\) are
\[
 H=128\prod_{p=7,11,13,17,19}(p-\epsilon_p)=47185920,\qquad
 J=128\cdot4^5=131072 .
\]

Geometric weighting of valid entries by
\(\beta^{(x^2+y^2-n_0)/S}\), with \(\beta\ne0\) and \(n_0\) in the
joint class, preserves the full rank of the joint mask. On any one
block choose integer representatives u and v for \(x^2,y^2\bmod S\).
The weight separates there into powers with exponents
\((x^2-u)/S,\ (y^2-v)/S,\ (u+v-n_0)/S\), so each nonempty block
still has rank one. The same reasoning works for the q-only mask
with the corresponding denominator q.

## Arbitrary reweighting and partial tables

Tile the positive quadrant by integer cells
\((iS,(i+1)S]\times(jS,(j+1)S]\) for nonnegative i and j.
Consider a cell entirely contained in the quarter-annulus.
For a partially retained mask the matrix is block diagonal after
permuting rows by \(x^2\bmod q\) and columns by \(1-y^2\bmod q\).
Each nonzero block contributes at least one to the rank.
For joint enforcement use classes modulo S instead.

Within one table, take a basis of the linear span of all completed
masks that can be returned in that cell. Combine the basis matrices
with independent indeterminates as coefficients over a rational
function field. Every entry used in any possible return is nonzero
in this formal sum. It still lies in the span of r rank-one products
after scalar extension, and all forbidden entries are zero. Hence
the **union** of blocks that can be touched by a single table has
size at most r on that cell. This argument works over binary fields
as well. Allowing \(2^b\) tables gives at most \(2^b r\) classes.
The actual classes may differ across cells.

## Bounding the chance of a hit

For the q-only filter, each supported class in a full cell contains
at most \(H4^K\) pairs that can represent sampled labels. For the
joint filter the bound is \(J4^K\). Write \(F=H\) or J accordingly.
The number of full cells is at most \(\pi X/(4S^2)\) by area.
Each pair represents at most one of the M progression values.
A union bound over all L indices thus bounds the hit probability
from full cells by
\[
 \frac{\pi F}{4m(1-2^{-512})}\frac{L\,2^b r\,4^K}{q}.
\]

Cells crossing either boundary are allowed to retain every possible
pair. They lie within distance \(\sqrt2 S\) of a circle of radius
\(\sqrt X\) or \(\sqrt{2X}\). These two quarter-annular strips have
combined area at most
\(\pi\sqrt2(1+\sqrt2)S\sqrt X <11S\sqrt X\).
Each cell has at most \(H\prod_{p\mid q}(p-\epsilon_p)<2Hq\)
eligible residue pairs, since \(\exp(K/2^{511})<2\). The total
additional probability is at most
\[
 \frac{22HL}{m(1-2^{-512})}\frac{S}{\sqrt X}<2^{-470},
\]
using \(S/\sqrt X<2^{-512}\) in both cases.

Put \(u=113025024\) or \(110730937\), respectively, so \(q\ge2^u\).
At \(r\le2^{u-2K-27-b}\) with \(F=H\), the total probability is
below 0.318082. At \(r\le2^{u-2K-18-b}\) with \(F=J\) it is below
0.452384. These give the table.

## Controls

Direct binary elimination agrees with a second, geometrically weighted
minor over the field of 101 elements. The minor chooses one physical
row and column per admissible q class, fixing the two coordinates
modulo m using \(11711^2+11836^2=c\). The scaled radius is \(32S\)
and all pairs lie in the cell \((24S,25S]^2\).

| q | Fixed modulus | Binary rank | Weighted minor rank |
|---:|---:|---:|---:|
| 23 | 38,798,760 | 7 | 7 |
| 899 | 38,798,760 | 72 | 72 |
| 1,057 | 120 | 117 | 117 |
| 1,051 | 38,798,760 | 264 | 264 |

For the visible samples the fixed modulus is 120 in both cases.
Prime Grid's progression sieve agreed with FLINT at every position.
The replay enumerated positive odd x and tested the remaining square
exactly for each prime, then sorted the classes by observed prime
count. These are descriptive counts of primes on a finite grid.

| q | Labels | Primes | Occupied classes | Maximum in one class | Fewest classes covering half |
|---:|---:|---:|---:|---:|---:|
| 1,057 | 4,232 | 988 | 117 / 117 | 18 | 37 |
| 1,051 | 4,257 | 847 | 256 / 264 | 9 | 82 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_classes.py
~~~
