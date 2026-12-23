# One fixed-point count answers whether a grid interval contains a prime

On a [wheel grid](grid_circle_wheel.md) with a recursively certified
prime step, a trace modulo three can test an entire interval for a
prime. Bisection takes **at most 23 adaptive yes/no answers** to
choose among 5,275,487 positions. A normalized trace also permits
**at most 15 ternary answers**, each combining two counts. The
proposed 161-row version has a lower
bound of **50.19663%** for producing a verified 100,000,001-digit
prime, given the exact answers. With 255 rows this exceeds **65.68341%**.

[Direct tests and interval arithmetic](grid_circle_roots.py) ·
[Recursive certificate](grid_circle_recursive.md) ·
[Two verified 1,695-digit inputs](grid_circle_recursive.json)

On the separate Proth grid, a [weighted fixed-point count](grid_radial_trace.md)
recovers up to two prime positions from one 86-bit residue and signals
when the set contains more.

The first literal product for 161 rows needs over 109 TB to write out.
The replay checks the identity on small products and constructs fixed
points on the 11,256-bit product of two certified primes. A fast way to
compute the trace from the compressed grid specification is open.

## The operation

Let q be an odd prime with \(q=2\bmod3\). Use labels \(1<n<q^3\)
with \(n=1\bmod q\). For an interval I of indices write
\(P=\prod_{i\in I} n_i\), allowing repetitions and common divisors.
Define
\[
 R_q(P)=\#\{x\bmod P:x^q=1\},\qquad
 F_q(P)=\#\{x\bmod P:x^{q+1}=x\}.
\]
At modulus one take both counts to be one. The matrix of the map on
basis vectors \(e_x\mapsto e_{x^{q+1}\bmod P}\) has trace \(F_q(P)\)
over the integers. Over \(\mathbf F_3\) its trace vanishes exactly
when some prime divisor of P is one modulo q.

Indeed for a prime power \(p^e\parallel P\), we have \(p\ne q\).
There are exactly \(\gcd(q,p-1)\) local q-th roots of unity by the
cyclic unit group at p and unique lifting of each simple root.
A fixed point of \(x^{q+1}\) is either one of those roots or zero
modulo the whole prime power, since \(\gcd(x,x^q-1)=1\).
Write t for the number of distinct prime divisors of P equal to
one modulo q, and \(\omega(P)\) for the total number of distinct
prime divisors. The Chinese remainder theorem gives
\[
 R_q(P)=q^t,\qquad F_q(P)=2^{\omega(P)-t}(q+1)^t .
\]
Thus \(R_q(P)\bmod3=(-1)^t\) gives parity, while
**\(F_q(P)=0\bmod3\) exactly when \(t>0\)**. The fixed point at zero
on each local component is what prevents cancellation for even t.

If a composite label n has a prime divisor \(p=1\bmod q\),
then \(n/p=1\bmod q\) too. So \(n=(1+uq)(1+vq)\) with positive
u and v and \(uv<q\). The [cubic discriminant
test](grid_circle_certified.md#an-order-test-from-the-spacing) detects
all such labels with integer arithmetic alone. For exact equivalence
drop discriminant-confirmed composites before forming P. Then t counts
the distinct prime labels in the interval. For parity one must count
multiplicities separately if duplicates occur. The yes/no answer for
existence works even with duplicates.

Bisect the list, querying the left half. Keep that half if its trace
vanishes and the right half otherwise. If a prime was present it
remains present. A list with no prime ends with a failed certificate.
A single final [order proof](grid_circle_recursive.md#generate-a-prime-step)
suffices, with a miss probability of \(1/q\) on a prime. The top
list needs no initial existence query.

## A normalized trace and three-way descent

For odd P use the integer polynomial
\[
 f_q(x)=\frac{x^{2q}-1}{x+1}=-\sum_{j=0}^{2q-1}(-x)^j.
\]
Let \(G_q(P)\) count the fixed points of \(x\mapsto x+f_q(x)\)
modulo P, with \(G_q(1)=1\). The geometric sum gives a division-free
evaluation even when \(x+1\) is a nonunit. At each prime power
\(p^e\parallel P\), \(p\nmid 2q\). There are
\(\gcd(2q,p-1)\) roots of \(x^{2q}=1\) modulo this prime power by
simple lifting. Exactly one reduces to \(-1\bmod p\), namely
\(-1\bmod p^e\). Since \(f_q(-1)=-2q\) is a unit, the remaining
roots are exactly the zeros of \(f_q\). Their number is one if
\(p\ne1\bmod q\) and \(2q-1\) otherwise. Consequently
\[
 G_q(P)=(2q-1)^t\equiv
 \begin{cases}1&t=0,\\0&t>0\end{cases}\pmod3 .
\]
This eliminates the variable sign of the no-hit response in the
first trace. In particular, for any two such products U and V,
\(G_q(UV)\equiv G_q(U)G_q(V)\bmod3\) even if \(\gcd(U,V)>1\).
The identity modulo three follows from the union of the two sets
of distinct prime divisors. Shared divisors can prevent equality
over the integers.

For a list of length l, split after \(\lfloor l/3\rfloor\) and
\(\lfloor 2l/3\rfloor\) entries. Let U and V be the products in
the left and middle pieces, taking an empty product as one.
The trace on the disjoint union of the maps for U and UV is
\[
          G_q(U)+G_q(UV)\equiv G_q(U)(1+G_q(V))\pmod3 .
\]
Return zero to keep the left piece if it contains a hit, one to
keep the middle piece if it is the first with a hit, and two to
keep the right piece otherwise. A hit means a prime divisor equal
to one modulo q. The discriminant and exceptional-composite
treatment below applies to either descent. Each branch retains
at most \(\lceil l/3\rceil\) positions. At length two, the empty
left piece makes response zero impossible.

Both 161 and 255 rows fit between \(3^{14}\) and \(3^{15}\).
The smaller grid thus has worst-case depths 23 for binary and
15 for ternary descent. The latter uses up to 30 component counts
if evaluated separately. Its first larger product has at least
1,168,319,123,034,710 bits, over 146 TB, compared with at least
876,239,259,227,830 bits for the first binary query. A reduction
in adaptive rounds alone gives no runtime estimate.

## Leaving the interval intact

The algorithm can defer the discriminant check to the final candidate
and charge the risk of any exceptional label against the success bound.
The entire range below \(q^3\) contains at most
\[
 \sum_{u<q}\left\lfloor(q-1)/u\right\rfloor
 <q(1+\log q)
\]
possible exceptions. This bound includes all deterministic
discriminant rejections. At the top, each position is uniform on
\(M\varphi(T)>X/(2160q)\) labels. With \(L<2^{23}\),
\(q<2^{110730938}\), \(1+\log q<2^{27}\), \(X=2^{332192810}\),
the union bound
\[
  L\,2160 q^2(1+\log q)/X < 2^{-100000000}
\]
holds for every q in the specified interval, even a bad q in the
distribution estimate. At a lower level the probability is at most
\(L\,240 q^2(1+\log q)/X<2^{-1800}\), using the M at that level.

## Using the existing rows

Condition on a good q as in the [wheel proof](grid_circle_wheel.md).
Let p be the common marginal prime probability, \(a\le p\le b\),
and d the conditional upper bound at fixed wheel residue. The grid
has G rows of \(C=32767\) columns and \(L=GC\) positions.
For the number H of prime positions, the cross-row pair probability
is \(p^2\) and a within-row pair has probability at most dp.
Cauchy–Schwarz gives
\[
 \Pr(H>0)\ge\frac{(\mathbb E H)^2}{\mathbb E H^2}
 \ge\frac{Lp}{1+(L-C)p+(C-1)d}
 \ge\frac{La}{1+(L-C)a+(C-1)d}.
\]
With the existing eight units and shared cyclic start and stride,
this exceeds 52.50375% after allowances at 255 rows, or 50.03470%
for the first 231 rows. A stronger construction follows.

## Four-wise independent rows with one shared stride

Keep the step S, interval, index wheel W, cyclic period M and single
random stride B of the 255-row wheel. A shorter list uses a prefix.
Two changes suffice.

1. Generate four independent uniform integers modulo M as coefficients
   of a cubic. Use its value \(A_g\) at g as the cyclic start in row g.
   The cyclic coordinate at column j is \((A_g+jB)\bmod M\).
   Any four starts are independent and uniform because the Vandermonde
   determinant is a product of nonzero differences of magnitude below
   L, hence a unit modulo M.
2. Draw 17 independent uniform units modulo T. Identify \(g=1,\ldots,255\)
   with the nonzero elements of \(\mathbf F_{256}\) in a fixed binary
   basis. Take the product of units specified by the 17 bits of
   \(v_g=(1,g,g^3)\). The replay uses
   \(z^8+z^4+z^3+z^2+1\) as the field polynomial.

Any four distinct \(v_g\) are independent over \(\mathbf F_2\).
The first bit excludes odd-sized relations. Two equal pair sums
would determine the same unordered pair. For distinct x and y,
\(s=x+y\ne0\) and \(x^3+y^3=s^3+sxy\), so both the sum and
product are determined. An independent set of four columns in the
four-row matrix can be chosen to include the leading ones column.
Its determinant is odd. Subtract its first row from the other rows
and expand along the first column. The resulting three-by-three
matrix becomes binary after column sign changes. Its determinant has
absolute value at most two, verified for all 512 possibilities.
The odd determinant must have absolute value one. The associated
integer inverse therefore recovers the four selected units from the
four row products after fixing the other units. This proves four-wise
independence over the full unit group, including its even-order parts.

Conditional on B and q, row-hit indicators are now four-wise independent
with a common success probability \(r(B)\). Each row's expected prime
count given B is \(Cp\), so \(0\le r(B)\le Cp\). Averaging over B
restores pairwise independence of the cyclic coordinates within a row,
conditional on its wheel residue. By the two-term inclusion-exclusion
bound within one row,
\[
 \mathbb E_B r(B)\ge Cp-\binom C2 dp.
\]
Conditional on B use the four-term Bonferroni bound across rows,
\[
 D_G(x)=Gx-\binom G2 x^2+\binom G3 x^3-\binom G4 x^4,
 \qquad \Pr(H>0\mid B)\ge D_G(r(B)).
\]
For \(G>4\), \(D_G''(x)/[-G(G-1)]\) is the quadratic
\(1-(G-2)x+(G-2)(G-3)x^2/2\), positive by its negative discriminant.
The replay checks \(D_G'(Cb)>0\). Thus the graph lies above its
chord from zero to Cp, and it is increasing there. Consequently
\[
 \Pr(H>0)\ge
 \frac{\mathbb E_B r(B)}{Cp}D_G(Cp)\ge
 (1-(C-1)d/2)D_G(Ca).
\]

The following bounds subtract the exceptional-composite allowance and
include the \(2^{-60}\) bad-q and \(2^{-110730937}\) witness allowances.
They use the directly measured primorial bit length in the wheel proof.

| Rows | Labels | Existing rows | Four-wise rows |
|---:|---:|---:|---:|
| 255 | 8,355,585 | 52.50375% | 65.68341% |
| 231 | 7,569,177 | 50.03470% | 62.53712% |
| 161 | 5,275,487 | 41.10503% | 50.19663% |

## Recursive cost

All generated parents are 17 modulo 120. At the base, sample the
1,877-bit prime uniformly among primes that are 5 modulo 6. The 16
corresponding reduced classes modulo 120 give more than
\(0.495X/\log(2X)>X/2^{12}\) choices by the same endpoint estimates
as the [base case](grid_circle_recursive.md). This retains its bound
on the maximum probability of a single output. Each q now satisfies
\(q=2\bmod3\).

Keep the lower-level construction unchanged except for using the
existence test and the bisection decoder. At a good q the cyclic
coordinates are pairwise independent. For each lower level the
probability of a verified prime on one attempt is at least
\[
 \left(\frac{La}{1+(L-1)a}-2^{-1800}\right)(1-1/q)
 >0.56190047,
\]
using a for that level's prime lower bound. Thus the
[recursive bias and regeneration argument](grid_circle_recursive.md#bound-the-bias-of-a-recursively-chosen-q)
applies. In particular it only needs that each certified output was
on one of the sampled grids and that a 64-attempt block fails with
probability below \(\epsilon=2^{-31}\).

At intermediate levels first query the entire batch. A negative
result skips that batch with no witness work. Per successful generation
the expected number of attempts is at most
\((1/0.56+64\cdot 2^{-32})/(1-\epsilon)<1.786\).
The expected number of positive answers to the entire-batch query is
at most \(1+1.786\cdot2^{-1799}\). The one winning attempt is positive,
and the only additional positives require a witness failure or a
grid containing an exceptional composite. The bound on those two
causes holds for each fresh attempt, conditional on reaching it.
Each lower level is invoked at most \((1-\epsilon)^{-10}\) times
in expectation including regenerated subtrees. The sum of the ten
lower bisection depths is 180. Including a single top attempt, the
expected cost is **below 221 existence queries and 498,286,412 modular
squarings** for the order proofs. The figures exclude evaluation of
the queries, ordinary multiplications and the base proof. They do
not establish an end-to-end runtime.

For three-way descent the ten lower depths sum to 115. Replace 23
by 15 and 180 by 115 in the count of adaptive answers. This gives
fewer than **148 answers** in expectation, including the initial
whole-batch checks at the lower levels. Counting the two component
traces separately at each split instead gives fewer than **278
individual counts**. The initial checks take one count each. Either
descent uses a single order test per positive lower-level attempt.

## A limit on searching for a root directly

Suppose a table supplies r rational guesses per position, fixed given q
before the other draws, with an arbitrary choice among \(2^{30}\)
tables after seeing the draw. The test wants a nontrivial q-th root
at a prime label. For a rational guess \(A/B\) of height at most H bits,
the prime must divide \(A^q-B^q\) and B must be invertible there.
The identically zero difference only gives the trivial root because
q is odd. Otherwise there are at most \((qH+1)/N\) distinct prime
divisors of size at least X. Union over positions, tables and guesses
bounds the hit probability by
\[
  \frac{L\,2^{30}r(qH+1)}{N M\varphi(T)}
  < rH\,2^{-110730896}.
\]
Here \(M\varphi(T)>X/(2160q)\) and \(N>2^{28}\). With \(H\le2^{29}\),
a 50% chance requires more than \(2^{110730866}\) guesses per position.

This also covers fixed binary arithmetic formulas modulo n with
constants of at most N bits, using the inputs n and
\(k=(n-1)/q\). Substitute 0 and \(-1/q\) respectively for those
inputs. Each add, subtract, multiply or divide increases the maximum
numerator and denominator bit bound from h to at most \(2h+1\).
All divisions must be by units modulo n. A formally zero denominator
is unusable, and reduction of a rational expression agrees with
every valid modular evaluation. At depth t the resulting height is
below \(2^{29+t}\). Thus one formula per position in this model
requires depth at least 110,730,867 to have a 50% chance. This is
a bound on finding a witness using fixed rational guesses. It leaves
open direct computation of a trace, integer digit operations, new
draw-dependent constants and adaptive methods with more feedback.

## Replay

The direct loop computed both counts for all 480 odd labels
\(1<n<q^3,\ n=1\bmod q\) with \(q=5,11,17,23\). It found 132
primes. Ten composites would have triggered the raw existence test,
and the discriminant test caught all ten among 14 total rejections.
The example \(q=5,\ n=121\) gives \(R=5,\ F=6\).
On 166 small lists, including shared factors and repeated labels,
all 140 lists containing primes yielded a prime by bisection. The
other 26 ended with a composite. The same outcomes held for three-way
descent. The direct tests used 181 half queries and 155 ternary
answers. For each representative \(0\le x<P\), the normalized
check used \(x^{2q}=1\bmod (x+1)P\), equivalent to integer
divisibility by \((x+1)P\) before canceling \(x+1\). The replay
checked the normalized formula for all 480 individual counts using
the unit counts and on the 166 lists using the prime labels. Three
additional five-entry lists had a common divisor across the first
two pieces. They included the pair 21 and 91, a repeated prime 11,
and a case with no primes. The four-wise control verified all 32,385 unordered
binary pair sums.

The [stored seed](grid_circle_recursive.json) is already 11 modulo
120. The replay identifies it by its digest, reuses its earlier FLINT
proof and checks both 1,695-digit parent certificates again using
integer powers. The two witnesses supply a unit q-th root on their
product by CRT. Replacing the first component by zero gives a nonunit
fixed point on the same product. The formulas give \(R=q^2=1\bmod3\)
and \(F=(q+1)^2=0\bmod3\). The large-product check constructs examples,
while the exhaustive trace evaluations were on the small lists.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_roots.py
~~~
