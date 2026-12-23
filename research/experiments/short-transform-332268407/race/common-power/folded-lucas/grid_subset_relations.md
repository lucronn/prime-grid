# Computing the prime product with polynomial relations

Two exact updates recovered the product of the primes in each of 63
small grids. The faster update took **8.19 ms** for 47 squarings on
one seven-label grid. The corresponding seven ordinary modular chains
took **0.0804 ms** in total. Retaining only the first reduced row at the
end gave an incorrect product on 20 grids. The full basis has a
determinant that prevents a large saving in stored bits.
[Offline replay](grid_subset_relations.py)

## What the computation returns

Use any selection of the [25-factor grid](grid_subset_round.md).
Write \(C=2^m R^3,\ S=CR,\ n_v=1+Cv\) and let L be the lcm of
the selected labels. For \(z=3^{S/2}\),
\[
             G=\gcd(L,1+z)=\prod_{n_v\ {\rm prime}} n_v .
\]
The [order argument](grid_subset_round.md#cost-of-a-shared-power-after-removing-every-repeated-factor)
works even when composite labels share factors. At a prime, the
base-three Euler test is also a deterministic Proth proof for this
family. The computed G supplies the rounded Bernoulli readout modulo
\(K=Q^3,\ Q=134217773\) as detailed below.

For a residue y use the coefficient lattice
\[
 \Lambda_d(y)=\{F\in\mathbf Z[X]:\deg F\le d,\ F(y)=0\bmod L\}.
\]
Its index is L since evaluation is onto. It has basis L and
\(X^j(X-y)\) for \(0\le j<d\), by monic division. At the final
state the gcd of all basis evaluations at −1 is G because the ideal
they generate is invariant under an integer basis change and the
displayed basis gives exactly \((L,1+z)\) in the integers.

### Eliminate the odd columns

For \(d\ge2\), put \(h=\lfloor d/2\rfloor\). From any basis at y,
take the integer combinations whose odd coefficients vanish, and
compress \(X^2\) to Y. These are exactly \(\Lambda_h(y^2)\).
A unimodular row reduction of the odd columns supplies a basis of
the full integer kernel. Its zero rows record the desired combinations.
For a step \(y\mapsto by^2\) instead, stack the input rows and
\(-b^j X^{2j}\) for \(0\le j\le h\). The last \(h+1\) coordinates
of the integer relations between these rows give precisely
\(\Lambda_h(by^2)\), because the original rows are independent.
The replay starts at 3 and uses b equal to 1 or 3 for all remaining
binary digits of \(R^4\), followed by \(m-1\) unscaled steps.

The leading coefficients of the contracted basis have gcd one since
the lattice contains \(Y^{h-1}(Y-by^2)\). Form a monic degree-h
combination W by extended gcd and append \(Y^jW\) for \(1\le j\le d-h\).
The expanded matrix has determinant of absolute value L by triangularity.
Every row is a relation, proving equality with the full degree-d
lattice. The implementation uses LLL to shorten the rows. The update
needs just the matrix and b. Row elimination can create large temporary
integers, including integers of the size of L.

### A second update by products

Take the even part of \(u(X)v(-X)\), compressing \(X^2\) to Y, for
every unordered pair of basis rows including a row with itself. At
\(Y=y^2\) twice this polynomial equals \(u(y)v(-y)+u(-y)v(y)\).
The terms vanish modulo L and L is odd. The integer span of all
products is independent of the basis by bilinearity. In the displayed
basis, pairs of shifted linear factors give every shift of \(Y-y^2\)
through degree d up to sign. The other products include \(L^2,-Ly\),
which generate L since y is a unit. This proves the second update.

## Checks and cost

* For 60 two-factor grids, two three-factor grids and one four-factor
  grid the two methods matched FLINT primality on all 209 labels.
  The grids contained respectively 0, 1, 2 and 3 primes in 47, 13, 2
  and 1 cases. Thirteen grids had a shared factor between labels.
  All 8,707 checked updates passed the determinant, modular evaluation
  and projected gcd tests. Taking the gcd of L with just the first
  reduced row at −1 gave 20 wrong products, including seven cases
  where that row evaluated to zero.
* An independent run with shuffled integer bases checked the doubled
  degree then compressed version on 768 systems and the half-degree
  contraction then shifts on 672. A further 220 random systems of
  degrees 2 through 12 passed with the monic expansion. The product
  rule passed 480 unit cases. The unit condition matters for this rule.
* For \(R=7\cdot13\cdot31,\ m=48\), L has 623 bits. A low-priority
  single-thread run gave the times below, excluding initialization
  and prime verification. Direct chains use FLINT, while the polynomial
  implementations also use Python loops. The timings measure these
  implementations at this size. The direct common chain took 0.0283 ms.

| Degree | Products, ms | Contraction, ms | Largest coefficient, bits | Mean sum of coefficient widths, bits |
|---:|---:|---:|---:|---:|
| 2 | 50.45 | 8.19 | 210 | 1,860 |
| 3 | 120.12 | 12.79 | 178 | 2,472 |
| 4 | 175.73 | 59.62 | 178 | 3,079 |
| 6 | 101.41 | 70.40 | 178 | 4,280 |

For each full basis of dimension \(u=d+1\), Hadamard gives
\[
       \log_2 L\le \tfrac12 u\log_2 u+
       \sum_{i=1}^u\log_2\max_j |B_{ij}|.
\]
Even storing one largest coefficient per row densely therefore uses
nearly the width of the original common residue for moderate d.
The [previous lower bounds](grid_subset_round.md#cost-of-a-shared-power-after-removing-every-repeated-factor)
give more than 30.835 TB at the modeled 50% selection size and
293.092 TB for the whole screen. The actual prime count is unknown.

## Recovering the 82 bits from G

For up to two hits, just \(G\bmod K\) suffices. Put
\(A=1+C,\ \lambda=C/A\bmod K\). At Q the residue of A is 34968694,
of full order since the powers at \((Q-1)/r\) for \(r=2,13,367,541\)
are all different from one and \(Q-1=4\cdot13^2\cdot367\cdot541\).
Because \(G\bmod Q=A^t\bmod Q\) and \(0\le t<2^{25}<Q-1\),
comparison with the first three powers detects those three counts
without aliasing any larger count.

For the selected masks x put \(s=\sum x,\ w=\sum x^2\).
The construction gives \(v=(1+Q)^x\bmod K\). Therefore
\[
 Z=G/A^t=1+Q\lambda s+
  Q^2\big(\lambda(w-s)+\lambda^2(s^2-w)\big)/2\bmod K .
\]
The middle digit gives s as an integer because \(s<Q\).
Subtract \(1+Q\lambda s\) and divide by \(Q^2\) to solve for w
modulo Q, using \(\lambda(1-\lambda)\ne0\bmod Q\).
The rounded readout is
\[
       -3R\sum v^{-1}=-3R\big(t-Qs+Q^2(w+s)/2\big)\bmod K.
\]

For any number of hits one additional binary window suffices.
Take bits m through \(m+31150\) of G, counting from zero. They give
\(R^3\sum v\bmod 2^{31151}\) because \(m>31151\).
Multiplication by the inverse of \(R^3\) recovers \(V=\sum v\)
exactly since \(V<2^{25}2^{31126}\). Thus \(t=V\bmod Q\).
Set \(\delta=V-t,\ \rho=\sum(v-1)^2\). Then
\[
 Z=1+\lambda\delta+\lambda^2(\delta^2-\rho)/2\bmod K,\qquad
 -3R\sum v^{-1}=-3R(t-\delta+\rho)\bmod K .
\]
The replay used the actual 25 parameters and 32 planted sets of up
to 101 masks. It checked both readouts against direct weights.
Obtaining the indicated windows of G at prize size remains open.

## Can a single small equation replace the whole basis?

Suppose each of 80 consecutive states \(y_{i+1}=y_i^2\bmod L\)
has a nonzero integer polynomial \(f_i\) of degree at most D with
\(f_i(y_i)=0\bmod L\). The equations can be unrelated, reducible,
and chosen after seeing the states. Set \(1\le D\le2^{20}\).
Require the first equation of the block to have no root of unity or
zero as a complex root. Factors X can always be removed for unit
states. Cyclotomic factors require separate consideration.

For \(\log_2 L>H\), using either H from the table below,
\[
             \sum_{i=0}^{79}\log_2\|f_i\|_2> H/(4D-1).
\]
The next argument also holds if the equations have no common
characteristic-zero path \(a_{i+1}=a_i^2\) through their roots,
regardless of which roots of unity occur.

### A linear system for the powers

Give state i formal moments \(X_{i,j}\), \(0\le j\le4D-2\),
using only \(0\le j\le2D-1\) at the final state. Identify
\(X_{i,2j}=X_{i+1,j}\) for \(0\le j<2D\). For each state impose
the recurrence with coefficients of \(f_i\) at every shift fitting
in the supplied moments. Modulo L, the actual powers \(y_i^j\)
give a solution with constant moment one.

Over the rationals, start with \(g_0=f_0\). If the moments obey
\(g_i\mid f_i\), the even moments obey the polynomial h with the
squares of the roots of \(g_i\), with multiplicity. This follows
from \(g_i(X)\mid h(X^2)\) and linear combinations of shifts.
They also obey \(f_{i+1}\). On the \(2D\) shared positions they
therefore obey \(g_{i+1}=\gcd(h,f_{i+1})\).

More explicitly, reduce any shift \(X^j g_{i+1}\) of degree below
\(2D\) first modulo \(f_{i+1}\). Its remainder r is a multiple of
the gcd. Solve \(b(h/g_{i+1})=r/g_{i+1}\bmod f_{i+1}/g_{i+1}\)
with \(\deg b<\deg(f_{i+1}/g_{i+1})\), taking b zero for a constant
modulus. Then \(bh\) and the difference \(r-bh\) have degree below
\(2D\), and the latter is divisible by \(f_{i+1}\).
This proves every required shift on the prefix. Subsequent shifts
follow from the quotient recurrence over the rationals.

With no common root path the final gcd is constant, forcing the
shared constant moment to zero. Thus its coordinate functional lies
in the rational row span. A nonzero maximal-rank minor containing its
column exists. Replacing that column by the combination given by the
modular solution leaves the determinant unchanged and gives a column
divisible by L. Hence the determinant has magnitude at least L.
Hadamard gives the claimed inequality since each state supplies at
most \(4D-1\) rows of norm \(\|f_i\|_2\).
Fifteen small systems checked the rank and divisibility. Appending
a factor \(X-1\) to each polynomial removed the rank obstruction
in all 15 controls.

### Height along an exact path

For a nonzero algebraic number a of degree d which is not a root
of unity, its logarithmic height in bits obeys
\(h_2(a)>1/(16d^2)\). Here height equals \(\log_2 M(f)/d\)
for its primitive minimal polynomial f and Mahler measure M.
For nonmonic f this follows from the leading coefficient.
Otherwise choose a prime \(4d<p<8d\) by Bertrand. The p-th powers
of the conjugates are distinct. To see this, put
\(E=\mathbf Q(a^p),\ k=[\mathbf Q(a):E]<p\). The relative norm u
of a satisfies \(u^p=(a^p)^k\). Choose \(kv+pw=1\) in integers.
Then \(u^v(a^p)^w/a\) is a p-th root of unity in \(\mathbf Q(a)\),
hence one since \(p-1>d\). Thus \(a\in E\).
The two conjugate sets are disjoint, as an intersection would
permute them by powering and force torsion.

The monic polynomial on the p-th powers agrees with f modulo p,
so their resultant is divisible by \(p^d\). In the Vandermonde on
the union the other two factors have absolute values at least one
by their integral nonzero discriminants. Hadamard gives
\(p^d\le(2d)^d M(f)^{(p+1)(2d-1)}\), proving the height claim.
On a common path the last root has height \(2^{79}h_2(a)\).
By multiplicativity of Mahler measure and Jensen's inequality
\(\log_2\|f_{79}\|_2\ge2^{79}h_2(a)>H/(4D-1)\), since
\(2^{79}>16DH\) in both cases.

### Conditional data movement

If w is the bit width of the largest coefficient at a state,
\(\log_2\|f_i\|_2\le w+11\). For fixed \(D+1\) slots at that
state's width, every block needs more than
\(H/4-880(2^{20}+1)\) bits summed over its states. The sparse column
instead charges just the largest coefficient at each step for the
indicated degree limit. Assume one dense read and write per charged
coefficient at 320 GB/s and 4,151,243 full blocks.

| Selection | H in bits | Fixed slots, years | Largest coefficient only, years |
|---|---:|---:|---:|
| 9,226,644 | 246,685,932,031,422 | 6.34 | 1.10 at D ≤ 6 |
| 22,300,222 | 2,344,743,721,085,886 | 60.28 | 1.008 at D ≤ 60 |

These estimates concern materialized equations at every step. They
leave open compressed circuits, skipped states and methods that
extract G or the rounded residue directly. The 50% interpretation of
the first row uses the earlier independent-survivor heuristic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_subset_relations.py
~~~
