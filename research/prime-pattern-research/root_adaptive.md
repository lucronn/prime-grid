# Adaptive two-term numerators

## Protocol · 2026-12-16

Use the [planted carry model](root_planted.md) at
\(m=2^{20}, n=332192807, C=k2^n, N=C-1\).
Allow arbitrary signed numerator and denominator
digits through \(2^{128}\). The numerator occupies
two slots, the denominator can be dense. Probe
\(\ell\) is a fresh prime above \(2^{159}\) and
below \(2^{192}\), one modulo four with
\((C/\ell)=-1\), and \(d=(\ell/N)\ell\).
A unit fraction must solve a requested root at
each prime. As before, price the full screened
search through proof, replay and fallback. Only
toy powers and short coefficient calculations
are permitted by this protocol.

1. For each shift pair write the first digit \(a\)
   and second \(b\), separated by \(h\). Try the
   shortest solution of \(a+bW=0\bmod\ell\) by
   two-dimensional Gauss reduction with determinant
   \(\ell\). Count the unreduced search volume,
   primitive directions, common multiples and the
   cost to materialize a bit per direction. Test
   whether the size condition survives the first
   carries when the input has been chosen to fit
   both digits. Budget 2.156382 seconds per reached
   root. Reject an enumerative route if its charged
   traffic alone exceeds this figure.
2. Test whether at a prime there can be more than
   one valid normalized binomial direction among
   all digit pairs, multipliers, placements and
   separations. Use the small folded cross product
   of two successful fractions after matching root
   signs. Compare polynomials for their denominator
   squares. Seek a single exceptional prime menu
   covering the whole bank when the separations
   differ. At fixed separation check if the
   denominator must scale rationally, and whether
   the minimum allowed multiplier can exceed one.
3. Test the normalized carry formula including
   the seam, count distinct placements and try a
   necessary finite-field norm computed by repeated
   even and odd splitting. Test all linear leaves
   of the repeated splits of the defining binomial
   over the base probe field and over small primes
   one modulo four up to 97. Check the result by
   explicit polynomial multiplication or reduction
   and known squares. Include zeros and primes
   dividing coefficients in the local tests.
4. On all 25 previously used TF64 positions use
   the first five filtered probes from 17 as before.
   Fix \(m=4,\ h=1\), all four starts, coefficient
   bound \(\min(8,\lfloor\ell/2\rfloor)\), centered
   carries and denominator bound \(\lfloor\ell/2\rfloor\).
   Compare the shortest direction at multiplier one,
   all its possible multiples and all directions,
   up to simultaneous sign. Use literal square
   recovery and the exact field equation for every
   hit. Check whether imposing zero carries outside
   the cluster changes the answer on these tiny
   cases. Compare the complete restricted search
   with uniform, TF997, literal and fallback on the
   same pool through Lucas proof and replay. Exhaust
   extra small positions if no common-multiplier
   examples occur. Require a proof before excluding
   any prime on the basis of a search miss.
5. For an unlabeled target arithmetic diagnostic
   use seed 20261216, 32 weighted primes, the
   16 raw multipliers \(k=1,4,\ldots,46\) and
   16 near the upper limit \(2^{28}-3j\) for
   \(j=0,\ldots,15\). Use placements near \(m/3\)
   with enough large unwrapped cross coefficients,
   \(h=1,2,3,4\). Check the first 16 possible
   multiples of the shortest pair. Count stage
   failures and test the norm even on some failures
   as a diagnostic. Compare to a known-square
   control at degree \(2^{20}\) using polynomial
   products of bounded degree. Measure no target
   primality labels and keep ranking holdouts intact.

### Follow-up controls

The 1,453 adaptive ratio attempts produced zero
unit witnesses. A wider diagnostic stopped after
7,010 nonprimitive patterns without one. Test
instead by prescribing the four denominator digits
with \(b_0 b_3 T_3+b_1 b_2 T_1 T_2=0\), eliminating
the cubic coefficient. Use \(n=31,k=1\) and
solve for the argument from \(G(1)=d r^2\).
Verify the agent's positive example and the first
example requiring a multiplier greater than one by
enumerating entire small denominator boxes. Check
prime status independently and preserve the search
data needed to reproduce them.

For the proposed cross-product lift, form all
ternary-vector fractions at \(n=31,k=1,m=4\) and
match equal residues without assuming a particular
argument. Compare to \(n=7\) outside the bound.
For the dimension estimate use one fixed unwrapped
gap of 316 and \(h=1\). Check the primitive-direction
count by full enumeration on small primes and the
universal irreducibility estimate by exact arithmetic.
Test the signed wrap and common-scale identities by
comparing the low-degree polynomial with the full
field equation, including shifts across the seam.

### Consolidated search and denominator structure

After the paired audit, repeat the same 1,453 attempts
using only the second field root, filtering first at
the probe and then at primes one modulo four through
97 that are coprime to \(k\). Count which checks prevent
a second field root and charge the tests even on toy
inputs. Replay the two positive controls and feed all
reused requests through the filtered search with and
without literal fallback. Compare short centered
polynomials to literal products for every start in
additional grids of size 4, 8 and 16, including
\(h>1\), and compare the number of start profiles.

The short polynomial identity \(Y^2=G\) may force
the denominator to use many occupied blocks, even
when the digits are unconstrained. Test covers by
clusters of adjacent coefficients using the collision
argument. Also split the coefficient indices into
their residue modulo \(L\mid m\) and quotient.
Bound the rational matrix rank using twists by
\(L\)-th roots of unity and a determinant relation
among formal radicals. Test the rank bound by exact
small signed vectors with short squares, including
the dense degree-four examples. Check the special
case \(h=1\) and worst-case limits at separations
122, 170 and 7,715.

## The forced ratio leaves a short square

Let \(s_i=\lfloor ni/m\rfloor,\ T_i=2^{s_i}\)
also for indices past the seam, \(z^m=1/C,\ u_i=T_i z^i\).
For a numerator at \(t,t+h\bmod m\) use
\[
 w=\lfloor(t+h)/m\rfloor,\quad g=s_{t+h}-s_t,\quad
 W=k^w2^g,\qquad P(X)=a+bWX^h .
\]
The lifted numerator is \(u_tP(z)\).
The [gap theorem](root_planted.md) gives
\(1\le h\le7715,\ P(1)=0\bmod\ell\). In
particular the ratio of digits is known modulo
\(\ell\). With probability above \(1-1.874\cdot10^{-18}\)
over the 1,024 raw prime draws one may use
\(h\le170\) throughout. These statements allow
arbitrary common multipliers. On the target
\(P(1)\ne0\) over the integers since \(g\ge316\).

Extend \(y_i=T_iH_i\) by \(y_{i+m}=C y_i\).
Write \(D_j=y_{2t+j}/T_t^2\), \(0\le j\le2h+1\).
The exterior gap forces \(D_0=D_{2h+1}=0\).
For \(1\le j\le2h\), put \(w_j=\lfloor(2t+j)/m\rfloor\)
and \(\delta_j=s_{2t+j}-2s_t-s_j\in\{0,1,2\}\).
Then
\[
 D_j=k^{w_j}T_j2^{\delta_j}H_{(2t+j)\bmod m},
 \quad
 D_j\equiv
 \begin{cases}2ka^2&j\le h,\\-2ka^2&j>h\end{cases}
 \pmod\ell .
\]
The original carries have magnitude below
\(\ell/2047\). Hence \(2^{\delta_j}H\) is
exactly the centered residue after removing
\(k^{w_j}T_j\) from this congruence. This gives
the whole word from at most \(2h\) short computations.
One must also check divisibility by \(2^{\delta_j}\)
and the original carry bound.

Writing \(B_*\) for the lifted denominator and
\(Y(z)=B_*/u_t\) in the ordinary power basis, we get
\[
 Y(z)^2=G(z),\qquad
 2kdG(X)=2kP(X)^2+\sum_{j=0}^{2h}(D_j-D_{j+1})X^j .
\]
This is the [short reconstruction](root_adaptive.py).
In particular \(\deg G\le2h\) and
\(G(1)=P(1)^2/d\). It follows that \(G\) has at
least one nonzero root of odd multiplicity over
\(\overline{\mathbb Q}\). Otherwise
\(G=cX^j R^2\) for a rational scalar and polynomial,
and \(c\) has the square class of \(d\) by evaluation
at one. At every place over \(\ell\) in the radical
field, \(z\) is a unit and \(d\) has odd valuation,
since \(\ell\nmid mC\) and the defining binomial is
unramified there. This contradicts \(G(z)=Y(z)^2\).

Each of the first \(2h\) coefficients of \(G\)
is nonzero. In the original folded equation every
outgoing carry along the two plateaux is nonzero,
including the seam with outgoing \(kH_0\) if reached.
Its term has magnitude at least \(2^{316}\).
The folded numerator square plus incoming carry
has magnitude at most \(2^{305}+2^{182}\).
Unwrapping only rescales these coefficients.

### Sharing and local obstruction

For fixed \(h\) the sequence \(w_j\) starts at
zero or one and increases at most once, at an
even \(j\). Together with the numerator wrap
and gap this gives \(O(h)\) profiles. In detail,
\(w=\lfloor w_{2h}/2\rfloor\) and \(g\) has at
most two values, so \(4h+4\) profiles suffice.
Once the digits and profile are fixed, the same
\(D_j\) and \(G\) serve every allowed start.
This shares the square calculation. A proposed
solution still needs a valid rotation into the box.
The [rotation audit](root_adaptive_filter.py)
checked 420 placements, including 105 numerator
wraps and 210 changes of square wrap, in 310
profile groups on the short grids. The agent
independently derived the centered formula.

At any prime \(p=1\bmod4,\ p\nmid k\), reduce
\(G\) modulo \(p\), including at the probe itself
after exact division by \(d\). Another way at the
probe is to do the numerator calculation modulo
\(\ell^2\), then divide. This needs only short
residues. The normalized denominator has coefficients
integral away from \(2k\). Split the constant
\(c=C^{-1}\bmod p\) recursively in \(X^m-c\)
until the degree is one or the constant is nonsquare.
All resulting binomials are irreducible by the
[quadratic tower criterion](root_mixed.md).
Iterate
\[
        G_{j+1}(X^2)=G_j(X)G_j(-X),\qquad G_0=G .
\]
Degree never grows. At a leaf \(X^{2^j}-c'\),
\(G_j(c')\) is the norm to the base field.
This follows by pairing the two square roots
at each level. The original class is square at
that leaf iff the norm is zero or square, by the
finite-field norm exponent. One sequence serves
all leaves. This is an exact **local** test at
\(p\), with at most 20 polynomial steps at target
size. Failure at any leaf excludes the proposed
denominator. It cannot exclude the prime candidate.

The [norm program](root_adaptive_norm.py) verified
132 factorizations, 3,216 direct field norms and
1,584 comparisons, including zero, planted squares
and 481 rejections. At the target exponent all
1,032 planted polynomial squares passed the probe
and every eligible short modulus through 97.
The program needed no million-entry field vector.

## A single possible direction among many

### Exact cross products

On a prime \(N\), suppose two fractions with unit
denominators answer the same signed request.
Match signs so \(A_1B_2-A_2B_1=0\bmod N\).
For arbitrary dense 128-bit digits the folded
cross product, including its factor \(2k\), has
each coefficient bounded by
\(4km\,2^{256}\le2^{306}<2^{316}-1\).
Thus the [carry maximum argument](root_radix.md)
forces all its carries to vanish. Consequently
\[
                      A_{1*}B_{2*}=A_{2*}B_{1*}
\]
exactly in the radical field. The agent noted
that this also holds on dense supports. In fact
the bound still works at 132 bits on both sides.
The argument uses primality only to match signs.
It applies on composites if the modular roots
are known to match up to one global sign.

With two normalized binomials, squaring this
identity gives
\[
                P_1^2G_2=P_2^2G_1\qquad\text{in }\mathbb Q[X]
\]
since \(2(h_1+h_2)<m\). Coprime \(P_1,P_2\)
would imply \(P_1^2\mid G_1\), hence
\(G_1=P_1^2/d\) by its degree and value at one.
This contradicts the odd valuation at \(\ell\).
So the binomials must share a root.

For equal separations sharing a root forces
proportionality. For unequal separations let
\(g_0=\gcd(h_1,h_2)\) and let \(\beta\) be a common
root. Then \(\lambda=\beta^{g_0}\) is rational by
Bézout and \(\lambda=1\bmod\ell\), since each
\(\beta^{h_i}=-a_i/(b_iW_i)=1\bmod\ell\).
Set \(q=\max(h_1,h_2)/g_0\ge2\) and
\(F=\lfloor ng_0/m\rfloor\). In lowest terms
\(2^F\lambda=u/v\) satisfies, using the longer pair,
\[
              (u/v)^q=-a/(b k^w2^\delta),
              \quad 0\le\delta=g-qF\le q.
\]
Thus \(0<|u|\le2^{64},\ 1\le v\le2^{79}\) and
\(\ell\mid u-v2^F\). This last integer is nonzero.
The bound includes adaptive choices at all positions.

### Irreducibility and the exceptional draw menu

The agent observed that essentially the same
exception covers reducible binomials. By the
rational binomial irreducibility criterion,
\(X^h-\tau,\ \tau=-a/(bW)\), can be reducible
only if \(\tau\) is a \(q\)-th power for some
prime \(q\mid h\), or \(\tau=-4\lambda^4\)
when \(4\mid h\). In the first case use
\(g_0=h/q,\ F=\lfloor ng_0/m\rfloor\) and
\(u/v=2^F\sqrt[q]{\tau}\) rational as above.

* For \(q=2\), allowing both signs of \(u\)
  already covers \(u^2=2^{2F}v^2\bmod\ell\).
  With \(h\le H\), put \(J=\lfloor H/2\rfloor\).
  Using the [atom bound](root_power.md), the entire
  universal 1,024-draw risk is at most
  \[
   \frac{1024\cdot3.14\log2}{2^{192}}\,2^{144}
      \left(317J(J+1)/2+80J\right).
  \]
  There is no multiplier or candidate count here.
* For \(q\ge3\) there are at most \(2^{97}\)
  signed pairs per choice of \(q,g_0\), since
  \(|u|\le2^{43},v\le2^{53}\). Use
  \(\ell\mid u^q-2^{qF}v^q\) and at most \(H^2\)
  choices of exponents. The absolute bit length
  is at most \(317H+161\) using the bound on
  \(v^q\) before rounding.
* For \(-4\lambda^4\) use
  \(\ell\mid4u^4+2^{4F}v^4,\ |u|\le2^{32}\),
  \(v\le2^{41}\) with at most \(H\) exponent choices.
  Again the unreduced fourth power bound gives
  \(317H+161\) bits.

At \(H=170\) the three costs are
\(9.227948\cdot10^{-6},\ 8.79\cdot10^{-17}\)
and \(6.17\cdot10^{-26}\) or less. Including the
long-run event and sampler risk, outside probability
**0.000009229** all valid binomial directions for a
given prime and probe coincide up to a rational scalar
after normalization, anywhere in the TF28 mask.
The conclusion is simultaneous over the whole raw
stream. Using only the deterministic length 7,715
gives a weaker exceptional probability below 0.018678.
These are uniqueness bounds. Existence is open.

More generally any other valid numerator fitting
a cyclic arc of width \(D<m/2-170\) is divisible
after normalization by this same irreducible \(P\)
over \(\mathbb Q[X]\) outside the event. Its square
leaves a gap exceeding 340 slots, so its normalized
denominator square has degree at most \(2D\).
The cross-product identity holds since
\(2(D+h)<m\), and the multiplicity of \(P\) in \(G\)
is at most one. Each occupied residue class modulo
\(h\) in that arc therefore needs at least two terms,
by reducing the polynomial modulo \(X^h-\tau\).

At a fixed placement and primitive pair, successful
positive multipliers are all multiples of a least
one up to the limit imposed by both vectors.
The cross identity makes all sign-adjusted denominator
digits proportional to the multiplier. The least
one clears their common rational denominators. It
preserves a unit denominator since the divisor of
any successful multiplier is a unit modulo the prime.
Larger in-box multiples preserve the root and scale
the carries quadratically. Finding that least scale
is part of the cost.

### Size of the initial congruence search

Take one fixed nonwrapping separation one with
\(W=2^{316}\), for example \(t=0\). A Gauss-reduced
basis \(u,v\) of \(a+bW=0\bmod\ell\) has determinant
\(\ell\), angle sine at least \(\sqrt3/2\) and
\(\|u\|\le\|v\|\). The same log-divisor count
with \(2^{137}\) signed pairs and 385 bits excludes
\(\|u\|\le2^{68}\) outside a whole-stream probability
\(2.382\cdot10^{-11}\). Thus \(\|v\|<2^{125}\).

Take positive coefficients through
\(I=\lfloor2^{128}/(2\|u\|)\rfloor\) and the
corresponding \(J\) for \(v\). Every combination
fits the digit box. More than \(IJ/4\) pairs are
coprime by \(\sum_{j\ge2}1/j^2<3/4\). They give
distinct directions even after common scaling,
by linear independence. Each is primitive in
the ordinary integer lattice too, since a common
divisor below \(\ell\) could be divided out in
the congruence lattice. Using
\(\|u\|\|v\|<6\ell/5\) and rounding down by at
most a factor of two gives more than
\[
              \frac{5\cdot2^{256}}{384\cdot2^{192}}
                 >2.40\cdot10^{17}
\]
directions for this single gap. Writing one bit
per direction costs over **93,824 seconds** at
an ideal 320 GB/s. The budget is 2.156382 seconds
per reached request. This rules out materializing
that list under the budget. A mathematical selection
rule could avoid this traffic.

## A dense denominator with a short square

At \(m=4,\ n=31,\ k=1\) the basis scales are
\(1,128,32768,8388608\). For \(t=0,\ h=1\)
choose denominator digits \(b_i\) satisfying
\(2b_0b_3+b_1b_2=0\). This makes the square cubic
coefficient vanish, including before folding.
Compute \(G\) by reduction at \(z^4=2^{-31}\).
For example enumerate odd \(b_0=1,3,\ldots,15\),
\(b_1=-10,\ldots,10,\ b_2=-16,\ldots,16\),
requiring \(b_1 b_2\ne0\) and solving for integral
\(b_3\). Test \(d=G(1)/r^2,\ r=2,\ldots,8\)
for signed eligible primes \(|d|\le36,000,000\),
and solve \(a+128b=r|d|\) with \(|a|\le128\).
Require centered carries and test the primitive
pair separately.

* The first multiplier witness was \(d=-12941\),
  numerator \((39,303)\), denominator
  \((1,1,-4,2)\), carries \((0,2248,-1222,0)\).
  The primitive pair is \((13,101)\). Denominator
  digits through four give no solution at multiples
  one or two and precisely the stated vector and
  its negative at three.
* The prime-researcher agent independently constructed
  \(d=2238749\), numerator \((29,17490)\),
  denominator \((3,3,8,-4)\), and carries
  \((0,-1014420,808513,0)\). Here
  \(G(X)=29-5888X+2244608X^2\).
  Both denominator signs exhaust the box through
  eight. Both examples pass every local test.

The [independent audit](root_adaptive_check.py)
checked 103,204 literal denominators by modular
substitution, the probe factorizations, Lucas
proof and replay of \(2^{31}-1\), both exact
squares and the compressed and full computations of
each carry word. On all ternary fractions at
\(n=31\), 4,314 repeated ratios across 2,086
distinct values agreed in the radical field.
At \(n=7\), outside the cross bound, 5,566 of
6,274 repeats disagreed. The basis test also
verified 1,686 Gauss reductions and 18,958
primitive combinations. The four-slot examples
show why assuming a short denominator from a
short square can lose solutions.

## Restrictions on constructing the denominator

### A small collection of clusters

Suppose the power-basis support of \(Y(z)\) can
be covered by \(r\) cyclic intervals of length
\(B\). Assign every occupied slot to one such
interval. Give each interval an independent
formal start weight and every within-interval
offset \(i\) weight \(is\). On the right of
\(Y^2=G(z)\), give degree \(j\) weight \(js\).
For collisions in the reduction modulo \(m\)
equate the formal weights. Actual starts and
\(s=1\) solve the equations modulo \(m\).

The \(s\)-column has entries bounded by
\(D=\max(2B-2,2h)\). All other parts of each
row are sums of two incidence differences,
allowing the zero anchor. Expansion down the
\(s\)-column bounds relevant minors by
\((r+1)D2^r\). If this is below \(m\), the
[adjugate argument](root_planted.md) supplies
an integral lift with \(s\ne0\). The lifted
identity makes \(G(zX^s)\) a Laurent square in
characteristic zero. A nonzero root of odd
multiplicity contradicts this. For instance,
at \(h\le122\) the support cannot fit eight
intervals of 123 slots. The agent supplied
this cluster argument.

### A rank test which permits dense vectors

For \(L\mid m\) split the rational coefficients
of \(Y\) by index \(i+Lj,\ 0\le i<L\). If the
matrix has rank \(r\), write
\[
             Y(X)=\sum_{j=1}^r U_j(X)V_j(X^L),
                   \qquad \deg U_j<L .
\]
Use the ordinary coefficients of the normalized
polynomial, including the powers of two. Removing
those powers entrywise could change the rank.

Let \(\zeta\) have order \(L\). The square
classes of \(G(\zeta^i X)\) over
\(\overline{\mathbb Q}(X)\) are distinguished by
their nonzero roots of odd multiplicity. The
stabilizer of this nonempty root set acts freely,
so its size divides both \(L\) and the cardinality
of the set, at most \(2h\). It is therefore at
most the largest power of two through \(2h\).
For \(h=1\), the nonzero constant and linear
coefficients exclude a pair of opposite roots
and the stabilizer is trivial.

If there are at least \(r+1\) distinct classes,
choose \(r+1\) such twists. Among the rows
\((U_j(\zeta^iX))_j\) take a minimal dependent
set of \(s+1\) rows. Here \(1\le s\le r\), as
each row is nonzero. On \(s\) independent columns
the signed \(s\)-row minors give a dependence
valid on all columns. By Cauchy–Binet each minor
uses sums of \(s\) distinct exponents from
\(0,\ldots,L-1\). Remove the common monomial
\(X^{s(s-1)/2}\) to get coefficients \(c_i(X)\)
of degrees at most \(s(L-s)\).

Distinct square classes have linearly independent
square roots over the rational function field,
by their distinct characters in the multiquadratic
extension. Thus every signed linear form
\(\sum_i\pm c_i(X)\sqrt{G(\zeta^iX)}\)
is nonzero. Take the product over the \(2^s\)
sign patterns modulo global sign, fixing the first
sign positive. The product is invariant under each
root flip, including the first as \(2^s\) is even.
It is a nonzero polynomial, of degree at most
\[
                         2^s\bigl(s(L-s)+h\bigr).
\]
At **every** root \(x\) of \(X^m-1/C\), each
\(Y(\zeta^i x)\) supplies a compatible square root,
and their combination with the \(c_i(x)\) vanishes
by the row dependence with the same \(V_j(x^L)\).
Hence the degree must be at least \(m\). This
argument needs no independence between the
cyclotomic and radical fields. Test every possible
\(s\) through the proposed rank.

| Separation through | Width \(L\) | Necessary rank at least |
| ---: | ---: | ---: |
| 1 | 16 | 16 |
| 2 | 64 | 11 |
| 4 | 128 | 10 |
| 16 | 512 | 9 |
| 122 | 1,024 | 8 |
| 170 | 2,048 | 7 |
| 7,715 | 32,768 | 4 |

At \(h=1\) even the rank-15 bound is
\(2^{15}(15+1)=524288<m\). The normalized
coefficient matrix must have full row rank 16.

### A stronger result when pair products are independent

The agent also proposed a test in the quotient
\(X^L=T\). Assume \(L>2h\), put \(R=r(r+1)/2\)
and reduce \(U_i U_j,\ i\le j\) modulo \(X^L-T\).
The resulting \(L\)-row matrix has entries of
degree at most one in \(T\). Suppose its \(R\)
columns are independent over \(\mathbb Q(T)\).
Absorb the factor two for off-diagonal entries
in the columns. At \(T=z^L\) the coefficients
\(V_i V_j\) must solve the linear system with
right side \(G\) because \(1,z,\ldots,z^{L-1}\)
are independent over \(\mathbb Q(z^L)\).

If \(m/L>2R\), a nonzero \(R\)-row determinant
still survives the specialization. By Cramer
the solution has a common denominator and
numerators of degrees at most \(R\). All residual
equations and all two-by-two minors of the
symmetric solution vanish identically, since
their cleared degrees are at most \(2R\) and
\(z^L\) has degree \(m/L\). A nonzero symmetric
rank-one matrix is a scalar times an outer square.
Substituting \(T=X^L\) gives
\(G(X)=c(X^L)W(X)^2\) with rational functions.
Any nonzero odd-multiplicity root now forces
a whole orbit of \(L\) such roots, impossible.
At width 1,024, ranks through 31 therefore
require a dependency among pair products.
Dependent spans may exist even at small ranks.

The [rank audit](root_adaptive_rank.py) tested
13,122 vectors at \(z^m=1/2\), with 316 short
squares having negative value or nonsquare odd
part at one. It checked 644 ranks with exact
rational elimination and reduction modulo 65,537,
including 438 tight cases. Both four-slot examples
gave nonzero signed products vanishing on all
conjugates. At width 16 the monomial exponent
sets \((0,1,3,7)\) and \((0,1,2,3)\) gave
product ranks 10 and 7. The low-rank restrictions
alone give no target runtime or guarantee of
finding a dense solution.

## Measurements and decision

On the prior TF64 population of 25 positions,
19 prime, exponents 7, 9 and 11, the 125 requests
gave 1,453 centered binomial attempts up to
simultaneous sign. The [full audit](root_adaptive.py)
compared the exact ratio list to brute enumeration,
the carry word to full prefix sums and the compressed
square to the full residual. All comparisons agreed.
No unit witness passed. Imposing zero carries outside
the cluster was automatic on the forced ratio list.
These tiny controls understate the number of
directions available at the target.

The [filtered run](root_adaptive_filter.py)
rejected 770 zero numerators, 322 nonsquares at the
probe and 356 failures at other small primes. Just
five requested a denominator field root. All five
failed the exact check. Both constructed positive
controls passed all 42 leaf checks together.

| Method | Kept | Prime hits of 19 | Time through replay, ms |
| --- | ---: | ---: | ---: |
| Uniform | 25 | 19 | 0.112 |
| TF997 | 19 | 19 | 0.205 |
| Literal | 19 | 19 | 0.311 |
| Shortest only | 0 | 0 | 4.555 |
| Shortest and multiples | 0 | 0 | 9.902 |
| Every direction | 0 | 0 | 22.947 |
| Every direction then literal | 19 | 19 | 59.447 |
| Filtered | 0 | 0 | 10.502 |
| Filtered then literal | 19 | 19 | 22.301 |

Both fallbacks used all 101 reached powers.
Descriptive lift for both fallback methods,
literal and TF997 is \(25/19\). Times
include each method's setup. These reused small
comparisons make no estimate of target enrichment.
The restricted searches lost all 19 primes.

At the target exponent, 17,772 proposals and
2,513 strong tests produced 32 short probable
primes. There were 258 eligible requests across
32 raw multipliers. At the prescribed four
separations the 1,032 shortest pairs had maximum
digit bit lengths 93 through 96. Even the smallest
available multiplier cap was 5,351,014,696.
Of 8,832 small-\(k\) and 7,680 large-\(k\)
attempts, ten passed the first carry bound,
all at large \(k\). Zero passed the entire word.
For diagnostics, on the 1,032 first multiples
even when the carry bound failed, 504 passed
the probe norm and zero passed every local test.
Sampling took 0.135 s, preparation 0.011 s,
Gauss reduction 0.034 s, carry attempts 0.827 s,
local diagnostics 0.182 s and positive controls
0.825 s. The raw multipliers carry no target
primality labels.

~~~sh
/usr/bin/time -l nice -n 15 python3 -B root_adaptive.py
/usr/bin/time -l nice -n 15 python3 -B root_adaptive_norm.py
/usr/bin/time -l nice -n 15 python3 -B root_adaptive_check.py
/usr/bin/time -l nice -n 15 python3 -B root_adaptive_filter.py
/usr/bin/time -l nice -n 15 python3 -B root_adaptive_rank.py
~~~

Apple M4, Python 3.14.6 and NumPy. Final programs
used 0.30, 2.18, 0.29, 0.36 and 0.39 CPU seconds,
3.52 total, 4.46 summed wall seconds and below
37 MiB peak RSS. The extra diagnostic, development
searches and agent checks were small unmetered
runs. No target powers, new ranking holdouts,
GPU or Colab use.

The fixed mask still has 7,766,338 positions.
Retain [4,617,173 full tests plus replay](eta.md),
**325,150 T4-years** for 50% before overhead.
The full 128-bit direction problem is narrow
in its possible answers and enormous in its
unfiltered choices. The next experiment should
try to solve for the common multiplier using
the simultaneous carry constraints on its square.
Measure whether lattice reduction can produce
or rule out admissible scales without scanning
billions. Also test the quadratic lift in
\(a^2,ab,b^2\), including its rank-one constraint,
and charge all discarded points. A negative result
on that route should redirect the search toward
other candidate families or proof algorithms.
