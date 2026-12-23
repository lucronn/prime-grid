# Real descent and the cyclic quintic case

## Protocol before the field calculations · December 21, 2026

The [five-sheet analysis](gfn_discovery_grid_fivecycle.md#which-branch-patterns-matter)
leaves three affine groups. First test whether the group of
order twenty can arise over a real field. The splitting curve
should have genus one and a differential multiplier of order
four. An independent reviewer suggested using reflection
of loops instead. Verify the normalizer in all 120 permutations
and test conjugation on every ordered branch tuple of the
required signature inside the affine group.

For a degree-five rational function \(A/C\) over the rationals
of coefficient height at most \(2^{159}\), test the remaining
cyclic case where the two total branch values are quadratic
conjugates \(\alpha,\beta\). The rational case is covered
by the [rational ramification proof](gfn_discovery_grid_quintic.md#result).
Grant each production row its own coefficients and argument.
The goal is a factorization of \(A^D+C^D\) over the rationals,
with \(D=2^{21},2^{23}\). Retire this screen if no such
factorization exists in the class. Keep all campaign costs.

* The ratio \(g(y)=(y-\alpha)/(y-\beta)\) evaluated at all
  primitive \(2D\)-th roots should have a single fifth-power
  class if a split occurs. Check three sets of auxiliary
  primes q that are 1 modulo 5. For \(\alpha+\beta\ne0\)
  use the reviewer's trace-zero line at \(q=Dk+1\), k odd.
  For opposite roots with \(\alpha\beta\ne1\), use the
  norm-one torus at \(q=2Dk-1\). For the remaining pair
  \(\{i,-i\}\), use a split field at \(q=2Dk+1\). Grant
  \(D>5\sqrt q+10\). Require prime products exceeding
  \(2^{1640}\) separately for each case and grid. Use
  trial division and an independent progression count.
* At each of the three types take the first two suitable
  primes with D a power of two from 1024 through 8192,
  increasing D then k, k at most 100. Check every primitive
  root directly by quadratic field arithmetic. Compare the
  direct fifth-class test to an independent norm calculation.
  Use split pairs (2,3), (2,−2), (2,1/2), conjugate pairs
  \(1\pm u,\pm u\) for the least positive nonsquare
  \(u^2\), and \(\pm i\) in the split case. Require
  counterexamples to the norm obstruction using the
  reciprocal pair on the torus and opposite split roots
  on the trace-zero line. Keep separate tallies for
  applicable and deliberately exceptional tests.
* Use exact counts, one low-priority offline CPU thread
  and no target-size primality tests, training or cloud.
  Accept the exclusion only after independent proof
  review and arithmetic agreement. The dihedral case
  with four branch values stays separate.

### Additional checks after the auxiliary fields

The field controls distinguished all five classes except in
the four predeclared cancellation panels. Check the step back
to rational maps by constructing
\(f=\phi^{-1}\circ(T\mapsto T^5)\circ\phi\) for
\(\phi(T)=(T-\alpha)/(T-\beta)\) with the pairs
\(1\pm\sqrt2,\ \pm\sqrt2,\ \pm i,\ 2\pm\sqrt3\).
The last pair is reciprocal. Factor the compositions at D
equal to 2, 4, 8 and 16. Expect a failure at D = 2 with
branches \(\pm i\), where primitive values are themselves
branch points. Record any other small failures without
extrapolation. Check the derivative numerator and coprimality
of the original maps by exact polynomial arithmetic.

## Result and remaining cases

A degree-five rational map over any real field cannot have
geometric monodromy the full affine group on five letters.
For the cyclic group of order five with quadratic conjugate
branch values, **every** map in the protocol gives an
irreducible \(A^D+C^D\) at both production exponents.
This includes the reciprocal case where the first norm
test can be constant. The argument allows any rational
change of variable on the source.

Together with the [large-group bound](gfn_discovery_grid_fivecycle.md#result-and-scope)
and the [rational ramification bound](gfn_discovery_grid_quintic.md#result),
this leaves just the dihedral case with four branch values
in the height-159 class at \(D=2^{23}\). Indeed for the
dihedral signature with three branch values the unique
total point is rational by Galois invariance. At \(D=2^{21}\)
the bounds for the large groups also depend on height
and branch count.

## Reflection of the branch loops

Write the affine group as \(x\mapsto ax+b\) over the field
of five elements. Its unique subgroup of order five consists
of translations and the normalizer of that subgroup in
\(S_5\) is the affine group itself. Thus the affine group
is self-normalizing. Its quotient by translations is the
group of slopes of order four.

Over the complex numbers inertia generates the geometric
group, and the product of suitable positive branch loops
is one. To generate all slopes requires an element of
order four. Its permutation fixes one point and cycles
four others, of index three. Other possible nontrivial
indices are two and four. Total index eight therefore
requires orders \(4,4,2\). The last slope is −1, so
the two primitive slopes must be equal.

Choose a real base point away from all branch points.
Complex conjugation permutes its five preimages and
normalizes geometric monodromy by conjugating lifted
paths. It must act by an inner automorphism, preserving
the slopes. But it sends each positive loop to a negative
one around the conjugate point, up to conjugacies. The
two order-four slopes would have to be closed under
inversion, impossible for a repeated primitive slope.

An alternative checks this on the regular cover. Its
degree is 20, and Riemann–Hurwitz gives genus one from
the same three orders. The action on the one-dimensional
space of holomorphic differentials at an order-four
fixed point has primitive fourth-root multiplier, seen
in a local parameter. Complex conjugation lifts to the
regular cover since it preserves the monodromy kernel.
It conjugates the multiplier to its inverse, whereas
an inner automorphism preserves this character. The
[finite check](gfn_discovery_affine_descent.py) found
normalizer size 20 in all 120 permutations. With the
involution last there are 20 generating tuples for each
primitive slope, all with the first two slopes equal.

## A common fifth-power class

Let \(f=A/C\) have cyclic geometric monodromy of order
five. Each nontrivial branch has index four, so there
are two, both totally ramified. If the two values are
not rational they are the two roots \(\alpha,\beta\)
of a primitive irreducible \(aT^2+bT+c\) over the
rationals. Neither is zero or infinity. The two ramified
preimages are individually rational over the quadratic
field because each is unique above its value. Therefore
over that field
\[
 g(f(t))=d M(t)^5,\qquad
 g(y)=(y-\alpha)/(y-\beta),
\]
with M fractional linear. This follows by comparing the
zero and pole divisors. Choose a rational point \(t_0\)
and normalize M to be one there, so \(d=g(f(t_0))\).
A pole of f gives \(d=1\).

Put \(K=\mathbb Q(\zeta)\) for a primitive \(2D\)-th
root and \(E=K(\alpha)\). The equation \(f(t)=\zeta\)
has degree five and no pole among its solutions. Each
solution generates a field containing K. A splitting of
the degree-\(5D\) composition over the rationals implies
reducibility of the fiber over K, hence also over E.
Over E it is equivalent by a fractional linear change to
\(z^5=g(\zeta)/d\). By the prime-degree binomial criterion
a split forces \(g(\zeta)/d\) to be a fifth power in E.

Every conjugation of \(\zeta\) extends to E and either
fixes the two branch values or swaps them. In the latter
case it also inverts d and the function g. Hence at all
primitive roots \(\zeta_i\), the quantities \(g(\zeta_i)/d\)
are fifth powers in the same field. In particular **all
ratios** \(g(\zeta_i)/g(\zeta_0)\) are fifth powers. Taking
ratios before reduction eliminates any need to bound the
prime support of d or to pick a small rational argument.

## Three ways to reduce the ratios

Use one place of E above a prime \(q\equiv1\bmod5\)
avoiding \(ac(b^2-4ac)\). In each of the first two
cases \(q^2\equiv1\bmod 2D\). The quadratic branch field
is unramified at q, so the residue field of the compositum
embeds in \(\mathbb F_{q^2}\). The primitive roots remain
distinct. Below, a superscript \(\sigma\) on g conjugates
its coefficients by q-power Frobenius.

**Trace zero.** If \(b\ne0\), also avoid b and take
\(q=Dk+1\) with k odd. For a primitive root y we have
\(y^q=-y\), so y cannot be a branch value. A rational
reduction would force \(y=0\), and a conjugate pair
would have sum zero. The roots are precisely
\(y=y_0t^k\) with \(t\in\mathbb F_q^*\). Use
\[
 h(t)=g(y)g^\sigma(-y).
\]
This is a rational function over \(\mathbb F_q\)
giving the norm at rational t. With split branches its
zeros before pullback are \(\alpha,-\alpha\) and poles
\(\beta,-\beta\), which cannot coincide by the exclusions.
With conjugate branches the zeros are \(\alpha,-\beta\)
and poles \(\beta,-\alpha\), again disjoint. The
geometric orders after pullback have magnitude one or
two at a total of at most \(4k\) distinct points.

**Norm one.** If \(b=0,\ c\ne a\), avoid \(c-a\) and
take \(q=2Dk-1\). Now \(y^q=1/y\). A primitive root
cannot be a split branch, and conjugate branches could
only contain it if \(\alpha\beta=1\). The roots are
exactly \(y=y_0z^{2k}\) for z on the norm-one torus.
Use
\[
 h(z)=g(y)g^\sigma(1/y).
\]
For split branches cancellation would require
\(\alpha\beta=1\). For conjugate branches cancellation
would require a branch fixed by inversion, hence rational.
The possible orders have magnitude one or two, at most
\(8k\) points in all. Over the algebraic closure z is a
multiplicative coordinate. The two added points on the
projective compactification have no zeros or poles here.
Conjugation acts on the coordinate by inversion and
exchanges the factors in h. The compactification is a
genus-zero curve with \(q+1\) rational points, all on
the torus. For example parametrize it by
\(z=(u-\theta)/(u+\theta)\) with \(\theta^q=-\theta\ne0\).

**Split.** If \(b=0,\ c=a\), the branches are
\(\pm\sqrt{-1}\) and lie in K. Take \(q=2Dk+1\).
All reductions are in \(\mathbb F_q\), and primitive
roots have order greater than four. Use
\(h(t)=g(y_0 t^{2k})\) directly. There are \(4k\)
simple zeros and poles in total.

In every case divide h by its value at parameter one.
The ratios proved above are units at the chosen place,
so their fifth roots are units too. Taking the norm in
the first two cases gives fifth powers for the normalized
function at every parameter of interest. The compact
smooth curve obtained by adjoining its fifth root is
geometrically connected since a divisor order is prime
to five. If there are r geometric zeros and poles, the
tame genus formula gives \(2g_{\rm curve}=4(r-2)\).
There would be at least \(5(q-1)\) rational points in
the trace and split cases or \(5(q+1)\) on the torus.
The curve Weil bound gives at most
\(q+1+4(r-2)\sqrt q\). These inequalities contradict
\(D>5\sqrt q+10\). In the trace case use \(q-1=Dk\)
and \(r\le4k\), on the torus \(q+1=2Dk,\ r\le8k\),
and in the split case \(q-1=2Dk,\ r\le4k\).

## Heights and prime inventories

The homogeneous branch discriminant of the quintic is
an integer multiple of the fourth power of the primitive
quadratic \(\Theta\), since each branch has index four.
The [Mahler bound](gfn_discovery_grid_fivecycle.md#transferring-the-bound-to-characteristic-zero)
therefore gives
\[
 M(\Theta)^4\le 220^4 2^{8\cdot159}/125,\qquad
 \max(|a|,|b|,|c|)\le 2 M(\Theta)<2^{326}.
\]
Let m be b, \(c-a\), or 1 respectively. All excluded
primes divide the nonzero integer \(ac(b^2-4ac)m\),
of magnitude below \(10\cdot2^{5\cdot326}<2^{1640}\).
Use trial division in increasing k and stop at the first
product exceeding \(2^{1640}\) in each case.

| Level | Type | Count | Last k | Last q | Product bits |
| ---: | --- | ---: | ---: | ---: | ---: |
| 21 | Trace | 52 | 4175 | 8755609601 | 1641 |
| 21 | Torus | 53 | 2018 | 8464105471 | 1671 |
| 21 | Split | 52 | 2385 | 10003415041 | 1644 |
| 23 | Trace | 49 | 4845 | 40642805761 | 1656 |
| 23 | Torus | 49 | 2442 | 40969961471 | 1656 |
| 23 | Split | 49 | 2370 | 39762001921 | 1662 |

An independent sieve matched all six products. The
smallest excess was .22692109 bits on the level-21 trace
list. The proof needs just one admissible prime for each
map, even if the map depends on the row.

## Finite controls and resource cost

Each of 18 applicable panels met all five residue classes.
The opposite split pair on both trace panels and the
reciprocal split pair on both torus panels were constant,
demonstrating why a single reduction type is insufficient.

| Mode | D | q | Largest class sizes in protocol order |
| --- | ---: | ---: | --- |
| Trace | 1024 | 15361 | 220, 1024, 218, 215, 209 |
| Trace | 1024 | 25601 | 232, 1024, 222, 215, 209 |
| Torus | 1024 | 8191 | 222, 240, 1024, 216, 230 |
| Torus | 2048 | 8191 | 446, 426, 2048, 420, 424 |
| Split | 1024 | 40961 | 220 |
| Split | 2048 | 40961 | 448 |

The [replay](gfn_discovery_affine_descent.py) checked
quadratic-field powering against the direct norm formula
on all 28,672 parameter and branch-pair combinations.
A separate enumeration at the same six field sizes
confirmed distinct classes and the constant controls.
For the rational examples put \(u=T-c_0\) and branches
\(c_0\pm\sqrt d\). The conjugated fifth power is
\[
 f=c_0+\frac{u^5+10du^3+5d^2u}{5u^4+10du^2+d^2}.
\]
The derivative numerator is \(5(u^2-d)^4\), with
coprime numerator and denominator in every case.
Of the 16 compositions, 15 were irreducible and the
one with D = 2 and branches \(\pm i\) was an irreducible
quadratic to the fifth power up to a scalar. This is
outside the proved range.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_affine_descent.py
~~~

The two M4 runs used 1.02 CPU / 1.04 summed elapsed
seconds, peak RSS 45,187,072 bytes. Independent checks
used .18 CPU / .21 elapsed, peak 23,232,512 bytes.
No training, accelerator, cloud or target powers.
The covered identities remove zero of the 4,301,440
five-factor 32-bit survivors or the 3,129,803 measured
shift-four 46-bit survivors. Give recognition zero cost.
Credit 0%, 1× against the [funded comparison](gfn_discovery_survival.md#joint-support-and-revised-50-price)
at 112,524.691365 / 113,642.000729 T4-years with
screening, full tests, recovery, proof, independent
replay and audit. These results concern factorization
identities, leaving individual integer divisibility open.

The next case is the four-reflection dihedral cover.
Test whether the trace-zero and norm-one reductions
can separate its two conjugate branch sets. In that
case the fifth-power argument would require new work
on the quadratic intermediate cover.
