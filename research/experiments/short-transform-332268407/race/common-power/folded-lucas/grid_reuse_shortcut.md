# How hard is recognizing the short M521 proposals?

The [elliptic construction](grid_reuse_construct.md) produces a proposed
witness with at most 434 modular products. Can short identities check
its order as well? For random seeds the following lower bound applies
even to tests that read parts of the binary representation, branch on
Jacobi symbols and see the original seed alongside the proposal.
[Reduced checks](grid_reuse_shortcut.py)

Let t count variable field products and divisions, c count quadratic
character queries, and \(w_j\) be the widths of contiguous bit windows
read from field residues. Give the process arbitrary constants, free
affine arithmetic and up to \(2^{78}\) equality tests. All counts bound
each path. Define
\[
                    C=t+c+\sum_j(w_j+56).
\]
The process may use up to \(2^{78}\) independent proposals, combine
information across them adaptively and choose which to accept.
Suppose it accepts at least half the time when the candidate is prime,
and always rejects when every proposed order falls below the required
P-power. Then the table gives necessary costs.

| Required order property | Minimum C | Single-bit reads if t and c are zero |
|---|---:|---:|
| Elliptic, order \(P^e\) | 166,095,104 | 2,913,950 |
| Scalar, order \(P^{2e}\) | 166,095,625 | 2,913,959 |
| Elliptic, order divisible by \(P^{159460}\) | 59,698 | 1,048 |

The units describe an arithmetic and query model. They have different
actual costs. These bounds apply to recognizing those specified
orders on uniformly sampled inputs. They leave open a method using
a special fixed seed, an unrestricted bit-level implementation, or
a primality proof accepting other orders. In particular, rejecting
all short-order inputs on a prime is stronger than the requirement
of rejecting composites. The weak elliptic row measures a relaxed
order requirement only.

## The short-order comparison

Fix a prime \(N=1+k^2P^{2e}\) from the grid, with \(P=2^{521}-1\),
\(e=318803,\ 2^{43}<k<2^{44}\). All calculations have field
\(\mathbf F_N\). Use either source of independent proposals.

* On \(E:y^2=x^3-x\), a uniform point R gives \(Q=[k]R\). Grant
  both affine coordinates of R and Q free. The group is \(E[kP^e]\)
  by the [Gaussian argument](grid_reuse_construct.md#why-one-small-scalar-is-enough-at-a-prime).
  Replacing R by \([P]R\) guarantees the proposal has order dividing
  \(P^{e-1}\). For the relaxed test use \([P^{e-159460+1}]R\).
  The degree A of each replacement as a map of curves is the square
  of the multiplier.
* For the [scalar calculation](grid_reuse_recognize.md), take a uniform
  unit g and grant \(g,\ g^{k^2}\) free. A full order \(P^{2e}\) of
  the latter is equivalent to passing the last two comparisons of the
  scalar calculation when powered from g. Replacing g by \(g^P\)
  guarantees order dividing \(P^{2e-1}\). Here the curve is the
  projective line and \(A=P\).

An elliptic seed with \([k]R=O\) is invalid. Extend the procedure to
reject if one of these exceptional seeds is drawn. Omitting them from
the original distribution costs at most \(2^{78}k^2/(N-1)<1/4\) in
probability. Hence the hypothesized success rate gives an unconditional
acceptance probability greater than \(1/4\). After replacing all seeds,
acceptance is zero. Replace them one at a time, fixing the other inputs
and the private coins for each comparison. It suffices to bound one
change in acceptance probability.

## Rational arithmetic and adaptive branches

Work on the smooth curve X of the one seed being changed. Before
the change use the identity map and afterwards use its replacement u.
Both are nonconstant and the latter has odd degree A. They induce
injective pullbacks on rational functions, so all formal identities
take the same branches before and after.

Initially all visible coordinates have a common pole bound of degree
below \(2^{90}\). On E use the divisor \(3[O]+3[k]^*[O]\) since the
coordinate functions have poles of orders 2 and 3 at O. On the line
use \(k^2[\infty]\). Maintain numerators and one common denominator
in the space of rational functions with poles bounded by a divisor D.
A product squares the denominator, while a division multiplies it by
the numerator of the divisor. Multiplying the other numerators by the
appropriate factor preserves all values. Each operation replaces D
by \(2D\). Along a path every field value thus has degree at most
\(2^{90+t}\) as a rational map. After either input substitution
the bound is
\[
                          U=A\,2^{90+t}.
\]

For a generic path fix all character and bit responses, branch on
equality according to identities in the function field and handle
identically zero character arguments or denominators directly.
Other exceptional cases occur only at zeros or poles of the values
queried, denominators or differences tested. For a given path the
union has at most \(2^{82}U\) geometric points, charging two divisors
of degree at most U for each expression and including the initial
punctures. We only need to consider \(C<2^{28}\). There are fewer than
\(2^{79}\) relevant tests and operations. Any first departure from
the formal equality or nonzero branches belongs to this exception
set on a generic completion of its earlier responses.

## The cost of observing words

A width-w observation starting at bit i of a least nonnegative
residue is an interval indicator modulo \(M=2^{i+w}\). Trim leading
bits above the field width so \(M\le2N\). On the cyclic grid of
length M, the normalized Fourier coefficients have absolute sum
at most \(2+\log M\), by bounding each nonzero frequency a by
\(1/(2|a|)\) with centered representatives. Changing a single
exponential \(\exp(2\pi i av/M)\) to the grid of length N costs at
most \(4+\log N\) in absolute sum. Its normalized coefficient at b
is bounded by
\[
            \min(1,1/(2N\|a/M-b/N\|)),
\]
and the two sides of the nearest frequency give the harmonic bound.
Thus the indicator on field residues has Fourier absolute sum below
\(2^{56}\), using \(N<2^{332192814}\).

On the good part of each path a character response has indicator
\((1\pm\chi(h))/2\), with expansion of absolute sum one.
After multiplying these indicators together, every summand is
\[
                   \chi(H)\exp(2\pi i f/N)
\]
for a product H of at most c arguments and a linear combination f
of field values. Their degrees after substitution are at most
\(cU\) and U respectively. In the latter bound all values use the
common denominator from the last step. Each word contributes a
factor \(2^{56}\) to the absolute sum of coefficients.

## Why replacing a seed hides its order

Consider f and H before substitution. If f is constant and H is a
square over the algebraic closure of the function field's constants,
the displayed summand is constant outside the exceptional points
and has the same value after substitution. Indeed Frobenius multiplies
a geometric square root by a fixed sign. That sign gives its quadratic
character at every regular nonzero rational value. Conversely a
geometric nonsquare stays a nonsquare after pullback by u. Taking
the field norm of a purported square root would make \(H^A\) a
square, impossible for odd A. Nonconstant f also stays nonconstant.

For completeness, the remaining sums have square-root cancellation.
All degree bounds needed below satisfy \(2U<N\) in the range where
the conclusion is nontrivial. For a nonconstant f on a curve of
genus g the additive Weil bound is
\((2g-2+\sum_j(d_j+1))\sqrt N\) away from the poles of orders
\(d_j\). A positive pole order smaller than N rules out an
Artin–Schreier phase. For a geometrically nonsquare H pass to the
smooth model of \(z^2=H\). Riemann–Hurwitz gives genus at most
\(1+cU\) since there are at most \(2cU\) branch points. The mixed sum
is the additive sum upstairs minus the one downstairs, up to omissions
over zeros and poles. The lifted additive phase has degree at most
\(2U\). This gives \((2c+6)U\sqrt N\) before omissions. When f is
constant, Hasse–Weil on the two curves gives at most
\((4+2cU)\sqrt N\) before omissions. For a geometric square H and
nonconstant f, just use the base-curve bound.
[Related double-cover estimate](grid_reciprocal_conic_bounds.md)

Omitting the exceptional points costs at most three terms per base
point in the double-cover comparison. Divide by \(N-1\), the size
of either seed domain before omissions. Including both substitutions,
the omitted terms and exceptional arithmetic paths costs less than
\(2^{90}U/\sqrt N\) per generic path before its Fourier absolute-sum
factor. This generous constant also covers the consistent constant
terms, which cancel on the common domain.

Each sign creates two generic children and a word of width w at most
\(2^w\). Weighting children by their Fourier costs and inducting up
the tree gives an overall factor at most \(2^C\) including arithmetic,
even for different path lengths. Finally sum over at most \(2^{78}\)
seed changes. Since \(\sqrt N>2^{166096405}\), the total change is
strictly below
\[
                   2^{C+90+90+78+\log_2 A-166096405}.
\]
Use \(\log_2 A<1042,\ 521,\ 318688\cdot521\) respectively. Below
each stated integer cost the change is less than \(1/4\), a
contradiction.

## Reduced controls

For \(P=3\) the replay exhausts all curve points and nonzero field
elements at three prime N. It enumerates abscissas with their
multiplicities, uses the tripling map for the elliptic substitution,
and cubing for scalars. All shifted proposals fail their full-order
tests. The last two columns give the total variation distance of one
specific adaptive transcript before and after substitution. A
quadratic character chooses a three-bit offset, and the word and
proposal enter a second character. For points, the transcript
comparison conditions on valid proposals.

| Field size | Full-order point seeds | Full-order scalar seeds | Point TV | Scalar TV |
|---:|---:|---:|---:|---:|
| 1,297 | 1,152 | 864 | 0.300000 | 0.105710 |
| 331,777 | 294,912 | 221,184 | 0.013837 | 0.004069 |
| 746,497 | 663,552 | 497,664 | 0.013454 | 0.003522 |

The replay also checks the two Fourier-grid estimates on 29 windows
and tests the quadratic, mixed and constant character cases. The
table concerns one small probe tree. The general bound comes from
the argument above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reuse_shortcut.py
~~~
