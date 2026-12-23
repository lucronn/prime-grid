# Lifting the cube mask to unary theta series

## Protocol · 2026-12-19

For the [five-input cube](quadratic_line_radius_strip_singular_cancel_cube.md)
lift each bit to an integer \(r\) with extra degree
\(B r(r-1)/2\). The two zero-energy values are
the original bit. Use a common \(B\) to kill the
first positive energy by one wheel congruence.
Test a fixed lower value of \(B\) using disjoint
wheel primes for successive energies. Include the
expanded support and the common section retained.

Try to cover the sampled addresses directly by
fewer unary quadratics. Allow the quadratics to
depend on all five inputs. Separately test whether
one can drop or retag fixed vertices on the actual
prime distribution. Seek a positive lower bound
for every clean singleton via three competitors.
Use the [cube joint rates](quadratic_line_radius_strip_singular_cancel_cube.py)
and count dependent quartets explicitly.

* At dimensions three and four check dependent
  quartets through a fixed vertex by integer
  matrix rank. Compare all assignments of primes
  on the three-cube with the singleton inequality.
  Reproduce the production size bounds without
  forming any production powers.
* Use \(t=3,\ R=17,\ m=3D\cdot5\cdot17\),
  \(C=8m+D(2D^{-1}\bmod255)-1\), \(D=2^a\),
  first \(a=13,15\), then \(a=17,19\).
  Compare the first-shell lift to direct binary
  expansion on the zero, four unit and all-ones
  direction parameters, with translations zero
  and one. Include every signed first-shell term
  and test dropping the wheel constraint.
* Check the fixed-degree construction on a
  four-energy version using small wheel primes
  and every residue for the common translation.
  Require all surviving masks to match the predicted
  exceptional-residue criterion. Check the
  quadratic enumeration by integer interpolation
  on miniature labels. Reject any identity on
  one mismatch. Use one low-priority local thread.

Before the first run increase the miniature center
from \(8m\) to \(2^{30}m\) in both lift controls.
The three-direction all-ones offset already
exceeds eight wheel steps, whereas the production
offsets are tiny compared with the initial label.
Use one of 5, 11, 13, 17 per energy in the
four-energy control. Test every independent
quartet of the three-cube for a quadratic fit on
the fully projected grid at zero and three unit
parameters. Retain small-scale counterexamples.

## One extra variable, or one ordinary theta product

Use the [cube notation](quadratic_line_radius_strip_singular_cancel_cube.md)
\(t=23,\ L=2^t,\ R=2L+1,\ Q=LR,\ W=m/24\),
\(J=2^{166098000}\). Write
\[
   b_v=\sum_i d_i v_i,\quad b_*=\sum_i d_i,\quad
   N_*=C+m(u+b_*),\quad A_*=(N_*-7)/24 .
\]
The bit directions obey \(d_i=2^i\bmod Q\).
For \(\mathbf r\in\mathbb Z^t\) put
\(h(\mathbf r)=\sum_i r_i(r_i-1)/2\).
The original mask is the constant coefficient in
\(y\) of
\[
    \prod_i \sum_{r\in\mathbb Z}
          (\alpha^{2^i}q^{Wd_i})^r y^{r(r-1)/2}.
\]
Only bits zero and one have zero energy. More
substantively, the auxiliary extraction can be
eliminated while retaining exact equality at the
requested label. Define
\[
     \Theta_i(q;B)=\sum_{r\in\mathbb Z}
          \alpha^{2^i r} q^{Wd_i r+B r(r-1)/2}.
\]
These are ordinary power series for \(B>W b_*\).
By Jacobi's triple product
one factor is
\[
    E(q^B)\prod_{j\ge0}
      (1+\alpha^{2^i}q^{Bj+Wd_i})
      (1+\alpha^{-2^i}q^{B(j+1)-Wd_i}).
\]

### An exact first shell

Choose the first \(B\ge C/36\) satisfying
\[
       W/R\mid B,\qquad
       24B=N_*-(3L/2)m\bmod R^2 .
\]
The factors of \(R=97\cdot257\cdot673\) occur
exactly once in \(W\), so this is one class
modulo \(WR\). Since \(b_*=L-1\bmod R\), only
\(u\bmod R\) is required from the draw. Then
**on every input**
\[
   [q^{A_*}] E(q)^7\prod_i\Theta_i(q;B)
       =\sum_v\alpha^{L-1-\iota(v)} f(C+m(u+b_v)).
\]
Here \(f(N)=\tau(N)/2\bmod2\) on the positive
labels seven modulo 24.

Indeed a signed vector presents the Euler marker
with label
\[
        N(\mathbf r)=N_*-24Bh(\mathbf r)-m\sum_i d_i r_i .
\]
For \(h\ge2\) the removed amount is at least
\(h(24B-m b_*)>N_*\), since \(r_i\ge-h\)
and \(m(u+b_*)<2^{-300}C\).
When \(h=1\), exactly one bit has become
\(-1\) or 2. Thus
\[
      -L/2\le\sum_i 2^i r_i\le 3L/2-1 .
\]
This interval misses \(3L/2\bmod R\). The new label
is divisible by \(R\) but not \(R^2\), since it is
\(m(3L/2-\sum_i 2^i r_i)\bmod R^2\).
Some prime of \(R\) occurs exactly once. None
are seven modulo 24, which forces a zero by the
[marker classification](quadratic_line_radius_strip_riesel.md).
The original \(2^{23}\) terms remain.

### Trading precision for more shells

There is also one **fixed** \(B\), chosen before
the draw, with an error probability below
\(2^{-160}\) at \(H=32768\) allowed positive
energies. The bound uses only the input distribution.

For each \(1\le h\le H\) choose a disjoint set
of 16 wheel primes in \((2^{23},2^{25}]\) different
from seven modulo 24. Call their product \(P_h\)
and let \(P=\prod_h P_h\). There are enough primes.
Of the [2,063,689 primes through the cutoff](quadratic_line_radius_strip_riesel.md),
fewer than 670,000 lie below the lower endpoint and
fewer than 600,000 are in the excluded residue,
by the [prime-count and Brun–Titchmarsh bounds](quadratic_line_radius_strip_singular_quarter_probes.md).
Choose the first \(B\ge C/(24(H+1/2))\) with
\[
    W/P\mid B,\qquad 24hB=C\bmod P_h\quad (1\le h\le H).
\]
All moduli are coprime, giving one class modulo
\(W\). This requires 524,288 small primes and a
product of at most 13,107,200 bits in addition
to the wheel arithmetic.

All terms above energy \(H\) overshoot by the
same inequality \(h(24B-m b_*)>N_*\). At energy
\(h\le H\) every vector remains in range.
The gap \(C/(2H+1)\) exceeds the rounding and
linear shifts, bounded by \((H+1)(24W+m b_*)\).
For \(1\le h\le H\), every prime of \(P_h\)
divides \(N(\mathbf r)\). A nonzero marker requires
\(P_h^2\mid N(\mathbf r)\). Conditional on the four
directions, division by \(P_h\) gives a single
class for \(u\bmod P_h\), since \(m/P_h\) is a
unit there. Its probability is at most
\(1/P_h+1/J<2^{-367}\).
All viable entries are in \([-255,256]\), so there
are at most \(512^{23}=2^{207}\) signed vectors
in total. The union bound proves the claim.
One must subtract this additional error if using
the fixed lift for discovery.

The lower value of \(B\) costs a larger number of
ordinary theta terms. In fact, except with
probability at most \(2^{414}/J\), **all viable
signed vectors give distinct exponents**. For
two different vectors let \(T(x)=\sum_i(r_i-r'_i)x^i\).
If \(T\) vanished at 4, 8, 16 and 32, its lowest
nonzero coefficient would be divisible by
\(4\cdot8\cdot16\cdot32=16384\), by removing the
power of \(x\) and dividing by four monic linear
factors. The coefficient has magnitude at most 511.
Hence equality of the exponents fixes at most one
value of one independent direction parameter when
the others are fixed. Sum over pairs. Taking all
entries from \(-52\) through 53 already gives
\(106^{23}>2^{154}\) terms in range, since
\(23\cdot53\cdot52/2<32768\).
At a bit per term and 320 GB/s, explicit expansion
would take over \(2^{87}\) years. Applying the
wheel argument first recovers the original task.
The exact and fixed lifts preserve a common section
of size \(W/R\) and \(W/P\), respectively, both
smaller than the original \(W\).

## Can a short list of quadratics cover the mask?

For the actual random draw, except with probability
below **\(2^{-41000000}\)**, every integer-valued
quadratic of degree two takes at most four vertex
addresses as values. Its coefficients, the order
of the chosen addresses and the integer parameters
can all depend on the full input. This holds for
the original Euler addresses, every intermediate
common dyadic section and the full wheel section.
It also holds for the complementary mask shifts
and the higher addresses after the 23 additional
binary sections, including the carry.

Fix four affinely independent vertices, the last
parameter \(X_5\), and one section. The addresses
have form \(a_0+V z\) with \(V\) the remaining
factor of \(W\), \(0\le z<T_0=2^{170}J\).
By the [nonzero four-point determinant](quadratic_line_radius_strip_singular_cancel_cube.md)
their four indices specify at most one choice
of \(u,X_2,X_3,X_4\). There are at most \(T_0^3\)
possibilities for the first three addresses \(y_i\).

Translate the integer parameter for the first
address to zero. For a fit by an integer-valued
quadratic \(A(t)\), the other two parameters
divide \(2(y_i-y_1)\) since \(2A(t)\) has integer
coefficients. Each signed choice fixes the whole
quadratic by interpolation. The absolute differences
after doubling are below \(2^b\) for
\(b=166085108+166098000+170-3\). Use
\[
                  \tau(N)\le2^{262144}N^{1/16}.
\]
For primes at least \(2^{16}\) this follows from
\(e+1\le2^e\). For the fewer than \(2^{16}\)
smaller primes use \(e+1\le16\cdot2^{e/16}\),
by grouping the exponents in blocks of 16.
So there are at most \(4\cdot2^{524288+b/8}\)
quadratics for these three values.

Each meets at most \(16\sqrt{T_0}\) possible
fourth addresses by the [quadratic progression
bound](quadratic_line_radius_strip_singular_cancel_euler.md).
The odd part of the step is squarefree, has
prime factors at least five and is below \(T_0\).
Taking all ordered quartets and section choices
gives the probability bound
\[
   2^{92+27}\,
   \frac{T_0^3\cdot4\cdot2^{524288+b/8}
                         \cdot16\sqrt{T_0}}{J^4}
   \le 2^{-41001082}.
\]
Subtracting an address from the top one preserves
the existence of a quadratic fit.

For an additional \(0\le p\le23\) binary sections
the higher addresses have form
\(\lfloor(h_0+u+b_v)/2^p\rfloor\), with \(h_0\)
the fixed wheel quotient. Fixing \(u\bmod 2^p\)
restores all discarded digits of all four indices,
since \(b_v=\iota(v)\bmod L\). This costs at most
\(2^{23}\) possible preimages in the same count,
now using \(V=1\). For the mask shifts
\(\lfloor b_v/2^p\rfloor\), add the common translation
\(\lfloor u/2^p\rfloor\) before the same argument.
All these values are distinct unless every direction
parameter vanishes. At the highest differing bit
each positive direction parameter contributes
at least \(Q\) more than all lower bits combined.
The exceptional draw has probability \(J^{-4}\).
The additional levels and both address choices
leave the total below \(2^{-41000000}\).

Finally, an affine plane in a binary cube contains
at most four vertices by projection to two
independent coordinates. Any five include an
independent quartet, proving the claim.

Consequently an exact cover of the full mask
requires at least \(2^{21}\) unary supports even
allowing arbitrary weights and subsets of each
quadratic. There is also an output-only implication
when the list is chosen from the four directions
before seeing the common translation. Retain only
terms at actual vertices, using supports on the
complementary mask shifts. These shifts are
independent of \(u\). At fixed directions each
selected vertex has probability at most \(h_1+e\)
of a mark, with \(h_1,e\) the [cube marginal and
composite bounds](quadratic_line_radius_strip_singular_cancel_cube.md).
For \(K\) supports the chance of any nonzero
readout is at most
\[
                 4K(h_1+e)+2^{-41000000}.
\]
Under Dirichlet GRH this requires at least
932,552 supports for a half chance and 1,035,420
to reach the cube's .555154046426 floor.
The output bound permits coefficients selected
after the translation. It assumes no extra inputs
off the cube. Products of theta factors can reach
many more vertices, as the first lift demonstrates.

## Clean singletons at every address

For a different obstruction use the actual prime
and mark distribution. Let \(L_i,H_i\) denote
the joint bounds on \(i\) affinely independent
vertices in the [cube calculation](quadratic_line_radius_strip_singular_cancel_cube.md).
Every triple of distinct vertices is independent.
The number of dependent quartets through one
specified vertex is
\[
                   D_4=(3^t-2\cdot2^t+1)/2 .
\]
Complement coordinates to move the vertex to zero.
The other three must be two nonempty disjoint
indicator vectors and their sum. Indeed overlapping
incomparable sets would exhibit all three patterns
10, 01 and 11, preventing a fourth binary linear
combination in their span. For nested sets take
the smaller one and the difference. The count now
assigns each bit to one of the two sets or neither,
removes empty sets and forgets their order.

Apply inclusion-exclusion through three competitors
to the event that the chosen vertex alone is prime.
Use the triple upper bound on dependent quartets.
Before any composite debit the lower bound is
\[
 a=L_1-(L-1)H_2+\binom{L-1}2L_3
       -\left(\binom{L-1}3-D_4\right)H_4-D_4H_3 .
\]
With the same GRH assumption, the chosen clean
singleton has probability at least
\(a-Le\ge1.4636\cdot10^{-8}\). Summing the disjoint
prime events before charging composites gives
\(La-Le\ge.303541315941\) for a clean singleton
anywhere. The empty support has probability at least
\[
         1-LH_1+\binom L2L_2-\binom L3H_3-Le
                  \ \ge\ .270802806149 .
\]
Thus even an affine identity among fixed vertex
amplitudes must match the constant and every
individual coefficient. Changing any fixed set
of \(k\) weights and keeping the constant has
error probability at least \(ka-Le\). These
witnesses use genuine primes on the same wheel.
They do not restrict all input-dependent formulas.

## Checks and price

The exact lift passed 48 rows and 1,152 signed
first-shell terms. Dropping the wheel condition
changed 24 of 24 answers at the first two heights
and 20 of 24 at the fresh heights. On the
four-energy control, 128 vectors contributed
1,616 residue checks. All 22 surviving marks
lay in the predicted exceptional classes.
Both dependent counts, six and 25, agreed and
all 256 small singleton inequalities passed.
Among 58 independent quartets per parameter
choice the zero vector and the units at powers
two, three and five gave 20, 2, 2 and 0 quadratic
fits respectively. The production estimate uses
the actual input sizes, with no extrapolation
from these small fit frequencies.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cube_theta.py
~~~

One M4 run used .17 CPU seconds, .20 wall seconds
and 33,718,272 bytes peak RSS. No production
powers, training, cloud or GPU. The [cube budget](quadratic_line_radius_strip_singular_cancel_cube.md)
leaves 15,660,524–17,730,512 seconds for the
coefficient after visits, reserve, proof and
independent replay. The new lifts give no measured
reduction. The next test is a contraction using
the linked directions inside a product, without
enumerating its signed terms.
