# The repeated digit in the one-word Euler query

## Protocol · 2026-12-19

Test a recurrence across the 55,365,471 identical
base-four sections in the [one-word query](quadratic_line_radius_strip_singular_one_word.md).
For the normalized states try a degree-three update in
the newest variable over the preceding signed-class field.
For the raw sections try even a pointwise Boolean rule.
Require the obstruction to hold at the actual finite
precision. A shortcut for the single final readout
would still need its own cost model.

An exploratory search found the small prime 967 and
checked the first local congruences. Fix those choices
before the series checks. Test the following predictions
and reject each identity on one discrepancy.

* At levels 0 through 5 on indices 0 through 63, then
  levels 0 through 6 on fresh indices 64 through 127,
  compare the Euler sections with direct counts of
  divisors below the square root. Require full row rank.
  Record the singleton and zero patterns observed.
* Verify each fixed prime, valuation, lifting condition,
  nonsquare certificate and production inequality.
  Check both signs of every distance through 10,000
  covered by the explicit small primes. Test the
  exceptions to the first five congruences separately.
* Use binary elimination at depth one, then fresh depth
  two, through \(\lfloor.055D^3\rfloor\) in the original
  variable. Require full rank for all the products below
  both with and without alignment by Frobenius. Work
  locally on one thread using reduced sizes.

## Finite obstruction for the normalized states

Use \(a=110730945,\ H=(a-3)/2,\ Q_j=8\cdot4^j,\)
\(D=Q_H,\ R=4^H,\ n=7460379\). Denote the last label
by \(N_*=N_0+(n-1)S\). For every permitted draw,
\[
 \frac{N_*}{D^3}>\frac{2n-1}{2^{28}}>.055,\qquad N_*<2^{332192831}.
\]
Write \(E(z)=\prod_{m\ge1}(1+z^m)\) over the binary
field, \(G=qE(q^{24}),\ Y=G^3\). Let
\[
 S_j(z)=\Lambda_1^j E(z)^7,\quad
 \Lambda_1\sum c_i z^i=\sum c_{4i+1}z^i,\quad
 r_j=(4^j-1)/3 .
\]
Retaining original exponents in a projection gives
\[
 B_j=\frac{\Pi_{-1,Q_j}G^7}{G^7}
     =\frac{q^{24r_j} S_j(q^{24\cdot4^j})}{E(q^{24})^7}.
\]
Thus \(B_0=1\). For each \(1\le j\le H\) choose any
power of four \(w_j\le4^{H-j}\), including one.
The largest choice puts every \(S_j\) at the same
argument \(q^{24R}\).

Consider the series
\[
       Y^u\prod_{j=1}^H (B_j^{w_j})^{e_j},
   \qquad 0\le u\le\lfloor D^2/50\rfloor,\quad 0\le e_j\le3 .
\]
**They are linearly independent over the constants
through degree \(N_*\) in \(q\)**, also after common
multiplication by \(G^7\).
This result is unconditional. In particular it excludes
polynomial relations of the indicated degrees across
the successive states, including rational formulas
whose cleared relation stays within the bounds.

Indeed the [signed classes](quadratic_line_radius_strip_singular_separation.md)
at modulus \(Q_j/2\) generate a cyclic field
\(\mathcal K_j\) of degree \(4^j\) over
\(\mathcal K_0=\overline{\mathbb F}_2(Y)\).
Summing each set of finer classes gives the coarser
one, so the fields are nested. The
[normal basis](quadratic_line_radius_strip_singular_euler_section.md)
implies \(B_j\) generates \(\mathcal K_j\).
Its conjugates stay distinct under Frobenius, so
\(B_j^{w_j}\) also generates this field. The degree
over \(\mathcal K_{j-s}\) is exactly \(4^s\).
Successively adjoining the generators proves the
product basis assertion for infinite series.

For the finite cut, the Euler projection uses the
integer \(\ell=(7+Q_j)/3\). Since \(\ell=1\bmod4\),
its bit at position one is zero. In the signed-class
pole estimate, each set bit \(i\) contributes less
than \(Q_j^2/(48\cdot2^i)\), relative to the pole of
\(Y\). The sum of the weights \(2^{-i}\) is less
than \(3/2\). Thus \(B_j\) is integral at finite
places with relative pole order below \(Q_j^2/32\)
at every place over infinity. Any displayed combination
has relative pole order below
\[
      D^2/50+\frac3{32}\sum_{j=1}^H 4^{H-j}Q_j^2
          < D^2(1/50+1/8).
\]
For a nontrivial combination its norm down to
\(\mathcal K_0\) is a nonzero polynomial in \(Y\)
of degree below \(R D^2(1/50+1/8)\). All conjugates
have nonnegative order at the chosen cusp. As \(Y\)
starts in degree three, the combination has \(q\)-order
below \(87D^3/1600\). Even adding seven stays below
\(N_*\) at the actual height.

## A zero and every singleton on the raw sections

The unnormalized coefficient sequence has a stronger
pointwise obstruction. Set
\[
  V=\lfloor A/R\rfloor=(N_*+1-D)/(3D),\quad
  L_j(v)=Q_j(3v+1)-1.
\]
Here \(A=(N_*-7)/24\).
On **every interval of \(2^{166250000}\) consecutive
indices** inside \(0\le v\le V\), the columns
\(([z^v]S_j)_{j=0}^H\) include zero and each of the
\(H+1\) unit vectors. In particular no row at these
positions can be computed by a fixed pointwise function
of all the other rows. Comparing zero with its singleton
gives a contradiction. The raw rows have full linear
rank on every such interval.

The geometric denominator after \(j\) sections is
\(1+\alpha z^{M/4^j}\), with \(M=S/24\). For
\(0\le v<M/R=S/(3D)\) every denominator has the
effect of one. Both \(V\) and \(M/R\) exceed
\(2^{221000000}\), so the pointwise obstruction
also holds on that common initial block. A common
unit applied to all rows preserves linear rank
on each prefix by triangularity.

### Constructing a column

The [marker](quadratic_line_radius_strip_riesel.md)
at \(L_j(v)=24(4^jv+r_j)+7\) is
\(\tau(L_j(v))/2\bmod2\). It is one exactly on
\(p f^2\) with \(p\) prime and \(v_p(f)\) even.
Here \(p=7\bmod24\) since \(f\) is coprime to six.
Thus any prime different from seven modulo 24 at
odd valuation forces a zero.

Fix the row \(j\) to isolate. Take
\[
      L_j(v)=967w^2,\qquad C=967w^2+1.
\]
The prime 967 is seven modulo 24. Set \(w=1\bmod967\)
for a singleton, or \(w=967\bmod967^2\) for an
all-zero column. Require \(w=1\bmod3\) and
\(967w^2=-1\bmod Q_j\). The latter is soluble
since \(-1/967=1\bmod8\), the square criterion for
dyadic units. This ensures \(C/Q_j=1\bmod3\), so
\(v=(C/Q_j-1)/3\) is integral. For a different row
at distance \(d\), its label is \(4^{\pm d}C-1\),
with the negative power interpreted as a unit at
each odd prime.

First use the pairs
\[
     (m,p)=(1,5),\ (2,17),\ (4,257),\ (8,65537),\ (16,641).
\]
They satisfy \(p\parallel4^m+1\) and
\(\left(\frac{-2\cdot967}{p}\right)=1\) in Legendre notation. Choose
\(C=-1\bmod p^2\) by lifting a nonzero square root
of \(-2/967\). For \(d=m u\) with \(u\) odd and
\(p\nmid u\), the binomial expansion modulo \(p^2\)
gives \(p\parallel4^d+1\), killing both signs.
At \(d=mp\) the valuation increases, so a separate
construction is needed for the exceptions.

Require \(w=0\bmod p\) for each of the pairs
\[
 \begin{gathered}
 (5,11),\ (11,23),\ (11,89),\ (23,47),\ (89,179),\\
 (17,43691),\ (34,137),\ (32,6700417).
 \end{gathered}
\]
Here \(p\parallel4^m-1\) and \(C=1\bmod p^2\).
They kill multiples of \(m\) with \(p\nmid d/m\).
Each prime used in these two lists differs from
seven modulo 24.

For four more pairs
\[
       (t,p)=(1,257),(2,257),(1,65537),(4,641)
\]
require \(w\) divisible by
\[
          Z_{t,p}=(4^{tp}+1)/(4^t+1).
\]
These integers are nonsquares. The first three
have residues \(10,8,10\bmod11\), respectively,
and the fourth has residue \(12\bmod19\). In each
case \(4^t+1\) is prime and distinct from \(p\),
so it divides the numerator exactly once. Every
prime \(b\) of the quotient has order \(2tp\)
for 4, since \(t\) is a power of two and the order
cannot divide \(2t\). Thus \(b=1\bmod4tp\) by
the order of two. In particular it is coprime to
the initial five primes, whose orders for 4 are
powers of two, and to \(6\cdot967\).

Choose any \(b\) at odd valuation \(e\) in that
quotient. Then \(b^e\parallel4^{2tp}-1\), and
\(C=1\bmod b^{e+1}\) since \(2e\ge e+1\).
This kills multiples of \(2tp\) except possibly
when \(b\mid d/(2tp)\). Existence suffices here.
The calculation uses only the four small residue
certificates.

### All distances and the finite cut

For each value of \(v_2(d)\) the remaining distance
would have to be at least the number on the right.
Every entry exceeds \(H\).

| \(v_2(d)\) | Lower bound for an uncovered distance |
| --- | ---: |
| 0 | \(5\cdot11\cdot23\cdot89\cdot47\cdot179\) |
| 1 | \(2\cdot17\cdot43691\cdot137\) |
| 2 | \(4\cdot257(4\cdot257+1)(8\cdot257+1)\) |
| 3 | \(8\cdot65537(4\cdot65537+1)\) |
| 4 | \(16\cdot641(16\cdot641+1)\) |
| at least 5 | \(32\cdot6700417\) |

For instance, an uncovered odd distance is divisible
by five, then eleven, then both 23 and 89, finally
47 and 179. At valuation two the two quotient primes
are distinct by their different orders.

The conditions on \(w\) are compatible by the Chinese
remainder theorem. Overlap among the conditions
requiring divisibility does no harm. Multiplying
all the moduli and using \(Z_{t,p}<2^{2tp+1}\)
bounds the step for \(w\) by \(Q_j2^{137922}\).
For an interval with endpoints \(l,r\) as specified,
the width of the corresponding real interval for
positive \(w\) is
\[
 \frac{3Q_j(r-l)}
 {\sqrt{967}\big(\sqrt{L_j(r)}+\sqrt{L_j(l)}\big)}
 >
 \frac{Q_j2^{166250000-1}}{64\cdot2^{166096416}}
 > Q_j2^{140000}.
\]
Here \(L_j(r)\le L_H(V)=N_*\). Hence a permitted
\(w\) always exists, proving the finite claim.

## Checks and scope

The [replay](quadratic_line_radius_strip_singular_quarter_orbit.py)
matched 384 and 448 direct divisor counts with raw
ranks six and seven. The two short samples contained
five and six distinct singleton types and one and
four zero columns. The construction guarantees every
type only on the stated longer intervals. All 27,706
signed local checks passed. Four distances through
10,000 needed the quotient argument.

For the normalized products, clear three copies of
each denominator. Group powers of \(Y\) modulo eight.
Each group differs from a subset of the first by
a common shift of at most 21 in \(q\) and a unit
in \(z=q^{24}\). Reserving those 21 places,
elimination gave rank 12 for the largest group at
depth one, hence 84 in total. At depth two it gave
656 and 5,248 respectively, for both alignments.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_quarter_orbit.py
~~~

The M4 replay used .36 CPU seconds, .40 wall seconds
and 31,653,888 bytes peak RSS. Including the exploratory
prime and residue check gives .37 CPU seconds and
.43 summed wall seconds. No production powers, GPU,
training or cloud.

The singleton construction deliberately uses composite
marks. Its indices may lie outside the 7,460,379
screened positions contributing to the requested word.
The rank results leave open an algorithm for that
single weighted output. The [one-word budget](quadratic_line_radius_strip_singular_one_word.md)
allows 15,536,837–17,640,725 seconds for the entire
coefficient, including preparation, after the reserve,
position costs and 85.74–110.09 modeled T4-days for
proof and independent replay. The conditional floor
of .5000000483933 still requires an affordable exact
evaluator. The direct fused estimate on the same
population remains 607,341–607,362 T4-years.
