# A fixed prime and one linear sign system for the odd row

## Protocol · 2026-12-19

Replace the expensive auxiliary prime in the
[primitive row](quadratic_line_radius_strip_singular_grid_telescope.md)
by **31** and a squarefree product \(b\) of primes
\(q=2u^2+uv+4v^2\). Use at least two such primes,
\(b=1\bmod3\) and \(A=8b\,31^{2j}\). Test the
following predictions before extending the height.

* The primitive row on \(v^2=9\bmod16\) has parity
  one exactly when the product of signs
  \(-(2/u)(-1/q)\) is positive. The other class
  has the opposite parity. Compare against the
  correction equation \(x^2+31y^2=8b\) and the
  singleton-factor exception. Seek failures when
  dropping the ray sign, replacing the nonprincipal
  form by the principal one or imposing one further
  bit. Check the parity polynomial through twelve
  prime factors and every pattern of conjugate signs.
* Generate the first distinct form primes up to
  251 in increasing order. Check all eligible products
  of one through three below 50,000 with \(b=1\bmod3\)
  on the correction equation. For eight products
  of two or three factors below 4,000 use the first
  four giving each sign. Check their full primitive
  divisor parities at height one and the smallest
  example of each sign again at height two. Hold
  the second height for confirmation. Compare
  prime visits, extra marks, size and modulus-32
  cuts on the same labels. Reject on one discrepancy.
* Impose \((8b/l)=-1\) at every odd wheel prime
  other than 3 and 31, plus \(b=1\bmod3\) and
  the ray sign. Use two fixed anchor primes, then
  stream independent columns to span the residual.
  Try wheel limits 1,024, 4,096 and fresh 16,384.
  Generate form primes above \(2^{25}\) with odd
  positive coordinates \(u=4097,4099,\ldots\),
  \(v=1,3,\dots,127\), in that order. Use at most
  64 spare columns. Check all selected factors by
  FLINT proved primality and recompute the final
  symbols directly on their product. Report a
  reproducible symbolic height giving \(A>2X\),
  with \(X=2^{332192807}\), without expanding it.
* Test whether the full wheel through \(2^{25}\)
  is achievable from 2,100,000 samples of primes
  below \(2^{80}\) under the appropriate number-field
  GRH. Require the probability of missing any
  independent sign direction to be below \(2^{-20000}\).
  Charge generation, ray evaluation, full matrix
  storage, solution and verification. Report what
  remains to localize an eligible prime. One
  low-priority thread and no full wheel run.

### Follow-up after the wheel replay

The large matrix exceeds a T4's memory. Price
a forward elimination in panels of 3,072 equations
with six pivots per addition table and full-width
packed rows. Predict less than 12 decimal GB
of primary working arrays, at most 12 ideal days
of dense update traffic at 320 GB/s and under
five ideal days of external traffic at 1 GB/s.
Charge one streamed pass through every remaining
equation per panel including writeback. Test the
same rule on the three wheel systems with 24-row
panels and six-row groups, and on independent
triangular examples and a deficient input. Compare
the reconstructed vector by direct multiplication,
allowing nonunique solutions. Include the full
cost of generating the sign columns separately.

## A forced odd answer with a small auxiliary prime

Take \(b\) a product of \(n\ge2\) distinct primes
\(q>3,\ q\ne31\), each given by
\[
 q=2u_q^2+u_qv_q+4v_q^2,\qquad
 \varepsilon_q=-\left(\frac2{u_q}\right)
                         \left(\frac{-1}q\right).
\]
Both coordinates are odd. Use the usual sign
\((2/t)=(-1)^{(t^2-1)/8}\) also at negative odd
\(t\). Suppose \(b=1\bmod3\), and put
\(A_j=8b\,31^{2j}\). For **every** \(j\ge1\)
the following holds unconditionally on these
verified inputs, with \(f(N)=\tau(N)/2\bmod2\).
\[
 \boxed{\displaystyle
 \bigoplus_{\substack{0<w<\sqrt{A_j},\ (w,186)=1\\
                     w^2=9\bmod16}}
       f(A_j-w^2)
   =\left[\prod_{q\mid b}\varepsilon_q=1\right].}
\]
The complementary square class one has the
opposite parity. The class nine gives labels
\(N=7\bmod24,\ N=-1\bmod16\).

This computes a complete parity at prize-size
heights via small factors. The [original version](quadratic_line_radius_strip_singular_grid_telescope.md)
required a prime of about 110.7 million bits
to impose its full wheel. Here the wheel constraints
are **binary linear equations** on factors of
at most 80 bits in the proposed full construction.
We have instantiated the equations through 16,384
and the symbolic height at the actual digit target.
A large row can contain many marked composites
and many labels outside the intended proof class.

### Reduction to a norm of discriminant minus 31

Follow the [pentagonal row identity](quadratic_line_radius_strip_singular_grid_telescope.md).
Before removing multiples of 31 the \(E^7\) marker
counts \(x^2+6y^2=A_j-w^2\) with positive \(x,y\),
\((x,6)=1\) and \(y\) odd. Swapping \(x,w\)
leaves the diagonal. The two unit square classes
are preserved because \(6y^2=6\bmod16\).
The diagonal parity is unchanged from height
\(j-1\). In detail, for \(c=b\,31^{2j}\) the
equation is \(x^2+3y^2=4c\). For \(c=1,3\bmod8\)
the involution in the earlier proof preserves
the square classes, with only a possible square
fixed point. For \(c=5,7\bmod8\) it swaps them,
so each count is half the Eisenstein ideal count.
Since \(31\nmid b,\ 31=1\bmod3\), the latter
count is \((2j+1)\sum_{d\mid b}\chi_{-3}(d)\),
whose half has constant parity in this case.

For a removed position \(w=31t\), set
\(M=A_{j-1}-t^2\). On the nonsquare class,
\[
 f(31^2M)=f(M)\oplus[M=31z^2].
\]
This follows by increasing one divisor-count
factor by two. The unchanged full rows cancel,
leaving just \(t^2+31z^2=8b\,31^{2(j-1)}\).
At each positive remaining height, both variables
are divisible by 31. Scaling preserves the square
class modulo 16. The desired parity therefore
counts positive solutions of
\[
                  x^2+31y^2=8b,\qquad x^2=9\bmod16.
\]
The variables are odd, since an even pair would
give \(x'^2+31y'^2=2\bmod4\), which is impossible.
Both are prime to three by reduction modulo three.

### Tracking the square class

A prime-researcher derived the following refinement.
In \(K=\mathbb Q(\sqrt{-31})\) put
\(r=(1+\sqrt{-31})/2\), so \(r(1-r)=8\).
The three reduced forms of discriminant \(-31\)
are \([1,1,8]\) and \([2,\pm1,4]\), obtained by
checking leading coefficient at most
\(\sqrt{31/3}\). Thus the class group has order
three. Let \(\mathfrak a=(2,r)\).
This ideal is nonprincipal, since there is
no element of norm two. We have
\((r)=\mathfrak a^3\), and \(r=1\bmod\bar{\mathfrak a}^3\).
Reduction at \(\bar{\mathfrak a}^3\) gives an
ordinary residue modulo eight.

For each \(q\) as above the element
\(\lambda=2u_q+v_q(1-r)\) has norm \(2q\).
Its ideal is \(\bar{\mathfrak a}\mathfrak q^+\)
where the class of \(\mathfrak q^+\) is that of
\(\mathfrak a\). Its conjugate \(\mathfrak q^-\)
has the other nonprincipal class. Conversely
a split nonprincipal prime occurs in this form,
by generating \(\bar{\mathfrak a}\mathfrak q^+\).

For an integral ideal \(I\) coprime to
\(\bar{\mathfrak a}\), let \(I^3=(\beta)\) and
define \(\chi(I)=(2/\beta_{\rm odd})\) by that
residue modulo eight. The units are \(\pm1\), so
this is well-defined and multiplicative. It gives
\(\chi(\mathfrak a)=1\).
For \(\mathfrak q^+\) take
\(\beta=\lambda^3/(1-r)=r(\lambda/2)^3\).
In the odd component \(\lambda/2=u_q+4v_q/r\);
therefore
\[
 \chi(\mathfrak q^+)=(2/(u_q+4v_q))=-(2/u_q),\qquad
 \chi(\mathfrak q^+)\chi(\mathfrak q^-)=(2/q).
\]
This also proves that alternative representations
of \(q\) give the same sign.

Each positive solution corresponds to one conjugate
pair of principal ideals of norm \(2b\) with generators
\((\pm x\pm y\sqrt{-31})/2\). Exactly one ideal
in the pair contains \(\mathfrak a\) in its
factorization. For that choice the generator
has odd component \(B\bmod8\), with other component
\(2b/B\bmod8\). Its trace up to sign is
\(B(1+2b)\bmod8\). Thus \(x^2=9\bmod16\)
exactly when \(\chi(I)=(-1/b)\).

Choosing \(s\) conjugate factors among the \(n\)
odd primes gives a principal product exactly for
\(s=-n-1\bmod3\). Let \(h\) of the \(n\) primes
have \((2/q)=-1\). In
\(\mathbb F_2[X,Z]/(X^3-1,Z^2-1)\) count the
choices and their changes in \(\chi\) by
\[
 (1+X)^{n-h}(1+XZ)^h=(1+X)^n+
 (h\bmod2)(1+Z)X(1+X)^{n-1}.
\]
For \(d\ge1\), \((1+X)^d\) has ones exactly in
the two classes other than \(-d\bmod3\), by
induction. At \(-n-1\) the first term contributes
one and the second term zero, using \(n\ge2\).
Hence the only surviving sign is the all-plus
orientation, proving the boxed formula. For \(n=1\)
one must instead use the conjugate sign. Over the
integers the total number of positive solutions is
\((2^{n+1}+2(-1)^{n+1})/6\), by the three-class
count for \(n+1\) choices including the prime two,
divided by conjugation.

## A wheel from sign columns

For any bound \(Y_0\) with all selected primes
above it, use one bit per odd prime \(l\le Y_0\)
except 31, and one additional ray bit. Encode a
negative sign by one. The column for \(q\) contains
\((q/l)\) and \(\varepsilon_q\). Require their
products to be
\[
  +1\quad(l=3),\qquad -(8/l)\quad(l\ge5,\ l\ne31),
  \qquad +1\quad(\text{ray bit}).
\]
Force two distinct anchor factors and solve for
the residual target using independent remaining
columns. This guarantees at least two factors
and never uses a repeated prime.

Now \(A_j\) is nonsquare at all screened odd
primes other than 3 and 31. At three the row
already avoids divisibility. At 31 the primitive
restriction suffices. Thus **every position in
the odd row passes the wheel**. For the full
TF25 system take \(D=2^{117510945},\ m=3DP_{25}\)
and require
\[
       N=-1\bmod D,\qquad N=A_j-1\bmod 3P_{25}.
\]
This changes the old odd wheel residues, in
particular to \(-1\bmod31\). The new class is
a unit at every wheel prime, equals one modulo
three, and has the same [deterministic trace
criterion](quadratic_line_radius_strip_singular_riesel_window.md).
There are four square roots for \(w^2=A_j+1\bmod D\)
and two choices \(w=\pm1\) at each odd wheel prime.
All of them give \(w^2=9\bmod16\).
Hence \(2^{2063690}\) progressions of \(w\bmod m\)
are available. With \(2X<A_j<2^{12}X\) and
\(0<w<\sqrt X\), where \(X=2^{332192807}\),
each has more than \(2^{11294}\) admissible
values. Distinct positive \(w\) give distinct
labels above \(X\) and below \(D^3/4\).

The guaranteed odd parity still covers the
entire primitive row. At most
\(2^{2063690}(\sqrt{A_j}/m+1)\) of its terms
lie in that particular proof class. Counting
the allowed residues modulo \(16\cdot3\cdot31\)
gives over \(\sqrt{A_j}/7\) terms in the row,
so the class is less than \(2^{-163447251}\)
of it, as in the original calculation.

### Explicit symbolic centers

The [replay](quadratic_line_radius_strip_singular_grid_ray.py)
takes odd positive \(u=4097,4099,\ldots\) in order
and for each one tries \(v=1,3,\ldots,127\).
Use the first two distinct primes as anchors.
Start each new column with its corresponding unit
vector as provenance. Eliminate the highest set
bit by the first stored pivot there, carrying
the provenance along by XOR. Store a new pivot
at the first uncovered bit. Stop at full row rank.
Reduce the residual target by those same pivots
and take the product of the indicated factors
and the anchors. This specifies \(b\) exactly
without printing thousands of digits.

For \(d=\operatorname{bitlength}(b)\), choose
\[
 j=\left\lceil\frac{332192808-d-2}{2\lambda}\right\rceil ,
 \quad\lambda=5-\frac{\log_{\rm hi}(32/31)}{\log_{\rm lo}2}.
\]
Both logarithms use the [rational 40-term
bounds](quadratic_line_radius_strip_ternary_line.md).
The opposite bounds check \(2X<A_j<2^{12}X\).
No power of 31 at the target size needs expanding.

| Wheel limit | Equations | Columns used incl. anchors | Factors | Bits in \(b\) | \(j\) | \(b\bmod10^{12}\) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,024 | 171 | 174 | 73 | 1,827 | 33,526,223 | 655337773459 |
| 4,096 | 563 | 567 | 286 | 7,166 | 33,525,685 | 240539502141 |
| 16,384 | 1,899 | 1,908 | 1,019 | 25,634 | 33,523,821 | 260152398411 |

All final symbols were recomputed at the product,
with proved primality of each factor and the
odd-component formula for the signs. These three
centers require no hypothesis on prime distribution.
The last center certifies one odd answer at the
target magnitude after every trial prime through
16,384. Its parity on a smaller size or proof
class has yet to be determined.

## Conditional full-wheel supply

For the TF25 construction we need 2,063,688 bits.
Assume GRH for the Dedekind zeta functions of the
degree-twelve fields below. This is stronger than
the Dirichlet GRH used for the progression grids.
Two prime-researchers independently checked the
character and field-degree argument.

For a nonempty binary linear test, let \(d\)
be the product of the odd primes selected by it
and \(\delta\) indicate the ray coordinate. On
ideals prime to \(8d\) of \(K\) use the character
\[
 \Psi(I)=\left(\chi(I)(-1/\operatorname N I)\right)^\delta
                 \prod_{l\mid d}(\operatorname N I/l).
\]
It is a quadratic ray character of conductor
dividing \(8d\mathcal O_K\), since it is trivial
on principal generators equal to one there.
For any odd prime in the mask the norm on units
modulo that prime is surjective, by splitting
or the degree-two finite field norm. The ramified
prime 31 was excluded. A principal generator
with nonsquare norm at just that place and one
at the remaining places proves nontriviality.
For the pure ray mask choose a generator one
at \(\bar{\mathfrak a}^3\) and three at
\(\mathfrak a^3\). Its norm is three modulo
eight, so the character is negative.

Compose the quadratic extension for \(\Psi\)
with the Hilbert class field of \(K\).
Over \(K\) the degrees two and three are coprime.
There are three unramified characters and three
whose conductors divide \(8d\mathcal O_K\).
Conductor-discriminant therefore gives
\[
  [F:\mathbb Q]=12,\qquad
  |\operatorname{disc} F|\le31^6(8d)^6,\qquad
  \log|\operatorname{disc} F|<203000000 .
\]
The two singleton Frobenius classes specifying
class \([\mathfrak a]\) and either sign each have
density \(1/6\) over \(K\). Inert ideals and the
ramified prime are principal. Exactly one ideal
of each eligible rational prime has that class.

At \(x=2^{80}\), apply the [explicit Chebotarev
estimate, equation (39)](https://arxiv.org/pdf/2301.13457v2#page=24).
The absolute error from \(\operatorname{Li}(x)/6\)
is at most \(\sqrt x/6\) times
\[
 12\left(\frac{\log x}{8\pi}+\frac1{4\pi}+
                    \frac6{\log x}\right)+
 \left(\frac1{2\pi}+\frac3{\log x}\right)
                    \log|\operatorname{disc} F|
 <43240009 .
\]
Delete everything through \(2^{25}\) and the
two fixed anchors. Since \(\operatorname{Li}(x)
\ge(x-2)/56\), both remaining counts are within
relative .0023 of the same main term. This proves
the dual directions are all present. It also
gives a practical sample-size bound conditional
on this GRH assumption.

Draw 2,100,000 independent uniform eligible
rational primes in this range with replacement,
excluding both anchors. Each nonzero linear
test is zero with probability at most
\((1+.0023)/2\). By a union bound over nonzero
tests, the probability of a deficient span is
less than
\[
 2^{2063688-2100000+2100000(.0023)/.693}<2^{-29000}.
\]
One can sample uniformly from odd integers under
\(2^{80}\), rejecting ineligible values. The
expected total is below 176,806,657 odd trials.
This law differs from the deterministic small
form enumeration. Only independent columns are
used, so duplicates cause no repeated factors.
Including the anchors, \(b\) has fewer than
165,095,200 bits of logarithmic size, giving
ample room for the height choice. A final check
of the factors and signs is independent of GRH.

## Bulk cost of the sign system

The binary matrix has 4,333,744,800,000 entries,
541,718,100,000 bytes packed. Each column needs
certified primality, the form representation
and ray bit, and 2,063,687 residue symbols.
One way to obtain a form after testing splitting
is to reduce the primitive quadratic form for
a root of discriminant \(-31\) modulo the prime.
Accept either nonprincipal reduced form, tracking
the unimodular change of coordinates, and verify
\(q=2u^2+uv+4v^2\) and the sign directly.

The [panel calculation](quadratic_line_radius_strip_singular_grid_ray_panel.py)
uses 2,100,001 augmented bits padded to 262,504
bytes per row. Store 541,726,354,752 bytes outside
the device. Load 3,072 independent residual rows
at a time. Within a panel, reduce groups of six
using distinct pivot columns. On full row rank
every next row has an unused pivot after reduction.
The \(2^6\) sums of a group are indexed by the
six original entries at these pivots, since the
restricted triangular matrix is invertible.
One lookup and XOR clears all six positions in
each later row. Keep all tables for the panel
and use one streamed pass over the remaining rows,
then back-substitute with nonpivot variables zero.
Any deficient system can be redrawn and checked.

The 672 panels require 10,214,555,648 bytes for
the tables and two panels. Charge up to 354,926,476,212
full-row combinations including table construction,
three row transfers each, six 64-bit key loads,
one pivot scan per row and two reads for back
substitution. This models 279,527,520,784,586,976
device bytes. Counting both directions on every
active panel and three further matrix passes
gives 366,084,422,244,288 external bytes. At assumed
sustained rates of 320 GB/s and 1 GB/s respectively
the bulk transfers take **10.11 and 4.24 days**.
This is an idealized traffic calculation. Pivot
coordination, arithmetic, random accesses, storage
provision, power and retries need separate prices.

For scale, allocating one more day each to the
odd trials, accepted form checks and sign production
would require about 2,047 odd trials/s, 25 accepted
forms/s and 50.2 million binary entries/s. These
are required rates, not throughput measurements.
The product tree, final symbol verification,
localization, proof and independent replay would
also be charged. No 541 GB allocation or production
matrix was made. The earlier 523.58-year traffic
estimate was for a specific auxiliary-prime search.
The two full workflows have no measured speed ratio.

## Falsification and reproduction

The 18 small form primes gave 130 eligible products
in the stated range. Five singleton products needed
the conjugate correction. Substituting a principal
split factor fails already at 67. All 8,188 subset
patterns passed. The positive sign examples at
height one were \(205,295,355,565\) and the negative
ones \(133,505,535,679\). The two smallest by
sign were repeated at height two. Direct divisor
counts matched every predicted row.

| Height | Class-nine visits | Primes | Other marks | Half-row changes | Modulus-32 changes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2,223 | 446 | 28 | 4 | 2 |
| 2 | 11,334 | 1,317 | 174 | 0 | 1 |

A forced odd answer does not guarantee a prime
or its size. The panel replay checked 164 triangular
systems and rejected a deficient system. On the
three wheel systems it returned different valid
solutions of 97, 277 and 971 factors with zero
residuals. No fitted model or extrapolated toy
prime density was used.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_ray.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_ray_panel.py
~~~

The first run took .47 M4 CPU seconds and .49 wall
seconds, peak 51,118,080 bytes. The panel replay
used .32 CPU seconds and .34 wall seconds, peak
60,768,256 bytes. No accelerator or cloud use.

### Independent check of the largest center

A second [implementation](quadratic_line_radius_strip_singular_grid_ray_check.py)
uses trial division, Euler powers for the columns,
elimination on equation rows from the lowest bit
and a Jacobi algorithm on the final product. It
cubes \(2u+v(1-r)\) in the integral basis, multiplies
by \(r/8\) and checks each norm \(q^3\) as well as
the product norm \(b^3\). It uses a separate rational
log series with 64 terms for the height.

It recovered the same 1,908 positions used, 1,019
selected, 25,634 bits, \(b\bmod10^{12}=260152398411\)
and \(j=33523821\). It verified all 1,897 negative
symbols, positive ray sign, \(b=1\bmod3,\ b=19\bmod31\)
and \(9.61654009<\log_2(A_j/X)<10.61654010\).
This checks the exact inputs to the row theorem.
The full row has too many terms for a direct count.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_ray_check.py
~~~

One M4 run took .38 CPU and .42 wall seconds,
peak 36,880,384 bytes.
