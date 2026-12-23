# Primitive parity over the theta field

## Protocol · December 20, 2026

The [primitive count](prime_norm_window_wheel_quarticgaussian.md)
gives an exact bit on the physical targets. The
[three ordinary counts](prime_norm_window_wheel_quarticthreeforms.md)
avoid the coprimality condition but still require a reader.
Investigate a different strategy. Could the parity series
itself be a fixed algebraic expression in the odd-square
series \(\Delta(q)\), its odd twists and \(q\) in characteristic
two? A positive answer would motivate a study of coefficient
extraction, without presuming it fast.

Test the prime-researcher agent's proposed prime-power
column obstruction. Require a proof even for arbitrary
nonzero weights, infinitely many finite columns, one infinite
column and arbitrary algebraic coefficient extensions of
the modular function field. Check how far it extends to
rational combinations of shifted, residue-restricted series.
For the unsieved primitive series at \(1\bmod8\), test a
quantitative version with the fifth-root projection at
\(q\) and \(q^{25}\). Require a nonzero difference, bounds on
all eliminated coefficients including repeated roots, and
a contact bound below the first admissible integer. Reject
any application to a sieved series that lost the fifth
column or to isolated target coefficients.

* Through 131,072 compare primitive representation parity
  to an independent sieve. Reproduce the agent's 3,067
  marks, two survivors at 49 and 68,929 for its shifted
  mask with moduli 41 and 7, and its counts 41 and six
  with the second filter dropped or shifted. Extend to
  262,144 and directly check every retained exponent.
  Test an inert-prime projection, the unsieved fifth
  column, deletion of that column, the wrong projection
  order, and the characteristic-two prime exception.
* Verify the degree-six adjacency relation as series.
  Exercise both inseparable and separable degree-two
  examples, including the agent's order 225 and 50
  controls through 4,096. Require agreement through
  16,384. Verify the upper bound of 1,500 on the joint
  line actions by a stabilizer computation independent
  of the agent's matrix enumeration.
* Check contact estimates with integer inequalities for
  all relations of degrees in \((q,\Delta,Y)\) bounded by
  \((2^{1000000},10300,1)\) or \((2^{1000000},20,2)\).
  Test the linearization and content step on toy polynomials,
  including powers, with orders computed independently
  from series. Verify the small-prime divisor inequality
  and the exponents without materializing the large bounds.

Use one low-priority M4 thread. No new GPU work or target
verdict. A lower bound on full-prefix formulas supplies
zero speed credit to a discovery schedule.

## Exact obstruction

Let \(k=\overline{\mathbf F}_2\) and put
\(\Delta=\sum_{m>0,\ m\ {\rm odd}}q^{m^2}\). Inside an
algebraic closure of \(k((q))\), let \(K\) be the algebraic
closure of \(k(\Delta)\). Then **every series with infinite
support contained in the powers of odd primes is transcendental
over \(K(q)\)**. The coefficients at the occupied positions
may be arbitrary nonzero elements of \(k\). This includes a
prime-only series. In contrast, the positive powers of two
including one give \(Z^2+Z=q\).

Here are the details of the prime-researcher argument.
The classical modular discriminant reduces to this \(\Delta\)
by Jacobi's identity, and the weight-four Eisenstein series
reduces to one, so \(j=1/\Delta\). For any odd prime \(p\),
the classical modular polynomial \(\Phi_p\) relates
\(j(q)\) and \(j(q^p)\). It is monic in both variables, so
the same holds after reduction. Replacing \(q\) by \(\zeta q\)
for any \(p\)-th root of unity fixes \(q^p\). Thus the twist
and its inverse preserve \(K\) after extending the series
automorphism. The substitution \(q\mapsto q^p\) also carries
\(K\) into \(K\). These assertions concern fields, with no
requirement of an efficient representation.

### Isolating shifts

Suppose \(\Delta\) satisfied a polynomial over \(k(q)\).
Finite dimension would yield a nonzero linear dependence
of its powers \(\Delta^{2^i}\), with polynomial coefficients
in \(q\) after clearing denominators. Each nonzero coefficient
monomial produces a progression \(b+2^i m^2\) for positive
odd \(m\). A fixed progression contributes order \(\sqrt U\)
positions through \(U\). Other progressions with the same
shift are disjoint by the two-adic valuation. For different
shifts, the intersections solve
\(2^i m^2-2^j n^2=c\ne0\). Integer points on this positive
branch, ordered by increasing \(m\), have distinct successive
chord slopes by strict convexity or concavity. Their total
Manhattan length is at most \(2\sqrt U\). At most
\(O(U^{1/3})\) different integer vectors have length at most
\(U^{1/6}\), and there are at most \(2U^{1/3}\) longer chords.
Thus cancellation cannot cover the fixed progression.
In particular \(q\) is transcendental over \(K\).

The argument still works with a polylogarithmic number of
shifts through \(U\), after collecting equal shifts at each
\(i\). In particular, take an infinite column
\(Z=\sum_{e\ge1} c_e q^{p^e}\) at one fixed odd prime.
It is transcendental over \(k(q)\). In a Frobenius dependence
a term \(b+2^i p^e\) for arbitrarily large occupied \(e\)
cannot equal any distinct term. With a bounded shift
difference both exponents would have to grow, making that
difference divisible by unbounded powers of \(p\). At equal
shifts the two-adic valuation fixes \(i\) and then \(e\).

If \(Z\) were algebraic over \(K(q)\), then it would be
algebraic over \(k(q,\Delta)\). Since \(Z\) is transcendental
over \(k(q)\), this forces \(\Delta\) algebraic over
\(k(q,Z)\). Clear a Frobenius dependence for \(\Delta\)
to get polynomial coefficients in \(q,Z\), at least one
nonzero as a series. Through \(U\) each coefficient has only
\(O((1+\log U)^d)\) shifts for fixed degree \(d\) in \(Z\).
This contradicts the preceding count.

### Projecting every prime with the same degree bound

For an alleged algebraic series \(F\), clear denominators
to obtain a polynomial over \(K[q]\) with \(q\)-degree
at most \(D\). Fix one extension of the infinite valuation
\(v(q)=-1,\ v(K^*)=0\). Every odd prime twist satisfies
an equation of the same degree bounds. A root cannot have
pole order above \(D\), since then its highest-degree term
in the root would have uniquely smallest valuation.

Write \(\Pi_p F=\sum_{\zeta^p=1}F(\zeta q)\). This selects
exactly the multiples of \(p\), with no scalar adjustment in
characteristic two. The sum is algebraic with pole order
at most \(D\). On the stated support it is a single column.
An infinite column is impossible by the preceding argument.
Every finite column is a polynomial, hence has degree at most
\(D\). This confines the entire support to \([1,D]\),
a contradiction.

### Shifts and dyadic sections

Write \(P_r\) for the series of positive powers of primes
\(p=1\bmod4\) in the reduced class \(r\bmod R\), with
\(4\mid R\) and \(r=1\bmod4\). These are the corresponding
primitive two-square parity series. The count at a split
prime power remains odd even for a square, since its axis
representations are imprimitive. No other \(n>1\) has odd
primitive count in these classes.

Every rational linear combination of these series with at
least one nonzero coefficient is transcendental over \(K(q)\).
Clear denominators and group by monomial shifts \(b\).
Fix a surviving class \(r\) at shift \(b_0\). For each
different shift \(b\), choose a distinct prime
\(\ell_b=3\bmod4\) coprime to \(R(b-b_0)\).
By CRT and Dirichlet choose a prime \(p\) with
\(p=r\bmod R,\ p=b-b_0\bmod\ell_b\) for all rivals.
Select \(n=b_0\bmod p\) and \(n=b\bmod\ell_b\) for
each rival by weighted root twists. Every rival vanishes,
since it would require an inert prime dividing a split
prime power. The remaining series, divided by \(q^{b_0}\),
is supported on powers of \(p\). It is infinite, because
all exponents one modulo the order of \(p\) in the product
of the auxiliary unit groups, including modulo \(R\),
repeat the selected coefficient. Apply the column theorem.

For normalized dyadic sections with common step \(2^h\),
raise a putative relation to the \(2^h\)-th power. This
restores the ordinary exponents with finite Laurent shifts.
The conclusion concerns whole series. A finite table of
target coefficients is outside its scope.

## A quantitative prefix exclusion

Put \(P=P_1\) for \(R=8\), including the powers of five
with positive even exponent. Suppose a formal series \(F\)
satisfies a nonzero polynomial equation
\(A(q,\Delta(q),F)=0\) over \(k\) of respective degrees
at most \(D,S,e\) and agrees with \(P\) through
\(U=2^{332000000}\), inclusive. Neither of these bounds
is possible.

| \(D\) | \(S\) | \(e\) |
| ---: | ---: | ---: |
| \(2^{1000000}\) | 10,300 | 1 |
| \(2^{1000000}\) | 20 | 2 |

This excludes low-degree relations over the specified
polynomial coordinates, even if a different relation is
designed for this finite prefix. The first 100-million-digit
integer exceeds \(U\). No assertion of accuracy on all
coefficients up to that integer follows from accuracy on
the actual quartic positions alone.

### Produce a short nonzero error equation

In characteristic two the fifth column is exactly
\(\Pi_5P=\sum_{j\ge1}q^{25^j}\), so
\[
 E=(\Pi_5F)(q)+(\Pi_5F)(q^{25})+q^{25}
\]
would vanish through \(U\). It cannot vanish identically.
Otherwise the two projected columns of \(F\) and \(P\) at
\(q\) differ by a series invariant under \(q\mapsto q^{25}\),
necessarily constant. This contradicts the infinite-column
theorem since \(\Pi_5F\) is algebraic over \(K(q)\). The
projection precedes the substitution. Removing the powers
of five in advance destroys this particular argument.

Set \(t=\Delta(q^{25})\), let \(\zeta\) have order five,
and write \(x_i=\Delta(\zeta^i q)\),
\(z_i=\Delta(\zeta^i q^{25})\), \(0\le i<5\).
There is a common field \(L\) over \(k(t)\) containing all
ten entries with degree \(d\le1500\). Each entry has pole
divisor of degree \(d\) in \(L\).

To see the degree bound, take an elliptic curve of generic
invariant \(1/t\) over \(k(t)\). The six 5-isogeny neighbors,
in reciprocal invariant coordinates, include
\(u=\Delta(q^5)\) and \(w=\Delta(q^{125})\).
The neighbors of \(u\) are \(t\) and all five \(x_i\).
Those of \(w\) are \(z_i\), including \(z_0=t\), and
\(\Delta(q^{625})\). These are the cyclic order-five
quotients, as seen from the usual modular polynomial roots
\(j(Q^5),j(\zeta^i Q^{1/5})\) for \(j(Q)\).
The six roots at each vertex are distinct by their leading
terms. The non-returning paths of length two correspond
to cyclic order-25 subgroups lifting the respective first
lines. The returning path is already rational over \(k(t)\).

The 25-torsion is étale and its Galois action has determinant
one by the Weil pairing, as \(k\) contains the roots of unity.
The action on first lines has size at most
\(|{\rm PSL}_2(\mathbf F_5)|=60\). In a basis for the
two chosen lines, the subgroup fixing all first lines acts
up to scalars by \(I+5M\). Its actions on their two sets of
five lifts are translations by the two off-diagonal entries
of \(M\bmod5\), hence at most 25 possibilities in total.
The subgroup fixing all this data has index at most 1,500
even if it is not normal. Its fixed field suffices.

For the pole bound, adjacent reciprocal invariants satisfy
\(XY=(X+Y)^6\) by the
[modular equation at five](https://arxiv.org/abs/1204.1036)
(see also the [local derivation](quadratic_line_radius_strip_singular_grid_cmappell.md)).
In a common extension adjoin \(h\) with \(h^4=X/Y\).
Then \(Y=h/(1+h)^6,\ X=h^5/(1+h)^6\).
Both rational maps have degree six, so the heights agree
upstairs and hence downstairs. Propagate from \(t\), of
height \(d\).

Use an indeterminate \(Q\) in place of the free power
series variable, keeping the ten modular inputs in \(L\).
Substitute \((\zeta^i Q,x_i)\) and
\((\zeta^i Q^{25},z_i)\) into the first two variables of
\(A\). For actual positive degree \(e\) in the last
variable these ten polynomials retain degree \(e\), since
the modular inputs are nonconstant. Multiply
\(Y+Q^{25}+\sum_j \alpha_j\) over all tuples of their
roots, with multiplicity, and multiply by the leading
coefficients each to power \(e^9\). This is a polynomial
in the ten coefficient lists, homogeneous of degree \(e^9\)
in each. Indeed the product is symmetric in each list of
roots, with degree at most \(e^9\) in each individual root.
Expressing in elementary symmetric functions uses ordinary
degree at most \(e^9\) in that list, cleared by the stated
leading power. This includes inseparable equations.
Its \(Q\)-degree is at most \(130De^9+25e^{10}\).
At \(Q=q\) it has \(E\) as a root.

Take its field norm down to \(k(t)\). The common pole
allowance at each place upstairs is \(Se^9\) times
the sum of the ten pole orders there. Norming adds these
bounds with residue degrees, so the total allowance downstairs
is at most \(10dSe^9\). Clearing all finite poles with one
polynomial leaves the degrees in \(t\) bounded by this
same total, including the allowance at infinity. Thus
\[
 r=\deg_Q\ {\rm bound}=1500e^9(130D+25e),\qquad
 s=\deg_t\ {\rm bound}=15000Se^9.
\]
The norm is nonzero and includes the original factor.
Divide out any common power of \(Y\), valid since \(E\ne0\).
Its nonzero constant coefficient \(R(Q,t)\) now vanishes
through \(U\) at \(Q=q\), because all higher coefficients
are polynomials in \(q,t\) and \(E\) vanishes to that order.
The independence of \(q,t\) follows by the shifted-square
argument above with scale 25.

### Bound the order of contact

Here is an elementary estimate specific to the required
degrees. Remove the content in \(Q\) from \(R(Q,T)\).
Degree zero in \(T\) is immediate. Otherwise let \(a(Q)\)
be the leading coefficient of the primitive part, of
\(T\)-degree at most \(s\). In the quotient over \(k(Q)\)
reduce \((aT)^n\) for \(n=2^i,\ 0\le i\le s\). Each
remainder has polynomial coefficients of degree at most
\(nr\) by induction, reducing the leading term with one
factor \(a\) per step. A minimally dependent subfamily
of these \(s+1\) vectors gives a nonzero linearized multiple
\(\sum_i A_i(Q)T^{2^i}\) by taking maximal minors on
independent rows and restoring the \(a^{2^i}\) factors.
A zero vector alone also works. The coefficient degree
is at most \(r(2^{s+1}-1)\).

If the first index \(i\) satisfies \(2^i\ge2s\), take the
square root of the multiple over \(k(Q^{1/2})\). Every
distinct root had multiplicity at least \(2^i\), so the
primitive part still divides this square root even with
repeated factors. Separate the \(1,\sqrt Q\) components.
Both are divisible over \(k(Q)\) by independence of the
two basis elements. Choose one retaining the lowest power,
and repeat until the least index has \(2^i<2s\). This
never increases coefficient degrees. Gauss's lemma gives
polynomial divisibility by the primitive part. Restore
the content, obtaining a nonzero polynomial multiple of
the original \(R\) with
\[
 B=r\,2^{s+1}\quad\hbox{bounding coefficient degrees},
 \qquad K_0=(s+1)(B+1)
\]
bounding the number of occupied pairs of index and shift.

Evaluating at \(t\) gives progressions \(b+25\cdot2^i m^2\)
with \(m>0\) odd. Using the least index, one progression
contributes at least \(\sqrt{U/(100s)}/3\) positions through
\(U\), since \(B<U/2\). A rival at the same shift cannot
intersect it. At a different shift any collision, after
division by \(25\cdot2^{\min(i,j)}\) and absorbing powers
of four into the variables, requires
\[
  u^2-v^2=\delta\quad\text{or}\quad u^2-2v^2=\delta,
  \qquad 0<|\delta|\le B,\quad 0<u,v\le\sqrt U.
\]
The first has at most \(\tau(|\delta|)\) solutions by
difference of squares. The second uses at most that many
ideals of norm \(|\delta|\) in \(\mathbf Z[\sqrt2]\).
For a fixed ideal and signed norm, successive positive
generators are separated by at least \(3+2\sqrt2\) in
ratio. Between 1 and \(3\sqrt U\) this allows fewer than
\(2^{29}\) choices.

Uniformly \(\tau(n)\le2^{327680}n^{1/16}\). For primes at
least \(2^{16}\), \(a+1\le2^a\le p^{a/16}\).
For each of fewer than \(2^{16}\) smaller primes use
\((a+1)p^{-a/16}\le\sum_{j\ge0}2^{-j/16}<32\).
In both proposed degree boxes
\(s\le154500000,\ r<2^{1000028}\), hence
\(B<2^{155500029},\ K_0<2^{155500057}\).
The total collision bound
\(K_0\,2^{29+327680}B^{1/16}<2^{165546518}\)
falls below the selected progression's
\(2^{165999980}\) lower bound. Some coefficient of the
multiple survives through \(U\), contradicting the required
order of \(R\).

## Replay and limits

The [replay](prime_norm_window_wheel_quarticprimecolumns.py)
uses direct primitive coordinates and an Eratosthenes
sieve independently. Through 131,072 both gave 3,067
positions, matching the agent. Through 262,144 both gave
5,770. The fifth column in both runs was 25, 625, 15,625.
Deleting it removed the test. The inert third column was
empty and the binary-power control satisfied its quadratic
equation. For the mask \(q^8 P_{17}+P_1\) modulo 24,
selecting \(n=8\bmod41\) gave 41 then 78 positions.
Imposing \(n=0\bmod7\) left exactly \(8+41\) and
\(8+41^3\) both times. The wrong phase one left six
then thirteen.

All four adjacent modular equations held through 16,384.
With \(F=\Delta\) or \(F=\sum_{j\ge0}\Delta^{2^j}\)
the order of \(E\) was 225 or 50 respectively. These
test the repeated-root equation \(F^2=\Delta^2\) and
the separable one \(F^2+F=\Delta\). With
\(C=\Delta(q^{25})+\Delta(q^{625})\) the checks included
\(E+q^{25}=C\) and \(E^2+E+q^{25}+q^{50}=C\),
respectively. Reversing the projection order changed
coefficient 25. The agent enumerated 15,000 determinant-one
matrices and found 60, 300, 1,500 actions on successive
line data. Enumerating only candidate stabilizers gave
sizes 250, 50, 10 and the same indices. Eighty polynomial
controls through degree five included nonconstant leading
coefficients, content, repeated factors and five injected
index reductions. All order inequalities held, 72 strictly.
Integer bounds on the large exponents passed without
constructing the corresponding polynomials.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticprimecolumns.py
~~~

The run took .09 M4 CPU seconds and .17 wall seconds,
peak 26,460,160 bytes. No new target tests, device or
cloud work. The [conditional cost](prime_norm_window_wheel_quarticsteps.md)
remains 278,386.15 years at .500090630. The exclusion
does not constrain a reader specialized to one coefficient
or the sparse signed quartics. Next test whether knowledge
of all neighboring counts can replace the real norm at
the center, preserving the screen and low residues.
