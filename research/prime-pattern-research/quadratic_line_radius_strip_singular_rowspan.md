# Linear recurrences on the actual quadratic addresses

## Protocol · 2026-12-19

Use the [pure 50-row distribution](quadratic_line_radius_strip_singular_port.md)
and the length-\(2^{18}\) marker vector in increasing
odd-parameter order. Test whether a recurrence fitted
separately on each row can generate that vector, or a
short candidate list which may miss arbitrary primes.
The [dense study](quadratic_line_radius_strip_singular_memory.md)
concerned all intermediate quotient indices on an
earlier wheel. Here there are no off-address terms.

* Predict full cyclic linear rank on every odd row
  in any ordering. Find the minimum possible weight
  of a nonzero low-rank cyclic guess. Test what is
  left of the 50-draw success chance with four
  false positives and arbitrary misses. Include
  affine and other recurrent forcing, plus explicitly
  state the limits for unrestricted forcing.
* For open recurrences give both orientations and
  row-specific parameters for free. Test the half
  threshold at a quarter row of memory, compute the
  largest memory ruled out by an edge bound, and
  test whether most successful odd rows need over
  an eighth row even under favorable orientation.
  Also test imperfect lists at widths 1/16 and 1/8.
  Compare direct seed costs with the scalar budget.
* Exhaust all binary vectors of dyadic widths through
  eight, compare rank by elimination and repeated-root
  valuation, and test all possible orders through the
  minimum weight inequality. Use direct divisor marks
  and proven small primes in the same miniature wheel
  at heights 13 and 15, then fresh 17 and 19.
  Reject on any mismatch. No target powers or fitting
  of an empirical rule to unseen labels.

## The row and the models

Put \(n=2^{18}\), \(B=3^{209590315}\) and use the
[complete CRT draw](quadratic_line_radius_strip_singular_port.md)
with \(2^{48}\mid A\). Write
\[
   y_i=f(A-B(2i+1)^2),\qquad 0\le i<n,\qquad
   f(a)=\tau(a)/2\bmod2\quad(a=13\bmod24).
\]
Every prime gives a one. Composite ones are possible.
Here the desired scalar is exactly \(\sum_i y_i\bmod2\).
Use the binary field or any field extension.

Allow a proposed vector \(v\) to be chosen with full
knowledge of the row. In the exact model \(v=y\). An
imperfect list may **miss any number** of genuine
primes. Success requires at least one predicted one
to be a prime. Charge at most \(F\) extra ones outside
the true marker support in that row. Give the method
perfect choice of a successful row among all 50 and
free choice of coefficients and orientation. In
particular these bounds need no generalization from
training data. They concern generating the vector or
a specified candidate list. Direct scalar evaluation
and choosing an unrestricted subset of a dense list
are separate problems.

An order-\(d\) linear recurrence may have a forcing
sequence which itself obeys any fitted homogeneous
linear recurrence of order \(s\). Multiplying their
monic annihilating polynomials gives homogeneous span
\(D=d+s\), valid after \(D\) entries in the open case,
or everywhere if both equations are cyclic. A constant
offset costs one, a period-\(s\) forcing costs at most
\(s\), and a polynomial in the binomial basis through
degree \(s-1\) costs at most \(s\) by finite differences.
Traces of powers of a fixed matrix, with a fixed linear
readout, obey its characteristic recurrence.

## Every odd row has full cyclic rank

For the cyclic shift \(S\), the dimension of the span
of the \(S^i v\) is
\[
     n-\operatorname{ord}_{X+1} V(X),\qquad
     V(X)=\sum_{i=0}^{n-1}v_i X^i ,
\]
using order \(n\) for zero. Indeed the translates span
the principal ideal of \(V\) modulo
\(X^n-1=(X+1)^n\). This is also the degree of the
shortest nonzero annihilator of \(v\) under \(S\).
If \(V(1)=1\), the rank is **\(n\)** in any ordering.
Thus a fitted cyclic recurrence with \(D<n\) always
predicts even parity. The affine boundary is sharp.
For any odd vector, the present bit is one plus the
sum of the preceding \(n-1\) cyclic bits.

The full-rank statement also holds for translation
matrices on any abelian group of order \(n\), including
XOR addresses. In its binary group algebra the
\(n\)-th power of an element of odd weight is the
identity by Frobenius. The translated vectors are
therefore independent. This applies to computing
the entire translation table by a sum of separated
row and column functions.

More generally, the exact minimum Hamming weight of
a nonzero cyclic guess of rank at most \(1\le D\le n\) is
\[
                  m(D)=n/2^{\lfloor\log_2 D\rfloor}.
\]
For \(p\) the least power of two at least \(D\),
\((S+1)^p=S^p+1\) annihilates the guess. Hence the
word repeats every \(p\) positions. If \(D<p\),
the base period must have even weight, because an
odd period has shift rank \(p\) even after repetition.
If \(D=p\) a single one per period suffices. In either
case a repeated singleton of period
\(2^{\lfloor\log_2 D\rfloor}\) realizes the bound.

## Open rows, including nonlinear zero-state behavior

For a forward homogeneous recurrence the first one
must be seeded in positions \(0,\ldots,D-1\).
The reverse case uses the other end. This remains
true for any row-dependent and time-dependent rule
that returns zero on a zero history of length \(D\).
If an order-\(d\) rule returns a recurrent forcing
of order \(s\) on that history, a block of \(d+s\)
zeros gives \(s\) successive forcing zeros. These
propagate, so a zero run of length \(D\) still
prevents all subsequent ones.

For a singleton in position \(i\) the exact least
homogeneous span allowing either direction is
\(\min(i+1,n-i)\). The seed bound is attained by
following the required seeds with the all-zero rule.
For an ordinary linear recurrence there is also a
restriction **after** a hit. If a one occurs beyond
the seeds, every consecutive block of length \(D\)
in the entire vector contains a one. Earlier zero
blocks would propagate forward. From a later zero
block, trim vanishing coefficients down to the
largest active lag and use that coefficient to solve
backward through the late one. If all coefficients
vanish, there is no late one. Thus a vector with any
late one has at least \(\lfloor n/D\rfloor\) ones.

### Arbitrary forcing in a fixed subspace

Allow the output on zero history to be any vector
in a fixed space of dimension \(s\) on the positions
after \(d\) seeds. All other transitions can be
arbitrary. The possible first nonzero positions of
the forcing form a fixed set of at most \(s\) pivots,
since distinct leading positions give independence.
Thus the first output one belongs to a fixed set of
at most \(d+s\) positions. This also handles affine
spaces by including one extra direction.

For a list with possible errors, define \(I_1\)
as these pivots and seeds. To form \(I_{j+1}\),
dilate \(I_j\) forward by offsets \(0,\ldots,d\);
then add the leading positions of the forcing
space restricted to the complement. The first
\(j+1\) output ones are in this set. Indeed up
through that hit, on the complement all earlier
ones are outside the preceding history, so the
output must equal the forcing there. Its first
hit there must be a new pivot. Consequently
\[
              |I_j|\le jd+s\left(j+d\binom j2\right).
\]
For the zero-run model of span \(D\) the simpler
first \(jD\) positions suffice by the gap bound.
With at most \(F\) extra ones before a true hit,
one of the first \(F+1\) predicted ones must be
a true mark. These arguments apply in either
orientation. A fixed menu of additional orderings
or spaces costs the union of their accessible sets.
Unrestricted row-dependent forcing can encode a
singleton by its index even at order zero. Locating
that index requires another method.

## Finite discovery bounds

Assume Dirichlet GRH and the [finite wheel and
joint estimates](quadratic_line_radius_strip_singular_budget.md).
Let \(p_-,p_+\) bound the prime marginal, \(b\)
the per-position composite-mark cap and \(c_t\)
the simultaneous prime cap at any \(t\) distinct
positions. The [rational calculation](quadratic_line_radius_strip_singular_rowspan.py)
recomputes the inverse wheel by integer rounding
after each prime. With \(V=\prod_{q\le2^{19}}(1-1/q)\),
\(\ell=110343000\), the following rounded bounds hold.
\[
 \begin{gathered}
 p_->1.0188238997\cdot10^{-7},\qquad
 p_+<1.0188239673\cdot10^{-7},\\
 b<1.368574\cdot10^{-13},\qquad
 c_2<1.881565\cdot10^{-13}.
 \end{gathered}
\]
For \(t=2,4,12\) retain the full Selberg remainder
before multiplying by the number of subsets,
\[
     c_t=t!(1/(V\ell\log 2))^t+
                2^{2\ell+54(t-1)-220686900}.
\]
Indeed \(1+\ell\log 2<2^{27}\) and the incomplete
period error is bounded by
\(2^{2\ell}(1+\ell\log2)^{2t-2}/J\) with
\(J>2^{220686900}\) centers. The same harmonic
sum proof applies since the \(t\) excluded residues
are distinct at every active prime, all above
\(2^{19}\). The resulting tails
\(\Pr(K\ge t)\le\binom nt c_t\) for the prime count
\(K\) are below .000041795365 and
\(7.300\cdot10^{-14}\) at four and twelve.

With \(m\) accessible first positions, the exact
recurrence's probability of a nonempty representable
row is at most \(e=m(p_++b)\). An independent
50-draw ceiling is \(1-(1-e)^{50}\). Internal
adaptation and choosing the most favorable row
cannot create a hit when no row has an accessible
mark. The better direction gives \(m=2D\) through
half width. The exclusion reaches **67,564**,
with cap .499997149 rounded up. At 67,565 the
cap exceeds .50000231. With one fixed direction
the exclusion reaches 135,129. Even with four
earlier false positives and arbitrary misses, the
zero-run model fails through span 13,512 by taking
\(m=10D\).

To condition on successful rows put \(t=n-m\).
The event of a genuine singleton outside the accessible
positions, with no other mark, has probability at least
\[
              g=t(p_--(n-1)c_2)-nb .
\]
This uses the pair bound once per other prime and a
single debit for any false mark. It is disjoint from
the accessible event and always yields an odd success.
For a successful odd row the probability of requiring
greater span is at least \(g/(g+e)\). The same ratio
applies to the first odd row conditional on a successful
return under identical independent draws and the fixed
decoder. For all prime-bearing rows, inclusion-exclusion
on interior primes and subtraction of their pairs with
accessible primes lets us increase \(g\) by
\(\binom t2 c_2\).

| Open span \(D\) | 50-draw ceiling | Longer span on successful odd rows | Longer span on all prime-bearing rows |
| ---: | ---: | ---: | ---: |
| 1,024 | .010379617 | .98496596 | .98969258 |
| 16,384 | .153972660 | .78313214 | .83589704 |
| 32,768 | .284639182 | .60747597 | .67661139 |
| 65,536 | .489413729 | .34031312 | .38908970 |

The last two columns are lower bounds, with strict
majorities through 44,605 and 52,186 respectively.
Every particular genuine singleton also occurs since
\(p_--(n-1)c_2-nb>0\). Thus exact representation on
every center would need at least half the row with
the better orientation and the full row in a single
fixed direction.

### Misses and four extra positive predictions

Suppose the entire list may contain four extra ones
and miss any other primes. A nonzero cyclic guess
with \(D<65536\) has at least eight ones. In the
absence of any composite mark, at least four primes
are necessary. Hence the 50-draw ceiling is
**.002089420**, using \(\binom n4 c_4+nb\) per row.
For \(D<32768\) at least 16 ones are needed and
the ceiling becomes .000001794.

For open linear recurrences either all predictions
are seeds, or there are at least \(\lfloor n/D\rfloor\)
ones. At \(D=32768\), adding the edge prime bound
\(2Dp_+\) to the four-prime case gives a 50-draw
ceiling of **.286143585**. At \(D=16384\) the
twelve-prime version gives **.153973992**.
The whole-list bounds require counting every
predicted one even if a later ranking discards it.
The earlier-mistakes bound above applies separately
to sequential testing in the recurrence direction.

## Cost and controls

Use the [existing proof prices](quadratic_line_radius_strip_singular_budget.md)
with fused small operations and one or two squares
per product. The primary trace costs 45.11–50.53
modeled T4-days, and proof with independent replay
90.23–101.97. With the 75-day reserve and one day
for decoding, four additional failed primary traces
fit at the lower price and three at the higher
price, even before pricing a predictor.

Grant an oracle orientation. A literal open recurrence
using 67,565 seeds on each planned row would require
3,378,250 seeds. Even granting free coefficients,
transitions and vector delivery, the available
16,144,112–17,158,332 seconds leave just 4.77–5.08
seconds per seed. Charging primary traces on those
positions alone would cost about 417,556–467,624
T4-years over the full cap, even ignoring how to
distinguish composite marks. Structured simultaneous
seed generation would need its own price. These
conditional exclusions give no increase to the
[existing discovery floor](quadratic_line_radius_strip_singular_descent.md).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_rowspan.py
~~~

All 278 binary strings at widths 1, 2, 4 and 8
passed elimination, repeated-root, cyclic and XOR
rank, minimum weight and open-span checks. The
forcing test covered 10,775 nonzero feasible cases
at width four over all pairs of generators and
orders zero to three. Direct linear equations and
Berlekamp–Massey agreed in both directions.

At width eight take \(B=3^h,\ X=27B\), the same
complete interval and all centers with
\(32\mid A,\ A=1\bmod3^{\lfloor h/3\rfloor}\).
At wheel primes five through 16 use one at seven
and the least residue with \(3A\) nonsquare elsewhere.
Every label passed that wheel. Use the exact divisor
count and FLINT primality on the same positions.

| Heights | Rows | Positions | Primes | False marks | Singletons | Odd | Odd with both spans above one |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 13, 15 | 7 | 56 | 15 | 2 | 1 | 3 | 3 |
| 17, 19 | 178 | 1,424 | 313 | 3 | 66 | 96 | 75 |

One M4 run took .18 CPU seconds, .21 wall seconds
and 32,980,992 bytes peak RSS. No production powers,
training, GPU or cloud. The probability bounds
come from the finite inequalities above. A decisive
further test would target an identity for the
scalar alone.

