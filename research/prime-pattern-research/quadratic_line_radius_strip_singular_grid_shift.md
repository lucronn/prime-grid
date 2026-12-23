# Short strides and the difference of two full-length answers

## Protocol · 2026-12-19

The previous [accepted rectangles](quadratic_line_radius_strip_singular_cube_accepted.md)
cannot dedicate even one external prime per slot
of the first 4,194,304-position query. Change the
stride law. Require a new discovery bound for this
law and examine the single longest query directly.
Preserve the [grid's](quadratic_line_radius_strip_singular_cube_grid.md)
eight independent residues, \(R=2^{20}\), 23 replies,
TF25 sieve, centered proof and independent replay.

Use \(J=2^w,\ B=J/(8R),\ S=m(B+b)\) for uniform
independent \(0\le u<J,\ 0\le b<B\). Use the previous
wheel \(m\), origin \(C\), and \(N_i=C+mu+iS\).
Compare the following choices.

* With \(w=\lceil\log_2(X/m)\rceil\), use the very
  same deleted-factor product for every reply.
  Treat any marked positive predecessor in the
  geometric expansion as a possible loss. Predict
  a conditional floor above .5119 with the actual
  number of predecessors and visits.
* With \(w=166097023\), cancel all earlier terms
  symbolically with one extra binomial. Predict
  above .5119 with all candidates sharing their
  top 10,000 bits and having 100 million digits.
  Check the cost of ignoring the low endpoint of
  this window. Include proof and replay for each
  new height. Use no timing credit for acquisition.

Count pairs by summing the exact lengths of the
allowed second intervals after the substitution
\(u+ib\), bounding endpoint errors separately.
Check both predictions under Dirichlet GRH. Compare
the rectangle enlargement from the original grid.
At fixed stride, translating by \(RS/m\) changes
each answer by one or two boundary markers. Test
whether this forces rank above \(2^{500000}\)
for the single long query, on a rectangle consisting
only of gcd-accepted inputs, with probability over
strides above .9999. Attempt both the unprojected
degree and the translation cut. Account for which
actual query is reached and all carry corrections.

* Toy populations use \(D=2^d,\ m=15D,\ R=4,\ J=64\),
  \(B=2,\ X=48m\) and \(384m\), heights 9,10 then
  fresh 11,12. Let \(C\) be the first wheel label
  above \(X\). Use widths four, two and one. On
  all starts, strides and residues compare geometric
  division of a pentagonal product against direct
  counts, with and without the finite numerator.
  Check the translated identity, common gcd, both
  trace paths, and the exact bisection outcome.
  Require a mismatch on dropping the history. Check
  the paired count by direct enumeration, including
  extra gap primes on an independent small example.
* For the bit split construct miniature two-terminal
  identity minors on accepted starts. Verify both
  carries, shifted coefficients and rank subadditivity.
  Use valuation-one prescriptions, or a nonsquare
  second digit, to suppress both boundary terms
  on crosses. Compare removing the second condition.
  Check every nonzero translation and both cut rules
  on small examples. One low-priority M4 thread,
  no target powers, model fitting, cloud or GPU.

Before replay try one more reduction. Fix the
outgoing label at \(p_0\eta\bmod p_0^2\) through
one common residue per side, where \(p_0>Y\) is
absent from the stride and \(\eta\) a nonsquare.
Then the incoming slot is a unit there for every
width under study. Use just one additional prime
square per orientation bit. Test whether this
same restriction also makes the cumulative and
finite-window differences agree exactly, and
whether it permits the same good stride set
for every allowed prefix. In the miniature test
the valuation condition and omit it as a control.

## Two laws with overlapping translations

Under Dirichlet GRH and correct replies, the
short-stride variants give the following lower
probabilities of selecting a genuine prime.

| Law | Floor | Required inputs |
| --- | ---: | --- |
| One fixed Euler product | .511928069573 | Up to 23 coefficients with one fixed deletion |
| Narrow interval | .511952781163 | Up to 23 finite windows, each with one additional binomial |

In the narrow interval **every candidate has
exactly 100,000,000 digits** and shares the
first 10,000 binary digits. The price of obtaining
the coefficients remains open. A fixed-length
answer has high rank across a single binary cut
even for the first 4,194,304 positions. The proof
uses the same stride on every input of its minor.

Use \(L=332192807,\ X=2^L,\ D=2^{117510945}\),
\(Y=2^{25}\), \(m=3DP_{25}\) with the [wheel
product](quadratic_line_radius_strip_ternary_line.md)
of primes from 5 to \(Y\). Let \(C\) be least above
\(X\) equal to \(-1\bmod D\) and \(1\bmod m/D\).
This gives the same TF25 screening and
[centered proof criterion](quadratic_line_radius_strip_singular_riesel_window.md)
as before. Set
\[
 R=2^{20},\quad J=2^w,\quad B=J/(8R),\quad
 s=B+b,\quad S=ms,\quad N_i=C+m u+iS.
\]
Draw \(u<J,\ b<B\) independently and uniformly
from zero. For \(j=1,\ldots,8\) use independent
uniform residues \(a_j<R\) and take positions
\(a_j+tR,\ 0\le t<n_j=2^{23-j}\). The potential
grid contains \(2^{42}\) positions but the eight
rows use only 8,355,840 slots before descent.
At least 4,194,304 are distinct even if residues
repeat. There are \(J\) possible origins. Every
label is seven modulo 24.

Fix \(a=a_j\) and a requested prefix length \(d\).
Over the binary field use
\[
 E(q)=\prod_{i\ge1}(1+q^i),\quad
 M=RS/24,\quad H(q)=E(q)^7/(1+q^M),\quad
 A_d=(N_{a+(d-1)R}-7)/24 .
\]
Write \(f(N)=\tau(N)/2\bmod2\) on positive labels
and zero on nonpositive labels. On the positive
class in use this is the Euler marker. Define
\[
 B_d(u)=[q^{A_d}]H,\qquad
 F_d(u)=[q^{A_d}]H(1+q^{dM})
       =\bigoplus_{t=0}^{d-1}f(N_{a+tR}).
\]
The finite identity holds at every prefix,
including non-dyadic lengths used in descent.

For the fixed product use
\(w=\lceil\log_2(X/m)\rceil\), between 166,107,699
and 166,397,248. Then \(X<mJ<2X\),
\(J/8\le Rs<J/4,\ N_0\le X+mJ\), and
\[
 X<N_i<(3+2^{21})X<2^{L+22}<D^3/4.
\]
Since \(N_a/(RS)<17\), the difference \(B_d+F_d\)
is the parity of at most 16 positive predecessors.
This unknown bit is common to all replies in a
row. Charge every marked predecessor before using
the bare product. For fixed \(a,b\) and one such
offset, the fraction over \(u\) with positive label
below \(X2^{-120}\) is at most \(2^{-120}+1/J\).
On the remaining interval the [explicit GRH
estimate](quadratic_line_radius_strip_grh.md)
gives a prime debit at most
\(1/(V_{\rm lo}(L-120)\log_{\rm lo}2)\) plus
endpoint error. A composite mark contains a
square \(f^2,\ f>Y,\ (f,m)=1\). Summing
\(1/f^2+1/J\) through \(2\sqrt X\) gives at most
\(1/Y+2\sqrt X/J\). Thus the entire extra loss is
at most
\[
 128\left(\frac1{V_{\rm lo}(L-120)\log_{\rm lo}2}
           +\frac1Y+5\epsilon\right)
 <.000020972 .
\]
Here \(\epsilon=2^{-120}\) and \(V_{\rm lo}\) is
the prior lower bound on \(\varphi(m)/m\).

For the narrow interval set \(w=166097023\),
so \(B=2^{166097000}\). The cap
\(m<2^{166085108}\) gives
\[
             X<N_i<X(1+2^{-10000})<2^{L+1}.
\]
The rational logarithm bounds in the replay put
both powers of two within the same 100-million-digit
band. Each geometric expansion in isolation would
have over \(2^{10000}\) predecessors. Cancel the
common history **before expanding** by the finite
numerator \(1+q^{dM}\). For \(d=2^\ell\) this
leaves the product of \(\ell\) binomials at
\(M,2M,\ldots,2^{\ell-1}M\). Only the finite
window is charged. This construction requires
an algorithm that honors that cancellation.

## Pair counts using the actual interval

The earlier enlargement \(1+iB/J\) can now exceed
500,000. Charging the largest such ratio uniformly
gives a negative raw bound on both laws. Use
\(U=L+22\) or \(L+1\) as appropriate. Let
\(\ell,h\) be outward bounds for the prime rate,
calculated at \(U,L\) with [the same wheel and
rounding](quadratic_line_radius_strip_singular_homogeneous_margin.md).
The single-slot rates hold for each fixed stride.
At the lower endpoint, the predecessor of the
first term may dip below \(X\) by a progression
step. The relative loss is below \(2^{-300}\)
and covered by the outward margins.

For \(i<i'\) condition on \(x=u+ib\). The first
label is \(C+m(x+iB)\). The admissible values
\[
 I_x=\{b:0\le b<B,\ 0\le x-ib<J\}
\]
are a consecutive interval. Given the first
label, the second has step \(m(i'-i)\) on this
interval. If its class is a nonunit the prime
count is zero. Otherwise the upper count is
\(\gamma h |I_x|+E_*\), where
\(E_*=2^{\lceil U/2\rceil+30}\).
Here \(\gamma=1\) for two positions in the same
residue class, and \(1+1/Y\) suffices for any
pair in the whole grid. Indeed a within-row gap
is \(R\) times an integer below \(2^{22}\), and
an arbitrary gap is below \(Y^2\).

Let \(I(x)\) indicate primality of the first
label. The weight in the main term can be
evaluated without approximating the shape,
\[
 \sum_x I(x)|I_x|
 =\sum_{b<B}\sum_{u<J} I(u+ib)\le JB h .
\]
This counts the first prime in the original
coordinates. The error term is at most
\((J+iB)E_*\), so after division by \(JB\)
the pair rate is at most \(\gamma h^2+\epsilon\).
This argument needs no lower bound on an individual
nonempty \(|I_x|\).

Use the [grid covariance recursion](quadratic_line_radius_strip_singular_cube_grid.md)
with these rates. For the composite debit update
the start exponent to the actual lower bound on
\(w\) in the progression square-tail estimate.
It is below \(2.57\cdot10^{-15}\) per slot in
both cases. The original scan and midpoint
descent use at most 23 answers. The fixed-product
floor before charging predecessors is .511949041499.
The same earlier answers recur throughout a row,
so the 128-position debit is taken just once.

## Why the first long query resists a separated representation

Fix \(s\) and let \(v=Rs\). For every \(u<J/2\),
the translated input \(u+v\) lies below \(3J/4\).
It passes the common gcd screen exactly when
\(u\) does. For **the same fixed width** \(d\),
\[
 \begin{aligned}
 B_d(u+v)+B_d(u)&=f(N_{a+dR}),\\
 F_d(u+v)+F_d(u)&=f(N_{a+dR})+f(N_a).
 \end{aligned}
\]
The length may be 4,194,304. The new terminal
is the last legal position of the translated
input. All unchanged interior marks cancel,
independent of their number. We will force the
outgoing bit to vanish. The argument yields a
rank bound for one of the two translated tables,
both restrictions of the same fixed query.

### The stride set and two cuts

With probability at least \(1-3.514\cdot10^{-23}\),
at most 63 distinct primes in
\(Y<p\le2^{1000000}\) divide \(s\). Use the
[Rosser–Schoenfeld product bounds](https://doi.org/10.1215/ijm/1255631807)
as in the previous accepted-input argument. The
reciprocal sum over the whole range is below
\(\log[(1000000/25)(1+\delta)/(1-\delta)]<11\),
where \(\delta=1/(2(25\cdot .693)^2)\). Count
sets of 64 simultaneous divisors over the \(B\)
consecutive possibilities for \(s\). Their
probability costs at most
\(11^{64}/64!+2^{64000000}/B\).
This good stride set works for **all** the
residues and lengths, although the minors can
differ between queries.

Use the [earlier two binary cuts](quadratic_line_radius_strip_singular_cube_cross.md).
Write \(u=u_l+2^f u_m+2^c u_h\), with \(u<J/2\).
For the translation cut take \(c=f=83048500\).
For the literal degree take \(c=107335550\),
\(f=58761300\), so the degree cut is 224,846,492.
Take \(t=2^{19}\) orientation bits. From the
auxiliary prime stock between \(Y\) and \(2^{27}\)
choose \(p_0,p_1,\ldots,p_t\) distinct and absent
from \(s\). Their squared product \(P\) has bit
length at most \(54(t+1)\), smaller than both
free side lengths in bits by over 100.

### A common outgoing zero

Require \(N_a=p_0\eta_0\bmod p_0^2\), with
\(\eta_0\) a nonsquare modulo \(p_0\).
Valuation one would force the remaining quotient
of a marked label to be a square. Thus \(f(N_a)=0\).
Every incoming \(N_{a+dR}\) is a unit at \(p_0\)
because \(0<d\le2^{22}<p_0\) and \(p_0\nmid RS\).
As \(u\) runs through this one class in \([0,J/2)\)
the incoming labels have step \(mp_0^2\). The
class has length at least \(\lfloor J/(2p_0^2)\rfloor\).
The explicit GRH endpoint error fraction is below
\(2^{-300}\) even at \(p_0^2=2^{54}\) and the
smaller \(J\). The inverse totient ratio can
only increase, so the incoming prime probability
is at least \(\ell\). This holds for each fixed
good stride. No conditioning on another prime
or on the full history is needed.

### Orientation and acceptance

Draw the common middle band uniformly. At \(p_0^2\)
choose the low residue uniformly and the high
residue to satisfy the outgoing condition above.
For each \(1\le j\le t\), work modulo \(p_j^2\)
with
\[
 L_*=C+(a+dR)S+mu_l,\qquad
 H_*=m(2^fu_m+2^cu_h).
\]
Independently draw two uniform residues. Assign
one to \(L_*\), the other to \(p_j\eta_j-H_*\),
reversing them according to bit \(j\), with
\(\eta_j\) a nonsquare modulo \(p_j\). Lift both
coordinates uniformly and independently in their
intervals for each orientation. Any two different
orientations force \(N_{a+dR}=p_j\eta_j\bmod p_j^2\)
on both crossed entries at a differing bit.
Their incoming and outgoing marks are both zero.

Each orientation individually samples the full
outgoing class to relative error below \(2^{-90}\).
Indeed conditional on the middle band there are
\(P^2/p_0^2\) equiprobable low/high residue pairs,
and each free side class count differs from its
mean by at most one. The same bound covers the
rounding of the full outgoing class. Expected
prime diagonals thus exceed \(1.01\cdot 2^{t-23}\)
up to this relative loss.

For every \(q>2^{1000000}\) dividing \(s\), the
chance that one specified cross has \(q\mid N_0\)
is bounded by \(1/q\) plus the reciprocal of
the number of high lifts. The latter is below
\(2^{-1000000}\) since even the shorter high side
has over 58 million free bits before the CRT
and \(\log_2 P<29\) million. Condition on all
residues and the low lift, then count high lifts.
Charging all \(2^t\) neighbors and fewer than
\(2^{29}\) stride primes costs below \(2^{-90}\)
per orientation. Remove the source of any bad
outgoing cross. Some realization retains more than
\(2^{t-23}\) prime diagonals. A prime guarantees
acceptance on its own diagonal since any common
prime would divide \(s<X\).

For the remaining at most 63 stride primes above
the wheel color all residues independently red
or blue. Keep a diagonal when \(C+mu_l\) is red
and \(-H_*\) is blue at each prime. These values
are different on each accepted diagonal. A choice
of colors retains at least \(4^{-63}\) of the
diagonals. All crossed cells now pass the screen,
also after translation. The **difference** table
contains an identity of size above \(2^{t-23-126}\).

### Transferring to a single reply

Adding \(v\) to \(u\) gives at most two low-block
carry classes at the translation cut. For the
literal cut the low increment is \(mu_l/24\),
strictly below the degree radix. Both \(A_d\) and
\(A_d+M\) have the same low increment, so their
two carry thresholds produce at most three classes.
Retain the largest joint class. Its low words
depend only on the row and high words only on the
column for each of the translated and untranslated
queries, with all entries still accepted.

Over the binary field, rank of the difference
is at most the sum of the ranks. At least one
of these two legal restrictions of the **same**
query therefore has rank greater than
\(2^{524137}\) at the translation cut and
\(2^{524136}\) at the literal cut, rounding the
three-way loss to two bits. Both statements
hold for the bare product and the finite window,
and for exact prime parity on each window. In
the raw tables the other slots may be marked.
Their cancellation is essential to this proof.

This excludes explicit exact sums of low-word
functions times high-word functions. Even reading
one bit per term at 320 decimal GB/s takes over
\(2^{524069}\) years at the latter cut. The
argument does not bound a nonlinear scalar method
or one with charged errors. These short strides
have a different distribution from the original
grid's strides above \(2X\).

## Cost and replay

| Quantity | Fixed product | Narrow interval |
| --- | ---: | ---: |
| Random bytes | 41,526,942–41,599,330 | 41,524,273 |
| Charged visits | 92,275,057 | 92,274,689 |
| Proof and replay, modeled T4-days | 84.69–108.65 | 84.69–108.65 |
| Seconds available for all acquisition and decoding | 15,576,638–17,646,626 | 15,576,639–17,646,627 |
| Equal seconds per answer | 677,245–767,244 | 677,245–767,244 |

The fixed product pays for 16 earlier terms on
every query including repeats. At \(p=U-117510945-1\)
and \(z=117510945-2\), charge \(2(2p+z)\) squares
at 6.6899224 ms and \(8p+3z\) linear operations at
0–1 ms, plus 75 days of setup, certification,
gap checks and retries and 1 ms per visit.
Independent direct redraws from either law require
5,171,166 tests for half odds at both endpoint rates.
Charging one primary trace per position, one replay
and the reserve gives 599,916–779,267 projected
T4-years. The rate assumptions and the coefficient
time remain unverified at target size.

The [replay](quadratic_line_radius_strip_singular_grid_shift.py)
matched all 240 exact weighted pair counts including
1,656 truncated first-prime intervals. On 4,096
toy rows, 16,384 prefix identities, 13,824 shifted
identities and 4,794 finite-window selections
passed. There were 5,098 prime visits and 493
extra marks across 20,480 label visits. Both
proof paths agreed with FLINT primality. The
history was odd on 1,960 rows. Omitting the
outgoing bit without forcing its valuation would
fail 3,920 translated comparisons.

For the cut check use \(D=2^{29},2^{31},\ m=3D\),
\(J=2^{44},\ X=3mJ/4,\ R=4,\ a=1,\ d=2,4\),
\(s=8J/256,13J/256\), and modulus squares at
5, 7 and 11. The outgoing residue is 10 modulo
25. Every one of 128 recombinations was accepted.
The two differences and rank checks agreed in
16 minors, with all 64 diagonals retained and
512 degree checks. These are identity checks only.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_shift.py
~~~

The bounds and population checks used .39 CPU
seconds and .42 wall seconds, and the additional
cut checks .70 CPU seconds and .77 wall seconds
on one low-priority M4 thread. Peak RSS was
43,253,760 bytes. No target powers, GPU, cloud
or training.
