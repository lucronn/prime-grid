# One linear congruence for the whole signed rank interval

## Protocol · 2026-12-20

Use the [bilateral design](prime_norm_window_bilateral.md)
unchanged, including its wheel, random starts, both signed
clips, 256 blocks and deterministic proofs. Compare two
ways to impose simultaneous equality before forming a
two-factor product. Work offline on one low-priority M4
thread. No production inputs, GPU, Colab or holdouts.

* Difference two represented norms on distinct slots.
  Test the prime-researcher's rational rotation on
  central pairs, with the same integer witnesses meeting
  the exact difference, both dyadic residues and the two
  thin real annuli. Test the signs and canonical classes.
  Try a lower bound on the total degree of any algebraic
  cover of the differences surviving this filter.
* For a positive approach, give the triangular index its
  unique even sign. Split the two free indices at
  \(M=2^s\). The signed rank should enter the second
  digit linearly since \(M\mid Q\). Use the
  [existing integer basis and sphere routine](prime_norm_window_blocks.py)
  to read the entire block at once per low row. Require
  exact agreement even on rows with more than one site.
  Compare the cost of expected exhaustive enumeration
  at \(s=2r/3+d\) for \(d=8,\ldots,20\), charging all
  prefixes. Test the wrong signed weight, missing carry
  and use of a nondivisible spacing as controls.
* At \(d=72\) test a three-dimensional nearest-plane
  reader on rows with long first reduced vector. Bound
  the probability of losing any true site to a short
  row over the full panel by \(2^{-90}\), or keep
  exhaustive enumeration. Challenge the exceptional-row
  estimate with an exactly tangent displacement. Check
  the conic, determinant and two-adic multiplicities
  on small cases. Count distinct necessary rows over
  the high seed completions even after conditioning on
  the adaptive transcript. Seek a rank bound of at least
  \(2^{110729000}\) for this specific witness table.
  Test against a high-word toy table with all other
  blocks fixed, including repeated starts and projected
  rows. Do not apply a table bound to the contracted
  scalar without a proof.
* Compare all node counts to the acquisition allowance,
  preserving the earlier proof and replay charges. No
  credit toward the calendar from a per-row reduction
  without an affordable way to combine the rows.

## Result

One low row now uses **one three-dimensional lattice
for every signed position together**, with no enumeration
of positions during setup. We can bound the expected
cost of exact enumeration, including empty and branching
prefixes. Both designs minimize this bound on the tested
grid at \(s=110730948\). Even the row count \(2^s\)
makes this unusable at target size.

Sixty bits further into the low indices a single
nearest-plane pass suffices on the long-vector rows.
Ignoring the others could change a true contribution
with probability below \(2^{-101}\) over the entire
sample. There is also an exact version keeping them.
On prime-bearing queries, the fine row table has rank
above \(2^{110729239}\) outside a stated small probability,
even on the corresponding adaptive transcript. The
claim concerns the table before summing out its rows.

The separate difference experiment leaves more than
\(2^{67}\) wheel-clean displacements on each of over
\(2^{68}\) lines for every central pair. This result
concerns a weaker, precisely specified test of equality.

## Simultaneous signed recovery

Use \(r=166096404,\ T=2^r,\ X=T^2,\ D=2^{r-175}\),
\(a=r-1428,\ W=\prod_{5\le p\le1024}p,\ Q=3W2^a\).
Write \(u_0=c_0+Wy\) for the [same wheel draw](prime_norm_window_bilateral.md)
with \(y\) uniform in \(r-1247\) bits and \(c_0\)
uniform on the passing residues. Then
\[
 N_0=X+D(3+18u_0)+1,\qquad
 N(j)=N_0+12(m(m+1)-k_j(k_j+1)),\qquad
 k_j=Q(bj+1).
\]
For \(b=4\), \(n=65535,\ m=Q(2n-1)\) and
\(-32767\le j\le32767\). For \(b=2\),
\(n=65528,\ m=Q(n-1)\) and \(-32764\le j\le32763\).
Use \(\nu_j=(N(j)-17)/72\), so \(\nu_0\) means
the central slot, distinct from the base \(N_0\).
Every requested answer uses the sites
\[
 F(i,v)=T_i+9v^2-2v=\nu_j,\qquad T_i=i(i+1)/2.
\]
Give \(i\) its unique even representative under
\(i\leftrightarrow-i-1\). Both \(i\) and \(v\) now
range over signed integers, with \(i\) even. Each site
adds 1 to the block parity and \(\gamma^j\) or
\(\gamma^{j+1}\) to the 16- or 13-bit word respectively.
The original field, clips and decoding apply. Compute
both sums on the same visit, retaining only their
totals per block. The adaptive group parities can
then be answered by adding block totals.

### Eliminate the whole rank interval in one lattice

Put \(M=2^s,\ s=2r/3+d\) with \(8\le d\le72\).
Use \(P=bQ,\ S=P/6\). Both \(Q\) and \(S\) are
multiples of \(M\). In particular
\[
 \nu_j-\nu_0=-Sj(1+2Q+Pj)\equiv-Sj\pmod{M^2}.
\]
For every \(0\le v_0<M\) solve
\(F(i_0,v_0)=\nu_0\bmod M\) for the even
\(0\le i_0<2M\). The map \(x\mapsto T_{2x}=2x^2+x\)
has odd difference quotient, so is a permutation
modulo \(M\) with a Newton lift by precision doubling.
Let
\[
 i=i_0+2Mu,\quad v=v_0+Mt,\quad
 A=2i_0+1,\quad B=18v_0-2.
\]
Since the quadratic error is \(M^2(2u^2+9t^2)\),
the next digit is exactly the single line
\[
 A u+B t+(S/M)j=
   (\nu_0-F(i_0,v_0))/M\pmod M.                 \tag{1}
\]
The carry on the right uses the full representative.
At each returned triple check the signed clip and
the original integer equality before adding its weight.

Use \(z=0,1\) for the 16- and 13-bit variants.
Take the half-widths
\[
 U=2^{r-s+6-z},\qquad V=2^{r-s+5-z},\qquad J=2^{15}.
\]
Indeed \(9(2i+1)^2+8(9v-1)^2=N(j)<2^{19-2z}X\)
puts \(|i|<121T/2^z,\ |v|<29T/2^z\).
The row origins cost at most one extra lift unit.
All true triples satisfy \(|u|\le U, |t|\le V, |j|\le J\).

Scale the coordinates by \(L/U,L/V,L/J\) with
\(L=\operatorname{lcm}(U,V,J)\). The kernel of (1)
has index \(M\) before scaling because \(A\) is odd.
Use the [exact integer basis and sphere calculation](prime_norm_window_blocks.py)
in dimension three. Check the reduced basis by its
determinant and adjacent squared Gram–Schmidt lengths
\(g_i\le2g_{i+1}\). Search a coset in reverse order
within squared radius \(3L^2\). Enumeration includes
every site even on multiply occupied rows. Basis work
and node costs are polynomial in the bit length in
this fixed dimension. A cost bound in nodes is not a
timing measurement.

### Price all prefixes

Let \(A_5\) count all solutions of (1) in the box of
five times the half-widths. There are at most \(4+3A_5\)
nodes, including the root. Indeed if a level has more
than one prefix, a branch at some orthogonal length
squared at most \(12L^2\) was needed. Complete each
prefix at this level by nearest-plane rounding of the
remaining earlier coordinates. Each completion has
squared length at most
\(3L^2+(12/4)(2+4)L^2=21L^2\), by the adjacent
length inequalities. They are distinct at this level
and all lie in the enlarged box. This charges empty
searches too.

The row origins are deterministic since
\(N(j)=1\bmod 8M\). Conditional on \(c_0\), the right
side of (1) advances by \(P_0 W\) per step in \(y\),
where \(P_0=2^{r-177-s}\) divides \(M\). For fixed
\(t,j\) there is just one permitted \(u\bmod P_0\),
then one class of \(y\bmod M/P_0\). Its probability
is exactly \(P_0/M\) since \(y\) has enough uniform
bits. Thus
\[
 \mathbb E A_5\le
 (10U/P_0+1)(10V+1)(10J+1)P_0/M
 <1001\, UVJ/M =1001\cdot2^{26-2z-3d}.
\]
The bound also applies to the extra triples outside
the physical clip used to charge prefixes.

Over \(d=8,\ldots,20\) the resulting bounds per block,
in units of \(2^{110730936}\) nodes, have minima
**28,396** and **19,387**, both at \(d=12\).
There is also one basis reduction per row plus the
cost of generating its root. The exponent \(2r/3\)
balances the number of rows and the relaxed volume.
A register per row, a loop over each row, or an
explicit list of their bases all exceed the budget.
Even a machine visiting \(2^{67}\) rows a year falls
short by a factor exceeding \(2^{110730880}\) per
block for this reader. The exact enumeration does
not require any probabilistic exclusion.

## Which rows can be reduced to one rounding?

Use \(d=72,\ s=110731008,\ H=2^{r-s+10}\) here and
scale instead by \(1,1,H/J\) on the looser box
\((H,H,J)\). The entire physical box is inside the
sphere of radius \(\sqrt3 H\). Call a row short if
the first reduced basis vector has length at most
\(8H\). Otherwise each Gram–Schmidt length exceeds
\(4H\), so every coordinate of any sphere solution
is forced by nearest-plane rounding in reverse order.
Check the resulting point against the sphere and
the original equation. This works for **all ranks**
in the block at once. Keep exhaustive enumeration
on short rows for exactness.

### Bounding the short rows including tangencies

Write \(K=8H\). A short vector yields a homogeneous
relation
\[
 A u+B t=c\bmod M,\qquad c=-(S/M)j,\qquad
 |u|,|t|\le K,\quad |j|\le8J,\quad |c|<H .
\]
Here \(u,t,j\) are displacements. Since \(|c|<M\),
a nonzero vector cannot have \(u=t=0\).
Also \(9A^2+2B^2=1\bmod M\) on every row.
There are fewer than \(2^{20}\) possible \(j\)'s.

For fixed \(j\), let \(2^e=\gcd(u,t,M)\), which must
divide \(c\). Divide all three of \(u,t,c\) by \(2^e\)
to obtain \(x,y',c'\). Put \(M'=M/2^e,\ K'=K/2^e\).
At least one of \(x,y'\) is odd. Then
\[
 Z=9y'A-2xB,\qquad
 Z^2=2x^2+9(y')^2-18(c')^2\bmod M'.             \tag{2}
\]
This follows by adding \(18(xA+y'B)^2\) to \(Z^2\).
The two linear equations for \(A,B\) have determinant
\(-2x^2-9(y')^2\) with two-adic valuation at most one.
At most two pairs modulo \(M'\) give each \(Z\).
For each pair choose among at most \(2^e\) lifts of
\(B\), at most four square roots for \(A\bmod M\),
and at most eight index representatives for \(A,B\).
Thus each root costs at most \(64\cdot2^e\) rows.

If \(c'\) is even, then \(x\) is even and \(y'\) odd
by the first line. Equation (2) has odd right side
and at most four roots. At most \(4(K')^2\) ordered
pairs satisfy the parity and size bounds. Summing the
geometric series over \(e\) gives fewer than
\(2^{11}K^2\) rows for these cases.

An odd \(c'\) forces \(e=\nu_2(c)\ge a-s\), with
\(a-s=55363968\). In particular
\(2^e>2^{20}K'\) and \(\sqrt{M'}<H/2^{10}\).
A nonzero integer on the right of (2) has magnitude
at most \(29(K')^2\) and at most \(24K'\) square roots
modulo \(M'\), by removing its even valuation.
With at most \(8(K')^2\) nonzero pairs this costs
less than \(K^2\) rows. The **zero** integer case
needs separate treatment. There are at most two
values of \(x\) per \(y'\), hence at most \(6K'\)
pairs, each giving at most \(\sqrt{M'}\) roots.
The resulting \(384K\sqrt{M'}\) rows also cost
less than \(K^2\). This case occurs, for example,
at \(x=3c',\ y'=0\). Counting it as an ordinary
nonsingular root would be invalid.

Consequently fewer than \(2^{12}K^2\) rows per gap,
or \(2^{110730850}\) rows in total, can be short.

### Probability of any changed exact site

For each such row and each physical \(j\), take
\(|u|,|t|\le H\). Even before the draw, the actual
equality fixes the class of \(u\bmod P_0\) for every
\(t\). This follows by reducing (1) modulo \(P_0\),
since \(18D/72=D/4\). There are at most \(4H^2/P_0\)
such pairs. Each full equality determines at most
one \(u_0\). Its probability is below \(2^{-r-166}\)
because \(W2^{r-1247}/(W/\varphi(W))>2^{r+166}\).
Summing over fewer than \(2^{24}\) slots puts the
probability of **any** exact site on a short row
below \(2^{-101}\). This accounts for composite
marks and for terms whose cancellation might be
disturbed. Only a probabilistic version may skip
these rows with that debit.

### Conditioning on the actual transcript

Fix one block's \(c_0\) and low \(2s-r+177\) bits
of \(y\), and all other blocks. There are
\(2^l\) equiprobable completions with
\(l=2(r-s)-1424=110729368\). All of (1), including
the row bases, is constant across them. Each long row
has at most one triple in the sphere, which specifies
at most one completion at equality.

At a fixed slot count completions with a prime there
and at least one long-row witness. A prime has odd
representation count by the [binary mark identity](prime_norm_window_bilateral.md).
Partition completions by the actual at most 24 answer
bits, padding shorter deterministic transcripts. The
probability that the drawn completion is such a prime
in a cell with fewer than \(2^{l-128}\) such completions
is at most \(2^{24-128}\). Union over the slots and
include the short-row debit above. Except with
probability below \(2^{-80}+2^{-101}\), every observed
prime has at least \(2^{l-128}\) such completions
in the same transcript. Use the exact answers here.
This is a joint error probability over draws.

For a question containing that block the transcript
fixes the mask and all nonzero weights. Take one
witness row for each such completion. In the matrix
of row contributions versus these high words, these
rows give a nonsingular diagonal matrix for the
varying block. Contributions from fixed blocks add
a constant vector to every column, losing at most
one rank. Even if an anchor repeats on the actual
draw, the rank is at least \(2^{l-128}-1\), above
**\(2^{110729239}\)** over the appropriate field.
The same rows project onto at least \(2^{l-188}\)
different low residues at the cheaper \(d=12\),
since each projected row has at most \(2^{60}\)
preimages. This last statement counts occupied rows
before adding their weights. Neither statement bounds
the complexity of the one scalar after summing all rows.

## Adversarial test of differencing two slots

Consider another shortcut. Before a full equality,
enumerate differences of two canonical representations
subject to the exact norm difference, the last
\(e=r-144\) bits of **both** norms, both real annuli
of relative squared width \(1/8\) immediately below
the targets, and coprimality to \(W\). For this test
the prime-researcher supplied a construction of
too many surviving differences even for a low-degree
algebraic cover. It uses no prime-density assumption.
The filter checks wheel coprimality, without requiring
the entire target residues modulo \(W\).

Use positive \(U\equiv3\bmod6,\ V\equiv-2\bmod18\)
and norm \(U^2+2V^2\), so \(U=3|2i+1|,\ V=18v-2\).
Take any two of the 8,189 slots \(|j|\le4094\) in
one block, naming their labels \(N_2>N_1\) and
parameters \(k_2,k_1\). Then \(|k_i|\le m/8\),
\(N_i>11.8m^2>2^{16}X\) since \(m>87T\).
Their difference is
\[
 \Delta=12(k_1-k_2)(1+k_1+k_2).
\]
Choose \(w=\eta 2^f(1+k_1+k_2)\equiv-4\bmod9\),
where \(\eta=\pm1,\ f\in\{2,3,4\}\). The six
multipliers cover the units modulo nine.
Put \(b_0=\Delta/(2w)=6(k_1-k_2)/(\eta 2^f)\)
and \(V_1=(w-b_0)/2,\ V_2=(w+b_0)/2\).
Since \(36\mid b_0\) and \(4\mid w\), both second
coordinates are \(-2\bmod18\). Each is a wheel unit
because \(W\mid b_0\) and \(w=\eta 2^f\bmod W\).
We have \(2(V_2^2-V_1^2)=\Delta\) and
\[
 |w|\le4m+16,\qquad |b_0|\le3m/8,\qquad |V_i|<2.2m.
\]

Start with \((x,V_1)\) and \((\epsilon x,V_2)\).
Choose coprime positive integers
\(h\le2^{39}, t\le2^{37}\) with
\((h,6t)=1,\ (t,W)=1,\ (p,W)=1\), where
\(p=h^2+18t^2\). Set \(a_0=h^2-18t^2\),
\(\epsilon=\operatorname{sign}(a_0)\) and choose
\(\sigma=\pm1\) with \(-\sigma V_2>0\).
Rotate just the second point to
\[
 \begin{pmatrix} y\\ z\end{pmatrix}
 =\frac1p
 \begin{pmatrix}a_0&-12ht\sigma\\6ht\sigma&a_0\end{pmatrix}
 \begin{pmatrix}\epsilon x\\ V_2\end{pmatrix}.
\]
The norm is preserved and \(y>0\).
Here \((a_0,p)=1\) since a common prime would divide
\(36t^2\) and \(p\) is coprime to \(6t\).
Requiring \(a_0\epsilon x=12ht\sigma V_2\bmod p\)
makes both outputs integral by the determinant
identity \(a_0^2+72h^2t^2=p^2\).
At \(x=3\bmod6\), the same classes hold for \(y,z\)
since \(a_0=p\bmod36\).

Choose \(x\) in the closed interval
\[
 \left[\sqrt{7N_1/8-2V_1^2},\,\sqrt{N_1-2V_1^2}\right].
\]
The lower radicand is positive by the preceding bounds.
The length is at least \(\sqrt{N_1}/16>16T\).
Both annulus constraints hold since the norm deficits
are equal. Impose \(x^2=N_1-2V_1^2\bmod 2^e\).
There are four roots since the right side is one
modulo eight. For each root, CRT with the conditions
modulo three and \(p\) gives one class modulo
\(3p\,2^e\). The two norms are equal modulo \(W\)
since \(W\mid\Delta\).

Writing \(u=y-x,\ v=z-V_1\), the differences lie on
the lines
\[
 \begin{cases}
 h\sigma u+6t v=-6t w,&\epsilon=1,\\
 3t\sigma u-h v=h(V_1-V_2),&\epsilon=-1.
 \end{cases}
\]
They are distinct within either family by reduced
ratios, and across the two families by different
intercepts since \(V_2\ne0\). Within a line \(u\)
depends injectively on \(x\).

### Wheel and real counts

For a progression of length \(n\) with \(k\) exclusions
at each prime in a set \(\mathcal P\), use an odd
Bonferroni order \(d\). The lower bound is \(n\)
times the sum of the coefficients through degree \(d\)
of \(\prod_{\ell\in\mathcal P}(1-kq/\ell)\), less
the sum through that degree of
\((1+kq)^{|\mathcal P|}\) for integer rounding.
Progression steps here are units at the screened primes.

* For \(t\), use \(k=1,d=5\) on all 170 wheel primes.
  The lower fraction exceeds .2379 before the rounding
  charge 1,149,438,630. More than \(2^{37}/5\)
  choices remain.
* For \(h\), use both classes \(\pm1\bmod6\).
  Exactly 82 wheel primes admit a square root of
  \(-2\). Only these exclude \(p=0\) and each excludes
  two classes since \(t\) is a unit there. Take
  \(k=2,d=3\) on these primes. The lower fraction
  exceeds .3161 with charge 721,929 per progression.
  Remove multiples of the at most three primes above
  1,024 dividing \(t\). More than \(2^{39}/48\)
  choices remain per \(t\).
* For \(x\), the same 82 primes each forbid two
  residues since \(V_1\) is a unit. Each CRT class
  has more than \(2^{148}/(3p)-1\) terms and
  \(p\le2^{78}+18\cdot2^{74}\). The lower fraction
  with \(k=2,d=5\) exceeds .3428, rounding charge
  901,837,641. Summing the four classes gives more
  than \(2^{67}\) points on each line.

Thus there are over \(2^{68}\) lines. A nonzero
real polynomial of total degree at most \(2^{67}\)
covering all the surviving differences would vanish
identically on each line by the univariate root
bound. Each line equation would divide it, which
is impossible. The proof includes unions of curves
of this total degree. It does not cover full integer
equality, nor an implicit summation of many lines.

## Reproduction, pricing and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_joint.py
~~~

The [exact replay](prime_norm_window_joint.py) compared
448 low rows with an independent square-root listing,
including 17,484 enumeration nodes, 67 sites and four
multiply occupied rows. All 24 tagged blocks matched.
Reversing weights changed 22 tags, dropping the carry
lost 50 site congruences, and incompatible spacing
broke every shared residue test. Of 216 planted
nearest-plane tests, 84 rows were short. Every one
of the other 132 recovered its exact lift and matched
an empty random-coset control. The conic replay covered
480 directions, 80,640 incidences and 168 tangent
residue pairs. Twelve high-word cells retained 72
private columns, total rank 66 after fixed translations.
Projecting 170 private rows left 120 occupied residues.

The wheel lower bounds use exact rational sums. On
42 toy pairs the two signs of the rotation gave
1,057 witnesses on 252 tested lines including 734
with negative cosine. Independent prime-researcher
checks included 370 rotated witnesses, the exceptional
row and transcript arguments, 43,688 low roots and
174,752 lift tests at the next precision. In particular
at modulus \(2M^2\) the term \(9Mt^2\) after division
by \(M\) becomes \(Mt\bmod2M\). Dropping it failed
87,376 odd lifts. Equation (1) uses only \(M^2\).
Two offline low-priority M4 runs used 1.34 CPU seconds,
1.39 summed wall seconds and 66,142,208 bytes peak RSS.
The independent rotation check used about .0011 CPU
seconds, with other small scalar controls unmetered.
Zero GPU, cloud, target labels or predictive holdouts.

The [previous supply and price](prime_norm_window_bilateral.md)
apply, with no prior exclusions. Under Dirichlet GRH,
each slot has over \(2^{166096547}\) prime choices.
At 256 independent blocks the conditional floors
.500543965115 and .500516202520 require timely
acquisition. With one or eight primary proofs and a
separate replay at .0066899224 s per T4 square and
.001 s per linear action, inputs and 75 reserve days,
the remaining allowances are 18,997,023 and 2,276,072
seconds. The extra debit below \(2^{-101}\) applies
only if omitting short rows. Neither reader fits.
The [direct independent estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years and the [dense GRH estimate](prime_norm_window_affine.md)
153,668–165,077 years at the projected 10 µs setup.
No discovery under the December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules).

Next try summing the short-vector test over packets of
low rows without storing their individual contributions.
The halved slope \(-(9v_0-1)/A\bmod M\) permutes the
row indices. Its first differing bit is that of \(v_0\),
since the change of \(A\) has two extra factors of two.
Test whether the associated offset can be advanced as
a low-degree function of this slope on long packets,
keeping the wrap in \(i_0\) and the quadratic carry.
Require a simultaneous bound on the number of pieces
and the cost of enforcing the final integer equality.
