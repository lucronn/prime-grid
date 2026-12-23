# Projective theta sums for exact block parity

## Protocol · 2026-12-18

Try an exact binary coefficient after the [real Fourier
truncation bound](quadratic_shells.md). Use the accepted
one-layer input, \(\ell=Z/2\) with \(8\mid\ell\). Replace
the four coordinates by two integral rows of norm weights
one and two. For a projective line at level \(\ell\) let
\(F_0,F_1\) count its two children at level \(2\ell\),
identifying opposite vectors. Test whether one coefficient
of \(F_0F_1(F_0+F_1)\) per orbit gives the whole-block
parity over the binary field. Check scaled levels for
odd-divisor queries recovering individual labels by
inversion. Include composite odd moduli, repeated factors,
empty lines and multi-hit cases. Test where the division
by the orientation orbit fails at lower levels.

Use \(A=7\bmod8\) through 511 and \(Z=16,32,48,64,80,96\).
Compare against direct square pairs subject to the
same coprimality requirements at every included slope.
Count integer outputs before reducing modulo two.
Verify Fourier invariance of the projective kernel on
all residues at small odd, even and mixed levels.
Charge building the line tables, child products, empty
states and label recovery. Bound the required number
of parent orbits after eliminating every locally
incompatible line at the target. Look for an operation
on the *sum* of the products which avoids listing the
orbits. No new prime holdouts or large tables.

### New duplication before measurements

Test the prime-researcher half-sum and quarter-difference
change of variables. A node is one projective line at
dyadic depth \(k\), with the odd line held fixed. Write
\(F\) for the odd-norm series of its unsigned vectors and
\(E\) for the unsigned vectors of its parent outside it,
with either norm parity. Test over the integers
\[
 F_{L0}(q)F_{L1}(q)=
 F_{\operatorname{sib}(L)}(q^2)E_{\operatorname{par}(L)}(q^8),
 \qquad E_L(q)=F_{\operatorname{sib}(L)}(q)+E_{\operatorname{par}(L)}(q^4).
\]
Compare the inverse on small signed rows. Over the binary
field, try to collapse a complete subtree with the state
\(x=F_L,\ y=F_{\operatorname{sib}(L)},\ e=E_{\operatorname{par}(L)}\).
For \(u+v=x,\ uv=y^2e^8,\ z=y+e^4\), the children
are \((u,v,z),(v,u,z)\). Test a formal trace reducing
the whole level to the initial series without generating
the missing dyadic directions. Use all depths feasible
through 8 on small moduli. Measure monomial count, degree,
series products and setup. Test high-index term survivors
under the required residue of \(A\) and the available
base-series orders before extrapolating.

### Controls after the first trace

The original \(A\le511\) controls at the deepest dyadic
level were necessarily empty. Extend the series through
1,023 and use \(Z=512\) for nonempty depth-eight tests.
Also recover the individual parity bits from the trace
alone in descending divisibility order and time this
without building any descendant tables. Verify the
prime-researcher low-degree family from determinants
\(D=2^{n+1}\), with rows \((a,L),(a-K,L)\), \(LK=D\)
and \(2K/3<a<K\), against the available formal traces.
Check its specialization on actual binary lattices,
including the condition that the generating line be
nonisotropic at every odd divisor of its modulus. Bound
the number of distinct leading orders below the target.
Separate expansion size from arithmetic circuit size.

## One coefficient for the block

Write \(Z=2\ell,\ \ell=2^k m\) with \(m\) odd and
\(k\ge3\). In the [unrestricted four-coordinate count](quadratic_single.md)
take the rows
\[
 x=(a,c),\qquad y=(-(b+d)/2,(b-d)/2).
\]
Then \(A=|x|^2+2|y|^2,\ D=2\det(x,y)\). At
\(A=7\bmod8\) both rows in any integral two-row
solution have odd norm. Indeed \(|x|^2\) is 1 or 5
modulo eight and \(|y|^2\) cannot be 3 modulo four,
forcing \(|x|^2=5\bmod8\). The inverse \(b=y_2-y_1,\
d=-y_1-y_2\) gives odd \(b,d\). Exactly eight of the 16
orientations at a specified \(D\) have integral rows,
since the unique even coordinate is in \(x\) half the
time. Taking both signs of \(\det(x,y)\) restores 16
per positive representation at a given positive slope.

For \(j\ge1\) let \(K_j(x,y)\) count projective lines
modulo \(j\) containing both rows. If \((A,j)=1\),
one row has a unit entry locally at each prime of \(j\).
The line exists uniquely precisely when \(j\mid\det(x,y)\).
Consequently \(K_\ell-K_{2\ell}\) selects exactly the
odd multiples of \(\ell\). Taking the coefficient at
\(A\) in the two corresponding theta series and dividing
the difference by 16 gives the total representation
count in the block.

The unnormalized finite Fourier transform of \(K_j\)
is \(j^2K_j\), also for even and composite levels.
Each summand is two copies of a line of size \(j\).
Its annihilator is two copies of the perpendicular line,
and taking perpendiculars permutes the line set. With
\(\Theta_j(t)=\sum K_j(x,y)\exp(-\pi t(|x|^2+2|y|^2))\),
Poisson summation and swapping rows give the identity
\[
 \Theta_j(t)=\frac{1}{2j^2t^2}\Theta_j(1/(2j^2t)).
\]
This reuses one theta series on the two scales. It
still requires extracting the very high coefficient.

### Removing the sign and line multiplicities

At the dyadic part every contributing line is of slope
\(2\bmod4\) or its transpose by the first-row norm.
Quarter turn and reflection act on these lines through
four distinct images, since \(t\) and \(-t\) differ
modulo eight when \(t=2\bmod4\). Take the representative
of slope \(2\bmod8\) in the first coordinate chart,
retaining **all** odd directions under CRT. Independently
identifying row signs divides by four. This accounts
for the factor 16, even when an individual row vanishes
at some odd primes.

For a parent line \(L\), each odd-norm row has a unique
child at twice the width, because its first coordinate
is odd. Define
\[
 F_L(q)=\sum_{\substack{w\in L/\{\pm1\}\\ |w|^2\ {\rm odd}}}q^{|w|^2}.
\]
Here membership denotes the integer preimage of the
line. The integer contribution of one orbit at \(A\) is
\[
 [q^A]\big(F_{L0}(q)F_{L1}(q^2)+F_{L1}(q)F_{L0}(q^2)\big).
\]
Modulo two this becomes the single product
\(C_L=F_{L0}F_{L1}(F_{L0}+F_{L1})\).
At the excluded lower level \(\ell=4\), reflection
identifies the two lift series. For \(A=15,Z=8\)
the displayed integer coefficient would be two,
while \(15^2-2\cdot8^2=97\) has one representation.

For positive odd \(j\) through the largest slope, use
level \(j\ell\) in place of \(\ell\). This returns the
sum over slopes divisible by \(j\). The largest slope
is bounded by \(A/(\sqrt2 Z)\) and every such \(j\) is
a unit at \(A\) on the accepted law. In descending order
subtract all proper odd-multiple answers already recovered,
or XOR for parity. This gives every slot. It costs one
coefficient per queried divisor and at most
\(R(1+\log(2R))\) elementary corrections for \(R\) slots,
apart from computing the coefficients themselves.

### Cost of a literal line table

At the odd primes the direction must have unit squared
length, leaving \(p^{a-1}(p-\chi_{-1}(p))\) directions
at \(p^a\parallel m\). Each is locally possible. The two
scalar multiples on that line solve a binary norm equation
for a prescribed unit, which is surjective over the odd
field and lifts by a unit derivative. The determinant
can simultaneously be prescribed to higher precision
by varying one row transverse to the line. Indeed the
two gradients of the norm and determinant are independent
there, as seen by testing the common scaling direction
and a transverse direction. At two choose
\(x=a(1,t),\ y=(1,t+d/a)\) for \(d=\ell s\), \(s\) odd.
The norm is \(7\bmod8\) for odd \(a\) and its derivative
in \(a\) has valuation one. Each further bit therefore
lifts. The two children are opposite by the valuation
of \(d\).

There are
\(2^{k-3}\prod_{p^a\parallel m}p^{a-1}(p-\chi_{-1}(p))\)
orbits after these local tests. With at most
\(166096422\) distinct odd factors, the product of
\(1-1/p\) exceeds \(2^{-28}\) by \(p_i\ge i+1\).
Since \(\ell>X/2^{27}\), the total exceeds
\(2^{166096364}\). The local tests do not decide
which of these lines has an integral pair on this shell.

## Duplication across every dyadic descendant

A prime-researcher change of variables eliminates the
explicit dyadic line table. Keep the odd direction fixed.
Let \(E_L(q)\) sum \(q^{|w|^2}\) over vectors modulo sign
in the parent of \(L\) outside \(L\), with either parity.
Write \(S,P\) for the sibling and parent of \(L\).
The integer identities are
\[
 F_{L0}(q)F_{L1}(q)=F_S(q^2)E_P(q^8),\qquad
 E_L(q)=F_S(q)+E_P(q^4).
\]
For the first identity take a row from each child, signing
their first coordinates to equal one modulo four. Then
\(u=(x+y)/2,\ w=(x-y)/4\) are integral. The second
coordinates agree modulo four because both rows are on
the original line there. For slope \(t\bmod 2^k\),
\(u_2-tu_1=2^{k-1}\bmod2^k\) and
\(w_2-tw_1=2^{k-2}\bmod2^{k-1}\). Both still satisfy
the common odd line. In reverse, form \(u+2w,u-2w\).
They have the same first coordinate modulo four, and
one lies on each child. Simultaneously sign them and
order them by child. Changing signs on \(u,w\) only
swaps or negates the pair. Their norm sum is
\(2|u|^2+8|w|^2\). For the second identity split off
the odd-norm sibling and halve the remaining even rows.

Over the binary field set \(x=F_L,\ y=F_S,\ e=E_P\).
The children \(u,v\) and the next third series satisfy
\[
 u+v=x,\qquad uv=y^2e^8,\qquad z=y+e^4.
\]
Thus the sum of the \(C\)'s at depth \(n\) below the
node is a polynomial in just the three original series,
\[
 \Phi_0(x,y,e)=xy^2e^8,\qquad
 \Phi_{n+1}(x,y,e)=\Phi_n(u,v,z)+\Phi_n(v,u,z).
\]
At the root use slopes 2 and 6 modulo eight and the
difference at slope 2 modulo four. The desired depth
is \(n=k-3\). To evaluate without computing either
child, replace \(x^a y^b e^c\) by
\[
 (y^2e^8)^{\min(a,b)}(y+e^4)^c P_{|a-b|}(x,y^2e^8),
 \quad P_0=0,\quad P_1=x,\quad P_j=xP_{j-1}+pP_{j-2},
\]
where \(p\) denotes the second argument of \(P_j\).
This is the power-sum recurrence for \(u^j+v^j\).
It is an exact way to reuse the three series per odd line.

### Expanded trace size

An output triple is \((s,a+b-s+j,4(a+b-s+c-j))\)
where \(s\) is a surviving exponent in the power sum
and \(j\) a binary submask of \(c\). Total degree cannot
decrease. Always \(a\) is positive odd, \(b\) positive
even and \(8\mid c\). The maximum weight
\(W=2(a+b)+c\) is attained only at
\((1,2,c_n)\) with \(c_n=8(4^{n+1}-1)/3\).
Indeed \(W'=4W-2(a+b)-4s-2j\le4W-10\), with equality
at this vertex by \(s=1,j=0\). Moreover for \(s=1\)
the top value of \(4b'+c'=4W-8\) comes only from
this source. All \(2^{n+1}\) submasks of \(c_n\)
survive on that edge in the next polynomial. High
terms may still disappear after truncating the series.

## Low terms that survive actual series truncation

The following family persists much lower. Write
\(D=2^{n+1}, L=2^{\lfloor(n+1)/2\rfloor}, K=D/L\).
For every odd \(2K/3<a<K\), take the two column vectors
\(r=(a,L)^t,\ s=(a-K,L)^t\) and form
\[
 B=rr^t+2ss^t,\quad
 B_{11}=a^2+2(a-K)^2,\quad B_{12}=L(3a-2K),\quad B_{22}=3L^2 .
\]
Then \(\Phi_n\) contains the monomial with exponents
\[
 (B_{11}-B_{12},\ B_{12},\ 4(B_{22}-B_{12})).
\]
Its degree is at most \(K^2+12L^2\le13D<2^{n+5}\).

**Proof by varying a positive definite metric.** In
an abstract integer plane take \(x,y,e\) to be the
unsigned theta series on parity classes \((1,0),(1,1)\)
and \((0,1)\) respectively, scaling the last squared
length by \(1/4\). Use any positive definite metric \(G\).
The same duplication proof works, including at its
first step, where \(2w\) has parity \((0,1)\).
Consequently the trace counts, modulo two, pairs of
vectors of parity \((1,0)\) with determinant exactly
divisible by \(2^{n+1}\) and norm weights one and two.
This follows because their first coordinates are units,
they share exactly one slope at that level and separate
at the next level. The weighted exponent of such a pair
is \(\operatorname{tr}(G B')\) for its analogous matrix.

Use \(G=D B^{-1}\). Every possible \(B'\) has determinant
at least \(2D^2\), and the trace-determinant inequality
gives \(\operatorname{tr}(G B')\ge2D\), with equality
only at \(B'=B\). At this matrix the pair is unique up
to its two signs. Indeed the change of columns has
dyadic rational entries and preserves
\(\operatorname{diag}(1,2)\) by congruence. Its first
row solves \(c^2+2d^2=1\). With a nontrivial common
power of two cleared, reduction modulo four forces both
numerators even. Descent leaves \((\pm1,0)\) and the
second row is then \((0,\pm1)\).

Since \(L\le K\le2L\), \(0<B_{12}<\min(B_{11},B_{22})\).
For example \(B_{11}-B_{12}\ge(3a-4K)(a-K)>0\).
Thus the metric is a positive combination of the
squares of the first coordinate, second coordinate and
their difference. The unique shortest representatives
of the three parity classes up to sign are
\((1,0),(1,1),(0,1)\). Perturb the metric generically
within the strict gaps to retain these minima and the
same least matrix. The three shortest rank-one matrices
are linearly independent, so distinct monomials have
different leading weights after the perturbation. The
least weight on the trace side must therefore come from
a monomial whose matrix is exactly \(B\). Comparing its
three entries gives the asserted exponents.

### Specialization to an odd line of every target block

Here \(m\ge L_{\rm wheel}>2^{24140073}\). Choose an integer
\(a_0=1\bmod4\) with
\(m<R_0=a_0^2+4<6m/5,\ (R_0,m)=1\).
Existence follows by a short inclusion-exclusion. There
are fewer than \(2^{28}\) odd factors, each excluding
at most two residue classes. Their density sum is below
\(2\log(2^{28}+1)<40\), and each density is at most
\(2/5\), since three has no root. The independent product
exceeds \(\exp(-40/(1-2/5))>2^{-97}\). Bonferroni through
odd order 511 loses at most \(40^{512}/512!<2^{-1100}\).
Rounding CRT counts costs less than
\(512\cdot2^{29\cdot511}<2^{14829}\) elements. The chosen
interval has more than \(2^{15000}\) available integers
in the progression, so some choice survives.

Take the odd line through \(g=(a_0,2)\). The level-four
lattice has basis \(g,\ h=(2a_0j-2m,4j)\) by determinant
\(4m\) and membership. Here level four means the modulus
\(4m\). Vary \(j\) to translate \(h\) by \(2g\), then
choose sign so
\(-R_0<g\cdot h<0\). The inequalities are strict since
\(\gcd(R_0,g\cdot h)=1\). The component of \(h\)
perpendicular to \(g\) has squared length \(16m^2/R_0>13m\).
The three base series have respective orders
\[
 R_0,\quad |g+h|^2,\quad |h|^2/4.
\]
Indeed \(g_2-2g_1=0\bmod8,\ h_2-2h_1=4\bmod8\);
the three classes in this basis are exactly the ones
above, including the half-scaling of \(h\). The same
shortest-vector criterion applies. All three orders are
below \(18m\).

Each displayed monomial now has leading degree below
\(60m2^{n+3}<A\), using the original sampling intervals.
Its terms are \(7\bmod8\) in degree because the first
two series are supported at \(5\bmod8\),
\(B_{11}=3\bmod8\) and the third exponent is divisible
by eight. The leading degrees
\(R_0B_{11}+2(g\cdot h)B_{12}+|h|^2B_{22}\)
are all distinct. Equality at \(a\ne a'\) would imply
\(R_0(3(a+a')-4K)=-6L(g\cdot h)\), impossible as \(R_0\)
is odd, greater than three and coprime to \(g\cdot h\).
There are at least \(K/8\) odd choices for \(K\ge8\).
At \(k\ge55365474\) this gives at least
**\(2^{27682733}\) linearly independent truncated monomial
series** on that one odd line. This rules out literal
monomial enumeration after ordinary degree and mod-eight
pruning. Other monomials may cancel these contributions
in the full sum, and a factored circuit could represent
many of them together. The argument gives no lower bound
on the cost of extracting a single coefficient by such
a circuit.

## Measurements and reproduction

Run [quadratic_line_theta.py](quadratic_line_theta.py) on
one low-priority CPU thread.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_theta.py
~~~

The first pass used degree 511. Increasing the cutoff
to 1,023 allowed 38 labels at \(Z=512\), of which 13
were odd. Across all 252 admissible test blocks the
integer pair computation matched all 526 exact counts,
95 greater than one. The separate three-series path
matched the 209 odd and 317 even labels with no child
tables in that path. There were 62 empty blocks.
Of 897 parent tests, 460 had an empty child. The replay
verified 8,770 inverse pairs, 238 subtree identities
and 159,203 Fourier kernel frequencies across ten moduli.

The exact expanded sizes at depths zero through four
were 1, 2, 12, 138 and 2,914. Through degree 1,023
there were 30,173 terms at depth five. The minimum total
degrees through depth four were 11, 19, 27, 59 and 99.
The independent prime-researcher calculation found 96,080
terms at depth five without truncation and supplied
the metric construction. The local checks verified the
four exposed terms in the tested polynomials and 13,014
distinct-order comparisons across 482 small choices of
odd modulus and line.

Building the shared formal polynomials with checks cost
0.047099 CPU seconds. The 21 needed levels used 206
initial triples, 29,436 degree omissions, 1,106 retained
terms, 1,942 power products and 2,212 final products.
The base tables and evaluation took 0.062777 seconds.
Label recovery used 319 XORs and 0.000138 seconds.
The separate integer replay with checks took 0.325972
seconds plus 0.003975 for recovery with direct square
pairs. These timings use small shared tables and different
validation workloads. The final run used 0.67 CPU seconds,
0.71 wall seconds and 59,457,536 bytes peak on an Apple M4.
Earlier pilots and independent derivations were extra.

The original sieve and proof assumptions still apply.
The descent removes the need to visit dyadic leaves
explicitly, but pricing a factored evaluation, the odd
line sum and the three input series at the required
precision is still open.
