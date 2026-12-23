# Choosing the origin after contracting the high orders

## Protocol · 2026-12-20

Retain the [24-quartet parity query](prime_norm_window_zero.md)
and the [segment decoder](prime_norm_window_hulls.md).
Use exact algebra and tiny deterministic single-thread
controls on the M4. Keep production draws, historical
labels, predictive holdouts, GPU and cloud compute unused.

1. Allow a separate choice of origin for every contracted
   table. Retain all row totals and even all bucket parities
   modulo a short power of two. Impose the second unary's
   exact low-word support. Try to determine the **minimum**
   remaining section count at a fixed full origin and then
   over origins, among completions of these constraints.
   Test whether the same data allow a large count at every
   origin. Keep the relaxation distinct from the physical draw.
2. Try arbitrary linear changes of the two low bases.
   Charge the work of finding a basis from contractions.
   Compare the exact rank of the scalar target with the
   smallest cost of acquiring it by adaptive separable probes.
   Check whether the result applies to a physical sampler.
3. Try to share the polynomial calculations across segments
   by a polynomial in the segment index, or by a bounded
   constant-coefficient recurrence. Allow genuine coefficient
   cancellation and arbitrary-degree dependence on the index.
   Also test allowing each small polynomial to claim an
   arbitrary subset of the full congruence classes and
   requiring integrality only over the lifts it claims.
   Reject an explicit sweep needing more than \(2^{67}\)
   tests even on one arc. Isolate assumptions for implicit
   sweeps, clips and exceptional rank specializations.

### Controls fixed before parent replay

* Test the proposed independent upper moments against a
  direct binary span of changes in the OR formula, with
  the fixed bucket parity constraints. Include all odd
  multipliers, regular and singular classes, and every
  origin on small widths. Exhaust small affine spaces
  where feasible, and compare the true minimum with
  the folded optimization. Try deleting a mandatory
  moment and suppressing all high bits as negative controls.
  Check the singular branches at additional depths.
* Build tiny cyclic products directly from clipped
  \(2x^2+x\) and \(9v^2-2v\). Compare explicit power-series
  multiplication with contraction and verify the folding
  lower bounds. Count strict gaps between the optimum
  from projected information and that of the original
  product. Use every origin on each selected miniature,
  count the zero and nonzero decisions separately, and
  make no probability inference from these sizes.
* Check the matrix rank and the zero-transcript argument
  on small binary domains. Verify the entropy margin at
  target size. Count acquisition and the deterministic
  primary and independent replay on the existing calendar.
* In the geometric tests check the rotation at two,
  interpolation spacings on sparse sets, and high-degree
  cancellation on progressions by independent exact
  polynomial arithmetic. Use a non-unit denominator and
  a non-unit progression. Check the height and period
  constants at the target with generous rounding.
  Independent prime-researcher probes and their costs
  are recorded separately from the timed parent work.

For the separable probes, allow a new origin at every
query and test a **single** pair of formal unary polynomials
with arbitrary binary coefficients on permitted low words.
Use separated high exponents and an interior offset to make
all cyclic low carries harmless. Test the zero-edge offset
as a control, along with the independent matrix rank.
For the section optimum, compare the full binary span
to the free moments as a coordinate subspace, including
every small odd coefficient through width 32. Check the
stronger proposed high windows of six and three buckets
at odd and even bit depths respectively. Test the exact
one-bucket lift for even depth after choosing the high
origin. Try to force each proposed width by a singular
example. Use explicit OR intervals and Pascal rows for
the controls.


### Refinement after the first checks

Test an additional consequence for polynomials with
ordinary integer coefficients in the segment index.
Bound the effective degree even for arbitrary assignments
by taking divided differences on the actual assigned
integers. Check nonconsecutive abscissas, arbitrary input
degrees reduced by a monic product, and an integer-valued
but nonintegral counterexample. Recheck the numerical
margins for the exceptional rank and denominator charges.
Use one unduplicated representative for each identical
high-fibre collection when checking the mask rule.

## Results

The information retained by a short projection determines
an exact minimum section count, even at a fixed full
origin, in a model allowing the unobserved parities to
vary. At any origin only **four** high positions per
low section can be necessary in an optimal completion.
The same information also admits one completion with
more than \(A/32\) nonzero sections **at every origin**.
In 52 of 72 small clipped products the projection
underpriced even the best actual origin. The sparse
completion is not a way to acquire a physical answer.

There is an explicit best origin for pruning by the
second quadratic residue support alone. It leaves
\((4A+13)/15\) possible sections. An unrestricted low
basis accessed by separable queries also has a large
worst case on formal unary inputs. The geometric tests
below exclude two related explicit ways of sharing a
segment search. These results give no improvement to
the measured or projected discovery calendar.

## Which sections can survive?

Use \(r=166096404,\ T=2^r,\ P=T^2/2^{18}\),
\(A=2^k,\ k=110730963,\ K=AM_0,\ M_0=WJ\).
The [guarded draw](prime_norm_window_translates.md) uses
all primes 5 through \(2^{25}\) in \(W\) and another
copy of 7,284 inert primes in \(J\). Write
\[
 f(x)=2x^2+x,\quad b(v)=9v^2-2v,\quad F=f(x)+b(v),
 \quad U_0=M_0^{-1}\bmod P .
\]
For the first 24 quartets, ranks \(0\le i<n=32768\)
and translates \(0\le d<4\), the physical sites have
\(F=t_0+iK+dP\). Their parity is the first decision.
The two unaries are clipped separately to \([0,3644P)\).
Guards eliminate unwanted lifts. Work in characteristic
two with \(q=1+z,\ q^P=1,\ m=P-1-(n-1)A\).

For a monomial pair let \(a=-1+U_0(t_0-f(x))\)
and \(b'=-U_0 b(v)\) modulo \(P\). Set
\(\delta=(a+b'+1)\bmod A,\ \beta=b'\bmod A\).
As in the [contracted identity](prime_norm_window_hulls.md),
\(H_\delta(\beta)\) sums the bit
\(\binom{(a+b'-\delta)\bmod P}{m}\) over that class,
including the entire first query. Transfer the origin
\(\sigma\) from \(a\) to \(b'\). The second low
Hasse index \(j\) contributes the scalar
\[
 C_j(\sigma)=\bigoplus_{\delta<A}
 H_\delta((j\mathbin{\mathrm{OR}}\delta)-\sigma\bmod A).
\]
The XOR of all \(C_j\) is the row total \(Y_0\) at
\(\delta=0\). Throughout, \(\subseteq\) on integers
denotes bitwise inclusion. Since \(9b(v)+1=(9v-1)^2\),
the possible shifted second words are
\[
 s=\beta+\sigma=\kappa+\alpha w^2\bmod A,\qquad
 \alpha=-U_0/9,\quad \kappa=\sigma-\alpha .
\]
The physical clip contains every \(v\bmod A\).
Write \(\mathcal T\) for the unshifted support.
An independent small sieve counted 515,714,
516,029, 515,931 and 516,013 wheel primes in
classes 1, 3, 5 and 7 modulo eight, after removing
2 and 3. The guards run from 4,111 through 165,229,
giving \(W=1,\ J=3,\ \alpha=5\bmod8\).
Odd units equal to one modulo eight are squares
at every precision, by lifting one bit at a time.
Thus we can replace \(\alpha\) by 5 for support
calculations while retaining the true \(\kappa\).

### Best origin before using cancellations

A section is possible exactly when \(j\subseteq s\)
for some attainable \(s\), if only this support is
imposed. Indeed \(\delta=s\) permits any such \(j\).
The set of these \(j\) is the downward closure.
All its coordinates can also be set independently
in the unrestricted \(H\) model, by the upper
moment calculation below.

Let \(f_k(\kappa)\) be the fraction of the \(2^k\)
words in this set, and \(o_k\) the fraction of all
words that are in it and odd. Put \(F_k=\min f_k\).
For \(k\ge3\), write \(\kappa=4\kappa'+c\),
\(0\le c<4\). Even \(w\) gives the submasks of
\(c\) times the smaller closure at \(\kappa'\).
Odd \(w\) gives the submasks of \((c+1)\bmod4\)
times all upper words if bit two of \(\kappa+5\)
is set, otherwise just even upper words.

The base minima for \(k=1,2,3,4\) are
\(1,1/2,3/8,5/16\). All fractions are at least
\(1/4\) by induction. Writing \(f'=f_{k-2}(\kappa')\),
the branches \(c=1,2,3\) have fractions at least
\((1+f')/4,1/2,(1/2+3f')/4\), respectively.
For \(c=0\) the fraction is \(1/2\) unless
\(\kappa'\) is odd. Then it is
\((1+o_{k-2}(\kappa'))/4\). If \(\kappa'\)
is one or three modulo four, this odd contribution
is respectively \(f_{k-4}(\lfloor\kappa'/4\rfloor)/4\)
or twice that. Hence \(F_k=1/4+F_{k-4}/16\)
for \(k\ge5\). At the target \(k=3\bmod4\) the
minimum count and a minimizing offset are
\[
             AF_k=(4A+13)/15,\qquad
       \kappa=(8A-4)/15,\quad \sigma=\kappa+\alpha\bmod A.
\]
This is a compression by less than \(15/4\) of the
unpruned list, before any further cancellations.

## The exact minimum with partial information

Fix \(B=2^b,\ b\ge3,\ A/B\ge16\). Supply
\[
     G_\delta(c)=\bigoplus_{\beta=c\bmod B}H_\delta(\beta)
              \qquad(0\le c<B,\ 0\le\delta<A).
\]
Allow **all** completions consistent with these parities
and \(\mathcal T\). This deliberately gives even more
information than the row totals used in the earlier
rank test. It already gives the answer by summing
\(G_0\). Its role here is to diagnose section sparsity.
Actual acquisition of the projected parities costs work.

### Independent coordinates

Use the upper moments \(D_R=\bigoplus_{j\supseteq R}C_j\).
Directly from the OR formula,
\[
 D_R=\bigoplus_{\beta:\,R\subseteq(\beta+\sigma)\bmod A}
             L_R(\beta),\qquad
 L_R(\beta)=\bigoplus_{\delta\subseteq R}H_\delta(\beta).
\]
Both subset transforms are involutions over the binary
field. In particular the \(L_R\) are independent rows
with only their own projected parities fixed. A moment
is free exactly when its inclusion predicate is
nonconstant on some nonempty bucket. Toggling a pair
there realizes the change. This proves sufficiency as
well as necessity.

For a low section \(j<B\) let
\[
 S_s=\{h:s+Bh=(\beta+\sigma)\bmod A,\ \beta\in\mathcal T\},
 \qquad
 E_{j,u}=\bigoplus_{h\supseteq u}C_{j+Bh}.
\]
The moment \(E_{j,u}\) is free exactly when
\(u\subseteq h\) varies on one \(S_s\) with \(s\supseteq j\).
Indeed at fixed \(u\), the set of free low indices of
\(D_{j+Bu}\) is downward closed. The upper transform
in the low word takes this coordinate subspace to
itself, and yields \(E_{j,u}\). Thus all these freedoms
are simultaneous. A fixed moment gets contributions
only from covering buckets where \(u\) is contained
in **every** \(h\). Each contributes
\[
  \bigoplus_{s\setminus j\subseteq d\subseteq s,\ e\subseteq u}
                G_{d+Be}((s-\sigma)\bmod B).
\]
Here \(s\setminus j\) clears the bits of \(j\).
For a particular lift with \(h\supseteq u\), the high
OR interval indexed by \(e\) contributes odd parity
above \(u\) precisely for \(e\subseteq u\).

### At most four positions per low word

For each \(j\), let \(M_j\) be the bitwise OR of all
fixed \(u\) supported by at least one covering bucket.
A regular nonempty bucket has \(S_s\) equal to all
high words. Indeed if the valuation of \(s-\kappa\)
is at most \(b-3\), the odd-square criterion is
already decided. There are two other possible buckets.

* The nonsingular boundary has valuation \(b-2\)
  for even \(b\), \(b-1\) for odd \(b\). Its highs
  form one class modulo two or four respectively.
* At \(s=\kappa\bmod B\), the highs are
  \(\lfloor\kappa/B\rfloor+2^{b\bmod2}\alpha w^2\)
  modulo \(A/B\). The bits set throughout are a
  submask of 2 for even \(b\), of 5 for odd \(b\).
  At even depth compare squares 0, 1 and 4, and use
  all lifts of 1 modulo eight. At odd depth double
  the differences and use the lifts modulo sixteen.

A regular covering bucket makes every nonzero moment
free. With both exceptional buckets present at even
depth, the singular bucket varies at bit zero and
the boundary varies at bit one. At odd depth the
two buckets vary at bits one and two respectively.
A fixed supported 3 would need boundary residue
3 modulo four and even singular heights. A fixed
supported 5 would need odd singular heights and
even boundary heights. They cannot coexist. It follows
that \(M_j\) is a submask of 1 or 2 at even depth
and of 3 or 5 at odd depth.

Fold each row by sending \(h\) to \(h\mathbin{\mathrm{AND}}M_j\)
and adding colliding bits. This preserves all fixed
moments, including the zeros outside the mask. It
cannot increase weight. The independent-coordinate
result realizes the folded table by a completion.
Enumerate the at most 16 binary patterns on the
submasks of \(M_j\), keep those matching the fixed
moments, and sum their row minima. This is the exact
minimum. Only \(j+Bh<3B\) at even depth or \(<6B\)
at odd depth is needed. The small masks and their
predicates require only \(\sigma\bmod 8B\) at odd
depth or modulo \(4B\) at even depth. Those depths
also suffice for minimizing over the origin.

The bounds are sharp at a **fixed** origin. Choose
\(\kappa=B-1+BM\), with \(M=2\) or 5 respectively,
and \(j=B-1\). Only the singular bucket covers this
\(j\). Its bitwise AND is \(M\). Set just the projected
bit for that bucket and \(\delta=BM\). On \(u\subseteq M\)
the fixed moments are zero except at \(M\). Folding
onto these bits forces one entry for every submask,
including a position of height at least \(M\).

If even \(b\) and the high origin is still selectable,
there is a sharper theorem. For any prescribed
\(\kappa_0=\kappa\bmod B\) put
\(\tau=[\kappa_0\ge3B/4]\). Choose
\(\kappa=\kappa_0+tB\) with \(t=0\) if
\((1-\alpha)/4-\tau\) is even and \(t=-\alpha\)
otherwise. Every attainable low \(s\) then has a
lift with \(h=0\). On the boundary
\(s-\kappa=(1-4\tau-4t)B/4\) has the required odd
unit modulo eight. On the singular bucket it is
zero or \(\alpha B\), with \(B\) square. Put all
projected bits on those lifts. Only \(h=0\) survives,
attaining the universal lower bound obtained by
XOR-folding all high positions. The odd-depth case
can fail even to have a common height for all buckets.

### What the extra information costs

For one origin, the parity \(E_{j,0}\) uses the
\(e=0\) data, at most \(3^b\) bucket bits over all
\(s,d\subseteq s\). The nonzero fixed moments use
only the two exceptional buckets. The sum of the
two counts \(2^{\operatorname{popcount}(s)}\) is at
most \(3B/2\). Each needs at most four high masks
including zero, or two at even depth. Upper subset
sums over \(d\) cost \(O(bB)\) additional XORs.

Only a small fraction of low positions can have a
nonzero \(M_j\). Both exceptional words agree with
\(\kappa\) on the bottom \(b-2\) bits. For
\(h=0,4,8,\ldots,\ h+3\le b\), a regular bucket
equal to \(\kappa+\alpha 2^h\bmod 2^{h+3}\)
has all higher bits freely choosable. Any exceptional
\(j\) is already covered below bit \(h\). The three
bits starting at \(h\) must therefore avoid at least
one pattern, or this regular bucket covers it too.
The windows are disjoint, giving at most
\(B(7/8)^{\lfloor(b+1)/4\rfloor}\) exceptional positions.

### The opposite completion, simultaneously at every origin

Fix any consistent \(G\), with \(B\le A/8\).
One full class modulo eight is in \(\mathcal T\)
from the odd squares. Add to \(H_0\) a uniformly
random binary vector on those \(A/8\) positions
with zero sum in each of their \(B/8\) buckets.
At every fixed origin this adds the same vector
permuted onto \(A/8\) output coordinates. With
\(h_2\) binary entropy, the probability of weight
at most \(A/32\) anywhere is at most
\[
     A\,2^{B/8-(1-h_2(1/4))A/8}<1 .
\]
This is the union bound on binary balls, since
\((1-h_2(1/4))/8-1/64>.0079\). The earlier sparse
construction and this dense witness agree on every
projected bit. The random vectors here prove
existence in the relaxation. They are not a
probability model for the physical experiment.

## Can a new low basis avoid finding the sections?

Consider a specific access model. The inputs are two
formal binary polynomials modulo \(q^P-1\), arbitrary
on low words \(a<A\) on the left and \(\beta\in\mathcal T\)
on the right. At each query choose a new origin,
apply any one binary linear form on each low word
space, and return the scalar product coefficient at
high Hasse order \(P/A-n\). The low monomial and
Hasse bases are interchangeable by Pascal inversion.
Queries may depend on previous answers. This includes
pricing a change of basis through such probes.

Exactly \(|\mathcal T|\) queries are necessary in
the worst case for a deterministic exact algorithm.
Pair each \(\beta\) with \(a=A-1-\beta\) at origin
zero for the upper bound. To prove the converse, let
\(D=P/A\), with \(D\ge nA,\ n=2^{15}\).
Use one left polynomial with a term at high exponent
\(na\) and low word \(a\) for every \(a\).
Use one right polynomial encoding an arbitrary matrix
\(Z_{c,\beta}\) at high exponents \(-2-nc\bmod D\)
and low words \(\beta\). Changing the origin introduces
a net high carry \(\epsilon\) in \(\{-1,0,1\}\).
The high coefficient of their monomial product is
\[
 \binom{(n(a-c)-2+\epsilon)\bmod D}{D-n}\bmod2=[a=c].
\]
Indeed the allowed exponents are \([D-n,D)\), and
the three interior offsets are all in the interval.
Each probe is therefore a rank-one linear measurement
of \(Z\), even with changing origins. The desired
coefficient pairs complementary low words and has
matrix rank \(|\mathcal T|\). On the all-zero answer
path it must be in the span of the queried forms,
or a second input on that path has the opposite
answer. Rank subadditivity proves the lower bound.
The single full odd-square class alone gives \(A/8\).

This prices discovering a basis by separable probes
on formal inputs. A calculation exploiting the actual
unary coefficients, their shared geometry or the
start address can read more than this oracle supplies.
In particular the arbitrary high exponents in the
rank witness need not occur in a clipped product.

## Explicit polynomial covers on arbitrary congruence classes

Return to a single label \(N=72t+17\),
\(p=12x+3,\ q=18v-2,\ p^2+2q^2=N\), on the
positive arc \(I=[T/128,T/64]\) in \(v\).
Here \(q\) is a coordinate. Let a rational
polynomial of total degree at most \(2^{25}\)
claim any subset of compatible pairs modulo \(K\).
Require integer values on **all integer lifts**
of those pairs. Require its restriction to be
nonzero and of magnitude below one at the real
arc points it covers. A single fixed compatible
pair modulo \(M_0\) already needs more than
\(2^{33932051}\) such polynomials, even when
all other odd pairs cost nothing.

Use the [rotation and real interpolation proof](prime_norm_window_hulls.md)
with restricted degree \(m\) after reducing
\(p^2=N-2q^2\). For the fixed odd pair every
\(v\) in its class lifts to a compatible \(x\bmod K\)
because \(f\) permutes the dyadic residues.
For odd primes dividing \(M_0\), lift an allowed
point by smoothness at unit norm and rotate at
steps \(36M_0\) to stay in the class. CRT gives
density of integer lifts in each such local class.
At three the unrestricted derivative in \(v\) is
a unit. At larger primes outside the wheel the
local domain is dense, and the original degree
cap gives integral coefficients there by finite
differences. Thus the odd part of the former
denominator \(E_m=4^m36^{2m}(4m)!\) gains at most
\(M_0^{2m}\).

At two start at a local solution \(p_*,q_*\) and
rotate by a dyadic integer \(z\), writing
\(D(z)=1+2z^2\). Then
\[
 \begin{aligned}
 x(z)-x_*&=-z(q_*+zp_*)/(3D(z)),\\
 v(z)-v_*&=z(p_*-2zq_*)/(9D(z)),\\
 \frac{v(z)-v(y)}{z-y}
   &=\frac{p_*(1-2zy)-2q_*(z+y)}{9D(z)D(y)} .
 \end{aligned}
\]
The quotient is a unit. The map to \(v\) permutes
every dyadic precision. For each covered integer
\(v\), choose the unique local parameter with
that value. The corresponding \(x\bmod A\) is
forced by the conic, and CRT restores the claimed
odd pair. These nodes give integral local values
even at precisions beyond \(A\).

Let \(b_0\) count covered integers in this odd
pair, and \(L_0\) be the total length of the real
strict sublevel set in \(v\), divided by \(M_0\).
For \(m>0\) there are at most \(c=4m+2\)
components by the two trigonometric level equations.
Put \(H=2m+1\). If \(b_0>2Hc\) take
\(a=\lceil\log_2(2HL_0/b_0)\rceil\ge1\), using
\(b_0\le L_0+c\). Each class modulo \(2^a\)
has at most \(L_0/2^a+c<b_0/H\) hits. Choose
\(H\) hits distinct at this precision. The
interpolation denominator at two then has valuation
at most \(2m(a-1)\). After clearing the same
rotation factors as before, the extra denominator
is at most \((2HL_0/b_0)^{2m}\).

The angular derivative in \(v\) is at least \(10/T\).
Using the enlarged denominator in the real leading
harmonic bound gives
\[
 10M_0 L_0/T\le\lambda
    <2^{15}m^2 M_0(2HL_0/b_0)/\sqrt T .
\]
Cancel \(M_0 L_0\). Thus
\(b_0<(2^{16}/10)m^2 H\sqrt T\), which also
covers \(b_0\le2Hc\). A nonzero constant
restriction is integral by the same local argument.
At the degree cap the log count is below
83,048,290.679. There are at least \(T/(128M_0)-1\)
eligible integers in this one pair, with
\(\log_2 M_0<49116055\). The ratio gives the
stated price. It allows completely different
classes for different rows. It uses integrality
on their full lifts and real smallness, and
charges explicit rows.

## Sharing a polynomial across many segments

Use the shared cubic length \(L=2^{68392615}\).
One arc contains \(2^{97703782}\) complete
segments, indexed by \(j\), in \(q\)-steps
\(M=18L\). At all ranks on this arc \(p>.91T\)
and \(d\theta/dq=\sqrt2/p\ge1/T\). The earlier
short-row norm guarantee applies throughout the
real segments, since the displacement bounds use
the whole graph. Study integral rows in the
canonical spatial basis of degree at most three.
Allow **any** subset of assigned segments for a
polynomial formula, subject to a nonzero restriction
of magnitude below one throughout each assigned
segment.

### Cancellation of the leading coefficient

On indices \(j=j_0+Qz\) write
\(w=q-q_0=M(Qz+\xi)\), \(0\le\xi\le1\), where
\(q_0\) starts segment \(j_0\). Let the row
coefficients be integer-valued polynomials in the
integer \(z\) of degree at most \(D\), taking
\(D\) to be the actual maximum degree after
canonical reduction. Their common denominator
divides \(D!\). Write the restriction
\(G(z,w)+p H(z,w)\) after eliminating \(p^2\).
Use \(z=w/(QM)-\xi/Q\) and let \(m\) be the
resulting spatial degree in \(w,p\). Then
\(m\le D+3\) and \(D\le m+3\).

For the second inequality consider each homogeneous
part of total degree \(e\) in \(z,w\). In either
component its transformed degree in \(w\) is at
most \(k=m\) or \(m-1\), respectively. Thus when
\(e>k\) the original homogeneous part is divisible
by \((w-QMz)^{e-k}\), by expansion in these new
linear coordinates. There is no cancellation across
different homogeneous degrees. This forces original
degree in \(w\) at least \(e-k\), hence \(e-k\le3\).

For a nonzero leading spatial coefficient let
\(\ell\) be its degree in \(\xi\). In the
homogeneous part \(e=k+\ell\), after clearing
denominators the primitive factor \((w-QMz)^\ell\)
leaves an integral homogeneous polynomial of degree
\(k\). Thus the top \(\xi\) coefficient has magnitude
at least \(M^\ell (QM)^{-k}/D!\). On \([0,1]\)
the leading coefficient of a degree-\(\ell\)
polynomial is at most \(4^\ell\) times its supremum
by Chebyshev interpolation. Since \(M\ge4\), choose
one \(\xi\) making this spatial coefficient at least
\((QM)^{-m}/(m+3)!\) in magnitude. At \(m=0\),
a positive \(\ell\) already gives magnitude above
one since \(D\le3\) and \(M>24\). A constant is
integral by evaluating at \(z=w=0\).

For \(m>0\) the top trigonometric harmonic has
magnitude at least
\((T/(2\sqrt2 QM))^m/(m+3)!\). Translation to
\(w\) does not affect that coefficient. Among
\(R_0\ge2m+1\) assigned segments use the chosen
\(\xi\) in \(2m+1\) evenly spaced order statistics.
Angular separation is at least \(QM R_0/(8mT)\).
The chord interpolation calculation in the
[arc bound](prime_norm_window_hulls.md) now gives
\[
          R_0\le64(m+3)^2\sqrt{T/(QM)} .
\]
Indeed the upper coefficient bound is
\((4\pi e T/(QM R_0))^{2m}\), and
\(((m+3)!)^{1/(2m)}\le(m+3)^2\).
Allow another \(2m\) segments for the small case.

### Arbitrary degree with ordinary integral coefficients

Take \(Q=1\) and ordinary integer-coefficient
polynomials in the index, with no degree cap.
On each assigned segment the canonical coefficients
are bounded by \(H_*=2^{6r+12}\). To see this,
interpolate the trigonometric polynomial times
\(e^{id\theta}\) at \(2d+1\) equispaced angular
nodes on the segment, \(1\le d\le3\). The numerator
chords are at most two and angular length at
least \(M/T\). This bounds the full-circle sup by
\((2\pi e T/M)^{2d}\). At \(p=0,1,2,3\) take
both signs of \(q\), then interpolate the two
polynomials in \(p\) in the canonical form
\(a(p)+q b(p)\). A factor 32 suffices for
their coefficients. Constants satisfy the same
height bound.

On any \(s+1\) assigned integer indices every
order-\(s\) divided difference is an integer,
by successive monic division. Interpolation
bounds it by \(2^sH_*/s!\). This is below one
from \(s=2^{31}\) onwards by using just the
largest half of the factorial. Newton interpolation
on the actual assigned indices therefore replaces
every such formula there by one of degree below
\(2^{31}\), still with integral coefficients.
Use the preceding bound with no factorial loss,
since these coefficients already are integral.
Even the looser displayed bound with \(m<2^{31}+3\)
covers fewer than \(2^{48851965}\) segments in
one formula. This excludes a short list of
ordinary polynomial formulas even with arbitrarily
scattered assignments. Integer-valued rational
polynomials can have nonintegral divided differences.


### A consecutive run with a rational linear recurrence

Allow a common constant-coefficient recurrence
over the rationals of order at most \(h\), or
separate recurrences with total order at most
\(h\), using the product of the characteristic
polynomials. Require valid bounded rows on every
segment of a consecutive run. Extend each scalar
sequence by the recurrence and use its minimal
recurrence of order \(a\le h\). Ignore zero
sequences. Its first \(a\) by \(a\) Hankel matrix
\(H_0\) is nonsingular. Otherwise a relation of
shorter length on the first \(a\) shifts would
propagate indefinitely. For a shift \(i\) still
within the run, \(H_i H_0^{-1}\) is the \(i\)-th
power of a companion matrix. Cramer's rule bounds
each entry by a ratio of integral determinants.
The original height above is below \(H_*/2\), so
even including the row sum, each complex root
satisfies \(|\rho|^i\le h!H_*^h\). At a finite
prime the same inequality in the local absolute
value follows using \(|\det H_0|\) as the bound
on the inverse denominator.

If the minimal monic recurrence has a nonintegral
coefficient, some local root has absolute value
at least \(2^{1/h}\), by the elementary symmetric
functions. Otherwise each nonzero noncyclotomic
root has a complex conjugate of modulus at least
\(2^{1/(16h^3)}\). Here is the quantitative argument.
For its irreducible monic polynomial \(P_0\) of
degree \(f\le h\), take a prime \(4f^2<p'<8f^2\)
by Bertrand's postulate. The conjugates \(\beta_i\)
and their \(p'\)-th powers are all distinct.
A quotient of two conjugates cannot have order
\(p'\) by degree. A conjugate equal to a power
of another would, by iterating a Galois
automorphism, give a root of unity. The product
of \(P_0(\beta_i^{p'})\) is a nonzero multiple
of \((p')^f\) by Frobenius and the integral norm.
The Vandermonde determinant of all \(2f\) points
has at least this magnitude, since the two internal
discriminants are nonzero integers. With \(R_*\)
the maximum modulus, Hadamard bounds it above by
\((2f)^f R_*^{p'f(2f-1)}\). This proves the claim.

It follows that runs longer than
\[
         2h+16h^4(\log_2 h+6r+12)
\]
have only cyclotomic roots and possible zero
transients. Drop at most \(h\) initial terms.
The remaining sequences are polynomial on each
progression modulo the common period \(Q\), of
degree at most \(h-1\), by the repeated-root
formula. These polynomials are rational and
integer-valued on all integers: the monic
recurrence is integral, so the forward extension
is integral, and integer forward differences on
a tail suffice.

The distinct cyclotomic orders \(d\) satisfy
\(\sum\varphi(d)\le h,\ d\le2h^2\), using
\(\varphi(d)^2\ge d/2\) prime power by prime power.
Also \(d/\varphi(d)\le1+\log_2 d\) by bounding
the \(i\)-th prime below by \(i+1\). With
\(c=\lceil\log_2(2h^2)\rceil\), summing the
distinct orders gives
\[
       \log_2 Q\le c\lfloor\sqrt{2h(1+c)}\rfloor .
\]
There are at most
\(64(h+6)^2\sqrt{QT/M}+2Q(h+3)\) assigned
segments after the transient, by the progression
bound. Even the largest short-run limit below
is less than \(2^{152}\).

For the shared cubic, apply the height argument at
the four ranks \(s=0,1,2,3\). The canonical
coefficients at those ranks are integral linear
combinations of the 16 source coordinates. They
share the recurrence. Interpolating back in
\(s\) therefore gives the same progression period
and the same degree bound in the segment index.
Each recovered coefficient is integer-valued
there since the original integral source sequences
satisfy the same minimal common recurrence as
these invertible rank evaluations. At a fixed rank
where a specialization vanishes, take the first
nonzero coefficient in powers of \(s-s_0\).
This is an integral linear operation. The earlier
[monic division argument](prime_norm_window_hulls.md)
retains real smallness at the rank. Charge all
four possible choices on every progression, with
arbitrary subsets assigned to each. The replay
rounds up by another factor two for the additive
terms and the transient.

| Order allowance | Upper bound on \(\log_2 Q\) | Lower bound on \(\log_2\) runs |
| --- | ---: | ---: |
| Common \(2^{25}\) | 3,012,723 | 47,345,469 |
| Seven times \(2^{25}\) | 9,408,648 | 44,147,500 |
| Sixteen times \(2^{25}\) | 14,975,321 | 41,364,162 |

This argument uses bounded consecutive runs in
the recurrence step. It leaves open nonlinear
switching among unbounded states or an implicit
calculation that aggregates all tests at once.

## Replay and calendar

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_origins.py
~~~

The [parent replay](prime_norm_window_origins.py)
tested 116,736 OR changes at 1,152 origins and
11,856 independent directions. All 576 selected
affine spaces, comprising 93,472 completions, gave
the predicted minimum. There were 1,396,736 row
mask checks, 41,172 exceptional rows, 3,328 valid
even-depth lifts, 336 odd-depth cases lacking a
common lift and five sharp examples. Deleting
the indicated mandatory moment lost each example.

The physical-shape miniature used \(A=16,32,64\),
\(P=8A,\ n=2\), clips at \(3P\), multipliers
1, 3 and 7, and eight targets. The projected
modulus was eight. Direct Pascal multiplication
matched all 129,024 entries. Of 39 even decisions,
22 had a strict gap between the minimum actual
and projected counts, totaling 140 versus 52
sections. Of 33 odd decisions, 30 had a strict
gap, totaling 153 versus 37. These are small
cyclic unaries without the production guards.
The test makes no extrapolation of their frequencies.

Additional controls checked 4,032 high channels,
28 ranks, 2,500 zero paths and 4,094 quadratic
shadows. Moving the interior offset to an edge
lost 112 channel checks. The geometric replay
checked 2,040 rotations, 5,249 spacings, 576
leading coefficients, 3,504 integral divided
differences and 144 monic remainders. Reversing
the shift broke 1,808 rotations. Dropping the
period or factorial charge broke 36 or 40 cases.
Nine binomial polynomials exhibited the failure
of integral divided differences.

Two single-thread low-priority M4 runs used
7.55 CPU seconds, 7.61 summed wall seconds,
62,078,976 bytes peak RSS. Caching each distinct
fibre calculation reduced replay CPU from 6.16
to 1.39 seconds. Independently, prime-researchers
checked 150,528 row cases, 32,764 shadow origins,
the wheel residues and the guard list, 2,040
rotations, 4,302 spacings, 1,200 index families,
36 Vandermonde bounds and 504 Hankel identities.
Reported separate timings include 1.51, .193,
.105 and .047 wall seconds on the origin and
sieve checks, and .122 CPU seconds on recurrence
checks. The short rotation and spacing probe was
untimed. No GPU, Colab, production candidate or
predictive holdout was used.

With no prior exclusions, the [parity tree](prime_norm_window_zero.md)
has over \(2^{221229661}\) prime choices per
position under Dirichlet GRH. For 56 independent
quartets, 7,340,032 positions and up to
1,548,608,600 input bytes its .500027405556
modeled floor requires timely exact replies.
This retains the false-mark union, seed, digit
and proof-guard tails and .002002 execution
debit. Charge the base-3 deterministic primary
and independent base-6 replay at 2,444,125.94
and 2,555,016.36 projected T4 seconds, 75 reserve
days, one CPU second, 4,700 seconds per real
start and .0010003 seconds per position. This
leaves 19,018,314 seconds for acquisition and all
remaining work. The [stopped list](prime_norm_window_annuli.md)
allows .93929 seconds per site including empty
regions. Neither route has an acquisition method
within budget.

The [direct model](prime_norm_window_reciprocal.md)
still projects about 138,222 years to 50% on a
T4 with a concurrent M4 thread. No discovery.
The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
require a first distinct prime of at least
100 million digits for the $150,000 tier,
verifiable UTC priority at deterministic proof,
a reproducible certificate, screening and computing
records, unrestricted independent replication and
EFF-approved refereed publication.

Next, test whether a low section can be acquired
as a **single weighted conic count** by moving
the mask into the physical rank rectangle.
Use the actual clipped unaries and charge any
correction for spurious lifts. For shared rows,
try a nonlinear state change tied to the rounded
normal root and test whether finding its exceptional
states costs as much as scanning the segments.
