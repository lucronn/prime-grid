# A binary path formula for one coefficient of the odd squares

## Protocol before the main replay · December 21, 2026

Use the [two-lift product](gfn_theta_tower.md#a-recursion-at-every-level)
on powers of the restricted squares themselves. For
\(1\le d\le N,\ d\equiv N\equiv1\bmod8\), put
\(x=(N-d)/8,\ A=(N-1)/2,\ \Delta=\sum_{b>0,\ b\ {\rm odd}}z^{b^2}\).
Test parity of the following paths starting at \(\ell=2\)
and ending in a zero tail:
\[
 x=\sum_{\ell\ge2}4^{\ell-2}c_\ell,\qquad
 c_{\ell+1}=\lfloor c_\ell/2\rfloor-s_\ell\ge0,\qquad
                   s_\ell\subseteq A+c_\ell.
\]
Here \(s\subseteq t\) means all one bits of s occur in t.
The prediction is \([z^N]\Delta^d\), with no Gaussian
divisor information. An independent prime-researcher already
checked all 8,385 pairs through \(N=1025\), found 3,838 ones
and obtained a Catalan proof. Test a second derivation with
integer elementary power sums on a different range.

* Verify the signed-lift trace and its initial constant-term
  extraction by direct series, independently comparing all
  possible d at \(N\equiv1\bmod8,\ 1033\le N\le4097\)
  with scalar paths computed in reverse depth order. Retain
  odd squares, perfect powers, and inputs with factors in
  every class. Require an error from omitting the half-input
  A and one from discarding every non-greedy child. Check
  the power-sum coefficients by the ordinary quadratic
  recurrence through exponent 511. Confirm the dependence
  on the signed-lift spacing by deliberately taking too
  small a modulus. Compare products directly at
  \(17\le N\le257,\ N\equiv1\bmod8\).
* For the actual input shape \(X=2^h w,\ N=X^2+1\),
  require that the first odd c index equals \(2j-1\)
  when \(d=1+4^j,\ 2\le j<h\), and that the first odd
  part of \(c_2\) is one modulo four. Verify the equivalence
  with one joint weighted path evaluation over all the
  d using these bits to identify the unique eligible level.
  Use \(3\le h\le7,\ w=1,3,5\), stopping at \(X\le256\).
  Compare each level to literal odd-square pairs. A top
  endpoint at \(j=h\) is handled separately. Check no deeper
  powers can contribute when \(2^{2h-1}>X+1\).
* Challenge a scalar implementation retaining a parity
  table indexed by the current state and exact unspent
  sum. At the first odd c, require a family of different
  states with **odd prefix count**, satisfying the target's
  actual total, lower and upper completion cost bounds and
  many low bits of that cost. Require an odd count at the
  upper extremum and an explicit path below the desired sum.
  This tests range and low-bit pruning, not the actual final
  parity of the intervening coefficient. Predict over
  \(2^{10000000}\) such states at every shift-48 input,
  for one active level after testing twenty million low bits.
  Test the construction with the same odd inputs in the
  2-adic lifting lemma for all odd residues through 11 bits
  and all positive initial depths through 9. Independently
  enumerate small paths near the proposed boundary.
  Pre-existing prime screens give no input labels for
  these deterministic identities. Charge every remaining
  state if the table is explicitly formed.

### Boundary controls before running

Take the greedy prefix \(s_\ell=0\) through the first a
transitions. For terminal odd u use \(c_2=2^a u\).
Put \(p=\lfloor\log_2 X\rfloor-a\) and keep u in
\([2^{p+1}-2^{p-5},2^{p+1})\). Compare the greedy tail
with the one taking \(s=2^p-2^{p-5}\) on the next step
and then only greedy steps. Use every
\(j=2,3,\ h=9,\ldots,14,\ w=1,3,5\) with
\(p\ge8,\ p<2h-2\), testing \(1\le b\le p-5-a\)
matched suffix bits. Enumerate the admissible u in that
interval, compare the count to one unique residue modulo
\(2^{a+b}\), and check both costs, every transition and
the exact total equation. For the prefix minimum verify
the reverse inequality \(c_\ell\ge2c_{\ell+1}\) explicitly
on all prefixes of length at most five with terminal
\(u\le7\) and \(0\le k_\ell\le3\). For valuation use
all admissible transitions in each enabled small panel as
well as the direct target coefficients. Keep even unfiltered
paths as controls for those bounds.

## One coefficient as a path count

For the odd squares in characteristic two put
\(\Delta(z)=\sum_{m>0,\ m\ {\rm odd}}z^{m^2}\).
For every \(N,d\equiv1\bmod8\) with \(1\le d\le N\), set
\[
          A=(N-1)/2,\qquad x=(N-d)/8.
\]
Then **\([z^N]\Delta^d\) equals the parity of the paths**
\[
 \boxed{\quad
 \sum_{\ell\ge2}4^{\ell-2}c_\ell=x,\qquad
 c_{\ell+1}=\lfloor c_\ell/2\rfloor-s_\ell\ge0,\qquad
 s_\ell\subseteq A+c_\ell
 \quad}
\]
where all c and s are nonnegative and the tail is zero.
The subset notation compares one bits, equivalently
\(s_\ell\mathbin{\&}(A+c_\ell)=s_\ell\).
One may instead count nonnegative digits
\(k_\ell=c_\ell-2c_{\ell+1}\) subject to
\[
 \sum_{\ell\ge2}2^\ell(2^\ell-2)k_\ell=N-d,\qquad
 k_\ell\mathbin{\&}(N+4c_{\ell+1}+k_\ell)=0.
\]
In particular only finitely many levels can be active.
The method works directly at one index without precomputing
conjugate vectors or learning any factors of N. It still
needs the parity of all admissible paths there.

### Derivation by a finite power sum

Choose any power of two \(K>2N\) and \(E=K-N\). Take
\(g=2^{r-1}>\sqrt N\), \(r\ge2\), and define
\(F_{r+1,m}=\sum_{u\equiv m\bmod4g} z^{u^2}\) with signed u.
Use one representative of each odd residue up to sign. Then
\[
 [z^N]\Delta^d=\operatorname{CT}_z
       \Delta^{d-K}\sum_m F_{r+1,m}^{\,E}.
\]
Indeed the class of one begins with z, with its next
exponent exceeding \(N+1\), and every other class starts
in degree at least nine. Also
\(\Delta^{-K}=z^{-K}(1+O(z^{8K}))\). These bounds leave
just the requested coefficient. If \(r\) is increased,
the same argument continues to apply.

At level \(\ell\), put \(X=F_{\ell+1,m}\) and
\(Y=F_{\ell+1,m+2^\ell}\) for this paragraph only.
The [split identities](gfn_theta_tower.md#a-recursion-at-every-level)
give
\[
 X+Y=F_{\ell,m},\qquad
 XY=F_{\ell,m+2^{\ell-1}}^2\Delta^{2^{2\ell-1}}.
\]
Begin at \(\ell=r\) with \(j=c_{r+1}=0\). Group two terms
with exponents \(E-2j,2j\) on X,Y in opposite orders.
Their sum is \((XY)^{2j}(X^{E-4j}+Y^{E-4j})\). For
positive odd n the elementary power-sum recurrence gives
\[
 X^n+Y^n=\sum_{0\le k\le n/2}
      {n-1-k\choose k}(XY)^k(X+Y)^{n-2k}\pmod2 .
\]
For example expand the recurrence
\(p_n=(X+Y)p_{n-1}+XYp_{n-2}\) with \(p_0=0\)
and \(p_1=X+Y\) in the binary field. At \(k=k_\ell\)
put \(c_\ell=2j+k\). This leaves exponents
\(E-2c_\ell,2c_\ell\) on the two coarser classes and
adds a power \(2^{2\ell-1}c_\ell\) of \(\Delta\).
Pairing at the next level has exactly the same form.
At level two both remaining classes are \(\Delta\), so
the whole power sum is a polynomial in \(\Delta\).

In this polynomial the path contributes at degree
\(E+\sum_{\ell=2}^r 2^{2\ell-1}c_\ell\).
Terms already overspending \(N-d\) may be discarded, since
the remaining products have order at least E in z.
Thus at every needed step \(j\le N/32,\ k\le N/8\),
so \(E-4j>0,\ k\le(E-4j)/2\) and
\(N+4j+k<K\). The coefficient at this step is odd exactly
when k is a subset of
\(K-1-(N+4j+k)\), by the binary binomial theorem.
This gives the AND test. Equivalently the two disjoint
summands k and \(N+4j+k\) add without a carry to \(N+2c_\ell\),
so \(k\subseteq N+2c_\ell\). Its bottom bit is the parity
of \(c_\ell\) and is always allowed. Dropping that bit gives
the subset test on \(s_\ell\).

Finally a Laurent polynomial in \(\Delta\) has the same
constant term in z as in \(\Delta\), since
\(d\Delta/\Delta=dz/z\) and the formal residue is invariant
under change of parameter. Equivalently every nonzero
power of \(\Delta\) has zero constant term. For negative
powers remove the largest Frobenius power and use odd
support. Only the exact budget contributes. Substituting
\(c_\ell=\sum_{i\ge\ell}2^{i-\ell}k_i\) gives the
alternative costs. The prime-researcher's
[second derivation](gfn_theta_local.md#a-catalan-derivation-of-the-walk)
sums a whole level by a Catalan series.

## One shared evaluation for the circle bins

Write \(N=X^2+1,\ X=2^h w\) for w odd, and
\(b_0=\nu_2(A)=2h-1\). For a state with
\(1\le v=\nu_2(c_\ell)\le b_0\) the chosen s is a multiple
of \(2^v\), forcing
\(\nu_2(c_{\ell+1})=v-1\). For \(v>b_0\) the next state
is a multiple of \(2^{b_0}\), possibly zero. Therefore
if \(\nu_2(c_2)\le b_0\), the term \(c_2\) has the
unique smallest valuation in the total. The following
valuations increase by one per step until the first odd c,
and all later cost multiples already have higher valuation.
If \(2^{b_0+1}\mid c_2\), every term is a multiple of
\(2^{b_0+1}\).

For \(2\le j<h,\ d=1+4^j\), a path contributing at the
requested cost necessarily has
\[
 \nu_2(c_2)=a=2j-3,\qquad
 c_\ell=2^{2j-1-\ell} u_\ell,\quad
 u_\ell\ \text{odd},\quad 2\le\ell\le 2j-1.
\]
The first odd state is at \(2j-1\). The odd parts are
nonincreasing. Since \(x/2^a\equiv-1\bmod4\), its two
lowest bits give \(u_2+2u_3\equiv3\bmod4\), hence
\(u_2\equiv1\bmod4\). The path also needs
\(x\ge2^a(2^{a+1}-1)\), by taking all these odd parts
at least one.

A single recurrence suffices for all j. Let \(Q_0(t)=1\)
and for positive c compute
\[
 Q_c(t)=t^c\sum_{\substack{s\subseteq A+c\\s\le c/2}}
              Q_{\lfloor c/2\rfloor-s}(t^4).
\]
For each positive c with odd \(a=\nu_2(c)<2h-3\) and
odd part one modulo four, take only the bit
\([t^{X^2/8-2^a}]Q_c\) and put it into bin \((a+3)/2\)
with the required clipped weight. This recovers all the
interior bins when \(X+1<2^{2h-1}\). Indeed for a point
with even leg divisible by \(2^h\) the odd leg must be
one up to sign modulo \(2^{2h-1}\), so it can only be
one. That is the known endpoint. At \(j=1\) the odd
square class already forbids an odd second leg after scaling.
The shift-48 strip satisfies the inequality throughout.
With the [improved clip](gfn_theta_family.md#cubes-and-the-improved-shift-48-clip)
one may pool all bins from 55,532,140 onward. Even sharing
this recurrence, a literal prefix array has exponentially
many addresses.

## A fixed-target boundary after pruning

Fix \(j<h\) and \(a=2j-3\) as above. Consider a program
that keeps the parity for each pair of current state and
unspent cost after a steps. Allow the program to discard
a pair if the remaining cost is outside the attainable
range or its low b bits disagree with every completion.
The following count is at the **same N and d**, and allows
exact parity cancellation of all prefixes ending at the
same pair. It leaves open further algebraic contraction.

For odd terminal \(u=c_{a+2}\) the cheapest prefix
has every \(k_2,\ldots,k_{a+1}=0\). It starts at
\(c_2=2^a u\), and costs
\(P=(4^a-2^a)u\) in units of x. It is unique, since any
other predecessor exceeds twice its child at some step.
Put \(R=(x-P)/4^a\). The largest attainable tail cost from
u is
\[
             S(u)=\sum_{i\ge0}4^i\lfloor u/2^i\rfloor .
\]
At each step choose \(s=0\), which is always allowed.
Any other choice strictly decreases that or a later state
and can never exceed the greedy upper trajectory. This
upper extremum has odd count.

The condition that R be integral and match \(S(u)\)
through b low bits is
\[
        (2^a-1)u+2^a S(u)\equiv x/2^a\pmod{2^{a+b}}.
\]
It selects exactly one residue of u modulo \(2^{a+b}\),
and that residue is odd. Indeed S preserves congruences
modulo \(2^l\) for every l, since each floor loses at
most i bits and the multiplier adds \(2i\). Thus
\(-u+2^a(u+S(u))\) preserves the exact valuation of
every difference. This is a permutation at every binary
precision, with the next input bit forced by the next
desired output bit.

Set \(p=\lfloor\log_2 X\rfloor-a\), require \(p\ge8\),
\(p<2h-2,\ a+b\le p-5,\ b\ge1\), and take
\[
           2^{p+1}-2^{p-5}\le u<2^{p+1}.
\]
Exactly \(2^{p-5-a-b}\) choices satisfy the congruence.
They have \(2^{2p-4}<R<2^{2p-1}\), using
\(R=X^2/(8\cdot4^a)-2^{-a}-(1-2^{-a})u\).
The upper completion exceeds R since
\(S(u)\ge S(2^p)=2^{2p+1}-2^p\).
For a lower completion take
\(s=2^p-2^{p-5}\) and then greedy steps. The required
bits of s are present in u and unaffected by A.
The next state \(v=\lfloor u/2\rfloor-s\) lies between
zero and \(2^{p-5}-1\). Thus
\(u+4S(v)<2^{p+1}+8\cdot2^{2p-10}<R\), using
\(S(v)\le2v^2\), obtained by bounding each floor by
\(v/2^i\) up to its last term. This lower path has the
same b low bits as the upper path because the two next
states agree modulo \(2^{p-5}\). Only existence is needed
for the lower path, while both the prefix and the upper
extremum have odd multiplicity.

At shift 48 choose \(j=33554432\), an individual bin below
the pool, so \(a=67108861\) and \(p\ge98987542\). Even
with **20 million bits** tested, the count is at least
**\(2^{11878676}\)** surviving boundary pairs for each N.
None of these inequalities asserts that the exact middle
cost has an odd completion. A method restricted to exact
global equality could bypass this table.

The prime-researcher independently checked both proofs
and noted that this also applies to a joint table of
weighted queries. At this fixed depth the prefix supplies
the coefficient one at \(\lambda^j\) for its particular
remaining sum. Other levels cannot erase it identically
because this j is strictly below the pool. If all levels
are added into these same cells using a shared uniform
64-bit field point, each selected cell vanishes with
probability at most \(55532140/2^{64}\) by the degree
bound. Hence the expected fraction of them vanishing is
no larger, regardless of dependence. By Markov's inequality
the chance of erasing at least half is below
\(6.021\cdot10^{-12}\) at any fixed physical input.
This concerns the count of cells, separate from the
chance of falsely nominating a composite. The deterministic
construction also works for every \(3\le j\le33554432\)
with exponent at least \(146096404-4j\) at that level's
own boundary.

## Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_walk.py
~~~

The [replay](gfn_theta_walk.py) checked 32,896 elementary
coefficients and 558 direct signed-lift tests. Setting g
to one failed 241 of the latter. All 123,456 further
degree pairs matched, including 55,589 ones. Dropping A
changed 54,496 answers, and taking only greedy children
changed 54,915. Together with the independent panel
through 1,025 this covers every prescribed pair through
4,097. These exact panels overlap neither each other nor
any unknown target label.

The first joint run applied the strict valuation decrease
above \(b_0\) too. The corrected replay checks divisibility
there instead and retains all 16 exceptions to the stronger
claim. It tested 617,284 transitions, 31 levels on 12 inputs,
423 odd cells and 13 interior points. The lifting lemma
passed 18,423 checks, the cheapest-prefix condition passed
5,456, and all 1,840 surviving boundary pairs over 130
panels passed the two completion tests.

The first run on the Apple M4 used .24 CPU / .26 wall
seconds, the corrected run .44 CPU / .45 wall, peak
20,791,296 bytes with Python 3.14.6. No GPU or cloud.
The [separate interval transfer](gfn_theta_local.md#three-levels-in-eighteen-states)
handles all paths with three given external parameters
in constant state per bit. Its cost still depends on the
number of distinct parameter choices if one lists them.
No campaign saving is credited against the
[current estimate](gfn_wave_valuation.md#results-at-the-two-matched-budgets).
Next keep the exact total constraint within the transfer
while eliminating the state at the join.
