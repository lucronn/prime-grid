# Two early Euler endpoints with the same shifted input

## Protocol · December 20, 2026

On the [signed quartics](prime_norm_window_wheel_quarticdual.md)
take an odd prime witness b through 61 and the independent
replay base 2b. At a prime p write \(q=2^s,\ s\ge3\),
\(q\mid p-1\), and
\[
 Y=b^{(p-1)/q},\qquad Z=(2b)^{(p-1)/q}.
\]
Can a cheap joint polynomial equality recognize all
primes without finishing the last \(s-1\) squares?
Grant both endpoints for the price of one. Test even
adaptive equality filters with constants in the quartic
field, and tests on the traces \(Y+Y^{-1},Z+Z^{-1}\).
A 1% shortening would require over three million omitted
squares. Reject any claimed universal obstruction if an
admissible ray or shift restriction forces a smaller grid.

Start with the agent's extension of the [single-base
criterion](prime_norm_window_wheel_quarticforced.md).
Allow any compatible ray class, \(p=1\bmod Q\) for
a power of two Q divisible by q, prescribed negative
quadratic characters and **all** dyadic power-symbol
equalities through Q implied by the physical relation
\(\theta=2^a\bmod\mathfrak p\). Keep a fixed modulo Q.
Distinguish these conditions from the literal equality
at a candidate. Seek a density bound on the first
nontrivial equality of a decision tree and state which
outcomes it restricts.

* Check the field hypotheses on both signs of all 474
  coefficients, including elementary modular witnesses
  to nonsquareness. Check all 17 odd bases in the panel.
  Exhaust the small affine actions at Q = 8 and 16 and
  enumerate the allowed translations and projected grids
  at Q = 8, 16 and 32. Include every shift residue, every
  dyadic q from eight through Q, raw and trace grids, a
  wrong-sign control and an upper-degree equality that
  actually vanishes on the whole grid.
* The agent found two exploratory examples at q = 8
  with all four possible relations between Y and Z.
  Verify them by the ordinary Euler criterion, the
  quartic order proof and a second integer primality
  implementation. Also scan 8 through 128 in a single
  fixed order by v, cubic sign, then shift class modulo
  eight. For positive v from 1 through 239 in the
  eligible rows at b = 3, keep each shift class
  separate. At fixed v, sign and class test how often
  the four equalities \(Z=Y,-Y,Y^{-1},-Y^{-1}\)
  all occur. All inputs then have the same generator
  residue modulo 96. A miss is inconclusive. Count
  all tested groups and all positive instances, with
  no extrapolation of the observed frequencies.
* Use only small deterministic controls on one
  low-priority M4 thread. No GPU, cloud or full-sized
  search. Price any surviving proposal on the
  [current schedule](mersenne_paired_cadence.md).

### A coarser shift class after the first census

No group reached all four relations with a fixed
modulo eight. At this level the symbol coordinate of
2 is even. Consequently shifts differing by four
impose the **same** constraint. Pool just those pairs
on the original census, retaining v and t, and check
the first two complete groups with independent
primality and signed-endpoint arithmetic if any occur.
Recheck all positive labels with the signed base-3
chain. This is a follow-up on the same inputs.

## Joint support

For this enlarged class both primary bases still have
**every pair** of formal primitive q-th roots. In
particular a nonzero polynomial in the two early
endpoints that vanishes for every such prime must have
individual degree at least \(q/2\) in one variable.
For the two traces the threshold is \(q/4\). This
obstruction uses all degree-one primes consistent with
the symbol data. Equidistribution in the very sparse
physical sequence is a separate question.

### Field calculation

Take \(K=\mathbb Q(\theta)\) with minimal polynomial
\(f(x)=x^4+tx^3+vx^2+1\) from the signed panel.
The [quartic field checks](prime_norm_window_wheel_quarticforced.md)
give odd discriminant of the order and no proper
nontrivial subfield of K. Its intersection with the
cyclotomic fields is rational. Let \(F=K(\mu_Q)\).
The quadratic subfields over K in F correspond to
the classes of \(-1,2,-2\). The three elements
\(b,\sqrt2,\theta\) are independent modulo squares
in F, as follows.

1. For every polynomial the [local check](prime_norm_window_wheel_quarticjoint.py)
   found a simple root modulo a prime \(\ell\le313\)
   with \(\ell\equiv1\bmod8\). The root is a nonsquare.
   Hensel lifting gives a place where the four elements
   \(\theta,-\theta,2\theta,-2\theta\) are nonsquares.
   Hence \(\theta\) stays nonsquare in F.
2. If \(u^2=\delta\sqrt2\) in F for \(\delta=1\)
   or \(\theta\), then \(x^4-2\delta^2\) is Eisenstein
   at a place over two because two is unramified and
   \(\delta\) a unit. The degree-four extension \(K(u)\)
   would be abelian, contain i by normality, and contain
   \(\sqrt2\). It would equal \(K(i,\sqrt2)\). The
   involution fixing i and negating \(\sqrt2\) would
   send u to \(\pm iu\), so its square negates u.
   This is impossible.
3. At each odd b there is a place of K with odd
   ramification index. Otherwise multiplication by
   \(\theta\) on the integers modulo b has square
   characteristic polynomial, by the filtration by
   powers of each prime above b. Each residue-field
   characteristic polynomial occurs with multiplicity
   its ramification index. But \(f\bmod b\) cannot
   be a square. A monic quadratic square with constant
   term 1 and cubic coefficient t would have linear
   coefficient \(\pm t\ne0\). The extension to F is
   unramified at b, so the odd valuation separates b
   from both other classes. This test covers all 16,116
   field and odd-base combinations.

Adjoin Q-th roots of b, 2 and \(\theta\) to F.
Use the positive real radical for 2. An automorphism
over K acts on \(\zeta_Q\) by a unit c and on the
three chosen radicals by factors \(\zeta_Q^{u,v,w}\),
respectively. The parity of v records the action of
c on \(\sqrt2\), so v is even when c is one.
Over F the translation group is
\[
 A=(\mathbb Z/Q)\times(2\mathbb Z/Q)\times(\mathbb Z/Q).
\]
Indeed its image modulo \(2A\) acts on \(\sqrt b\),
\(2^{1/4}\) and \(\sqrt\theta\) independently by the
three square classes. A subgroup surjecting modulo
\(2A\) equals A by iteration. Thus every lift consistent
with the parity constraint exists.

Composition multiplies the cyclotomic components and
adds the translations after scaling the second by the
first cyclotomic component. Commute inversion with zero
translation against the three elements
\((1,1,0,0),(3,0,1,0),(1,0,0,1)\). This gives
translations by minus two in each separate coordinate.
Conversely the quotient retaining c and the parities
is abelian. The commutator is exactly the even
translations. Its elements lift fixing any given ray
field, since the intersection is abelian over K.

### Which pure-power information is included?

For degree-one prime ideals with \(p\equiv1\bmod Q\)
the three translations give the power symbols of
b, 2 and \(\theta\) by Frobenius. The negative character
requires u odd. The shift imposes
\[
 w\equiv a v\bmod Q .
\]
Here v in the translation vector denotes the coordinate
of 2, separate from the polynomial coefficient. This
one equation implies every lower dyadic level.
Starting from any compatible lift, the translations
\((2,0,0)\) and \((0,2,2a)\) preserve the constraint.
Hence \((u,u+v)\bmod q\) covers every odd pair with
equal multiplicity. This gives the grid for Y and Z.

One may also fix compatible odd-order data for these
same elements. Adjoin the odd roots of unity of order
m and the m-th roots of the three elements to the
ray field. Over the ray and cyclotomic compositum
the radical layer has odd degree. Its intersection
with the dyadic extension can contribute only abelian
data over K, because the odd kernel maps trivially
into any 2-group. Thus the even translations still
lift fixing that layer. Coprime orders combine by
Bézout when both power symbols exist.

Chebotarev on the finite compositum gives the relative
frequencies for conjugacy-invariant events. Higher
residue degrees have density zero. Changing the
primitive root orientation acts simultaneously on
the two coordinates by an odd unit. Equality events
with coefficients in K respect that action. A fixed
nonzero algebraic evaluation can reduce to zero at
only finitely many primes, by its norm after clearing
denominators. This justifies counting formal grid
points for such events. Trace values identify just
inverse pairs and have equal multiplicities.

### Cost of an equality filter

Let a generic transcript follow the unequal branch
on each nonzero polynomial and the equal branch on
identities. With at most J adaptive equality queries
of total degree at most D, the relative prime density
departing that transcript is bounded by
\[
 \min(1,2JD/q)
\]
for the raw endpoints, or \(\min(1,4JD/q)\) for
the traces. Apply the polynomial grid zero bound to
the first departure among those J queries. Branches
after departure add no further events. The individual
degree assertion follows by interpolation in each
variable. It is sharp via \(Y^{q/2}+1\), or the
trace polynomial taking \(Y+Y^{-1}\) to
\(Y^{q/4}+Y^{-q/4}\).

For polynomial circuits of multiplicative depth d
on just these inputs, \(D\le2^d\). Thus a filter
which rejects the generic outcome and retains at
least half of these primes needs \(d\ge s-2-\log_2 J\)
on the raw grid. Even \(2^{40}\) free queries permit
at most 41 saved levels against \(s-1\) final squares,
or 42 on traces. These are extremely favorable cost
assumptions. Extra inputs must be counted after
substitution, including lower-level endpoints. A
generic-accepting filter, tests using other kinds
of information, and extra consequences of the exact
integer \(X=2^a\) remain open.

### Independent controls

The generated action sizes at Q = 8 and 16 were
1,024 and 16,384. Both matched the complete affine
lists, with commutator sizes 64 and 512. At Q = 8,
16 and 32 the filtered projections checked 26,752
points counting multiplicities. All raw and trace
grids, signs and sharp-degree equalities agreed.

The two exploratory sets at \(t=-1,v=13,25\)
realized all four q = 8 relations. The independent
scan tested **19,239** inputs. The base-three order
criterion proved 486 primes, with counts 122, 120,
126 and 118 in the displayed relation order. All
passed the second signed base-three chain and the
base-six endpoint. The 1,272 groups at fixed shift
modulo eight covered zero through three relations
in 882, 324, 61 and 5 cases. None covered four.
With shifts pooled modulo four, the 636 groups
gave counts 329, 196, 99, 11 and **one**.

At \(v=106,t=-1\), the four exponents
\(a=40,16,24,108\) give \(Z=Y,-Y,Y^{-1},-Y^{-1}\)
respectively. All have \(X\equiv64\bmod96\),
\(N\equiv65\bmod96\) and \(w=0\bmod8\). The
generators \(X-\theta\) are congruent units modulo
96 with prime norm, hence define the same ray class.
The polynomial is positive on the real line. Both
signed endpoint chains and FLINT's integer primality
test independently confirmed all twelve example
primes. These examples establish actual variation
inside the family at q = 8.

Retire the generic-rejecting equality route under
the proved information model. No change to the
[Mersenne and generalized Fermat projection](gfn_bases.md)
of 156,481.13 T4-years at .500637065528. No search
exclusion or candidate ranking depends on this result.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticjoint.py
~~~

Two M4 invocations used 6.49 CPU and 6.87 wall
seconds, peak RSS 38,453,248 bytes. No GPU, cloud
or qualifying prime.
