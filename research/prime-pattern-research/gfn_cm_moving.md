# Moving a midpoint shift with the original input

## Protocol · December 21, 2026

At \(p=M^2+1\) prime with \(4\mid M\), keep the
[original branches](gfn_cm_shift_signs.md)
\(\chi(x)=-1,\ \chi(x-1)=-\chi(x+1)=\eta\).
At \(z=x^M\) try the moving shifts \(z-x^j\) and
\(z-x^{-j}\). Multiplying by powers of x changes only
a known sign. Thus study \(\chi(1-x^e)\) for
\(e=M+k\). A shift costing a few extra products can put
e outside the earlier low-degree bound and can evade a
fixed-coefficient census. Require constancy on every
regular input of a branch even if the sign depends on
p and the branch. A balanced screen at the midpoint
could save a quarter of primary work under the earlier
optimistic continuation assumptions.

* For both physical grids seek a uniform obstruction for
  \(0<|k|\le2^{s-1}\) where \(s=v_2(M)\). For odd e
  test the inversion symmetry. For the resulting even
  exponent E use \(g=\gcd(E,M^2)\). If \(g=2\), test a
  permutation on a balanced set of equal sign counts and
  an even iterate sending each value to its negative.
  For \(4\le g\le M/8\) compare two translates and
  bound their overlap. Use exact sign counts and the
  character second moment over a multiplicative coset.
  Retain the small-field exceptions to the assumptions.
* Check both branches literally on all qualifying primes
  for \(16\le M\le256\) and every offset in the specified
  interval. Count cases with and without each proof,
  and check the correlation and permutation identities.
  Verify the two forced neighboring signs at \(e=1,2\)
  as positive controls. Check a larger, cheap set of
  exponent-only instances without computing branches.
  Reject any false universal exclusion. No candidate
  ranking, timing credit or composite verdict from these
  tests alone.

### Extension after the unit-shift checks

Allow a different nonzero coefficient a in every field
and branch, and test \(\chi(x^e-a)\), skipping zeros.
The conjecture is that the entire offset window still
fails, including all nontrivial coefficients. For odd
unit e, intersect the two sign constraints coming from
\(x\mapsto-1/x\). Compare this intersection and its
negative using complete character sums. For even e with
kernel two exploit the inversion symmetry on squares of
nonsquares. For larger kernels use translates of the
original branch. Check the coefficient collisions
\(a^2=\pm1\) separately. Require a deterministic bound
already for \(M\ge1024\) under the indicated kernel and
iterate conditions.

Test all nonzero coefficients and both signs through
M=256 by independent bit rotations of residue sets,
including zero holes. Use all the earlier exponents
and both branches, and the first two eligible fields
with M at least 1024 as transfer controls. Verify every
surviving coefficient by direct evaluation and compare
with literal counts at the first two fields. Reuse the
coefficient-one results as controls, and check known
positive examples with e=1,2. Charge no time gain for
ruling out these screens.

The first two transfer fields M=1036,1060 have no
offsets meeting the even-iterate condition. An
exponent-only check gives all eight offsets in the
next field M=1080 covered, including odd and even
nontrivial kernels. Add it as a separate positive
test of the theorem's hypotheses before the sign scan.

### Heuristic refinement

After the all-coefficient scans, retain the number of
wrong regular signs in each counting inequality. Normalize
by the size of one branch, exclude holes from the wrong
count, and seek an explicit lower bound at the physical
parameters for both choices of sign. Check both unit
coefficients on the small direct census, then the analytic
error charges separately.
The iterate obstruction may allow a much smaller minority.
Do not extrapolate these fractions to a particular seed
or to candidate density on composites.

## Result at both physical grids

For a prime \(p=B^{2^{23}}+1=M^2+1\) from either
[shift one](gfn_disjoint_grid.md) or
[shift four](gfn_shift_four.md), set \(s=v_2(M)\).
For **every**
\[
 0<|k|\le2^{s-1},\qquad e=M+k,\qquad
 a\in\mathbb F_p^\times ,
\]
the sign \(\chi(x^e-a)\) takes both nonzero values
on each branch. Zeros may be left inconclusive. This
also covers \(\chi(x^M-a x^{-k})\) up to a known
sign. The radius is at least \(2^{4\,194\,303}\).
The [fixed midpoint](gfn_cm_trace.md) at k=0 requires
a different argument.

### Two counting estimates

Write X for the nonsquares, \(n=|X|=M^2/2\), and
A for one of the two branches. By the
[branch count](gfn_cm_points.md), \(|A|=n/4\).
Negation swaps the branches. Their union is exactly
the negative half of \(F(x)=\chi(1-x^2)\) in X.
The map \(x\mapsto-1/x\) preserves each branch,
as division by x reverses a nonzero character on X.
Write \(Y=X^2\), the coset of squares that are not
fourth powers, of size \(n/2\). Then \(f(y)=\chi(1-y)\)
is balanced on Y. Each negative y has exactly one
square root in each branch.

For any multiplicative coset U of size h and any a
different from zero,
\[
 \left|\sum_{u\in U}\chi(u-a)\right|\le\sqrt{p-h}.
\]
Indeed the sum of squares over all a is \(h(p-h)\)
by quadratic-character orthogonality. Multiplying
a by members of the underlying group gives h
distinct shifts with the same squared sum. The zero
shift is excluded from this orbit argument.

For k distinct nonzero shifts with prescribed signs,
the number of regular matches on X is within
\[
             E_k=(k/2)\sqrt p+k+1
\]
of \(n/2^k\). For a nonempty subset of j shifts, its
monic product R is squarefree and nonzero at zero.
On X the sum of \(\chi(R)\) is bounded in absolute
value by \(((2j-1)\sqrt p+1)/2\). Expand the nonsquare
indicator using the complete sums for R and xR, apply
the quadratic Weil bound, and remove zero. Expanding
the k sign indicators averages j to \(k/2\).
Removing all shift positions costs at most k. The
same calculation for two coprime squarefree quadratics
nonzero at zero gives error at most \(2\sqrt p+3\),
since the mean product degree is two.

### Kernel size and the exceptional iterate

Let \(d=\gcd(e,M^2)\). Since \(v_2(e)=v_2(k)<s\),
the d-th roots of unity are all squares and d divides
n. The image of X under the e-th power is a coset of
size \(n/d\) with multiplicity d. Write b for the
number of regular inputs in A with the wrong sign
for a proposed common value. At most d positions in X
are holes. For odd e and \(a=\pm1\) we also use E=2e.
All relevant kernels obey
\[
 d\le\gcd(2e,M^2)\le2k^2\le 2^{2s-1}< M/2^{20}.
\]
Indeed \(M\equiv-k\bmod e\), and on the grids
\(M=B^{2^{22}},\ B>2^{39},\ 1\le v_2(B)\le10\).
The following arguments use \(M\ge1024,\ d\le M/64\)
for the sign contradictions, plus a separate iterate
hypothesis in the two unit-coefficient cases.

When d is one take \(q=e\). When d is two take
\(q=e/2\). Then q is prime to \(M^2\). We need an
even t with \(q^t\equiv 1+n/2\bmod n\). To see it
exists on both physical lists, let \(c=v_2(q^2-1)\).
Then \(c\le s+1\). For odd e each \(e\pm1\) has
valuation at most s, since \(k\pm1\) has magnitude
less than \(2^s\), possibly zero. For even e use
\(q\pm1=(M+k\pm2)/2\) instead. For odd q one of
the two neighboring valuations is one. This argument
uses \(s\ge4\).

All odd primes dividing M are below \(2^{18}\).
Thus the order of q modulo the odd part of n has
two-adic valuation below 18, by the prime-power
orders and their least common multiple. Take t with
two-adic valuation \(2s-1-c\ge s-2>18\) and odd
part equal to the odd part of that order. Repeated
squaring gives \(v_2(q^t-1)=2s-2\), since the first
square contributes c and every later one adds one.
The congruence follows by the Chinese remainder
theorem. For \(y\in Y\), \(y^{n/2}=-1\), so the
t-th iterate of \(y\mapsto y^q\) sends y to −y.

### Even e with d = 2

Write \(u=y^q\), where \(y=x^2\). The map permutes Y.
If \(a^2\ne1\), the \(n/4\) images from the negative
half lie in an inversion-stable set. The two signs at
\(u-a\) and \(u-a^{-1}\) must be the proposed sign
and that sign times \(\chi(a)\), except for at most
\(2b+2\) positions. Pull these constraints back under
\(u=w^2\) with \(w\in X\), giving
\[
 n/2-4b-4\ \le\ n/4+2\sqrt p+3 .
\]
Here the two quadratics in w are coprime and squarefree.

For \(a=\pm1\), the test is \(f(Ty)\) with
\(Ty=y^q\) or \(-y^q\), both permutations of Y.
Neither has a hole. If the proposed sign is \(\epsilon\),
balance implies \(f(Ty)=-\epsilon f(y)\) except at
exactly \(2b\) positions. The even iterate sends y to
−y for either choice of T. Hence \(f(y)\ne f(-y)\)
at most \(2bt\) times. But \(f(y)f(-y)=f(y^2)\),
and the coset bound on \(Y^2\) limits the sum to
\(2\sqrt p\). Thus
\[
                 2bt\ge (|Y|-2\sqrt p)/2>0 .
\]
The factor t may be very large.

### Odd e with d = 1

The image \(S=A^e\) has size \(n/4\), is disjoint
from \(-S\), and is invariant under \(u\mapsto-1/u\).
The proposed sign \(\epsilon\) gives simultaneous
conditions at shifts a and \(-1/a\) with signs
\(\epsilon,-\chi(a)\epsilon\). For \(a^2\ne\pm1\)
let C be the set of regular matches to both signs
in X. Then \(|S\setminus C|\le2b+2\). Negating C
adds two distinct shifts, hence
\[
 n/16-E_4 \ \le\ |C\cap(-C)|\
 \le 2|C\setminus S|\le2(E_2+2b+2).
\]
The upper bound uses \(S\cap(-S)=\varnothing\).
At \(a^2=-1\) the two conditions are opposite at
the same shift since \(\chi(a)=1\). Exactly half
the branch fails by the involution, with no holes.

At \(a=1\) the sign at \(-1/x\) is
\(-\chi(1+x^e)\), so the proposed common value forces
\(\chi(1-x^{2e})=-1\) except for at most \(2b\)
positions. For \(a=-1\) negate x and use the other
branch. The preceding even-iterate argument applies
to \(q=e\) and gives \(4bt\ge(|Y|-2\sqrt p)/2\).

### Higher kernels

Put \(G(x)=\chi(x^e-a)\). For any d the coset estimate
gives \(|\sum_X G|\le d\sqrt p\). Take w of order d.
Then \(G(wx)=G(x)\). If the translated constraints
cover U with at most l wrong signs there, the sum in
the proposed direction is at least
\(2|U|-n-2l-d\), including zeros.

For even \(d\ge4\), first include the negative branch
\(-A\) using the even power, then include the translate
by \(w^{-1}\). The union U is where \(F(x)\) or
\(F(wx)\) is negative. Both are balanced, and
\(w^2\ne1\). The product has four distinct roots,
so the earlier complete-sum calculation gives
\[
 C=\sum_X F(x)F(wx),\quad |C|\le(7\sqrt p+1)/2,
 \qquad |U|=(3n-C)/4 .
\]
At most \(4b\) errors are copied into U. Therefore
\[
 8b\ge n/2-(7\sqrt p+1)/4-d(1+\sqrt p).
\]

For odd \(d\ge3\), take the three translates
\(A,wA,w^2A\). Their six shifts \(\pm1,\pm w,\pm w^2\)
are distinct. Each pair intersection is at most
\(n/16+E_4\), the triple at least \(n/64-E_6\).
Inclusion-exclusion gives
\[
 |U|\ge37n/64-3E_4-E_6,\qquad
 6b\ge 5n/32-6E_4-2E_6-d(1+\sqrt p).
\]

### Limits on ranking by a sign

Every lower bound is positive under the stated physical
conditions. For the cases that do not use the iterate,
substitute \(\sqrt p<M+1\) and divide by \(n/4\).
The [rational check](gfn_cm_coefficients.py) uses
\(M\ge2^{20},\ d/M\le2^{-20}\). Each normalized error
decreases with M at fixed upper bound on \(d/M\).
For a uniformly sampled x in a branch at a prime,
either sign selection discards at least the following
fraction, counting a hole as retained.

| Case | Minimum rejected |
| --- | ---: |
| Odd unit, \(a^2\ne\pm1\) | 6.24% |
| Even with d=2, \(a^2\ne1\) | 24.99% |
| Odd with d≥3 | 10.40% |
| Even with d≥4 | 24.99% |

For the two exceptional iterate cases only a positive
fraction depending on t has been proved here. These
are per-prime input fractions. They do not measure
enrichment among surviving candidates for a fixed
seed, and do not price a new search.

## Reproduction and observations

The [unit scan](gfn_cm_moving.py) used all 20 fields
through M=256 and 444 offsets. Both signs occurred
in all 888 branches at both unit coefficients, over
10,909,216 nonsquare input and exponent combinations.
For the even reduction, 286 offsets had a verified
iterate, 107 passed the two-translate bound and 51 fell
outside those tests. The lowest observed minority
was 3/16 at M=16 and e=24, outside the analytic tests.
Another 49 fields through M=1200 gave 350 iterate
and 245 translate passes in 700 exponent-only checks.
An independent trial-division and literal power check
through M=400 found both signs at a=1 in all 1,248
branch and offset combinations. Its 116 controls at
e=1,2 agreed with the initial characters.

The [all-coefficient check](gfn_cm_coefficients.py)
intersected residue bitsets, allowing a hole at each
tested value and stopping only after every coefficient
had two opposing witnesses. It found zero constants in
43,636,864 small branch and coefficient combinations
and 36,237,568 more at M=1036,1060,1080. Literal
enumeration matched the first two fields. The 92
positive controls passed. M=1080 exercised each of
the four kernel cases twice per branch. These are
dependent algebraic comparisons.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_moving.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_coefficients.py
~~~

The final unit run took .44 CPU / .47 wall seconds
on one low-priority M4 thread, peak RSS 43,581,440
bytes. The coefficient scan used .50 CPU / .52 wall
seconds. The joint verification with the coset and
trace replays used 2.26 CPU / 2.51 wall seconds,
peak RSS 67,338,240 bytes. Independent direct powers
used .43 CPU / .64 wall seconds. No GPU or cloud use.
The next open issue is the minority for the exceptional
unit coefficients, where the iterate length makes
the bound much weaker.
