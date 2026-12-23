# A limit on low-cost prime certificates from local residue conditions

## Protocol before the finite replay · December 21, 2026

A short algebraic witness imposing many simultaneous restrictions
on every prime divisor could replace a long power chain in a
primality proof. Try to bypass the [multiplicative gate result](relations.md#the-price-of-a-multiplicative-proof)
by allowing arbitrary rational linear operations, auxiliary
witnesses, tests for nonzero values and positive-dimensional
solution sets. The proposed obstruction counts the degree of
one number-field solution and looks at its reductions. The
method is intended for the local implication in a deterministic
prime certificate.

* For modulus \(M=2^s\), predict that a successful local branch
  with a solution over the algebraic closure of the rationals
  needs at least \(s-1\) products to impose \(p=1\bmod M\)
  on all sufficiently large primes with a solution. Try
  \(s-2\) for \(p=\pm1\bmod M\). Test sharpness by counting
  exact roots of the power and trace equations. For \(s=3\)
  through 6 use all odd primes through 251. For \(s=7\)
  through 10 use primes from 257 through 1,021 plus 8,191
  and 12,289. Check every residue. Also count extra allowed
  primes after deleting the last multiplication.
* Test both signs in the [full binary interval](digit_sieve.md#result),
  first at exponents 3 through 6, then 7 through 10. Use
  odd \(M/2\le k<M\) and \(N=kM\pm1\). Use the same sieve
  through 17. Search the auxiliary parameter by Jacobi
  symbols, run the ordinary power on plus and a trace on
  both signs. Recheck positive witnesses with a different
  recurrence. Check the results by direct trial division.
  Count arithmetic used in generating a proposed witness
  separately from checking its terminal identity.
* Try to break the lifting assumption using the integer
  constant \(2^{2^h}\) at all \(0\le h\le s-2\).
  Check all odd primes through 12,289 at \(3\le s\le10\).
  Require a nonempty prime support with one multiplication
  and a strictly larger predicted degree. Compute the cost
  of the coefficient and the limit of that construction at
  target width. Try the same obstruction on a mixed
  modulus by requiring independent orders 8 and 3.
* Reject any claimed identity on one discrepancy. There is
  no fitting. These small exponents may overlap older
  mathematical controls. Retain all costs in comparisons
  and infer no target prime frequencies from these samples.
  Use one priority-19 M4 thread, the Python standard library
  and a budget of two CPU seconds. No physical prime tests,
  GPU or cloud work.

### Follow-up after the first price calculation

The idealized full-schedule limit came to 915 products
per candidate. Try to exclude even a much broader allowed
set of classes than the two signs. For an index through
\(2^{915}\), predict that the subgroup necessarily contains
every odd class congruent to one modulo \(2^{917}\).
Construct an explicit prime in that progression, above
\(2^{26}\) and below the square root of every target. Use
the first \(k=5\bmod6,\ 5\le k<4096\) with
\(q=1+k2^{917}\) surviving through 509 and a negative
base-three half power. Verify by separate integer chains.
Check the claimed two-adic order formula at 5 on all
exponents through 915. Require an actual prime obstruction
and explain what a further certificate would have to prove.

## A subgroup that every lifting branch must allow

Fix an integer modulus \(M\ge 2\) and one finite accepting
branch of a proposed primality certificate. Its local condition
is the existence of a solution over the **prime field** to a
fixed finite system of polynomial equations and disequations
over \(\mathbb Q\). Clear denominators and omit primes dividing
them. A branch can have any finite number of variables and
arbitrary rational constants of any finite bit size. Fix them
before varying the local prime p. Include the auxiliary inputs,
intermediate values and outputs among the variables. A linear
equation is free, and at most t equations have degree two. No
higher-degree equations are used. A product is one quadratic
equation. Division is one quadratic equation with a nonzero
denominator condition. Even arbitrary polynomial nonvanishing
conditions are free for the bound. A nonzero check over the
candidate ring must imply nonvanishing at **each** divisor to
be used in this local argument, for instance via a unit check.

Let \(G=(\mathbb Z/M)^\times\) and let \(S\subseteq G\) be
any set of allowed divisor classes. Suppose that for every
sufficiently large prime p admitting a solution,
\(p\bmod M\in S\). If the system has a point over
\(\overline{\mathbb Q}\), then
\[
        \exists H\le G,\qquad H\subseteq S,\qquad
        [G:H]\le 2^t .                                      \tag{1}
\]
The claim concerns the implication of the local equations.
For a fixed candidate N, an argument using only the finitely
many primes dividing N need not satisfy this hypothesis.
When a rule uses candidate parameters, one can include them
as additional variables if the local implication holds for
every assignment satisfying the stated equations. Numerical
bounds on those variables, the characteristic itself, and
conditions on integer representatives require separate
justification. This is a result on certifying prime integers
by restrictions on their divisors. It counts algebraic
equations on an accepting path and assumes access to all
witness inputs. It makes no assumption about the difficulty
of computing any hidden group element.

**A point of small degree.** Intersect the affine linear
solution space with the quadratics, working first over the
algebraic closure. By the projective Bézout inequality the
sum of degrees of the geometric irreducible components is at
most \(2^t\). Indeed at each section keep components contained
in the hypersurface at their old degree, intersect the others
at a cost of at most twice their degree and discard components
at infinity and duplicates. Take a component meeting the
nonvanishing conditions, together with its distinct Galois
conjugates. This union is defined over the rationals, is of
pure dimension d and has degree at most \(2^t\). The excluded
locus on each component has dimension less than d. A generic
affine slice of codimension d meets the union in a finite
nonempty set avoiding the exclusions and infinity. Choose
the slice over the rationals by Zariski density. At dimension
zero take the union itself. The resulting points are Galois
stable as a set and there are at most \(2^t\) of them. The
coordinates of any one generate a number field K of degree
at most \(2^t\). This also covers nonisolated witnesses and
branches with many unused inputs.

**Reduction at primes.** Take a finite Galois extension L
containing K and \(\mathbb Q(\zeta_M)\). Put
\(\Gamma=\operatorname{Gal}(L/\mathbb Q)\) and
\(U=\operatorname{Gal}(L/K)\). The cyclotomic restriction
\(\pi:\Gamma\to G\) is onto. Let \(H=\pi(U)\).
For each \(\sigma\in U\), the Chebotarev density theorem
gives infinitely many rational primes with Frobenius in its
conjugacy class. Choose a prime of L above each of these
with Frobenius equal to \(\sigma\). Exclude the finitely
many primes of ramification, denominators, divisors of M
and zeros of nonzero witness evaluations. All coordinates
of the point reduce to elements fixed by the p-power map,
hence lie in \(\mathbb F_p\). They solve the local system
and \(p\bmod M=\pi(\sigma)\). Thus \(H\subseteq S\) and
\[
      [G:H]\le [\Gamma:U]=[K:\mathbb Q]\le 2^t .
\]
In fact the primes admitting solutions have lower natural
density among primes at least \(2^{-t}\), since the union of
the conjugacy classes meeting U contains U. No effective
least-prime estimate or GRH enters either conclusion.

If the local implication is required only on an already
allowed **subgroup** \(R\le G\), this argument gives
\(H\cap R\subseteq S\) and \([R:H\cap R]\le2^t\).
For instance with \(M=2^s,\ s\ge3\), even granting
\(p=1\bmod2^r,\ 2\le r<s\), a demand for
\(p=1\bmod 2^s\) still needs at least \(s-2\) products
unless extra witness data are imposed beyond that residue
promise. Otherwise H contains \(5^{2^{s-3}}\), a class equal
to \(1+2^{s-1}\bmod2^s\), which lies in R. A promise on a
coset may have empty intersection with H.

**Failure of lifting.** If the branch has no point over
\(\overline{\mathbb Q}\), combine the nonvanishing conditions
in a single product B and add \(zB-1=0\). The weak
Nullstellensatz gives a polynomial combination of the
equations equal to one over \(\mathbb Q\), since a linear
system with rational coefficients admitting an algebraic
solution admits a rational one. Clearing denominators gives
a nonzero integer in the ideal over \(\mathbb Z\). Only its
prime divisors and the previously omitted primes can admit
the branch. Thus any fixed finite family covering infinitely
many primes has some lifting branch. Finitely many exceptional
primes can nevertheless include every candidate of interest
in a fixed interval.

## Sharp local certificates

For \(M=2^s,\ s\ge3\), \(S=\{1\}\) has index \(2^{s-1}\)
and \(S=\{1,-1\}\) has index \(2^{s-2}\). These lower
bounds on the number of products are attained over odd
prime fields.

* The equation \(x^{2^{s-1}}=-1\) uses \(s-1\) squares.
  Its solutions have order M, giving \(M/2\) solutions
  when \(p=1\bmod M\) and zero otherwise.
* Iterate \(z\mapsto z^2-2\) exactly \(s-2\) times and
  require zero. Write \(z=u+u^{-1}\) in the algebraic
  closure. The final equality forces u to have order M.
  Frobenius fixes z precisely when it sends u to u or
  its inverse. Thus there are \(M/4\) solutions when
  \(p=\pm1\bmod M\) and zero otherwise. This attains the
  bound while using additive constants.
* The pair \(x^4=-1,\ y^2+y+1=0\) uses three products.
  For primes away from 2 and 3, it gives eight solutions
  exactly at \(p=1\bmod24\), attaining the index eight
  for the simultaneous conditions.

Each system has a characteristic-zero solution. The test
concerns the terminal witness. Finding x or z can cost more.

For the actual binary candidates let \(N=kM+\epsilon\),
\(\epsilon\in\{1,-1\}\), k odd with \(M/2\le k<M\).
Every prime divisor of a trace pass is at least \(M-1\).
If \(k\le M-3\), then \(N<(M-1)^2\). At \(k=M-1\)
the candidate is coprime to \(M-1\), so any such divisor
is at least \(M+1\). The analogous power pass always gives
divisors at least \(M+1\). A pass proves primality in these
ranges without a probabilistic assumption.

For plus powers choose a Jacobi-negative a and use \(x=a^k\).
For a trace choose a with \((a+2\mid N)=-1\) and
\((a-2\mid N)=-\epsilon\) in Jacobi notation. Use
\(z=V_k(a)\), where \(V_j(a)=u^j+u^{-j}\) and
\(u+u^{-1}=a\). If N is prime the discriminant has symbol
\(\epsilon\), giving \(u^N=u^\epsilon\). In the split case
\((u+1)^2=u(a+2)\) gives \(u^{(N-1)/2}=-1\).
In the other case \((u+1)^{N-1}=u^{-1}\) and
\((u+1)^{N+1}=a+2\) give \(u^{(N+1)/2}=-1\).
Hence the trace passes. Such a exists for primes by taking
u of order M in the split or norm-one group. Its trace
avoids \(0,\pm1,\pm2\). The small search stops at a zero
symbol since all tested arguments lie strictly between
zero and N.

## The exception from a fixed integer

Take \(c=2^{2^h}\), \(0\le h\le s-2\), and impose
\[
            x=c,\qquad x^{2^{s-1-h}}=-1 .
\]
This system is inconsistent in characteristic zero, yet
every accepting odd prime has 2 of order \(2^s\).
At \(s=3,\ h=1\) the one product \(4^2=-1\bmod17\)
already beats the lifting bound of two. At \(s=6,\ h=4\)
the one-product test accepts 641. This is genuine
compression of the local equation count if the arbitrary
integer constant is available for free.

Here c needs \(2^h+1\) bits in expanded form. The same
growth holds for any integer \(c=b^u,\ |b|\ge2\), if
\(2^h\mid u,\ u>0\). The order of b in a successful
odd prime field has two-part \(2^{s-h+v_2(u)}\).
At \(s=166096404\), an expanded constant of at most the
\(2s\) candidate bits has \(h\le28\). If a generator
instead computes this particular residue from 2 by h
modular squares, it has simply paid those h steps before
the check. This arithmetic observation applies to the
stated powers. It leaves open different exceptional systems,
implicit coefficient representations and faster ways to
evaluate them.

## Matched finite checks

The [checker](relations_lift.py) exhausts the following
field tests. Counts of extra fields refer to primes at a
specified exponent accepting the shortened equation while
the full one has no solutions.

| s | Field/exponent pairs | Residues per rule | Power roots | Trace roots | Extra power / trace fields |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3–6 | 212 | 24,316 | 144 | 192 | 23 / 50 |
| 7–10 | 480 | 378,352 | 1,408 | 1,216 | 5 / 6 |

Every root count agreed. The mixed test on 170 primes
gave 120 solution pairs. Of 64,636 exceptional comparisons
ten passed, counting repeated choices of h. The three
one-product cases at \(s=3,4,6\) accepted 17, 257 and
641 respectively.

The regular candidate comparison uses disjoint exponent
ranges and distinct inputs. The direct-power and trace
rules use identical plus survivors. The minus trace is
a transfer control on a separate family. Trial division
checks every decision independently. Each successful
entry also gets a separate power computation or a linear
seed recurrence and a companion-matrix replay. The seed
count is the literal products of the chosen implementations,
including the initial operations of the [binary trace](binary_rank.py).
The timing includes candidate generation, sieving, parameter
selection, terminal checks and successful replays. The
independent labeling pass is included in the full run below.

| s | Rule | Raw | Survivors | Parameter trials | Seed products | Tail products | Proved primes | CPU ms |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3–6 | Plus power | 30 | 11 | 48 | 76 | 48 | 7 | .060 |
| 3–6 | Plus trace | 30 | 11 | 115 | 118 | 37 | 7 | .120 |
| 3–6 | Minus trace | 30 | 11 | 26 | 122 | 39 | 8 | .052 |
| 7–10 | Plus power | 480 | 174 | 744 | 2,235 | 1,438 | 74 | .598 |
| 7–10 | Plus trace | 480 | 174 | 2,022 | 3,164 | 1,240 | 74 | 2.813 |
| 7–10 | Minus trace | 480 | 173 | 443 | 3,214 | 1,261 | 86 | 1.885 |

At the larger plus exponents the trace construction saved
one product per completed terminal identity, but seed
and tail together used 19.902% more products. Parameter
search can also stop at a nonunit before reaching the
tail. Equal prime yield gave 1.000× enrichment. The
single-run through-replay time increased 370.4%, a .213×
speedup. Small timings have substantial interpreter and
timer sensitivity. The computations validate the identities
on these ranges and supply no evidence of enrichment at
record size.

## Price and a small prime in every affordable subgroup

Use the [TF26 plus population](overlap.md) at \(s=166096404\).
There are \(2^{s-2}\) distinct inputs of exactly 100 million
digits. For a uniformly translated block of 100 million
raw positions the earlier bound gives 5.6–6.9 million
survivors except with probability at most
\(.00068+2^{-255}\). Use an unsearched block and the
conditional independent heuristic \(e^\gamma26/(2s)\),
which gives 4,972,340 tests for 50% modeled success.
At 26.11 days each and one replay, that is 355,449.21
T4-years. These premises differ from those of the
Mersenne leader and from the generalized Fermat panel.

As a favorable price scenario assume every product or
division costs just the archived 6.6899224 ms per square.
Give away candidate generation, trial division, auxiliary
witness construction, linear operations, memory, retries
and setup. If every primary pays a complete \(s-1\)
product identity and a successful one gets an independent
replay at that same rate, each costs 12.860788 T4-days.
The total is 175,080.69 years, a hypothetical 50.74382%
saving or 2.03020×. Even a full schedule saving one more
product on each tail costs 175,080.69 years to two decimal
places. Taking 28 products off every power tail saves
at most .029515 T4-years at that tariff before charging
the constant. No actual target speedup is credited.

Allowing one replay at 12.860788 days leaves 6.123159
seconds per primary for one T4-year, or **915 products**
at that price. Even granting a 915-product replay instead
leaves fewer than 950 products per primary. We use 915
in the following more precise example. The price scenario
assumes every attempt pays a fixed schedule. The lower
bound on a lifting success does not require every failed
attempt to pay the same amount.

For any \(t\le915\) and any S in (1), the quotient
\(G/H\) is a two-group of order at most \(2^{915}\).
It follows that \(5^{2^{915}}\in H\).
By induction \(v_2(5^{2^j}-1)=j+2\), since each squaring
introduces exactly one extra factor two. Thus this element
generates every class \(1\bmod2^{917}\) inside G.
The checker verifies the valuation directly through 915
and gives the explicit prime
\[
                       q=233\cdot2^{917}+1 .
\]
The first 39 raw multipliers in the progression 5 modulo
6 gave eleven tests after dividing through 509. The
negative base-three half power holds by direct modular
exponentiation and by a separate 916-square chain seeded
at \(3^{233}\). Thus the order at every prime divisor is
a multiple of \(2^{917}>\sqrt q\), proving q prime.
Its width is 925 bits, strictly above the TF26 sieve and
far below every target square root.

The class of q is therefore in every permitted S.
There are even binary plus candidates passing that sieve
with q as a divisor. Let P be the odd prime product through
\(2^{26}\). The [exact count bound](cf_sieve.md) gives
\(P<2^{96987712}\). Impose
\[
 k=1\bmod2,\qquad k=0\bmod P,\qquad k=-M^{-1}\bmod q .
\]
The three moduli are coprime. In the multiplier interval
of length \(M/2\) this progression supplies at least
\(2^{69107765}\) distinct k. Every \(N=kM+1\) passes
the wheel and is a multiple of q. Its complementary
integer factor is \(q^{-1}\bmod M\), also in H.

This disproves a size argument requiring **every** prime
above the sieve whose class belongs to S to exceed
\(\sqrt N\). The subgroup conclusion concerns residue
classes. Whether q admits the actual witness, whether
all prime factors of the complementary integer do, and
whether a chosen short block contains such an input are
separate questions. Extra integer tests on allowed classes,
exceptional-prime checks, cheap rejection paths and
[smaller orders combined with integer remainders](prime_cube_certificate.md#primitive-marks-and-the-certificate)
remain possible. A next test would bound the number of
different record-size primes supported by a nonlifting
system in terms of coefficient height, including the cost
of generating those coefficients.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B relations_lift.py
~~~

Apple M4, one thread, standard library. Initial checks
used .42 CPU / .45 elapsed seconds and the timing pass
.39 / .41 seconds. The final run including the explicit
925-bit prime took .83 CPU / .85 elapsed seconds with
21,839,872 bytes peak RSS. All three used 1.64 CPU seconds,
maximum RSS 21,856,256 bytes. No GPU or cloud allocation.
The prime-field checks and trial-division controls use
independent arithmetic routes. A separate prime-researcher
confirmed the small-degree Galois orbit after slicing and
identified the cyclotomic image index directly as
\([K\cap\mathbb Q(\zeta_M):\mathbb Q]\). Reduction at
the corresponding Chebotarev primes gives the stated
bound. This review covers the fixed existential systems
above. Candidate-specific integer constraints still need
their own argument. A further M4 replay reproduced the
counts and prices in .82 CPU / .83 elapsed seconds,
peak 22,020,096 bytes. No qualifying prime was found.
