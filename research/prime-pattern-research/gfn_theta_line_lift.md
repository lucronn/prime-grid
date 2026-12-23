# At most one short lift for a whole progression of coefficients

## Protocol before testing · December 21, 2026

The [positive inverse line](gfn_theta_line_linear.md)
eliminates the fine power lookup but costs one inverse
for each divisor up to \(\sqrt{HK}\), with \(K\)
the largest tested multiplier. Try to work with one
common table at \(J\) just above \(\sqrt H\), reducing
the width by about 4,000. An intended gain in table
width is distinct from a measured gain in time.
Select enough small prime powers in both factors of
\(H=JT\) to ensure uniqueness of a *linear congruence*
on two bounded lift digits. Require the congruence to
be independent of the random start T.

Use \(C=2^{85000000}L_{24}\), where \(L_{24}\) is the
lcm of prime powers through \(2^{24}\) at primes at
least five. Require C to divide both J and T. Pad J
with primes from \(2^{24}\) through \(2^{25}\) and an
odd factor v so it is just above
\(2^{166096404}(1+2^{-26})\). Include the remaining
primes through \(2^{26}\) and an odd factor w in T,
retaining the [linear design's](gfn_theta_line_linear.md)
H interval and congruence. Use 5,420,000 coefficients
\(k=1+3j\), so \(K=16259998<2^{24}\). Require a
separate audit of supply, density, cost and the claim
that restricting to coprime pairs makes the returned
bit exact on every panel. Check the primorial and
shift costs of this change and retain the earlier
ordinary-bit comparison.

* For \(0<d<J,\ e=d^{-1}\bmod J,\ c=(de-1)/J\),
  test uniqueness of \(c+ex+dy=0\bmod C\) throughout
  \(0\le x,y\le K\). Two solutions force their
  differences u,v to have absolute ratio a power
  of three. Modulo eight, expect opposite signs and
  a square ratio. Apply a second congruence at the
  **product** precision to the difference of cross
  terms. Check the valuation when u and v are even.
  Include failed controls with missing prime powers
  or insufficient precision. Seek a cheap locator
  by testing just two short floor sums and finding
  a unique x by monotone bisection.
* Recover the initial smaller-divisor interval below J
  separately. For every central pair both digits are
  positive. Recover all actual pairs using orientation,
  the exact final product, and the interval endpoints.
  Check the empty prefix, the trivial pair, a boundary
  coefficient and false ordinary positives. Test
  every small residue on first boards and every
  smaller divisor by direct division. Compare with
  a separate enumeration on larger transfer boards
  subject to the same proved size bounds. Record
  the number of residue groups and the number of
  true and extraneous short lifts. Test the physical
  bit lengths symbolically without constructing H.
* Charge generation, all queries, counters, proof
  and independent replay. Require a separate check
  of the lift theorem. Aim for two M4 CPU seconds
  in local controls. No accelerator, cloud or target
  labels. A remaining exponential loop earns no
  end-to-end savings.

### Correcting a small precision condition

The first trial matched five complete boards and the
seven-bound transfer board. Its suggested missing-prime
example at \(C=J=1024,\ d=129,\ K=12\) had digits
\((4,11),(8,7)\). Both differences have magnitude four,
so their ratio already satisfies the desired conclusion.
This exposes an incorrect **size check in the first toy
driver**. From \(D^2=4|uv|\bmod2^{2t}\) one must lose
\(2+\nu_2(u)\) bits in passing to a root comparison.
Retain the preceding data only as numerical tests. Use
\(2^{2t-2-\lfloor\log_2 K\rfloor}>2JK(K+1)+2K\)
for every new board. The physical margin exceeds three
million bits even with this loss. Check the actual
1024 example explicitly as a negative control. Look
for a separate collision for odd differences and
missing primes. If absent, test the loss of the
square-ratio **implication** alone via three and eleven
and avoid claiming necessity for the entire result.

## The short and the unbalanced branches

Let \(H=JT\) with \(T\le J\), \(C\mid J,T\),
\(t=\nu_2(C)\), and take the panel in the protocol.
For the first construction require that C contains
the part coprime to three of every integer from one
through K. The [audit](gfn_theta_line_lift_audit.md#short-digits-are-unique)
proves the following with no condition on T beyond
those needed for passage to the short equation.
For \(2^t>8K\) and
\[
            2^{2t-2-\lfloor\log_2K\rfloor}>2JK(K+1)+2K
\]
there is at most one solution in the full square
\(0\le x,y\le K\) to
\[
       c+ex+dy=0\bmod C,\qquad e=d^{-1}\bmod J,
       \qquad c=(de-1)/J,\quad 1\le d,e<J .
\]
In particular, the possible solution is common to
every start. Here and below d must be a unit modulo J.

Indeed write \(A=d+Jx,\ B=e+Jy\). Then
\(AB=1\bmod JC\). For differences u,v of two solutions
we have \(uB+vA=0\bmod C\). The two gcds with C agree,
so if either is zero both differences vanish. Otherwise
the two absolute values are equal up to powers of three.
After removing their common power of two the negative
product must be a square modulo eight by the linear
relation and \(AB=1\bmod C\). The signs are opposite
and the total exponent of three is even. Set
\(R=\sqrt{-uv},\ Z=uB-vA\). Since \(C^2\mid JC\),
\[
       Z^2=(uB+vA)^2-4uvAB=4R^2\bmod 2^{2t}.
\]
The smaller valuation of \(Z\pm2R\) is at most
\(2+\nu_2(u)\) since their difference is \(4R\).
The other valuation forces equality by the size bound.
But \(|Z|\ge2R\sqrt{AB}\), so \(A=B=1\), incompatible
with the opposite changes starting from \(x=y=0\).

For a proper pair \(1<A<B,\ AB=1+Hk\), every prime
factor exceeds \(Y=2^{26}>K\) by the wheel and
the residue two modulo three. Hence both factors
are below H. Group by \(d=A\bmod J\).

* If \(A<J\), take \(A=d>1\). Require \((d,H)=1\),
  take \(B=d^{-1}\bmod H\) and check the smaller-first
  orientation, k and interval. This branch can have
  \(y>K\). In particular do **not** discard it when
  the short congruence also has a solution.
* Otherwise \(x,y\ge1\), and \(J^2xy<AB-1=JTk\)
  gives \(xy<K\) and \(x\le\lfloor\sqrt K\rfloor\).
  Test the short solution for these bounds, order,
  exact divisibility of \(AB-1\) by H, the residue
  of k modulo three and the requested interval.
  The condition \((d,T)=1\) is unnecessary here.
  The lifted factor A can be a unit even when d is not.

For either branch keep only pairs with \((A,B)=1\).
Add one for the trivial pair on every slot. The
result modulo two is **exact prime parity**. For
one N the number of unordered coprime pairs is
\(2^{\omega(N)-1}\), by assigning each complete
prime power independently. Even exponents in a
single prime power are impossible modulo three.
For an odd exponent \(f\ge3\) a root is one modulo
\(2^{170000000}\) because raising to f permutes
the odd units there. A nontrivial root would be
below \(\sqrt N<2^{170000000}\). This also excludes
the remaining composite case. The eventual nomination
still needs the [deterministic base-three proof](gfn_theta_line_linear.md#certificate)
and independent replay for an actual discovery.

### Locating the short solution

Use the least inverse E of d modulo H when it exists,
and modulo JC otherwise. The low digit is e. Since
\(dE=1\bmod JC\), the second digit is
\[
 y=\left(\left\lfloor E/J\right\rfloor-e^2 x\right)\bmod C .
\]
For \(x=i+1\), put \(a=-e^2\bmod C\) and
\(b=(\lfloor E/J\rfloor+a-1)\bmod C\).
The number of admissible hits through x equal to h is
\[
 \sum_{i=0}^{h-1}
 \left(\left\lfloor\frac{ai+b}{C}\right\rfloor-
       \left\lfloor\frac{ai+b-K}{C}\right\rfloor\right).
\]
Use the two [Euclidean floor sums](pell.py) once to
test existence. At most 12 further bisections locate
the unique hit. The intercept shift excludes zero.
The coefficient branch needs no power lookup. A
sparse list of actual hits could be shared by every
interval query, charging the work of obtaining it.

The width goes from about \(4032.37\sqrt H\) to J,
just over \(\sqrt H\). This counts groups only.
Inverse widths, floor sums and gcds differ and their
times on these operands are unknown. The [prime
interval argument](gfn_theta_line_linear.md#exact-answer-from-one-low-threshold)
still gives more than \(2^{166096374}\) unit groups
in the first construction, since J has only wheel
primes. Literal traversal is infeasible.

## Supply and calibrated comparison

Use \(M=332192808,\ L=2^{M/2}(1+2^{-26})\).
Let \(J_0=C\prod_{2^{24}<p\le2^{25}}p\) and
\(T_0=C\prod_{2^{25}<p\le2^{26}}p\). The earlier
[25-bit measurement](quadratic_heath.md#full-target-size-preparation)
and [26-bit quotient bound](cf_sieve.md#a-finite-sieve-calculation-without-constructing-the-primorial)
give the required product bounds. The sum of upper
binary lengths for odd primes through \(2^{24}\) is
24,678,265. The higher powers add at most \(4096\cdot24\)
bits. Thus \(\log_2 J_0<133501223\) and
\(\log_2 T_0<158361363\).

Choose a nonnegative a so \(z=L/(J_0 5^a)\) lies in
\([2^{48},5\cdot2^{48})\). Let m be the least integer
one modulo six strictly above \(\sqrt z\), and u
the largest nonnegative multiple of six strictly
below \(\sqrt{m^2-z}\). Take \(v=5^a(m-u)(m+u)\).
We have \(m<37515002,\ u<21218\) and
\[
 0<m^2-u^2-z\le12u+36<2^{18}.
\]
Both factors are positive, one modulo six and below Y.
Consequently \(L<J=J_0v<L(1+2^{-30})\) with no new
prime support. This argument is deterministic even
at square and multiple-of-six boundaries.

Set \(T=T_0w\), choosing w uniformly in the single
class modulo six giving odd w and \(H=JT=1\bmod3\)
within \([2^M,2^M(1+2^{-26}))\). Then \(T<J\),
\(\nu_2(H)=170000000\), and the count W satisfies
\[
 W\ge 2^{M-26}/(6JT_0)-1>2^{7735010}.
\]
The [sampler and disjointness argument](gfn_theta_line_linear.md#two-complete-progressions)
applies to the \(5420000W\) distinct numbers. All
qualify by length. Excluding D prior numbers costs
at most \(D/W\) in the random start. Prices assume
no such exclusions. Prior art must be checked on
any nominated input.

The only fixed primes are in the 26-bit wheel. Each
fresh prime above Y strikes at most one slot for
a given w. Apply the [conditional progression model](gfn_theta_line_linear.md#conditional-prime-model-and-the-number-of-replies)
with independent fresh columns, independent terminal
decisions, total mean between \(np_{26}\) and 1.2
and squared group means at most .15 times the square
of that mean. For 25 replies and 5,420,000 inputs,
charge \(.0040042001+1.2^2/(Y-1)+2^{-128}\) for
execution, dependence and sampling. The exact bit
removes the ordinary false-mark debit. Net floors
are **.504189345533 / .500894710352** at nominal
and .99 density. At equal-rate concentration plus .005
the first passing size in the same quadratic bound
at .99 falls by one to 5,400,891. Adjacent scores
are .500087541785 and .500087601511 against .500087571661.
These are model conditions. The wheel and uniform
start do not establish the transfer of prime rates.

Allow 75 days for generation including the full wheel,
sampling, control, handoff, retries and interruptions.
For a binary proof with s trailing shift bits charge
\(2\cdot332192835-s\) full operations, using the
[generic price scenario](inverse_block.md#cost-and-arithmetic-tests).
For one proof plus one independent replay, at one,
two and three times 6.6899224 ms per operation the
remaining seconds are 18,462,796.464, 11,847,992.928
and 5,233,189.392. At twice the unit price, extra
setup S, fixed price per answer Q and marginal price
per visit V must satisfy
\[
              S+25Q+5419999V\le11847992.928 .
\]
The fixed-only ceiling is 473,919.717 seconds per
answer and the purely marginal one 2.185976958 seconds.

At uniform rates with the same density, execution
and gate budget, charging a full quota plus one
replay gives the following T4-year scenarios.

| Shift | 5,054,419 nominal | 5,105,474 at .99 |
| ---: | ---: | ---: |
| 112,000,000 | 1,183,752.515 | 1,195,709.668 |
| 170,000,000 | 1,059,459.584 | 1,070,161.247 |

The 10.50% difference in the operation ceilings
charges every scalar triple as a full multiplication.
With free triples the common upper square count gives
zero such saving. A separate hand check reproduced
the quotas, pricing, padding and a weaker sufficient
supply bound using just the prime count through \(2^{24}\).
No generic device measurement or aggregate speed credit.

## Reproduction and failures

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_lift.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_lift_price.py
~~~

The [exact controls](gfn_theta_line_lift.py) tested
11,776 unit groups on four complete boards. Of 32
short hits, 30 were filtered and two were actual
central pairs. There were 22 unbalanced pairs and
12 prefix comparisons. Three transfer boards checked
1,707 unit groups including all true smaller divisors
and a spaced sample, with 19 unbalanced pairs, one
central pair and ten prefixes. Every board also had a
complete reference enumeration by trial division.
Of 137 separate eligible small labels, ordinary parity
made five errors and coprime parity made zero. At 125
the latter fails without the width constraint.

The first correction run stopped because the fixture
at 1024 listed only two of the three hits, omitting
\((12,3)\). All three now pass as a negative control.
At \(C=16384,\ K=12\) without odd coverage the
nonsquare relation \(11d^2=3\bmod C\) holds at
3,155, 5,037, 11,347 and 13,229. There was no actual
short collision there. The [independent enumeration](gfn_theta_line_lift_audit.md#independent-checks-and-cost)
covered another 5,587 groups. It also shows both
branches can contribute at one residue on two
scaled examples with a relaxed congruence at three.

The [size and price check](gfn_theta_line_lift_price.py)
tested 507 padding boundaries and a conservative
3,903,521-bit margin in the corrected inequality.
The last arithmetic run took .25 CPU / .26 elapsed
M4 seconds, peak 25,378,816 bytes. Parent totals
including both pilots and the price check were
1.05 CPU / 1.48 elapsed, peak 25,542,656 bytes.
The separate lift audit took 1.31 CPU / 1.35 elapsed,
.31 CPU over plan. No target labels, GPU or cloud.
Next test smaller common wheels via [quadratic
characters](gfn_theta_line_signature.md), and whether
one can sum across d without a pass over the residues.
