# Prime selection by nonlinear address tests

## Protocol · 2026-12-20

Continue the [full-address comparison](prime_norm_window_addresses.md)
at the same TF25 sampling law, zero prior exclusions and price
for success, using one low-priority offline M4 thread. Measure
the chance of choosing a prime directly. Allow free independent
training and any choice of output slot at a leaf. A proof of
a cap below .50 even at seven full-price attempts retires the
particular selection strategy on this calendar. Give no prime
yield credit for fitting miniature tables. Keep predictive
confirmation data sealed.

1. A binary test sees whether an integer quadratic polynomial
   of the anchor modulo its full period is in an interval.
   Test an adaptive path of one million questions with a
   shared relation between the linear and quadratic terms.
   Compare true survivors to a Selberg upper sieve by Fourier
   completion at every combination of the phases. Control
   choice of coefficients on earlier answers, every odd
   sieve step, displacement of the slot and interval ends.
   Try to certify a per-proposal ceiling below three in a
   million. Independently check small periods and an odd-step
   linear resonance between two individually regular squares.
2. Remove the common relation. Try replacing only the high
   bits of the nonlinear powers by independent random words,
   shared over an entire path. Bound the cost of this change
   on the sieve majorant. Condition on the low anchor word and
   all those substitutes. For each leaf choose an affine
   progression step before building its sieve and remove its
   prime divisors from the weights. Test 8,192 adaptive or
   16,384 fixed binary queries, with arbitrary coefficients.
   Require the simulation to preserve the full weight,
   including residues of the step and the slot wrap.
3. Try arbitrary monomials through degrees 3, 16, 256 and
   1,024. Use a primitive nonlinear coefficient, eliminate
   the top half of a complete sum by a derivative condition,
   and bound the number of surviving low residues by
   interpolation. Test a restricted linear term and fully
   unrestricted degree mixes. Let any cost in leaf count,
   Fourier tails, endpoints or short progressions reduce the
   certified sieve level. Compare to the GRH baseline and
   the 10 through 111,000 enrichment milestones.
4. On toy panels compare complete phase coefficients and
   derivative counts, exact rational sieve weights and
   their expanded square, clipped and wrapped intervals,
   full decision-tree outputs and randomized nonlinear bits.
   Use a shared versus independently redrawn high word as
   a negative control. Reject an identity on one discrepancy.
   Test attempts to remove a factor of the step or an odd
   modulus assumption. Use exact FLINT small prime labels
   and request independent checks of the strongest positive
   and negative findings.

### Refinement after the first complete replay

The unrestricted simulation with a step fixed per leaf
gave .016654 for 8,192 adaptive tests and .014226 for
16,384 fixed tests. Try to avoid paying the leaf count
on short affine runs. Transfer only the event of having
no additional prime divisor through \(2^z\) to the model
with randomized high powers. Use an even Bonferroni
polynomial for the transfer, charge its excess over
**all** slots and discard it. Then use the lattice
decomposition on the actual surrogate survivor indicator,
choosing a new Selberg sieve on every long progression.
This permits the sieve to depend on the progression
direction. Try 16,384 and 65,536 unrestricted adaptive
quadratic tests at seven attempts and at both charged
calendar endpoints. Require the truncation and clipping
debts separately below \(2^{-90}\) and agreement of
the finite count with every toy shift and tape.

### Refinement after the adaptive replay

At degree 1,024 with 3,072 adaptive tests the order-64
bound gives .125341 per proposal, too high even for four.
Shorten the transfer by stopping a descending-prime
expansion at the **product** threshold \(2^{28z}\).
Try a Rankin weight with exponent \(5/(z\log 2)\) on
the first overshoots. Require an excess below \(2^{-100}\)
and seven times the resulting prime cap below .50 on
that failed case. Check the signed frontier, both
inequality directions, shared products and the
per-progression price on miniature instances.

## Outcome and scope

A decision tree of 65,536 binary interval tests on **arbitrary
integer quadratics** has probability below **.068072** of
selecting a prime per proposal. The one-year cap on the
charged calendar is .340356 or .272285. Even seven proposals
stay below .476498. The same test with cubic polynomials
also falls short. At degree 1,024 the refined estimate for
3,072 adaptive tests is below .062592 per proposal.

For a restricted input, one million adaptive quadratic tests
give a much smaller cap of **.000002895056**. Their linear
coefficients must share the relation specified below.
These are upper bounds on prime selection, independent of
any representation-based algorithm or density assumption.
They permit all independent training data for free.

Use the [address model](prime_norm_window_addresses.md).
Condition on the full allowed class \(c\), odd slope \(b\),
and independent coins. The anchor \(a\) ranges uniformly
over \(0\le a<J=2^\kappa\), with
\(117522239\le\kappa\le117698471\). Select any one of the
\(n=2^{25}\) positions
\[
    N_j=Y+c+m_0((a+bj)\bmod J),\qquad
    m_0=32HW,\quad Y=m_0J .
\]
The primes of \(m_0\) are exactly those through \(2^{25}\).
At most \(B\) times ask whether \(P_i(a)\bmod J\) is in a
cyclic interval, where \(P_i\) is an integer polynomial of
degree at most \(h\). Complementing a test still gives a
cyclic interval. Allow all choices on previous responses.
There are at most \(2^B\) leaves, each with a fixed slot.
Each slot wraps at most once. One bit of a polynomial product
is covered by rescaling into the high position modulo \(J\).
More general inspections must pay for their interval tests.

## Cancellation before applying the sieve

Write \(e_q(x)=\exp(2\pi i x/q)\), \(D=h-1\),
\(q_0=\lfloor\log_2 h\rfloor\) and
\[
             t(r)=\max(0,\lceil(r-q_0-2)/h\rceil).
\]
If some **nonlinear** coefficient of an integer polynomial
\(F\) of degree at most \(h\) is odd, then
\[
    \left|2^{-r}\sum_{x\bmod 2^r} e_{2^r}(F(x))\right|
          \le D\,2^{-t(r)} .                                \tag{1}
\]
Any linear twist is allowed.

To prove (1) take \(g=F'\). On a residue class of depth
\(a_0\) write \(g(x_0+2^{a_0}u)=2^\nu G(u)\) with at least
one coefficient of \(G\) odd. Let \(d\) be its formal
degree modulo two. Initially \(\nu\le q_0,\ d\le D\).
At a child \(u=\beta+2w,\ \beta=0,1\), let \(m_\beta\)
be the multiplicity of \(\beta\) in the reduction of \(G\),
zero for a nonroot. The coefficient of \(w^{m_\beta}\) has
valuation \(m_\beta\) in \(G(\beta+2w)\), and all higher
coefficients have larger valuation. Thus the child content
increases by at most \(m_\beta\), and its reduced degree is
at most \(m_\beta\). The sum of degrees at any depth is at
most \(D\), and \(\nu\le q_0+Da_0\).

For \(t=t(r)>0\), at most \(D\) children at depth \(t\)
come from roots of their immediate parents. In every other
child, \(G\) after normalization has odd constant and all
higher coefficients even, with
\(\nu\le q_0+D(t-1)\). Thus \(s=r-1-\nu\ge t+1\).
Write \(g^{[i]}(x)\) for the coefficient of \(y^i\) in
\(g(x+y)\). Throughout the child,
\(\nu_2(g^{[i]}(x))\ge\nu+1-it\) for \(i\ge1\).
As \(j F^{[j]}=g^{[j-1]}\), the Taylor term of degree
\(j\ge2\) under translation by \(2^s\) has valuation at least
\[
           \nu+s+1+(j-1)(s-t)-\nu_2(j)\ge r.
\]
The linear term has valuation exactly \(r-1\). Translation
permutes the class and negates the summands. Only the
exceptional children can contribute. For \(t=0\) the bound
is immediate.

### Why the exponent matters

For \(h=3,16,256,1024\) and \(r\) a multiple of \(h\),
the normalized complete mean for \(x^h\) is exactly
\(2^{-r/h}\). At valuation \(j<r/h\) reduce to odd arguments
at exponent \(l=r-jh\). Translation by \(2^{l-\nu_2(h)-1}\)
negates every term, by binomial expansion and
\(l\ge h\ge\nu_2(h)+3\). All higher valuations contribute
one. The final inequality fails for \(h=4\), and the low
endpoint really can contribute.

Even interval discrepancy against an odd divisor can attain
this power. Fix odd \(d>1\), \(R=2^r\), and \(k\) nearest
to \(R/d\). For \(f(x)=e_R(x^h+kx)\) let
\(D_a(T)=\sum_{x<T,\ x=a\bmod d} f(x)-d^{-1}\sum_{x<T}f(x)\)
starting at zero. The common term cancels in
\(\sum_a e_d(-a)D_a(T)\). Partial summation against
\(e_R((R/d-k)x)\), of total variation at most \(\pi\),
recovers the complete monomial sum. Therefore
\(\max_{a,T\le R}|D_a(T)|\ge R\,2^{-r/h}/((1+\pi)d)\).
A uniformly stronger power saving would fail on this family.

### Linear resonances and related coefficients

Use normalized Fourier coefficients. An interval on
\(\mathbb Z/J\) has coefficient sum in absolute value
at most \(2+\log J<2^{27}\), by the geometric sum bound
\(1/(2\min(k,J-k))\) at nonzero frequencies. Expanding
the interval indicators of a leaf costs at most \(2^{27B}\).
Every combined phase has polynomial \(\sum_i u_iP_i\).

Two regular phases can have an irregular difference.
For odd \(d=33554467,\ v=d^{-1}\bmod J\), compare \(a^2\)
and \(a^2+va\). Their difference on \(a=dk\) advances by
one residue per term while its complete mean vanishes.
Its sum has magnitude at least half the number of terms.
At \(J=2^{160}\) this already exceeds
\(4\sqrt J(2+\log J)\). The same obstruction occurs at
the physical scale.

First require a common relation on each path. For every
queried polynomial with coefficients \(c_i\), require
\[
 c_1=\sum_{i=2}^h\lambda_i c_i \pmod {2^{\lceil\kappa/2\rceil}}
\]
with the same \(\lambda_i\) along that path. All Fourier
combinations inherit it. Ignore constants when finding
the common dyadic content. Either the period is at most
\(\sqrt J\), or reducing to \(R=2^r\) gives an odd nonlinear
coefficient. For the short period, one residue modulo an
odd \(d\) on an interval differs from \(1/d\) of the
interval sum by at most \(R\), comparing each of the \(R\)
residues separately. In the other case the constant Fourier
mode costs at most one by counting endpoints. The nonconstant
modes on each of the two intervals cost at most
\(R(1+\log R)D\,2^{-t(r)}\) by (1) and harmonic summation.
Odd steps permute the frequencies. This works for intervals
covering any number of periods. Since \(r-t(r)\) is
nondecreasing, the discrepancy for each phase is at most
\[
  2^{29}J\,2^{-s_*},\qquad
  s_*=\min(\lfloor\kappa/2\rfloor,
       t(\kappa)-\lceil\log_2 D\rceil).
\]

## Sieve costs

Take \(Z=2^z\) and a label progression of step \(m_0 d\).
Additional dyadic factors in the step are free. Let
\(\mathcal D\) be the squarefree positive integers through
\(Z\) coprime to the step, and
\(G=\sum_{e\in\mathcal D}1/\varphi(e)\).
The [Selberg weights](prime_norm_saturated.md) have
\(\lambda_1=1,\ |\lambda_e|\le1\) and
\(\sum_{e,f}\lambda_e\lambda_f/[e,f]=1/G\).
The square \((\sum_{e\mid N,\ e\in\mathcal D}\lambda_e)^2\)
majorizes the indicator of having no prime factor through
\(Z\). On a length \(l\) progression its sum is at most
\(l/G+Z^2\), since every divisor pair imposes one class.
Removing step factors only enlarges the survivor event.
All labels exceed \(Z\) here.

Group the harmonic sum through \(Z\) by the part supported
on step primes and the radical of the rest. Extending each
geometric series gives
\[
       \log Z\le \frac{m_0d}{\varphi(m_0d)}G .
\]
At \(d=1\) use \(1/.03240017066179\) for the ratio.
Otherwise \(d<J\) and the [step bound](prime_norm_window_addresses.md)
gives 34.491. These are proof weights. No large sieve
is actually constructed.

For related coefficients take \(d=1\). Expand the square
on the actual leaves and split at each wrap, with one odd
residue per divisor pair. The main terms sum to \(1/G\)
because the leaves partition the anchor. The combined cap is
\[
   \frac1{.03240017066179\,z\log2}
       +2^{30+28B+2z-s_*}.                                 \tag{2}
\]
Use the lower endpoint for \(\kappa\) and make the error
at most \(2^{-100}\).

| Degree | Tests | \(z\) | Prime cap | Proposals still below .50 |
|---:|---:|---:|---:|---:|
| 2 | 1,000,000 | 15,380,494 | .000002895056 | 172,708 |
| 3 | 1,000,000 | 5,586,974 | .000007969859 | 62,736 |
| 16 | 200,000 | 872,503 | .0000510341 | 9,797 |
| 256 | 12,000 | 61,467 | .000724412 | 690 |
| 1,024 | 3,000 | 15,314 | .002907627 | 171 |

## Arbitrary coefficients

### Keep the low powers, replace the high powers

For every \(2\le i\le h\) substitute for \(a^i\) the word
\[
        (a^i\bmod 2^v)+2^v\zeta_i ,
\]
where each \(\zeta_i\) is independently uniform modulo
\(J/2^v\) and shared across the tree. Use one common tape
for all anchors when averaging. In a combined phase write
\(A_i\) for the coefficients. Averaging this tape preserves
the phase exactly if \(2^v A_i=0\bmod J\) for all \(i\ge2\).
It annihilates the other modes.

For a lost mode put \(r=\kappa-\min_{i\ge2}\nu_2(A_i)>v\).
Each complete Fourier coefficient on the original word
adds a linear twist. Summing over translates by \(2^r\)
gives zero unless the twisted linear coefficient is
divisible by \(2^{\kappa-r}\). Otherwise division produces
an odd nonlinear coefficient modulo \(2^r\), so (1)
gives the normalized bound \(D\,2^{-t(v+1)}\). Completing
on the whole \(J\) along an odd-step interval costs
\(2^{27}J\) times this bound in absolute value. This time
the constant mode is included.

Consequently any sum of at most \(2^F\) odd-divisibility
terms per leaf with coefficients bounded by one changes
in normalized expectation by at most
\[
     2^{28+28B+F+\lceil\log_2 D\rceil-t(v+1)} .               \tag{3}
\]
Here the two wraps, \(2^B\) leaves and all Fourier products
are included.
The divisor conditions and weights must be fixed at each
leaf before comparison. Revealing the low anchor and tape
in the **substitute** model afterwards is legitimate.
Revealing them to the original rule for free would change
the class.

### First calculation with a direction fixed beforehand

For a fixed leaf, condition in the substitute model on
\(a\bmod 2^v\) and the tape. Each test becomes an affine
interval test in \(y=\lfloor a/2^v\rfloor\), of slope
independent of the conditioning. Put
\(\gamma=\lfloor(\kappa-v)/(B+1)\rfloor\).
By [simultaneous approximation](prime_norm_window_addresses.md)
choose one step \(d\le 2^{\kappa-v-\gamma}\) for this
path, giving circular movements below \(2^{-\gamma}\).
This step is known **before** comparison. Exclude its
prime factors from the Selberg weights. Use (3) on the
square with \(F=2z\).

Counting the two boundaries per test and the slot wrap
gives at most \((8B+2)2^{\kappa-v-\gamma}\) affine pieces
per leaf and conditioned word. For fixed queries use one
common step and count all signature changes at once.
The substituted leaves partition every conditioned word,
so their main terms cost at most \(34.491/(z\log2)\)
in total. Allowing \(A=1\) for adaptive queries or 0 for
fixed ones, the rounding cost is at most
\((8B+2)2^{AB+2z-\gamma}\).
Making this and (3) at most \(2^{-100}\) gives .016654
at 8,192 adaptive quadratics and .014226 at 16,384 fixed
quadratics. The adaptive term grows quickly.

### Transfer the survivor event instead

The remaining issue is that the best progression direction
may depend on the tape and on the part of the leaf under
consideration. Majorize a prime by survival of all primes
\(2^{25}<p\le2^z\), transfer this event, then choose
directions and new sieves **afterwards**.
Two finite expansions give explicit prices.

For \(25<z\le8192\), write \(r(N)\) for the number of
these prime divisors. The even Bonferroni sum
\(\sum_{i=0}^{64}(-1)^i\binom{r(N)}i\) equals the
survivor indicator plus an excess bounded by
\(\binom{r(N)}{64}\). Each term after expansion is a
different squarefree product at most \(2^{64z}\).
Use (3) with \(F=64z\). Back in the substitute model
remove the excess by charging **all** \(n\) slots.
At a fixed slot any product \(d\) has density at most
\(1/d+1/J\) by the odd step coprimality and one complete
permutation of the addresses. The sum of \(1/p\) over the
sieved primes is below 6 by the [wheel bracket](prime_norm_split.md)
and [Mertens product bound](quadratic_line_radius_strip_square_budget.md).
The total excess is thus at most
\[
       n(6^{64}/64!+2^{64z}/J)<2^{-105}.                    \tag{4}
\]

At degree 1,024 and 3,072 adaptive tests this approach
only permitted \(z=397\), giving a four-attempt bound
of .501361. A different expansion fixes this loss.
For a prime set \(P\), its survivor indicator satisfies
\[
    R(P)=1-\sum_{p\in P}[p\mid N] R(\{q\in P:q<p\}).
\]
This partitions a failure according to its smallest
dividing prime. Expand recursively, stopping as soon
as the path product exceeds \(2^{28z}\). Every product
occurs once, in decreasing prime order. At the stopping
points use 1 for a positive remaining indicator and 0
for a negative one. The result majorizes survival,
all coefficients have magnitude at most one, and all
products are at most \(2^{29z}\). The excess is bounded
by the sum of the stopping-product divisibility indicators.

For \(y_p=\log_2(p)/z\) put \(H_*(y)=\sum_{y_p>y}1/p\)
over the sieve range. We have \(H_*(0)<6\) and
\(H_*(y)\le-\log y+.005\) on \(0<y\le1\) by the same
two product bounds at \(2^z\) and \(2^{\max(25,zy)}\).
In particular, with \(\eta=1/(2(25\log2)^2)\),
\(\log((1+\eta)/(1-\eta))<.005\). Partial summation gives
\[
  \sum_p e^{5y_p}/p
  =H_*(0)+\int_0^1 5e^{5y}H_*(y)\,dy
  <6+.005(e^5-1)+\sum_{i\ge1}5^i/(i\,i!)<45.
\]
The sum through 40 plus twice term 41 is below 38.
Multiply the reciprocal of each stopping product by
\(\exp(5\sum_{p\mid d}y_p-140)>1\). Extending to all
squarefree products gives the excess bound
\[
     n\left(e^{-140}\prod_p(1+e^{5y_p}/p)+2^{29z}/J\right)
     \le n(e^{-95}+2^{29z}/J)<2^{-110}.                      \tag{5}
\]
This reduces the transfer price to \(F=29z\). It also
allows \(z=795\) on the failed case.

### Price the exact substitute survivors

Fix a tape and the low \(v\) anchor bits. On each leaf,
represent a cyclic interval by translating its start to
zero before introducing the unique integer floor. The
[convex lattice decomposition](prime_norm_rank_lattice.md)
applies to the remaining scalar word in dimension
\(l=B+1\). Split at the single wrap of the selected slot.
With minimum line length \(2^m\), \(m=2z+100\), and relative
loss \(2^{-100}\), the absolute lost fraction is bounded by
\[
      2^{B+1+l(m+4+4\lceil\log_2 l\rceil+100)-(\kappa-v)}.
\]
The projected label steps are nonzero and have the required
form because the lift is unique. On each long progression
choose its own Selberg weights with step primes removed.
Apply them directly to the **survivor indicator** now.
The rounding cost is at most \(2^{2z-m}=2^{-100}\).
All these estimates are uniform in the conditioning.

To reproduce the table put \(F=29z\) and
\[
 v=h(28B+28+100+\lceil\log_2D\rceil+F)+q_0+1.
\]
This sets (3) at most \(2^{-100}\). Maximize integer
\(z\le8192\) subject to the absolute lost fraction at
most \(2^{-100}\) at the lower \(\kappa\) endpoint.
The transfer, excess, relative, absolute and rounding
losses together give
\[
       \Pr(\text{prime})\le 34.491/(z\log2)+5\cdot2^{-100}.
\]

| Degree | Adaptive tests | \(z\) | \(v\) | Prime cap | Seven proposals |
|---:|---:|---:|---:|---:|---:|
| 2 | 16,384 | 3,419 | 1,116,064 | .014554 | .101878 |
| 2 | 65,536 | 731 | 3,712,672 | .068072 | .476498 |
| 3 | 65,536 | 717 | 5,567,792 | .069401 | .485802 |
| 16 | 49,152 | 833 | 22,408,725 | .059736 | .418152 |
| 256 | 8,192 | 2,378 | 76,409,353 | .020926 | .146477 |
| 1,024 | 2,048 | 1,720 | 109,938,699 | .028931 | .202512 |
| 1,024 | 3,072 | 795 | 111,830,027 | .062592 | .438139 |

For quadratics the largest tested depths certified below
the enrichment milestones, relative to the [GRH lower
rate](prime_norm_window_permutations.md), are as follows.
Use the stronger of the two unrestricted adaptive bounds.
Zero indicates that these sufficient bounds do not reach
the milestone at any positive depth.

| Tests | 10 | 100 | 1,000 | 10,000 | 111,000 |
|---|---:|---:|---:|---:|---:|
| Related, adaptive | 0 | 1,861,326 | 2,074,878 | 2,096,233 | 2,098,392 |
| Arbitrary, fixed | 0 | 12 | 155 | 1,576 | 17,118 |
| Arbitrary, adaptive | 0 | 12 | 155 | 1,544 | 16,733 |

## Reproduction and implications

[Replay](prime_norm_window_nonlinear.py) on a low-priority
single Apple M4 thread with small integers, exact rational
weights, FLINT small labels and outward Arb bounds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_nonlinear.py
~~~

* The derivative test checked 223,904 opposite terms in
  340 complete phases and 120 further monomial shifts.
  Exact opposite-residue histograms agree for degrees
  three and five and detect the degree-four endpoint.
  The upper-sieve square agreed with expansion at 5,832
  labels on 72 progressions. Keeping a divisor of the
  step broke the unit-step error in 36 controls.
* Exact projection in the primitive-root basis checked
  384 leaf and input combinations, summing 3,840 tape
  cases. On the 96 actual toy inputs the rule chose 44
  primes. Redrawing the high words separately for each
  test changed 160 projections. On 21,504 substitute
  selections there were 2,880 pieces, 277 wraps and
  2,048 inputs with step removal. The rule selected
  6,438 small primes versus 6,504 for one fixed slot.
  The first version of this run missed the step-removal
  case, so the replay includes slopes 13 and 26 on a
  64-point word inducing step five.
* At 1,344 tapes the finite Bonferroni test covered 74,752
  inputs and 237 squarefree products. The upper excess
  was positive on 968 tapes. The product recursion checked
  all 768 subset and threshold cases, with 105 first
  overshoots, 506 overlaps and strict upper and lower
  inequalities in 473 and 537 cases.
* An independent prime-researcher checked 2,720 quadratic
  combinations and 2,616,096 interval discrepancies, including
  367,472 at short periods. At \(J=65536,d=3\) the bound
  used in that control was 13,404.53. Changing a linear
  term by \(3^{-1}\bmod J\) gave discrepancy 18,066.28
  in the difference, even though the individual quadratics
  gave 104.46 and 79.45. An even step gave 32,768.
  Other agent reviews independently derived the dyadic
  cancellation by derivative roots, checked the common
  tape and progression argument and audited both transfers.
* Eight timed parent runs including two diagnostic failures
  used 5.43 CPU seconds, 5.69 summed wall seconds and
  63,963,136 bytes peak RSS. The separate interval replay
  used .20 CPU seconds, .22 wall seconds and 19,873,792
  bytes peak. No GPU, cloud or predictive holdout use.

The [same calendar and population](prime_norm_window_addresses.md)
apply. Under Dirichlet GRH there are over \(2^{166096821}\)
prime anchors per initial class, slope and position, and
the .82291973 net floor still requires timely exact parity
acquisition. There are zero prior exclusions. The packed
input is below 121,142,671 bytes in expectation, capped at
6,252,966,511, with a 4 MiB bitmap. A full primary and an
independent signed replay each use 546,863,815 T4 squares
at .0066899224 seconds and 761,534,824 linear steps at
zero to .001 seconds. With 75 days reserve, three setup
hours, 60 input seconds and four .001-second actions per
position, five or four primaries fit with one replay.
One primary and replay leave 16,070,899–17,593,969 seconds
for the wheel, CRT, all other setup, rejected inputs,
acquisition, transfer, recovery and retries.

Even granting the entire 365 days for full paths, at most
seven primaries plus replay fit. The union bound applies
to independent fresh draws or to proposals on a common
draw along the all-failure path. In the latter case count
all earlier observations used in choosing each proposal
against its budget. A richer test transcript, cheaper
composite rejection or a different label family requires
a separate calculation. These results exclude the listed
selection rules on this schedule. No speed improvement
or candidate exclusion follows.




