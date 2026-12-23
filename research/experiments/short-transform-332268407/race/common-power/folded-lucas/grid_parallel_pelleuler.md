# A one-year check on deeper sieving and shared powers

Even granting a free sieve through \(2^{80}\) plus \(2^{73}\) further
prime queries, a year of dense shared powers on a T4 has **under 2.899%**
modeled chance of a hit. A single pool using a common fraction at every
step has **under 19.521%**. Both bounds allow the search to choose its
positions after seeing the sieve. They assume a specific random model
and explicit writes at every squaring. An algorithm extracting a final
answer directly falls outside this calculation.

[Interval replay](grid_parallel_pelleuler.py) · [Integer width calculation](grid_parallel_pellcapacity.md) · [Actual screen and work saved](grid_parallel_pelltransfer.md)

| Quantity | Free through \(2^{80}\), plus \(2^{73}\) queries | Free through \(2^{256}\) |
|---|---:|---:|
| Maximum multiplier on the uniform-screen rate | <5.03909 | <15.63423 |
| Success in 14 full tests | <0.000681% | <0.002113% |
| Success in 731 full tests | <0.035554% | <0.110308% |
| Individual attempts necessary for 50% | ≥1,425,150 | ≥459,342 |
| One year of dense pools | <2.899% | <8.722% |
| Dense write time necessary for 50% | >263 years | >47 years |
| One common-fraction pool in one year | <19.521% | <49.022% |

These percentages are ceilings. A ceiling near 49% supplies no evidence
that a strategy approaches 49%. The 14-test scenario transfers a measured
Mersenne update time to the new integers. The 731-test scenario counts
only one s-bit write for each of \(s-2\) squarings. The time bounds hold
the query allowances fixed. All scenarios give arithmetic, setup and
verification every advantage consistent with the specified costs.
[GPU timing](grid_census.md#costs-and-assumptions) · [Earlier sieve estimate](grid_parallel_pellceiling.md)

## Probability experiment

Fix \(s=332192932,\ T=67108863,\ N_j=1+2^s3^j,\ 1\le j\le T\).
Use the actual 10,329,678 labels passing the uniform sieve to
\(X=262144\). Write \(\alpha=\log_2 3\) and
\[
 K=\frac1{\log 2}\prod_{p\le X}\frac p{p-1}=32.06293069236\ldots,\qquad
 \rho_j=\frac K{s+\alpha j}.
\]
Here log is natural unless a base is shown. These marginals come from
the [rough-density model](grid_parallel_pellrate.md). The fixed labels
have definite primality. Randomizing the unexplored evidence allows a
conditional comparison of search strategies.

As in the [shared-residue experiment](grid_parallel_pellceiling.md#conditional-experiment),
for every prime \(X<q\le2^{256}\) draw one independent uniform nonzero
residue \(U_q\) shared over j. A strike is
\(1+U_q^4 3^j=0\bmod q\), of probability \(f_j(q)\).
A position surviving every q receives an independent success coin
of probability \(\rho_j/\prod_q(1-f_j(q))\). The largest such
probability is bounded by \(c=K G_{256}/s<1.51\cdot10^{-6}\),
where the gain bounds G are derived below. This defines valid coins
and reproduces the marginals. In both scenarios the observed residues
of the six earlier trial primes and all 292 transfer primes may be
fixed at their real values as part of the free prefix. Their strikes
then have probability zero of success and their survival credit is
already inside G.

For the first scenario allow all residues through \(Z=2^{80}\) and
at most \(B=2^{73}\) further distinct primes up to \(2^{256}\).
The second gives all residues through \(Z=2^{256}\) with \(B=0\).
A full test or pool returns one bit indicating any success. No other
observation of the hidden variables is available.

Fix the strategy's random choices. Simulate its path answering all
full tests with failure and all residue queries truthfully. Until a
first success, the actual choices agree. Require the strategy to fit
its budget on this path. Condition on this simulated transcript. The
unrevealed residues retain their laws since the simulated failures
are fixed. Every unstruck tested j now has success probability
\(\rho_j\prod_{q\ {\rm seen}}(1-f_j(q))^{-1}\le G\rho_j\).
Let J be the union of the positions selected on this path. Repeats
count once.

Given all remaining residues, the conditional probabilities \(p_j\)
are zero or the independent coin rates. Put
\(M=KG\sum_{j\in J}1/(s+\alpha j)\).
Since \(\log(1-p_j)\ge-p_j/(1-c)\), the conditional probability of
no hits is at least \(\exp(-\sum p_j/(1-c))\). Average over the
remaining residues using convexity and \(\mathbb E\sum p_j\le M\).
Thus
\[
 \Pr(\text{hit})\le1-\exp(-M/(1-c)),\qquad
 M\ge (1-c)\log2\quad\text{is necessary for 50%}.
\]
This step permits dependencies from shared prime progressions.
The two small test budgets in the table use the simpler upper bound
\(M\le |J|KG/s\).

## Bounding the sieve multiplier

Five already removed \(j=2\bmod4\). For the other positions
\(f_j(q)=r_q/(q-1)\), where \(r_q\) counts roots of \(x^4=-1\)
for \(4\mid j\), or \(x^4=-3\) for odd j. In the first case set
\(x=U_q3^{j/4}\). For j equal to one or three modulo four, respectively,
set \(x=(U_q3^{(j-1)/4})^{-1}\) or \(x=U_q3^{(j+1)/4}\).
For \(q>X\),
\[
 -\log(1-f_j(q))\le\frac{r_q}{q-1-r_q}
 \le\frac{r_q}{q}+\frac{21}{q^2}.
\]
Summing the last error costs at most \(21/X\). The extra B queries
cost at most \(4B/(Z-5)\) in log gain.

Use two Euler products \(F(\sigma)\) for real \(\sigma>1\). A tuple D
represents the local factor \(\prod_{d\in D}(1-q^{-d\sigma})^{-1}\).
All log coefficients are nonnegative. At every \(q>X\) the first
coefficient equals \(r_q\).

* For \(4\mid j\) use the product of all four Dirichlet L functions
  modulo eight including the principal one. The tuple is empty at two,
  \((1,1,1,1)\) for \(q=1\bmod8\), and \((2,2)\) otherwise.
* For odd j use \(\zeta L(\chi_{-3}) L_\psi\), where the last
  character is described below. At two and three the tuples are
  \((2)\) and \((1)\). At \(q=5,7,11\bmod12\) the respective tuples
  are \((4),(1,1,2),(2,2)\). At \(q=1\bmod12\) use \((1,1,1,1)\)
  if \((-3)^{(q-1)/4}=1\bmod q\), otherwise \((2,2)\).

For a Gaussian ideal coprime to six take a generator \(a+bi\) with
odd positive a and even b. Its square modulo three is a fourth root
of unity in \(\mathbb F_9\). Identify that group with the complex
fourth roots using the same i, defining \(\psi\). Changing sign does
not affect it, so this is multiplicative. Its real part is
\([3\mid b]-[3\mid a]\) and conjugation cancels the imaginary parts.
For split \(q=1\bmod12\), quartic reciprocity for a primary associate
\(\pi\) and the primary integer \(-3\) gives
\((-3/\pi)_4=(\pi/-3)_4=\pi^2\bmod3\). The sign in reciprocity is
positive since \((9-1)/4\) is even. At split \(q=5\bmod12\), the
character has values \(\pm i\) since its square is \(q\bmod3=-1\).
At inert primes above three the ideal has norm \(q^2\) and character
one. Multiplication by the first two L factors gives the tuples above.

## A cutoff with a provable sign

Put \(b=\log_2 Z,\ \delta=2/b\). The replay constructs an exact
degree-40 rational polynomial \(P(x)=\sum_{k=1}^{40}c_kx^k\).
At 22 increasing knots including \(0,1/4,1\), interpolate the values
\([x\ge1/4]\). Also impose zero derivative at the 19 interior knots
other than \(1/4\). The knots approximate \(\sin^2(i\pi/42)\), rounded
to ten-thousandths. The exact list is in the replay.

Of 21 intervals, 20 have equal endpoint values. Rolle's theorem
gives a root of the derivative inside each of those 20 intervals.
Together with the 19 prescribed roots this exhausts degree 39, so
all roots are simple. The derivative is positive across the jump
interval and changes sign at each root. Every equal-value interval
therefore rises and falls back to its endpoint value. Thus
\(P(x)\ge[x\ge1/4]\) throughout \([0,1]\).

Let \(F_X\) retain every local factor through X. Apply P to the
log series of \(F/F_X\) term by term at \(x=(q^m)^{-\delta}\).
It gives weight at least one at \(m=1,\ q\le Z\) and nonnegative
weight everywhere else. Since \(P(0)=0\), the resulting finite
linear combination uses absolutely convergent log series. Hence
\[
 \log G\le\frac{21}{X}+\frac{4B}{Z-5}
  +\sum_{k=1}^{40}c_k\log\frac{F(1+k\delta)}{F_X(1+k\delta)}.
\]
The replay takes the larger upper bound across the two label types.
The alternating coefficients are handled with interval arithmetic.

## Computing the Gaussian L function

Write \(W(a,b)=[a\ {\rm odd},b\ {\rm even}]\,([3\mid b]-[3\mid a])\)
and \(D(a,b)=W(a,b)+W(b,a)\). The unnormalized Fourier transform
modulo six of W is \(3(-1)^u([3\mid u]-[3\mid v])\) at \((u,v)\).
Consequently \(\widehat D=6D\). With a radial summand the swap
preserves the sum. By Poisson summation,
\[
 \Theta(t)=\tfrac14\sum_{\mathbb Z^2}D(a,b)e^{-\pi(a^2+b^2)t/6}
           =t^{-1}\Theta(1/t).
\]
The factor \(1/4\) accounts for coordinate exchange and the sign of a.
The Mellin integral split at one gives
\[
 L_\psi(\sigma)=\frac{(\pi/6)^\sigma}{\Gamma(\sigma)}
 \int_1^\infty \Theta(t)(t^{\sigma-1}+t^{-\sigma})\,dt .
\]
For \(1<\sigma\le2\) a term at norm n contributes at most
\(2(2/n+4/n^2)e^{-n/2}\) before scaling. There are at most \(9n\)
lattice points, so the omitted sum for \(n>256\) is less than
\(200e^{-128}\). Arb encloses this error before combining the values.

The replay uses 240-bit intervals, checks all 36 transform entries
exactly and verifies 1,124 local tuples by factoring the two quartics
at each prime from five through 4,096. At \(\sigma=2\) direct multiplication
through 262,144 gives full-to-partial ratios near 1.000000283698 and
1.000000283231. Both are inside \((1,e^{5/X})\), as required by the
log tail with at most four degrees per prime.

A second calculation solved the 41 interpolation equations over the
rationals and matched every coefficient. It used 320-bit intervals,
extended the theta sum to norm 384 and evaluated each local product
directly at every argument. Both runs agreed on all four gain bounds
to within \(10^{-15}\).

| Cutoff with its stated query allowance | Odd j | j divisible by four |
|---|---:|---:|
| \(2^{80}\) | <5.039084 | <5.037952 |
| \(2^{256}\) | <15.634226 | <15.630718 |

## What fits in one year

Let \(A=8\cdot320\cdot10^9\cdot365\cdot86400\) bits, a year of
continuous writes at 320 GB/s. The [common power](grid_parallel_pellseed.md#one-exact-power-for-every-subset)
uses \(s-2\) binary squarings. Charge one dense write per step at
the bit width of each pool's modulus. The combined LCM of their
positions divides the product of the moduli, so its log width is at
most \(W=\lceil A/(s-2)\rceil=243027929583\).

A simple independent check partitions the row into 121 intervals of
length \(w=\lceil T/121\rceil\). For m selected positions in an
interval starting at a, the [period argument](grid_parallel_pellseed.md#a-lower-bound-on-the-common-modulus)
bounds \(m(s+\alpha a)\) by \(W+\alpha w(w-1)/2\). Hence
\[
 \sum_{j\in J}\frac1{s+\alpha j}
 \le \sum_{i=0}^{120}
 \frac{W+\alpha w(w-1)/2}{(s+\alpha(iw+1))^2}<0.000405253 .
\]
This alone puts dense success below 6.338% and 18.384% in the two
scenarios. The [stronger integer calculation](grid_parallel_pellcapacity.md)
uses divisibility by prime powers, occupancy in progressions and the
screened residue classes. It gives \(0.000182035\) as an upper bound
at W and yields the dense entries of the table.

For **one common-fraction pool**, impose the following necessary
condition for a real success as a deterministic eligibility rule in
the probability experiment. A successful pool with LCM \(\Lambda\)
contains a prime at which 2,275 has order divisible by \(2^{s-1}\).
For states \(i=1,\ldots,s-3\) of \(2275^{3^h2^i}\bmod\Lambda\),
each reduced fraction with invertible denominator has log height
\(h_i=\log_2\max(|a_i|,|b_i|)\ge1\) because its value at that prime
is neither zero nor either sign of one. The [fraction argument](grid_parallel_pellseed.md#could-a-much-smaller-fraction-carry-each-step)
gives
\[
 h_{i+1}=2h_i\quad\text{or}\quad 2h_i+h_{i+1}\ge L,
 \qquad L=\log_2\Lambda-1.
\]
Every window of 44 states plus its first height again costs at
least \(\min(2^{44},L)\). This follows by doubling up to the first
exception and applying the second inequality there. Sum the windows
and charge only the larger component written in dense binary.
Then \((s-3-44+1)\min(2^{44},L)\le45A\). The right side divided by
the number of windows is below \(2^{44}\), giving
\(\log_2\Lambda\le10936258279777\). The integer capacity at this
width is below \(0.001344096\). Simulated coins alone imply no order
constraint. This calculation covers a single eligible pool, since a
failed pool need not pay the same height cost as a successful one.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelleuler.py
~~~
