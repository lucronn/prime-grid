# Auxiliary-field sign tests on the 62-row walk

Moving the [signed order test](grid_radial_subset.md) to a common
auxiliary field gives a divisibility test on the **row multiplier**.
Even with free access to all such signs at every prime below \(2^{128}\),
and arbitrary additional fields for up to \(2^{78}\) sign tests, a
50% chance of locating a prime requires at least **297,997 proposals**
in the following model.

Use the [saved step and 62 residues](grid_radial_walk.md), fix any
walk moves, and draw the common start uniformly. Give a selector the
moves, the wrap bits, and the following information about each \(k_i\).

* All remainders modulo primes through \(Y=10^8\).
* The exact exponent \(v_p(k_i)\) of every prime \(p\le H=2^{128}\).
* Up to \(2^{80}\) additional adaptive yes/no questions \(d\mid k_i\)
  across all rows, for arbitrary positive integers d.

It may select proposals using these data, independent randomness and
prime or composite answers to earlier proposals. Count a final guess
as a proposal. Under the [dense lcm budget](grid_radial_walk_budget.md),
the annual probability is below **0.123156%** for 734 full chains and
**0.372823%** for 2,222 chains charging just the q-power.

This bound concerns selection before revealing the random start.
The actual saved grid is one realization. Full multipliers, raw
power residues, tests with extra hidden inputs, and comparisons
between powers from different rows would give other information.
The [replay](grid_radial_lift_bound.py) verifies the constants and
two finite controls.

## What moves across fields

In an odd auxiliary prime field choose a nonzero base b of order s,
a positive coefficient C and an odd prime r. Compute
\(x=b^{Ck_i}, y=x^r\). The coefficient may include \(Wq/r\), the
walk's denominator product or an individual scale. For
\(t=1,2,r,2r\),
\[
 x^t=1\quad\Longleftrightarrow\quad
                   \frac{s}{\gcd(s,Ct)}\mid k_i .
\]
These four answers give both signs of x and y. The test for a surviving
sign is just \(x^{2r}=1,\ x^2\ne1\), or order r or \(2r\). For a field
smaller than r neither order occurs. A zero base contributes no sign.
The same equivalence holds for any supplied finite multiplicative order.
It grants the selector free order information for its chosen bases.

The field, coefficient and base may depend on previously available
information. In particular, arbitrarily many queries whose divisors
have all prime factors at most H follow from the supplied valuations.
The original signs modulo the unknown candidate labels have different
orders at each prime component.

A separate random representative also loses the desired information.
For any integer x, label product P, and prime \(\ell\nmid P\), the
residue \(x+tP\bmod\ell\) is exactly uniform for fresh uniform
\(t\bmod\ell\). The unconditioned distribution of a sign from this
residue is independent of x. A decoder that also receives t can
recover \(x\bmod\ell\), which requires separate analysis.

## How much do all positive divisibility answers reveal?

Use the notation of the [walk budget](grid_radial_walk_budget.md).
Let \(P_x=\prod_{p\le x}p\), \(D=P_{65536}/2\), \(N=332192810\).
On a fixed wrap interval \(k_i=b_i+DZ\) with common uniform start Z
and constants \(b_i\). Drop intervals shorter than \(M/2^{100}\),
with total probability at most \(62\cdot 2^{-100}\). The retained
interval has length \(L_0>2^{221245804}\) and
\(DL_0>2^{221339930-100}\).

Put \(m_p=\max_i v_p(k_i)\), \(B=10^6\) and
\[
 A=\prod_{p\le H}p^{\max(0,m_p-v_p(D))}.
\]
For any \(p^j\mid A,\ j\ge1\), some row satisfies
\(p^{j+v_p(D)}\mid b_i+DZ\), fixing one class modulo \(p^j\) if
solvable. Thus \(d\mid A\) allows at most \(62^{\omega(d)}\)
classes modulo d, with \(\omega\) counting distinct prime divisors.
If \(A>2^B\), multiplying its prime factors one at a time gives
a divisor \(2^B<d\le2^{B+128}<L_0\). Each allowed class has probability
at most \(2/d\).

Write \(C(m)=m/\varphi(m)\) and \(U(x)=C(P_x)\). We use the explicit
bounds \(U(H)<160,\ U(Y)>32\), and below use the upper estimate
\(U(x)\le e^\gamma\log x(1+0.2/\log^2 x)\) at larger x.
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

With \(\alpha=1/256\), we have \(p^\alpha\le\sqrt2\) for \(p\le H\)
and \(1/(p^{1-\alpha}-1)\le5/p\). Hence
\[
 \Pr(A>2^B)
 \le 2^{1-B\alpha}
       \prod_{p\le H}\left(1+\frac{62}{p^{1-\alpha}-1}\right)
 \le 2^{1-B\alpha}160^{310}<2^{-1635}.
\]
The second step uses \(\sum_{p\le H}1/p\le\log U(H)\).

Give the selector even the full row remainders modulo
\[
 T=P_Y\prod_{p\le Y}p^{m_p}
        \prod_{\substack{Y<p\le H\\m_p>0}}p^{m_p+1}
 \ \le P_Y D A^2<2^{146345829}
\]
on the retained outcomes. Here \(P_Y\) has
[144,251,803 bits](grid_radial_forecast.md) and D has 94,026.
The extra power at every included prime fixes every row's valuation
there. For a fixed, consistent record the revealed remainders
determine one class of Z modulo \(T/D\). Before enforcing negative
answers at the omitted primes, this leaves a consecutive parameter
t running over
\[
 L\ge\lfloor DL_0/T\rfloor\ge2^{74994001},\qquad k_i=c_i+Tt .
\]
The remaining conditions are precisely that t avoid \(\nu_p\le62\)
residue classes for each \(Y<p\le H\) with \(p\nmid T\). Each
forbidden class makes at least one row multiplier zero modulo p.

## Counting the negative answers

Put \(\nu_p=0\) at all other primes. Define
\[
 \lambda=\sum_p\nu_p/p\le62\log(U(H)/U(Y))<100,\qquad
 J=\prod_p(1-\nu_p/p)>e^{-200}>2^{-289}.
\]
The second estimate uses \(\nu_p/p<1/2\). Consider one specified
class modulo a squarefree f that avoids all forbidden classes at
the primes dividing f. Among the L terms, the proportion in that
class satisfying every negative answer is
\[
 Jg(f)+E_f,\qquad
 g(f)=\prod_{p\mid f}\frac1{p-\nu_p},\qquad
 |E_f|\le \frac{100^{1024}}{1024!\,f}
             +\frac{2^{1+134\cdot1024}}L.                         \tag{1}
\]
Indeed omit the primes dividing f and bracket the other exclusions
by inclusion-exclusion through degrees 1023 and 1024. The complete
period model lies between the same two density sums. Their difference
is at most \(\lambda^{1024}/(1024!\,f)\). Each term in the actual
interval has at most one endpoint error per joint residue class,
and the number of terms counting classes is at most
\(\sum_{j=0}^{1024}(62H)^j<2^{1+134\cdot1024}\). Taking \(f=1\)
gives the normalizing probability \(J+E_1\).

For a query \(d\mid k_i\) involving a prime \(p>H\), a yes requires
one specified class modulo p because \(p\nmid T\). By (1) its
conditional probability is below \(2^{-127}\). Fix the selector's
coins and simulate its path answering no to every such d and composite
to every proposal. All smooth divisibility answers are already fixed.
Every first departure on the true path is either one of these rare
yes answers or a prime proposal on the simulated list. Charge at most
\(2^{80}2^{-127}\) for the first possibility. This argument conditions
on the enriched record, before using any of the simulated answers.

## The prime sieve under these conditions

A proposed label is \(n=1+2qa(c_i+Tt)\), with stride \(S=2qaT<2^N\).
If the progression is nonreduced it contains no prime here. Otherwise
omit from the prime sieve all divisors of
\[
 R=S\prod_{j\ne i}|1+2qa(c_i-c_j)|.
\]
Each factor in the product is a nonzero integer smaller than
\(2^{N+44}\), by the range of the two labels at scale a. For every
prime \(p\nmid R\) the single root \(n=0\bmod p\) is compatible with
the negative answers. Indeed coincidence with \(k_j=0\bmod p\)
would force \(p\mid1+2qa(c_i-c_j)\). This accounts for the dependence
between rows. With \(Z_*=2^{34}\) the Euler factor satisfies
\[
 C(R)\le U(Z_*)\exp\left(\frac{62(N+44)}{34(Z_*-1)}\right)<43.497 ,
\]
since there are at most \(62(N+44)/34\) prime factors above \(Z_*\).

Use \(z=2^{37400000}\) and squarefree sieve indices \(d\le z\)
coprime to R. With \(h(p)=g(p)/(1-g(p))\) and h multiplicative, put
\(G=\sum_d h(d)\). The [Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
give \(\lambda_1=1,\ |\lambda_d|\le1\) and
\(\sum_{d,e}\lambda_d\lambda_e g([d,e])=1/G\).
Here \([d,e]\) denotes the least common multiple. Since
\(h(p)\ge1/(p-1)\), grouping reciprocals of integers up to z by
their radical gives \(G\ge\log z/C(R)\). Restoring the prime
powers excluded by R costs at most \(C(R)\).

The square \((\sum_{d\mid n}\lambda_d)^2\) is nonnegative and is one
at every prime label. Apply (1) to each \(f=[d,e]\). The main term
before normalization is \(J/G\). The sum of all absolute errors is
bounded by
\[
 \frac{100^{1024}}{1024!}\prod_{p\le z}(1+3/p)
      +z^2\frac{2^{1+134\cdot1024}}L < 2^{-1500}J .
\]
There are at most three nonempty placements of each prime into d and
e. The replay even allows the larger factor \(U(z)^6<2^{153}\).
This also bounds the absolute error for the denominator. Thus a
proposal on the simulated list has conditional prime probability at most
\[
 \rho=\frac{C_{\rm upper}(R)/\log z+2^{-1500}}{1-2^{-1500}}
      <1.677871\cdot10^{-6}.
\]

Finally charge the short-interval, large-A and outside-query losses
once. Their sum is below \(2^{-47}\) using the unrounded query bound.
For m proposals use the union bound \(m\rho\) plus these losses.
Conditioning on every \(k_i\) being a unit modulo q costs a divisor
at least \(1-62\cdot216697\cdot2^{-511}\). The annual figures also
include the walk budget's exceptional probability below \(2^{-262}\)
for lcm sharing.

## Replay

The first control compared 182,928 auxiliary sign tests with their
divisibility predictions and counted 14,832 uncancelled signs. The
second enumerated all 5,005 starts of a small example with repeated
forbidden classes and an excluded coincidence prime. It retained
576 starts. Both direct averaging and the Selberg quadratic form
gave \(168/269\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_lift_bound.py
~~~
