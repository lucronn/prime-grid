# Sparse exponent wheels chosen separately for each quartic

## Question · December 20, 2026

The [true-index bound](prime_norm_window_wheel_quarticindex.md)
loses a factor depending on the fraction of shifts retained
on the wheel. Can a singleton shift, selected adaptively
with its own modulus, give a polynomial increase in the
modeled local survival of a candidate?

## Result under GRH

Use \(g=-2\), a retained quartic
\(f(Y)=Y^4+s_vY^3+vY^2+1\) from the two-parity grid,
a positive integer \(W\) and any nonempty set
\(C\subseteq\mathbb Z/W\mathbb Z\). For an odd prime
\(p\) write \(I_p=(p-1)/\operatorname{ord}_p(g)\) and
\[
 R_p(i)=\frac1{|C|}\sum_{b\in C}
 \#\{z\in\mathbb F_p^\times:f(g^b z^{Wi})=0\},
 \qquad q_p=\frac{R_p(I_p)}{p-1}.
\]
Choose representatives \(0\le b<W\). The quantity \(q_p\)
is the single-prime strike fraction for \(g^{b+Wt}\)
over complete periods. For \(3\le B\le T<\infty\), put
\[
 \mathcal C(B,T)=\prod_{B<p\le T}\frac{1-q_p}{1-1/p},
 \qquad H=\log\log(3W),\quad U=\log\log B,\quad h=\min(H,U).
\]
All logs are natural. Let \(D=\gcd(W,r-1)\) for a
uniformly random unit \(r\bmod W\), taking \(D=1\)
for \(W=1\). Under the Dedekind zeta GRH assumptions
specified below, there are constants depending only
on \(v\) such that
\[
 \begin{aligned}
 \log\mathcal C(B,T)
 &\le \mathbb E(\log D-U)_+ + O_v(\log(2+H))\\
 &\le H-h+\frac{e^{-\gamma}h^2}{2H}
          +O_v(\log(2+H)).
 \end{aligned} \tag{1}
\]
Here \(x_+=\max(x,0)\) and \(\gamma\) is Euler's
constant. A zero product satisfies the bound immediately.
The constants are uniform in \(W,C,B,T\). In particular,
for bit length \(n\to\infty\) and fixed \(A>0\), every
choice \(W\le n^A\), including a single shift, satisfies
\[
 \mathcal C(B,T)\le(\log n)^{1+o(1)} .
\]
If also \(B\ge n^\beta\) for fixed \(\beta>0\), the
exponent falls to \(e^{-\gamma}/2+o(1)\), about
\(0.28073+o(1)\). Indeed \(H\le\log\log n+O_A(1)\)
and then \(H-h=O_{A,\beta}(1)\). Both bounds exclude
any fixed positive power of \(n\) in this model.

The choice of wheel, row and shifts can depend on the
candidate and prior observations because the bound
holds simultaneously over these choices. Each product
uses one wheel throughout. Intersecting congruences
uses their common period for \(W\). A polynomial
*bit length of the wheel* can allow an exponentially
larger period than \(n^A\). The theorem concerns the
product of full-period marginals. It supplies no law
of joint survival for the deterministic interval, no
individual prime probabilities for selected TF17
survivors, and no numerical savings at physical size.
Multiplying local fractions as probabilities would
require an additional independent-phase assumption.

## Reduce the degree before estimating the primes

Write \(D_p=\gcd(W,p-1)\). On \(D_p=d\) one has
\(\gcd(Wi,p-1)=\gcd(di,p-1)\) for every \(i\) by
comparing valuations. In the cyclic multiplicative
group the two power maps therefore have the same
image and the same fiber size. If \(i\mid I_p\),
\(g\) is an \(i\)-th power, so \(g^d\) is a \(di\)-th
power. Define
\[
 S_{p,d}(i)=\frac1{|C|}\sum_{b\in C}
 \#\{z\in\mathbb F_p^\times:f(g^{b\bmod d} z^{di})=0\}.
\]
Then \(R_p(i)=S_{p,d}(i)\) on \(D_p=d,\ i\mid I_p\),
and always \(0\le S_{p,d}(i)\le4di\). Repeated
residues of the shifts modulo \(d\) keep their
multiplicities. We will estimate this small-degree
count only on selected gcd classes. Simply deleting
a small fraction of primes from an unrestricted
weighted sum would lose control of their root counts.

## Fields and uniform estimates

For positive integers \(m,N\) take
\[
 E_m=\mathbb Q(\zeta_m,g^{1/m}),\qquad
 F_{m,N}=E_m\mathbb Q(\zeta_N).
\]
For each \(0\le a<d\), let \(K_{a,d,i}\) be the root
field of \(f(g^a Z^{di})\). Assume GRH for the
Dedekind zeta functions of all \(F_{m,N}\) and
\(K_{a,d,i}F_{m,N}\) used below. This includes the
cyclotomic fields and \(E_m\) themselves.
The [quartic descent](prime_norm_window_wheel_quarticorbit.md)
and [two-parity inputs](prime_norm_window_wheel_quarticindex.md)
give irreducibility over the metabelian Galois field
\(F_{m,N}\). Thus the degree of \(K_{a,d,i}\) is
\(4di\) and the fields are linearly disjoint. The
root discriminants of both fields being counted have
logs \(O_v(\log(2dimN))\), by containment in
\(K_{0,d,i}E_{\operatorname{lcm}(di,m,N)}\) and
the binomial and tower estimates in the true-index proof.

On \(x<p\le u\le2x\) let \(L=\log x\), \(t=\log L\).
First require \(t\) larger than an absolute constant
and \(L\ge(2+H)^4\). Below, \(di\le L\),
\(\log(mN)\ll L+\log(3W)=x^{o(1)}\), and
\(\omega(mN)\ll L+t^2\), where \(\omega\) counts
distinct prime factors. Outside the primes dividing
\(2dimN\operatorname{disc}(f)\), the pair of conditions
\(m\mid I_p,\ N\mid p-1\) is complete splitting in
\(F_{m,N}\). As in the earlier proof, divide the
degree-one prime count of \(K_{a,d,i}F_{m,N}\) by
\([F_{m,N}:\mathbb Q]\) to obtain the root count on
split primes. Apply the same normalization to the
count for \(F_{m,N}\), subtract and average over \(b\).
The [GRH prime-ideal estimate](https://arxiv.org/abs/1312.4463)
gives, uniformly in \(u\),
\[
 \begin{aligned}
 \sum_{x<p\le u}\mathbf1_{m\mid I_p}\mathbf1_{N\mid p-1}
           (S_{p,d}(i)-1)&=O_v(x^{1/2+o(1)}),\\
 \sum_{x<p\le u}\mathbf1_{N\mid p-1}
    &=\frac{\operatorname{Li}(u)-\operatorname{Li}(x)}
            {\varphi(N)}+O(x^{1/2+o(1)}).
 \end{aligned} \tag{2}
\]
In the second line use \(F_{1,N}\). More explicitly
the first error is bounded by a constant times
\(di\sqrt x\,L(L+\log(2dimN))\) plus
\(O_v(di(1+\omega(dimN)))\) for the bad primes.
The latter allowance covers ramified \(p\mid N\)
even when \(N>x\). The corresponding bound for the
second line takes \(di=m=1\). Averages over shifts
preserve these errors. Large \(W\) enters through
its log and the number of terms, never as a degree
factor in (2).

## Separate the small index from the small gcd

Use \(Y=L,\ y=t^2,\ Z=L/t^6\) and
\(P=\prod_{\ell\le Y}\ell\) over primes. In particular
\(P\) has no extra prime factors from \(W\). For \(i\le y\),
\[
 A_i(p)=\sum_{j\mid P}\mu(j)\mathbf1_{ij\mid I_p}
       =\mathbf1_{\{i\mid I_p,\ \gcd(I_p/i,P)=1\}}.
\]
These are disjoint indicators, since \(i\) must be
the entire part of \(I_p\) supported on \(P\). When
\(I_p\le y\) the corresponding indicator is one.
The three-range order estimate and smooth-divisor
bound in the [true-index proof](prime_norm_window_wheel_quarticindex.md)
give the following counts over the full block.

* A prime factor \(\ell>L\) divides \(I_p\) for
  \(O((x/L)t/L)\) primes. The proof sums GRH split
  estimates up to \(\sqrt x/L^6\), uses
  Brun–Titchmarsh through \(\sqrt x L^2\) and
  bounds the remaining small orders by the log
  of \(\prod_{j\le2\sqrt x/L^2}(g^j-1)\).
* If every prime factor of \(I_p\) is at most \(L\)
  but \(I_p>y\), a divisor of \(I_p\) lies in
  \((y,yL]\). The GRH split counts in \(E_m\),
  \([E_m:\mathbb Q]\ge m\varphi(m)/2\) and
  \(\sum_{m>y}1/(m\varphi(m))\ll1/y\) give
  \(O(x/(Ly))\) such primes.

On \(D_p\le Z\) the selected proxy
\(\sum_{i\le y}A_i(p)S_{p,D_p}(i)\) is at most
\(4Zy=4L/t^4\), including on the first exceptional
set. On the second it vanishes. Thus the cost of
discarding this proxy on both sets, together with
their missing indicator mass, is \(O(x/(Lt^2))\).
Controlling the proxy off \(D_p\le Z\) is unnecessary
once the next step is established.

## Impose the gcd condition at bounded cost

For \(d\mid W,\ d\le Z\), write \(J_d(p)=\mathbf1_{D_p=d}\).
Take \(k\) the least even integer at least \(t^2\).
For \(a=k-1,k\) put
\[
 B_{a,d}(p)=
 \sum_{\substack{r\mid\operatorname{rad}(W/d)\\\omega(r)\le a}}
       \mu(r)\mathbf1_{dr\mid p-1}.
\]
Conditional on \(d\mid p-1\), the omitted events are
that a prime dividing \(W/d\) divides \((p-1)/d\).
Bonferroni gives \(B_{k-1,d}\le J_d\le B_{k,d}\).
Their difference \(V_d\) is the nonnegative sum
over exactly \(k\) prime factors. This formulation
also handles prime powers shared by \(d\) and \(W/d\).

There are at most \(Z(k+1)(1+\omega(W))^k\)
terms altogether before counting \(i,j\).
Its log is \(O(t+t^2(1+H))=o(L)\) since
\(\omega(W)\le\log W/\log 2\). The additional
\(y\,2^{\pi(L)}\) terms cost \(x^{o(1)}\) as well.
In (2) use \(m=ij,\ N=dr\). Then
\(\log m=O(L)\), \(N\mid W\) and the stated bounds
on \(\omega(mN)\) hold. All summed GRH errors
are \(O_v(x^{1/2+o(1)})\).

To bound the total width of these brackets, put
\(S=\sum_{\ell\mid W}1/(\ell-1)\) over primes.
Splitting at \(\log(3W)\), the prime reciprocal
estimate below the split and the count of prime
factors above it give \(S=O(1+\log(2+H))=O(t)\).
Since \(\varphi(dr)\ge\varphi(d)\varphi(r)\),
\[
 \sum_{\substack{d\mid W\\d\le Z}}
 \sum_{\substack{r\mid\operatorname{rad}(W/d)\\\omega(r)=k}}
 \frac1{\varphi(dr)}
 \ \le\ Z\frac{S^k}{k!}\ \le\ L^{-10}
\]
for sufficiently large \(t\), by \(k!\ge(k/e)^k\).
The second line of (2) bounds
\(\sum_{x<p\le u}\sum_{d\mid W,d\le Z}V_d(p)\)
by \(O(x/(Lt^2))\). The same bracket width under
the uniform unit law is at most \(L^{-10}\), since
\(\Pr(dr\mid r_0-1)=1/\varphi(dr)\) for a uniform
unit \(r_0\bmod W\) and every \(dr\mid W\).

For clarity, the signed comparison for the root
counts uses a lower bracket only. Sum over the
block, \(d\mid W,\ d\le Z\) and \(i\le y\). Then
\[
 \begin{aligned}
 \sum J_d A_i S_{p,d}(i)
 &\ge\sum B_{k-1,d} A_i S_{p,d}(i)\\
 &=\sum B_{k-1,d} A_i+O_v(x^{1/2+o(1)})\\
 &\ge\sum J_d A_i-O_v(x/(Lt^2)).
 \end{aligned}
\]
The first inequality uses nonnegativity. The
equality expands both finite sums and uses (2).
The last loss is bounded by \(\sum_{p,d}V_d(p)\)
because \(\sum_i A_i(p)\le1\). Thus the large
proxy weights never multiply the bracket width.
Applying both brackets without the \(A_i\) and
using (2) for each progression gives
\[
 \#\{x<p\le u:D_p>Z\}
 =(\operatorname{Li}(u)-\operatorname{Li}(x))\Pr(D>Z)
   +O(x/(Lt^2)).
\]
Here the total prime count uses \(N=1\) in (2).
Discarding the true nonnegative count on \(D_p>Z\)
and charging the two index exceptions inside the
small-gcd set now yields
\[
 \sum_{x<p\le u}(1-R_p(I_p))
 \ \le\ (\operatorname{Li}(u)-\operatorname{Li}(x))\Pr(D>Z)
    +O_v(x/(Lt^2)). \tag{3}
\]

## Integrate with the exact leading coefficient

For fixed \(x\), the threshold \(Z\) in (3) applies
to every endpoint \(u\) of the block. Partial summation
with \(1/p\) therefore bounds the signed reciprocal
sum above by
\[
 \Pr(D>Z)\log\frac{\log u}{\log x}
   +O_v(1/(Lt^2)).
\]
The log product is bounded above by the same sum
plus \(O(1/B)\), using \(\log(1-q_p)\le-q_p\).
Start dyadic blocks at
\(x_0=\exp(\max(\log B,(2+H)^4,L_{\min}))\),
with a sufficiently large fixed \(L_{\min}\).
Write \(J=\log\log x_0\). Dropping all numerator
losses before \(x_0\) costs at most \(J-U+O(1)\)
in the log by Mertens' theorem, including when
\(T<x_0\). This is \(O(\log(2+H))\).
The sum of the block errors is bounded by the
integral of \(1/(L(\log L)^2)\) and an absolute
endpoint allowance.

For fixed \(D\), a block is charged in the main term
only if \(t-6\log t<\log D\). For large enough
\(t\) this implies \(t\le2\log D\) and then
\(t\le\log D+6\log(2+\log D)+O(1)\).
The block weights are consecutive increments of
\(\log\log x\) starting at \(J\), each bounded by
an absolute constant. Their total on the charged
blocks is at most
\[
 (\log D-J)_+ +6\log(2+\log D)+O(1).
\]
Take expectations. The next paragraph gives
\(\mathbb E\log D\le H+O(1)\), so Jensen's inequality
bounds the second term by \(O(\log(2+H))\).
Using \(J\ge U\) proves the first line of (1).

## A uniform bound on the expected excess

Put \(R=\log(3W)\), so \(H=\log R\). The valuations
of \(D\) at different primes are independent by the
Chinese remainder theorem. For \(1\le j\le\nu_\ell(W)\)
one has \(\Pr(\nu_\ell(D)\ge j)=1/\varphi(\ell^j)\),
and above this range the probability is zero.
Primes \(\ell>R\) contribute only \(O(1)\) to the
expected log since
\(\sum_{\ell\mid W,\ell>R}\log\ell\,\ell/(\ell-1)^2
\ll(\log W)/R\) for \(R\ge2\).

For each \(\ell\le R\) use an independent geometric
variable \(G_\ell\) with tail \(\Pr(G_\ell\ge j)=\ell^{-j}\)
for \(j\ge1\). Couple to \(\nu_\ell(D)\) using the
same uniform draw for both tails. Summing their
positive differences at every threshold gives
\[
 \mathbb E(\nu_\ell(D)-G_\ell)_+
 \le\sum_{j\ge1}(1/\varphi(\ell^j)-\ell^{-j})
 =\frac1{(\ell-1)^2}.
\]
The sum of these errors weighted by \(\log\ell\)
converges. For \(V=\sum_{\ell\le R}G_\ell\log\ell\)
we get \(\mathbb E(\log D-V)_+=O(1)\) and
\(\mathbb EV=\sum_{\ell\le R}\log\ell/(\ell-1)
=H+O(1)\) by Mertens' first theorem. This proves
the expectation bound used above. Bounded \(R\)
is covered by increasing the absolute constants.

For \(0\le h\le H\) each integer \(m\le e^h\)
has all prime factors at most \(R\), giving
\(\Pr(e^V=m)=m^{-1}\prod_{\ell\le R}(1-1/\ell)\).
Consequently
\[
 \begin{aligned}
 \mathbb E(\log D-U)_+
 &\le \mathbb E(V-h)_++O(1)\\
 &=H-h+\mathbb E(h-V)_++O(1)\\
 &=H-h+\prod_{\ell\le R}(1-1/\ell)
       \sum_{m\le e^h}\frac{h-\log m}{m}+O(1)\\
 &=H-h+\frac{e^{-\gamma}h^2}{2H}+O(1).
 \end{aligned}
\]
For the last line the decreasing summand gives
\(h^2/2+O(1+h)\) by integral comparison and
Mertens' product is \(e^{-\gamma}/H+O(H^{-2})\).
This proves (1). The coefficient bounds the cost
of ignoring large gcds. There is no claim that
any wheel attains this much enrichment.

## Falsification protocol

Use small odd primes, an odd and an even retained
multiplier, and wheels containing both repeated
prime powers and distinct primes. Include a singleton
and a shift set with a repeated residue modulo \(d\).
Test the following finite identities before relying
on the estimates.

1. For every \(i\mid I_p\), compare direct counts
   for \(Wi,b\) and \(D_p i,b\bmod D_p\). Compare
   the true count to enumeration of complete exponent
   periods. As a negative control take \(p=5,W=3\),
   \(v=14,i=4,I_p=1\). At shifts zero and one the
   counts are zero and four although \(D_p=1\).
   Dropping \(i\mid I_p\) can change the answer.
2. For small even \(k\), compare both brackets and
   their width with direct gcd indicators for every
   divisor of the wheel. Include \(d\) sharing a
   prime with \(W/d\). Check the lower bracket
   after multiplication by a nonnegative root count.
3. Compare the exact unit histogram of \(D\) with
   independent valuation probabilities and its
   expected positive log excess at several cutoffs.
   For \(e^h\le R\) verify the geometric mass on
   integers through \(e^h\) from their prime powers.

Any mismatch rejects the corresponding finite identity
or implementation. The checks do not test GRH or
infer target-size prime yields from small labels.

### Independent check settings

Use every odd prime through 251, multipliers \(-238,14,239\)
and \(W=1,3,8,12,30,60,210,2310\). Sum over one shift,
an initial interval and the entire wheel. Check every
individual shift too. Compare all divisors of the order
index and use \(k=2,4\) for the truncations. Count changes
from discarding shift multiplicities. Verify the full gcd
distribution for these wheels and also \(W=27\,720\)
with cutoffs \(B=3,17,2^{17}\). Check the geometric
sum through each integer at most \(\log(3W)\). Use
integer counts and rational probabilities throughout,
apart from taking the logarithms. Target three seconds
on one Apple M4 thread.

## Finite checks

The [independent replay](prime_norm_window_wheel_quarticsparseindex.py)
verified 758,592 shift comparisons, of which 418,806
used the true index and also matched complete exponent
orbits. Of 6,336 grouped checks, losing multiplicity
changed 378 averages. At the invalid index \(i=4\)
modulo five, the two shifts indeed gave zero and four.

All 8,586 bracket tests passed. These included 848
cases with a prime shared by \(d\) and \(W/d\) and
305 negative lower brackets. The widths were positive
303 times at \(k=2\) and twice at \(k=4\). Using the
singleton \(W-1\), the replay computed the root count
for each divisor's own power map, including the maps
off the true gcd. The sum of the lower brackets across
divisors was strictly below the true total across three
multipliers in 126 and two cases respectively.

For all nine wheels the unit histograms matched the
independent valuation law exactly. At \(W=27\,720\)
there were 72 positive bins among 5,760 units.
The mean positive log excesses were 2.81783529,
1.91944627 and .86875244 for the three cutoffs.
The geometric probabilities matched the harmonic
formula through all 43 tested integer positions.
These are checks on pieces of the proof. In
particular .86875244 alone is not an upper bound
at TF17 because the remainder in (1) is unevaluated.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarticsparseindex.py
~~~

The first run and the stronger off-class test together
used .47 M4 CPU and .49 wall seconds, peak RSS
18,710,528 bytes. No GPU, cloud, qualifying prime
or new labels. The [estimated .50 time](prime_norm_window_wheel_quarticprefold.md)
including proof remains 307,639–316,712 years.
The next test is an explicit bound on the product
at the actual digit scale, with the errors charged
and a finite limit on wheel size.
