# Deterministic selection through TF22 by an exact gcd density in the large sieve

## Question and control · December 20, 2026

Can an exact early sieve record concentrate on exceptionally
favorable later marginals at a **fixed** phase? The
[entropy calculation](prime_norm_window_wheel_quarticentropy.md)
controls a rare set in a translated ensemble. Here the test
allows every phase of a wheel containing the entire TF22
history. It charges high primes at their actual gcd with
that wheel. Charging a full loss whenever the gcd meets a
new coordinate can discard useful information about small
gcd classes.

Use the same 633 signed quartics and TF17 rate model.
Require a conditional three-attempt union ceiling below
one half. The numerical targets from the independent
floating calculation are a directed integral above 1.740,
an error debit below .006 and a multiplier below
1,795,000. Test the large-sieve factors at small moduli,
including an unsaturated prime power, a saturated power,
a prime absent from the gcd and the prime two. Compare
the resulting density with enumeration of units and
verify that lifting a phase uniformly leaves each
marginal unchanged. An error in an identity rejects
that step. The numerical certificate requires outward
rounding. No primality labels are used.

## Statement and scope

Let \(g=-2\), \(f(Y)=Y^4+sY^3+vY^2+1\) from the
[633-row panel](prime_norm_window_wheel_quarticshiftdual.md),
and set
\[
 B=2^{17},\qquad Q=2^{21},\qquad 1\le U\le2^{64},
 \qquad V=\operatorname{lcm}(U,1,\ldots,Q).
\]
For every odd prime \(p<2^{22}\), each odd prime power
in \(p-1\) divides \((p-1)/2<Q\). The power of two
dividing \(p-1\) is at most \(2^{21}\), since \(p-1<2^{22}\).
In particular \(2^{22}\) cannot occur, and \(p-1\mid V\).
This is a divisibility statement about each prime power
separately. It covers all TF17 and TF22 masks, the
witness tests and simultaneous observations at any
collection of fixed exponent offsets and signed rows.

For \(a\bmod V\), put \(I_p=(p-1)/\operatorname{ord}_p(g)\) and
\[
 q_p(V,a)=\frac{\#\{z\in\mathbb F_p^\times:
                f(g^a z^{V I_p})=0\}}{p-1}.
\]
This is the strike fraction over a complete period of
\(a+Vj\), by cyclicity. Write \(q_p\) for its mean over
any single probability law on the phases, including a
point mass. The same law must be used throughout the
product. The proof also permits a common mixture over
row and phase pairs because the lower sum is uniform
and linear in that mixture.

Under the Dedekind zeta GRH assumptions below, for
\(B\le R_0\le\exp(15000)\),
\(115000000\le\log T\le117000000\) and \(0\le J\le1\),
the bound is
\[
 J\frac{\prod_{R_0<p\le T}(1-q_p)}
         {\prod_{B<p\le T}(1-1/p)}<1\,795\,000.       \tag{1}
\]
For \(R_0=2^{22}\), \(J\) can be the exact early joint
survival, including one if survival was required.
Averaging \(q_p(M,a')\) over **uniform** lifts \(a'\)
of each \(a\) to \(M=\operatorname{lcm}(U,1,\ldots,2^{61})\)
gives exactly \(q_p(V,a)\). Indeed the decomposition
\(j=j_0+(M/V)t\), \(0\le j_0<M/V\), covers the original
progression uniformly over a common period. Thus a
selection based solely on the early record can use
any distribution on its \(V\)-phases, even when the
record is very rare. A further selection within an
\(M/V\) fiber can change the higher marginals. The
theorem imposes no bound on an arbitrary such selection.

Applying (1) to the nominal TF17 rate at most
\(9.115\cdot10^{-8}\) gives the three-attempt union
ceiling **.49084275**. This last step assumes the
conditional product bounds the prime rate at the
information level used to rank. It allows dependence
between attempts. The arithmetic bound concerns a
product of full-period marginals. It gives no
primality verdict for any physical exponent.

## Blocks and root proxy

All logarithms are natural. Use
\[
 L_0=15000,\quad L_1=115000000,\quad K=2150,\quad
 C=115,\quad P=2^{64}.
\]
On the 1,149,850,000 successive blocks of log width .1
from \(L_0\) to \(L_1\), write \(x=e^L\),
\(x<p\le e^{.1}x\) and
\(\Delta=\log((L+.1)/L)\).
Keep only \(d=\gcd(V,p-1)\le L/K\), so \(d\le53488\).
At one phase the proxy
\[
 S_{p,d}=\#\{z\in\mathbb F_p^\times:
             f(g^{a\bmod d}z^d)=0\}\le4d
\]
equals \((p-1)q_p(V,a)\) whenever
\(\gcd(VI_p,p-1)=d\). The two power maps then
have the same kernel size and image, and changing
the exponent representative by \(d\) preserves
that coset. Use weight \(1/p\) on the final
nonnegative retained counts, a lower bound for the
desired weight \(1/(p-1)\).

Let \(W_0=\operatorname{lcm}_{3\le p<B}(p-1)\) over
primes. A change of gcd requires a prime \(\ell\mid I_p\)
with \(\ell^{1+\nu_\ell(W_0)}\mid p-1\), since
\(W_0\mid V\). The prime two is excluded by
\(2^{16}\mid W_0\) and \(d<2^{16}\). We remove
all these possible exceptions through \(P\)
and all larger prime factors of \(I_p\).

## Small-index losses and inclusion errors

For \(m,N\ge1\) write \(E_m=\mathbb Q(\zeta_m,g^{1/m})\),
\(F_{m,N}=E_m\mathbb Q(\zeta_N)\), and let
\(K_{b,d}\) be the field generated by one root of
\(f(g^b Z^d)\). Assume GRH for the Dedekind zeta
functions of \(F_{m,N}\) and \(K_{b,d}F_{m,N}\)
used here, the rational field and the \(E_\ell\)
in the medium range. The [field checks](prime_norm_window_wheel_quarticshiftdual.md)
and [descent](prime_norm_window_wheel_quarticorbit.md)
give degree \(4d\) and disjointness from \(F_{m,N}\).

When \(d\mid p-1\), exclude \(dq\mid p-1\) for
each prime \(q\mid V/d\) to impose the exact gcd.
Use the lower Bonferroni sum through 99 distinct
prime factors and the upper sum through 100 for
the excluded counts. Multiplication by \(S_{p,d}\)
preserves these directions. Each term imposes
\(dr\mid p-1\) with squarefree \(r\mid V/d\) and
at most 100 prime factors. The main count takes
\(m=1,N=dr\). For each odd prime \(\ell\le P\)
subtract the upper count for
\[
 m=\ell,\qquad N=\operatorname{lcm}(dr,\ell^{1+\nu_\ell(W_0)}).
\]
Complete splitting in \(F_{m,N}\) imposes \(m\mid I_p\)
and \(N\mid p-1\). For odd \(\ell\) the radical has
degree \(\ell\) over the cyclotomic field containing
\(\zeta_\ell\), since the nonnormal real root field
cannot be contained in an abelian extension.
Thus the main coefficient is \(1/\varphi(dr)\)
or \(1/(\ell\varphi(N))\) respectively.

Here \(\log d<11,\log P<45\), and
\(\ell^{1+\nu_\ell(W_0)}\le P\), giving
\(\log N<4556\). The [root discriminant and degree-one estimates](prime_norm_window_wheel_quarticfiniteindex.md)
give
\[
 \log\operatorname{rd}(K_{b,d}F_{m,N})
 \le 10+11+2(11+45+4556)<9400<L.
\]
The block exceeds every exceptional prime divisor
of \(2dmN\operatorname{disc}(f)\). The same estimates
apply here at the smaller \(L_0\). In detail, the
coefficient in the degree-one Chebyshev error divided
by the field degree and \(\sqrt y L^2\) for
\(x\le y\le e^{.1}x\) is at most
\[
 \frac{1.00001}{2\pi}+\frac2{L_0}
 +\frac{1.00001^2}{8\pi}+\frac2{L_0^2}
 +\frac{1.00001}{L_0}<.20 .
\]
Partial summation, differencing the two endpoints
and dividing by the degree of the splitting field
used for the congruences gives reciprocal error
at most \(4dLe^{-L/2}\) per inclusion term.
Its main term is the stated coefficient times
\(\Delta\), independent of the shift. Since
\(r\le P^{100}\), the total analytic error has log
at most
\[
 11+4500+45+13+19+22-7500<-2800.
\]
The factors here count \(d,r\), the index choice
including the main term, \(4d\), the log weight
and the number of blocks.

Let \(u\) be a uniform unit modulo \(V\) and
\(D=\gcd(V,u-1)\). Extend the modulus as needed
for the additional congruence. The sum of
\(1/(q-1)\) over primes \(q\le Q\) is below
3.713. At most three new prime bases can occur
from \(U\), since \(Q^4>2^{64}\), giving a sum
over the support of \(V\) below four. Thus
\(\sum_{d\mid V}1/\varphi(d)\le
\prod_{q\mid V}(1+q/(q-1)^2)<e^8\).
The width between orders 99 and 100 in the main
coefficients, including all exclusions, is below
\[
 (1+P)e^8\,4^{100}/100!<10^{-70}.
\]
Indeed \(\varphi(dr)\ge\varphi(d)\varphi(r)\),
and adding the extra congruence can only lower
each positive order-100 mass. The full main term
is therefore \(\Delta\Pr(D\le L/K)\) up to the stated
errors. Dropping restrictions in the nonnegative
excluded main coefficients costs at most
\[
 \Delta\sum_{2<\ell\le P}
 \frac{1}{\ell\varphi(\ell^{1+\nu_\ell(W_0)})}
 <.000174\Delta,
\]
over primes. This uses the [earlier TF17 sum](prime_norm_window_wheel_quarticwheelcap.md)
through 8192 and the integer tail \(1/8192\).

## Index primes outside the middle range

Set \(Y=\sqrt x/L^{9/4}\), \(Z=\sqrt x L^{3/4}\).
Then \(\log Y>.498L>7400\). At any \(w\ge Y\)
one has \(\pi(w)\le1.001w/\log w\). To check the
smaller endpoint here, apply the rational GRH
estimate \(\theta(t)\le t+\sqrt t\log^2 t\le1.00001t\)
for \(t\ge\sqrt w\). Counting the lower half through
\(\sqrt w\) trivially, then partially summing,
gives relative coefficient at most
\[
 \frac{\log w}{\sqrt w}
 +1.00001\left(1+\frac4{\log w}\right)<1.001 .
\]

* For \(P<\ell\le Y\), splitting in \(E_\ell\)
  is necessary. Its log root discriminant is at
  most \(\log2+2\log\ell<L\). The upper degree-one
  Chebyshev sum through \(e^{.1}x\), divided by
  \(L\ell(\ell-1)\), costs error at most
  \(.22\sqrt x L\) per prime since
  \(.20\sqrt{1.106}<.22\). With
  \(\pi(Y)\le2.1\sqrt x/L^{13/4}\), the count is
  at most \(1.106x/(LP)+.47x/L^{9/4}\).
* For \(\ell>Z\), the order of \(g\) is at most
  \(J_0=\lfloor1.106\sqrt x/L^{3/4}\rfloor\).
  The log absolute product of \(g^j-1\) through
  \(J_0\) is at most \((\log2)J_0(J_0+3)/2
  <.43x/L^{3/2}\). Each prime costs at least
  \(L\) in this product, giving \(.43x/L^{5/2}\)
  possible exceptions.

Weight each of these primes by at most \(4L/(Kx)\).
Write \(F(s)=L_0^{-s}+10L_0^{1-s}/(s-1)\).
The integrated debit from these two ranges is
at most
\[
 \frac4K\left(10(L_1-L_0)1.106\cdot10^{-15}
 +.47F(5/4)+.43F(3/2)\right)<.003292 .
\]
Here \(10^{15}<P\) was used for convenience.
Adding \(.000174\log(L_1/L_0)\) and \(10^{-6}\)
for all analytic and inclusion errors gives less
than .006, using \(\log(L_1/L_0)<8.95\).

## Recovering the exact unit mass in the middle range

For \(Y<\ell\le Z\), \(\ell\) exceeds every prime
factor of \(V\). The modulus \(V\) itself can be
much larger than \(x\). To count primes in the block
with \(\ell\mid p-1\) and \(\gcd(V,p-1)=d\), write
\[
 H=d\ell,\qquad p=1+Hk,\qquad
 X=(e^{.1}-1)x/H,\qquad R=\lfloor\sqrt X/L\rfloor.
\]
The \(k\) lie in an interval of at most \(X+1\)
consecutive integers. For each prime \(q\le R\)
forbid the residue giving \(1+Hk=0\bmod q\)
if \(q\nmid H\). The primes counted satisfy
\(p>x>R\). In addition forbid \(k=0\bmod q\)
if \(q\mid V/d\), since the exact gcd excludes
\(dq\mid p-1\). These residues are distinct
when both occur. Each prime factor of \(V\)
is below \(R\) by the estimate below. Put
\[
 \omega_q=\mathbf1_{q\nmid H}+\mathbf1_{q\mid V/d},
 \qquad g_q=\frac{\omega_q}{q-\omega_q}.
\]
Since \(d\) is even, \(\omega_2\le1\).

If \(N_*\) integers satisfy these exclusions,
the classical additive large sieve gives
\[
 N_*\le\frac{X+1+R^2}{G(R)},\qquad
 G(R)=\sum_{b\le R}\mu^2(b)\prod_{q\mid b}g_q.        \tag{2}
\]
For completeness, the large-sieve inequality used
here is the Montgomery–Vaughan bound for exponential
sums at points separated by at least \(R^{-2}\)
modulo one, with constant \(N+R^2\) for \(N\)
consecutive coefficient slots. See H. L. Montgomery
and R. C. Vaughan, *The large sieve*, Mathematika
20 (1973), 119–134. Use the reduced
fractions of denominator at most \(R\), including
zero, and the indicator of the admitted integers.
For each \(q\) with \(\omega_q>0\) the function
\(1-q\mathbf1_{\rm forbidden}/\omega_q\) has
mean zero, squared mean \(1/g_q\), and value one
on admitted residues. The product over \(q\mid b\)
for squarefree \(b\) has Fourier support on reduced
fractions of denominator \(b\). Parseval and
Cauchy–Schwarz give a lower bound
\(N_*^2\prod_{q\mid b}g_q\) for the sum of squared
exponential sums at these frequencies. Summing in
\(b\) proves (2). A zero local \(g_q\) contributes
nothing to that lower bound.

Start with \(g_q^0=1/(q-1)\) for \(q\nmid H\),
zero otherwise, and set \(\delta_q=g_q-g_q^0\).
The difference is nonnegative and supported
on the primes dividing \(V/d\). Expand the product
in (2) according to the squarefree divisor \(s\)
carrying the \(\delta_q\) factors. For \(A\ge1\)
and an integer \(h\ge1\),
\[
 \sum_{\substack{b\le A\\\gcd(b,h)=1}}\frac{\mu^2(b)}{\varphi(b)}
 \ge\frac{\varphi(h)}{h}\log A.
\]
For \(h=1\) group \(\sum_{j\le A}1/j\) by the
radical of \(j\), allowing all powers of the primes
in that radical for an upper bound on each group.
For general \(h\) the unrestricted sum is at most
\(h/\varphi(h)\) times the restricted sum by
removing the prime factors of \(h\).

Apply this with \(A=R/s,\ h=Hs\) to the inner
ordinary sum. Extend the resulting logarithms
to \(s>R\) by adding nonpositive terms. This gives
\[
 \begin{aligned}
 G(R)&\ge\frac{\varphi(H)}H
    \sum_{s\mid\operatorname{rad}(V/d)}
       \left(\prod_{q\mid s}c_q\right)\log(R/s)\\
 &=\frac{\varphi(H)}H
    \prod_{q\mid V/d}(1+c_q)
    \left(\log R-\sum_{q\mid V/d}\frac{c_q\log q}{1+c_q}\right),\\
 c_q&=\begin{cases}
     \delta_q(1-1/q)=1/(q-2),&q\nmid H,\\
     \delta_q=1/(q-1),&q\mid H .
     \end{cases}
 \end{aligned}
\]
In particular the reciprocal of the factor outside
the logarithmic correction restores the **exact**
unit-law density
\[
 \frac{1}{\varphi(d)}
   \prod_{q\mid V/d}(1+c_q)^{-1}=\Pr(D=d).
\]
Conditional on \(d\mid u-1\), the excluded next
valuation has probability \(1/(q-1)\) if \(q\nmid d\)
and \(1/q\) if \(q\mid d\). This explains both
local factors, including when \(q\) already divides
the gcd. The logarithmic correction is at most
\(\sum_{q\le P}\log q/(q-1)\le4\log P<180\)
over primes. Indeed
\(\lfloor P/q\rfloor\ge P/(2q)\), and counting
just the first multiples in \(\log(P!)\) gives
the required upper bound.

For the chosen \(R\),
\[
 \log R\ge L/4-\tfrac12(11-\log .105)
                 -\tfrac{11}8\log L-1,
 \qquad \log R-180>.236L .
\]
The first inequality uses \(\log d<11,\ell\le Z\)
and a loss of at most one for flooring. The second
holds at \(L_0\) with ratio above .2366 and the
ratio increases thereafter. Also \(X+1+R^2\le
.10518x/H\) by \(e^{.1}-1<.105171\) and \(R^2\le X/L^2\).
Consequently (2) gives the bound
\[
 N_* \le .447\,\frac{x\Pr(D=d)}{L(\ell-1)}.             \tag{3}
\]
This step keeps the ordinary density in \(d\)
even for a wheel with a very large logarithm.

Partial summation of the prime count on \((Y,Z]\)
gives
\[
 \sum_{Y<\ell\le Z}\frac1{\ell-1}
 \le\frac{1.01(1+3\log L)}{.498L}
 <6.31\frac{\log L}{L}.
\]
Here \(1.01\) includes the change from \(1/\ell\)
to \(1/(\ell-1)\). Weight (3) by \(4d/x\) and
integrate the block bounds, allowing
\((1+.1/L_0)^2\) for the variation of
\(\log L/L^2\) on a block. The resulting coefficient
is \(4(.447)(6.31)10(1+.1/L_0)^2<115=C\).

## Directed integral and numerical targets

For \(a_d=\max(L_0,Kd)\), set \(G_*(d)=0\) if
\(a_d\ge L_1\), and otherwise
\[
 \begin{aligned}
 G_*(d)&=\int_{a_d}^{L_1}
          \left(1-\frac{Cd\log L}{L}\right)\frac{dL}{L}\\
 &=\left(1+\frac{Cd}{a_d}\right)\log(L_1/a_d)
    -Cd(1+\log L_1)\frac{L_1-a_d}{a_dL_1}.
 \end{aligned}
\]
The block boundaries include every \(a_d<L_1\).
Because \(C\log L_1<115(18.57)<K\), the integrand
is nonnegative over the retained range and
\(G_*\) decreases with \(d\). The preceding bounds
therefore give
\[
 \sum_{R_0<p\le T} q_p\ge\mathbb E G_*(D)-.006.
\]
Dropping the caps of the independent prime valuations
for \(q\le Q\) can only decrease the right-hand
expectation. Require the at most three additional
prime bases from \(U\) not to divide \(u-1\),
at a union cost at most \(3/(Q-1)\). For each
even \(d\le53488\), all prime factors are at most
\(Q\). A lower bound on the expectation is thus
\[
 c_0\sum_{\substack{2\le d\le53488\\2\mid d}}
       \frac{G_*(d)}d
       \prod_{\substack{q\mid d\\q>2}}\frac{q-1}{q-2},
 \qquad
 c_0=\left(1-\frac3{Q-1}\right)
        \prod_{2<q\le Q}\frac{q-2}{q-1},               \tag{4}
\]
where products are over primes. Indeed an uncapped
positive valuation \(j\) has probability \(q^{-j}\),
and the probability of valuation zero at odd \(q\)
is \((q-2)/(q-1)\).

The independent calculation sieved \(q\le Q\)
by marking multiples from \(q^2\), then multiplied
the local corrections into the even multiples of
each prime in (4). The floating values were
\(c_0=0.05092525746649\), a sum before \(c_0\) of
34.171401 using 18.57 for the upper log, and an
expectation of 1.740187 at the shown precision.
The parameter grid and independent TF22 calculation
used .18 CPU and .22 wall seconds in total on one
low-priority Apple M4 thread, peak RSS 22,626,304
bytes. They used no GPU, cloud or target powers.

For the [integer replay](prime_norm_window_wheel_quarticexactmass.py),
round the positive factors and log ratios down as
in the [wheel certificate](prime_norm_window_wheel_quarticwheelcap.md).
Use \(1+\log L_1<19.57\) in the debit, checked by
the first 65 positive Taylor terms for the exponential.
Zero is also a valid floor near the upper endpoint.
The lower target for (4) is **1.740**. With the
[TF17 denominator error](prime_norm_window_wheel_quarticfiniteindex.md)
of .023 and \(1-q\le e^{-q}\), this yields
\[
 \frac{117000000}{17\log2}
    \exp(.023+.006-1.740)
 =\frac{117000000}{17\log2}\exp(-1.711)<1\,795\,000.
\]
The last comparison uses a lower logarithm of two
and a lower exponential series at 1.711. Multiplying
by three times \(9.115\cdot10^{-8}\) gives (1)'s
stated rate implication. This upper bound gives
no time saving to credit in the existing queue.

### Finite and arithmetic verification protocol

Independently sieve by storing odd numbers in the
first half of an array of length \(Q\), use fixed
point integer products throughout (4), and factor
each admitted \(d\) by trial division. Require the
1.740 gate, the earlier independent value to five
decimal places and the stated multiplier. Test (2)
and the expanded lower bound on \(G(R)\) using all
even divisors of wheels 12, 36, 60, 120, 210 and
420 with \(\ell=43,47\). Use \(R=11,17,31\) and
two different consecutive intervals in each case.
Verify each local count against the actual forbidden
residues. Compare all unit-law densities to enumeration
and check the correction by summing the expanded
radical formula independently. Include saturated
and unsaturated powers of two and odd primes.
Test the exact quotient of the fine and coarse
exponent periods by uniform averaging on small
actual quartics, with spurious fixed-lift equality
as a negative control. Target two M4 CPU seconds
for the replay. No GPU, cloud or new primality labels.

### Reproduction

The [integer replay](prime_norm_window_wheel_quarticexactmass.py)
counted 155,610 odd primes in the product and gave
\(c_0\ge .05092525746648\) and a reciprocal sum
including two below 3.712710. Factoring the even
integers independently gave the following directed
numerator at scale \(10^{48}\).
\[
 1740187400654444534064652363506668493758652698952 .
\]
The medium and very large estimate was .003291154
rounded up. Including the small-index loss, using
8.95 and including the extra analytic allowance gave
less than .004850. The ratio and union comparisons
both passed with the stated .006 debit.

All 324 density and expanded radical checks, 648
interval tests and 1,008 uniform lift equalities
passed. Individual lifts differed in 91 cases.
An arbitrary mixture over the larger unseen fibers
therefore needs separate control.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarticexactmass.py
~~~

The M4 replay took .37 CPU and .39 wall seconds,
peak RSS 25,968,640 bytes. No new GPU, cloud or
prime labels. Keep the [shared dispatch](prime_norm_window_wheel_quarticcoalesce.md)
projection of 294,395.16 years for .500083251 with
2,181,282 slots, all screening, corrections, builds,
reserve and independent proof. Next charge the
support actually needed by the larger sieve cutoffs
and determine the scope for additional sparse
observations.
