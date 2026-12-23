# A finite GRH ceiling for sparse quartic wheels

## Numerical question · December 20, 2026

The [one-year calculation](prime_norm_window_wheel_quarticmargin.md)
needs about 2,275,020 times the nominal TF17 prime rate
with three tests. Can a candidate-specific exponent wheel
produce this factor in the product of local survival ratios?
The [sparse-wheel result](prime_norm_window_wheel_quarticsparseindex.md)
is asymptotic. This calculation uses explicit inequalities
at the physical size.

## Claim and scope

Fix any retained two-parity quartic \(f(Y)=Y^4+s_vY^3+vY^2+1\),
with \(s_v=\pm1,\ 3\mid v+s_v\), and write \(g=-2\).
For any \(1\le W\le 2^{65536}\) and any one exponent class
\(b\bmod W\), let
\[
 I_p=\frac{p-1}{\operatorname{ord}_p(g)},\qquad
 q_p=\frac{\#\{z\in\mathbb F_p^\times:
                  f(g^b z^{WI_p})=0\}}{p-1}.
\]
This is the fraction struck by \(p\) over a complete
period of \(f(g^{b+Wt})\). The same results hold if
\(q_p\) is averaged over any fixed probability distribution
of the shifts. All logs are natural.

Under the Dedekind zeta GRH assumptions below, with
\(B=2^{17}\) and \(B\le T\le\exp(117\,000\,000)\),
\[
 \boxed{\displaystyle
 \mathcal C(B,T)=\prod_{B<p\le T}\frac{1-q_p}{1-1/p}
 <1\,962\,000.}
\]
In particular the true changing index contributes
\[
 \sum_{B<p\le\exp(115\,000\,000)}q_p>1.645.
\]
The interval for \(\log\sqrt N\) from 115 million to
117 million covers the trial-prime endpoint for the
physical 332–337 million bit range. The bound holds
simultaneously for all allowed choices of one wheel
per candidate. Its constants use the common bounds
on the 317 rows. This excludes the required factor
inside this particular local product, with even the
ranking work priced at zero.

The product multiplies full-period marginal survivals.
Interpreting it as joint survival requires a separate
model of the phases. The bound gives no forecast
for three deterministic shortlisted candidates, no
proof of a primality probability and no time saving.
It also leaves open rules that vary the wheel with
the trial prime or use other information.

## Numerical choices

Use the following parameters without fitting to any
primality labels.

| Parameter | Value |
|---|---:|
| First log endpoint \(L_0\) | 375,000 |
| Last log endpoint \(L_1\) | 115,000,000 |
| Log block width \(\delta\) | 0.1 |
| Threshold divisor \(K\) | 5,000 |
| Largest admitted gcd \(d_*\) | 13,000 |
| Small-index prime cutoff \(P\) | \(10^{15}\) |
| Prime powers included in the proxy | All bases through 101 |

Enlarge the bookkeeping modulus to
\[
 M=\operatorname{lcm}\left(W,
   \prod_{\ell\le101}\ell^{\lceil\log(24000)/\log\ell\rceil}\right),
 \qquad D_p=\gcd(M,p-1),
\]
where \(\ell\) runs over primes. Each added prime power
is at most \(24000\cdot101\). Thus
\(\log_2 M\le65536+26\log_2(24000\cdot101)<66100\),
so \(\log M<45818<L_0/8\).
Let \(D=\gcd(M,r-1)\) for a uniform unit \(r\bmod M\).
This random variable describes progression densities
in the estimates. The actual primes need no random
sampling assumption.

For each block \(x<p\le u\le e^{.1}x\) write
\[
 L=\log x,\quad t=\log L,\quad
 \Delta=\log(\log u/L),\qquad z=\min(d_*,L/K).
\]
The successive \(L\)'s start at \(L_0\) and increase
by .1. A last block may be shortened. Retain only
\(D_p=d\le z\). For every \(\ell\le101\) this forces
\(\nu_\ell(p-1)=\nu_\ell(d)\), since saturation of
the added prime power would require \(d\ge24000\).

## Positive proxy for all small-base index powers

Let \(d_s\) be the part of \(d\) supported on primes
through 101, and \(d'=\gcd(W,d)\). For \(i\mid d_s\)
use
\[
 A_i(p)=\sum_{j\mid d_s/i}\mu(j)\mathbf1_{ij\mid I_p},
 \qquad
 S_{p,d}(i)=\#\{z_0\in\mathbb F_p^\times:
        f(g^{b\bmod d'} z_0^{d'i})=0\}.
\]
The \(A_i\) are the disjoint indicators of
\(\gcd(I_p,d_s)=i\), and their sum is one. On the
retained class the selected \(i\) is the entire part
of \(I_p\) supported on primes through 101. Put
\(R_p=\sum_i A_i(p)S_{p,d}(i)\) there.

Indeed \(\gcd(W,p-1)=d'\) on \(D_p=d\), so the maps
of exponents \(Wi\) and \(d'i\) have equal kernel
and image sizes and the same image. Since \(i\mid I_p\),
\(g\) is an \(i\)-th power and shifting \(b\) by
\(d'\) preserves the root count. Moreover
\(\gcd(d'i,p-1)\mid d\). This follows prime by prime
from the saturation check for primes dividing \(i\)
and \(d'\mid d\) for all others. Consequently
\[
 0\le R_p\le4d,\qquad
 (p-1)q_p=R_p
 \quad\text{if no prime }\ell>101\text{ divides }I_p .
\]
The difference between the degree bound \(4d'i\)
and the weight bound \(4d\) matters for the price
of the excluded primes.

## Explicit GRH estimate used in the count

For \(m,N\ge1\), put
\[
 E_m=\mathbb Q(\zeta_m,g^{1/m}),\qquad
 F_{m,N}=E_m\mathbb Q(\zeta_N).
\]
Let \(K_{a,n}\) denote the root field of \(f(g^a Z^n)\).
Assume GRH for the Dedekind zeta functions of the
fields \(F_{m,N}\) and \(K_{a,n}F_{m,N}\) used here,
including \(\mathbb Q\), the cyclotomic fields and
the \(E_\ell\). The [metabelian descent](prime_norm_window_wheel_quarticorbit.md)
and [inputs for both parities](prime_norm_window_wheel_quarticindex.md)
give \([K_{a,n}:\mathbb Q]=4n\) and linear disjointness
from \(F_{m,N}\). Complete splitting in \(F_{m,N}\)
is equivalent at good primes to \(m\mid I_p,\ N\mid p-1\).

For the small-prime calculation below,
\(n\le13000^2,\ m\le13000P,\ N\mid M\).
The binomial root discriminant estimates from the
true-index argument and the containment in
\(K_{0,n}E_{\operatorname{lcm}(n,m,N)}\) give
\[
 \log\operatorname{rd}(K_{a,n}F_{m,N})
 \le \tfrac14\log|\operatorname{disc}(f)|
      +\log n+\log 2+2\log(nmN)<L.
\]
Here \(|\operatorname{disc}(f)|<2^{40}\) from the
quartic discriminant formula and \(|v|\le303\).
For the separate fields \(E_\ell\) with
\(\ell\le\sqrt x/L^{9/4}\) we have
\(\log\operatorname{rd}(E_\ell)\le\log2+2\log\ell<L\).
All primes on the block exceed the exceptional
prime divisors of \(2nmN\operatorname{disc}(f)\)
in each application.

Write \(n_F=[F:\mathbb Q]\) and \(a_F(p)\) for the
number of degree-one primes of \(F\) over \(p\).
The [Grenié–Molteni bound, Corollary 1.2](https://arxiv.org/abs/1312.4463)
and the [prime-power removal](polynomial.md) give
for \(x\le y\le u\)
\[
 \left|\sum_{p\le y}a_F(p)\log p-y\right|
 \le n_F\sqrt y\left[
  \left(\frac{\log y}{2\pi}+2\right)\log\operatorname{rd}(F)
  +\frac{\log^2 y}{8\pi}+2+\log y\right]
 \le .21 n_F\sqrt y\,L^2 .
\]
Taking a difference from \(x\), then applying partial
summation with \(1/(p\log p)\), yields
\[
 \left|\sum_{x<p\le u}\frac{a_F(p)}p-\Delta\right|
 \le n_F L/\sqrt x . \tag{1}
\]
The leading coefficient uses the integral of
\(dy/(y\log y)\). The error uses
\(.21(1+e^{.05})<1\) and the initial weight.

Divide the degree-one count of \(K_{a,n}F_{m,N}\)
by \([F_{m,N}:\mathbb Q]\). At a split prime this
gives the number of roots of \(f(g^a Z^n)\), by
disjointness and base change. At a nonsplit prime
it gives zero since the base field is Galois.
With \(F_{m,N}\) alone the same division gives the
split indicator. Therefore imposing the two split
conditions in (1) gives main coefficient
\(1/[F_{m,N}:\mathbb Q]\) with or without the
root count, and error at most \(4nL/\sqrt x\)
or \(L/\sqrt x\), respectively.

## Lower count and exclusion through \(P\)

Expand \(D_p=d\) by
\(\sum_{r\mid M/d}\mu(r)\mathbf1_{dr\mid p-1}\).
For each selected \(i\), expand \(A_i\) as above.
Equation (1) replaces the weighted sum by the
unweighted sum with \(m=ij,\ N=dr\), and with
\(m=\ell ij\) when also requiring \(\ell\mid I_p\)
for one prime \(101<\ell\le P\). The replacements
are valid since \(\ell\nmid ij\). After removing
the root count the sum of the \(A_i\)'s is one.
Thus the main term without the extra requirement
is \(\Delta\Pr(D\le z)\).

For the extra requirement,
\([F_{\ell,N}:\mathbb Q]=\ell\varphi(\operatorname{lcm}(\ell,N))\).
Indeed the cyclotomic field contains \(\zeta_\ell\);
adjoining an \(\ell\)-th root of \(-2\) has degree
\(\ell\) because the real root generates a nonnormal
degree-\(\ell\) field by Eisenstein and cannot lie in
an abelian extension. The resulting main term is
\(\Delta/\ell\) times the probability that
\(D\le z\) and \(r_0\equiv1\bmod\ell\), for a uniform
unit \(r_0\bmod\operatorname{lcm}(M,\ell)\). The
gcd here is still taken against \(M\).
Conditioning on the latter congruence can only
increase the \(\ell\)-part of \(D\) stochastically,
leaving the other parts independent and unchanged.
Hence this main term is at most
\(\Delta\Pr(D\le z)/(\ell(\ell-1))\).

Taking all the replacements and progression estimates
together costs less than \(e^{-100000}\) per block.
For example a bound on the error is
\[
 10(1+P)13000^3 M(4\cdot13000^2+1)L/\sqrt x ,
\]
by counting \(d,i,j,r\) before cancellation and using
the largest admissible degree. There are fewer than
\(1.2\cdot10^9\) blocks. Subtracting the union via
\(\sum_{n>101}1/(n(n-1))=1/101\), the retained
weighted reciprocal sum after these exclusions is
at least
\[
 .99\,\Delta\Pr(D\le z)-e^{-100000} . \tag{2}
\]
Every further loss below is charged even if it
overlaps an earlier exclusion.

## Medium and very large prime factors of the index

Set \(Y=\sqrt x/L^{9/4}\) and \(V=\sqrt x L^{3/4}\).
For \(P<\ell\le Y\), dropping all gcd restrictions
and applying (1) to \(E_\ell\) bounds the reciprocal
mass of the exceptional primes by
\[
 \Delta/P+\pi(Y)L/\sqrt x \le \Delta/P+9/L^{9/4}.
\]
Here \(\pi(Y)\le4Y/\log Y\le9Y/L\) follows by
counting primes below \(\sqrt Y\) trivially and
applying the rational Chebyshev bound above to
the rest. Multiply the first term by \(4d_*\)
and the second by \(4L/K\).

If some \(\ell>V\) divides \(I_p\), the order of
\(g\) is at most \(J=\lfloor e^{.1}\sqrt x/L^{3/4}\rfloor\).
Every such \(p\) divides the nonzero integer
\(\prod_{j\le J}(g^j-1)\), with log absolute value
at most \((\log2)J(J+3)/2<x/L^{3/2}\).
The number of primes is at most \(x/L^{5/2}\).
After weighting by \(4L/K\) the reciprocal loss is
at most \(4/(K L^{3/2})\).

Summing these two ranges and all previous GRH
rounding allowances costs less than .012. In detail,
the two decreasing series are bounded by integrals
starting one block before \(L_0\), giving in total
\[
 10^{-20}+\frac{4d_*}P\log(L_1/L_0)
 +\frac{36}{K}\frac{40}{(L_0-.1)^{1/4}}
 +\frac4K\frac{20}{\sqrt{L_0-.1}}<.012 . \tag{3}
\]

## Middle shell with the actual gcd weights

For \(Y<\ell\le V\), require just \(p\equiv1\bmod\ell\)
and the particular value \(D_p=d\). We have \(\ell>M\).
Each allowed unit residue modulo \(M\) gives one
class modulo \(M\ell\) by CRT. The interval
Brun–Titchmarsh inequality of Montgomery and Vaughan
(*The large sieve*, Mathematika 20, 1973) bounds
the count per class by \(2y/(\varphi(M\ell)\log(y/(M\ell)))\).
Use an integer interval starting at \(\lfloor x\rfloor\)
of length \(y=\lceil .1055x\rceil\), which covers
the block, with \(y<.106x\) and
\(\log(y/(M\ell))>.374L\). The latter uses
\(\log M<L/8\) and \(\log V=L/2+.75t\).

For the shell itself,
\[
 \sum_{Y<\ell\le V}\frac1{\ell-1}
 \le \log\frac{L/2+.75t}{L/2-2.25t}
       +5\frac{\log Y}{\sqrt Y}+\frac2Y
 \le 6.01\,t/L .
\]
Indeed for \(y\ge Y\) the rational prime sum has
\(|\theta(y)-y|\le\sqrt y\log^2 y\). Partial
summation gives the displayed error on replacing
the prime reciprocal sum by its integral, and the
last term covers the difference from \(1/(\ell-1)\).
For the elementary log bound use
\(3t/(L/2-2.25t)\) and \(L\ge375000\).

Summing over the \(\varphi(M)\Pr(D=d)\) classes
and paying at most \(4d/x\) per hit gives a block
loss at most
\[
 \frac{8(.106)(6.01)}{.374}\Pr(D=d)\frac{d\,t}{L^2}
 <13.63\Pr(D=d)\frac{d\,t}{L^2}.
\]
Let \(A_d=\max(L_0,Kd)\). For \(d\le d_*\), summing
from the first block with \(L\ge A_d\), and integrating
the decreasing function from \(A_d-.1\), costs at most
\[
 136.3\Pr(D=d)d\frac{\log(A_d-.1)+1}{A_d-.1}
 \le\Pr(D=d)\frac{140(\log L_1+1)}K .
\]
This last coefficient is below .548. Meanwhile the
sum of (2)'s main terms for this \(d\) is at least
\(.99\Pr(D=d)\log(L_1/(A_d+.1))\).
The inequality
\[
 .99\log(115/65)-.99\log(1+.1/L_0)>.564>.548
\]
absorbs the entire middle-shell cost by reducing
the upper log endpoint to \(65\,000\,000\).
Using \(L_0/K=75\) and \(65\,000\,000/K=13000\)
and dropping the nonnegative true counts outside
the selected sets proves
\[
 \sum_{B<p\le e^{L_1}}q_p\ge
 .99\,\mathbb E\left[\left(\log\frac{13000}{\max(75,D)}\right)_+\right]
 -.012. \tag{4}
\]
Here and below the positive part is taken inside
the expectation. We used \(q_p\ge R_p/p\) only
where the proxy is exact.

## Uniform comparison for all allowed moduli

For each prime \(\ell\) use independent variables
\(X_\ell=\nu_\ell\log\ell\) with
\(\Pr(\nu_\ell\ge j)=1/\varphi(\ell^j)\) for \(j\ge1\).
Under the uniform unit law, \(\log D\) is a sum
over primes dividing \(M\), with \(\nu_\ell\) capped
at \(\nu_\ell(M)\). This follows directly by CRT.
Removing the caps and adjoining extra primes can
only decrease the expectation of
\[
 F(y)=(\log13000-\max(\log75,y))_+ .
\]
Adjoin all missing primes through 211 first. The
flat part of \(F\) near zero requires care when
replacing any remaining large prime by a smaller one.

Fix the other log contributions \(y\ge0\), write
\(s=(\log75-y)_+\), \(a=F(y)\), and let
\(G(w)=F(y)-F(y+w)=\min(a,(w-s)_+)\).
The expected loss from one prime is
\[
 \sum_{j\ge1}\frac{G(j\log\ell)-G((j-1)\log\ell)}
                        {(\ell-1)\ell^{j-1}} .
\]
For \(\ell>211>75e\) every term is nonincreasing
as a function of \(\ell\). At \(j=1\) the numerator
is \(\min(a,\log\ell-s)\), and
\((\log\ell-s)/(\ell-1)\) decreases since
\(\log\ell-s>1\). For \(j\ge2\) the numerator is
\(\min(\log\ell,(a+s-(j-1)\log\ell)_+)\), so both
branches after division decrease weakly. Replacing
a larger prime by a smaller missing prime above 211
therefore increases expected loss. This argument
uses the specific clipped function, without claiming
stochastic ordering for every threshold.

The product of the first 4,900 primes has base-two
log above 68,119, greater than 66,100. There are
47 primes through 211. Consequently after adjoining
the missing small primes and replacing the rest,
the first 5,000 primes with uncapped powers give
a lower bound on the expectation. Their largest
prime is 48,611. The uncapped valuations have
\(\Pr(\nu_\ell=j)=\ell^{-j}\) for \(j\ge1\) and
\(\Pr(\nu_\ell=0)=(\ell-2)/(\ell-1)\). Every
integer below 13,000 has all its prime factors
in the list. Only even integers have positive mass
because \(\nu_2\ge1\). The resulting finite sum is
\[
 \sum_{\substack{2\le m<13000\\2\mid m}}
 \frac{\log(13000/\max(75,m))}{m}
 \prod_{\substack{3\le\ell\le48611\\\ell\nmid m}}
        \frac{\ell-2}{\ell-1}
 =1.6749445154\ldots>1.6749. \tag{5}
\]
Combining (4) and (5) gives the claimed lower
bound since \(.99(1.6749)-.012>1.645\).

## TF17 denominator and finite endpoint

For \(y\ge B\) the same rational Chebyshev bound
gives \(|\theta(y)-y|\le .15\sqrt y\log^2 y\),
using \(1/(8\pi)+2/\log^2 B+1/\log B<.15\).
Partial summation against \(1/(p\log p)\), plus
the log-product remainder bounded by
\(\sum_{k>B}1/(k(k-1))=1/B\), gives
\[
 \sum_{B<p\le T}-\log(1-1/p)
 \le \log\frac{\log T}{\log B}
      +.15\frac{4\log B+6}{\sqrt B}+\frac1B
 <\log\frac{\log T}{\log B}+.023 .
\]
For \(T\ge e^{L_1}\), use \(\log(1-q_p)\le-q_p\)
and the lower bound already proved. For smaller
\(T\), truncate the block calculation there but
keep every loss in (3) and the middle shell. The
missing main term of (2) is at most
\(.99\log(L_1/\log T)\), including a partial final
block. The resulting upper bound on the log ratio
increases with \(\log T\) up to \(L_1\). Thus over
the full requested range,
\[
 \mathcal C(B,T)\le
 \frac{117\,000\,000}{17\log2}\exp(.023-1.645)
 <1\,962\,000 .
\]

## Reproduction and falsification

For (5), sieve the first 5,000 primes, check that
the 4,900-prime product has 68,120 bits, and form
the product of \((\ell-2)/(\ell-1)\) over the
odd primes once. For each even \(m<13000\) divide
out that factor once for each distinct odd prime
of \(m\). The common product is .06867350742378
to the shown precision. For a directed lower
check use \(S=10^{20}\) fixed-point units and
round down at every division. Write
\(u=13000/\max(75,m)=2^k a/b\) with \(1\le a/b<2\).
Evaluate \(k\log2+\log(a/b)\) with the first 16
nonnegative terms of each series
\(\log u=2\sum_{j\ge0}z^{2j+1}/(2j+1)\),
\(z=(u-1)/(u+1)\), now at arguments 2 and \(a/b\).
Start the odd powers at \(\lfloor Sz\rfloor\)
and multiply successively by the exact rational
\(z^2\), flooring after multiplication. All omitted
terms are nonnegative. The integer check gave
6,867,350,742,377,922,886 units for the common
product, and 167,494,451,540,965,333,884 units
as a lower bound in (5). It applies the inverse
prime factors from largest to smallest, and floors
each final summand after dividing the product of
the two fixed-point numerators by \(Sm\).

On small primes compare the proxy with complete
periods when the index has only retained prime
bases. Include a prime with index divisible by an
omitted base to illustrate the cost of assuming
agreement everywhere. For test moduli containing
repeated prime powers, compare unit enumeration to
the valuation law and check the clipped expectation
before and after replacing a large base. Dropping
the restriction on small-base replacements can
reverse a comparison when a log increment lies
entirely in the flat range. A finite check validates
the arithmetic of this bound, leaving GRH and the
local-product interpretation as separate assumptions.

### Independent check

The [integer replay](prime_norm_window_wheel_quarticfiniteindex.py)
used 16 positive terms after reducing each ratio
to the interval \([1,2]\) by powers of two. It
floored the common prime product, every local
correction and each series term at scale \(10^{24}\).
The resulting lower bound for (5), rounded down
again to 20 decimal places, was 1.67494451540965391430.
A second implementation multiplied the local
corrections over all multiples and gave
1.6749445154096674 in floating point. The first
4,900 primes have product of bit length 68,120.
The replay gave .01166430 for (3), 13.626952
for the block coefficient before rounding and
1,961,037.19 for the final ratio expression.

The miniature check used retained prime bases
2, 3 and 5, added powers 32, 27 and 25, and
gcd cutoff 20. The first run through 499 failed
the requirement for a negative control. There
were no eligible indices containing an omitted
prime. A separate order check located the next
exceptions, and the replay added primes through
1,103 with omitted factors. It matched 3,305
exact cases. Eighty comparisons with omitted
factors differed. At \(p=953,W=1,v=-238\) and
shift zero the true index was 14. Replacing it
by two counted four preimages instead of zero.

Five small unit histograms matched their valuation
laws. With all other log contributions zero, replacing
227 by 223 increased the loss from .00497917 to
.00499061. Replacing 79 by 73 reduced it from
.00137675 to .00081348. This is why the replacement
proof adjoins the small bases first.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarticfiniteindex.py
~~~

The three local checks used .70 M4 CPU and .74
wall seconds including the failed control, peak
RSS 20,594,688 bytes. The [paired price](prime_norm_window_wheel_quarticpair.md)
still permits only three cheapest direct attempts
with the prior wider independent proof and reserve.
If the marginal product multiplies the nominal
TF17 rate, using \(9.115\cdot10^{-8}\) rounded
up for that rate gives at most .446282 for three
independent trials before any failure debit.
No new candidate tests, labels, GPU, cloud or
calendar gain. The next calculation can exploit
the known factors of the complete sieve period
to tighten the bound on that specific family.
