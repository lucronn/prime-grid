# Does the complete TF17 sieve wheel evade the finite bound?

## Protocol · December 20, 2026

A bound for a few selected exponent congruences may
omit the period needed to encode the actual survivors.
Take \(W_0=\operatorname{lcm}_{3\le p<2^{17}}(p-1)\)
over primes. Every order used in the prior TF17
sieve divides \(W_0\). Include all its surviving
classes, an arbitrarily selected nonempty subset,
or a single shift. Allow a further wheel of up to
64 bits if the numerical margin supports it.
The product is the ratio of full-period one-prime
survivals to the ordinary product, with a common
shift population throughout. Use one fixed quartic
per product, allowing all 317 choices. No claim of
independent phases or of a bound on individual
primality follows from the product bound.

First measure the exact modulus, prime support and
largest power of each prime by independent sieves.
Check the smaller lcm of the actual orders for
comparison. Test the conditional bound using the
[finite index calculation](prime_norm_window_wheel_quarticfiniteindex.md)
with the true unit law of the wheel or a uniform
dominating law. Prefer an explicit truncated
expectation over a worst-case value of the gcd.
Target a strict upper bound below the **2,275,020×**
local multiplier required for three TF17 attempts
at the stated independent conditional price.
Use \(115\,000\,000\le\log\sqrt N\le117\,000\,000\).
Charge the initial reciprocal mass and every finite
error including rounding and the two endpoint blocks.
If needed optimize only deterministic inequalities
over a small grid of split parameters. Report the
full wheel even on failure. Independently check the
finite numerical sum or use integer intervals.
No new prime labels, target powers, GPU or cloud.
Target five CPU seconds on one low-priority M4
thread.

### Freeze after the support census

The first census gives a 30,726-bit modulus with
2,334 distinct primes and the first absent prime
3,833. A floating-point exploration of the infinite
valuation tails used lower log cutoffs 170,400,
220,000 and 500,000 with \(K=1000,1500,2000,3000,
4000,6000,8000\), crude main factor .89 and shell
coefficient 120. At 170,400 and \(K=2000\) the
resulting proxy loss was 2.035. Refine the proof
using saturation of the primes already in the wheel.
Use log endpoints 180,000 and 115 million, step
.1 and \(K=3000\). Check the exact index primes
through 8,192 by a convergent majorant, then charge
all remaining integer indices through the medium
split. Bound the central shell by 140 in the integral.
Round down the unit masses and again round down
the benefit within bins of width 64. Cross-check
the lower sum with an independently evaluated
pointwise law. Require a positive margin after
all errors and independent review.

## Result at physical size

The final pointwise bound is **1,085,000×**, implying
at most **29.67%** for three slots in the conditional
product model below. The binned calculation gives a
weaker bound and checks the summation independently.

### Binned calculation

Let \(U\) be any positive integer at most \(2^{64}\),
and \(W=\operatorname{lcm}(W_0,U)\). For every retained
quartic, use \(g=-2\) and any fixed probability distribution
on shifts \(b\bmod W\). Write \(I_p=(p-1)/\operatorname{ord}_p(g)\)
and let \(q_p\) be the weighted mean over shifts of
\[
 \frac{\#\{z\in\mathbb F_p^\times:f(g^b z^{WI_p})=0\}}{p-1}.
\]
This is the complete-period fraction struck by \(p\).
As in the [general bound](prime_norm_window_wheel_quarticfiniteindex.md),
assume GRH for the Dedekind zeta functions of the
fields used in the count. For \(B=2^{17}\) and
\(115\,000\,000\le\log T\le117\,000\,000\),
\[
 \boxed{\displaystyle
 \prod_{B<p\le T}\frac{1-q_p}{1-1/p}<1\,236\,000.}
\]
This includes \(T=\sqrt N\) throughout the physical
strip. One may select the distribution and \(U\)
separately for every candidate, using the same choice
throughout its product. In particular any distribution
on a coarser period dividing \(W\) lifts by spreading
each class uniformly over all its refinements. This
leaves each full-period fraction unchanged.

If this product multiplies the TF17 conditional prime
rate, the marginal success probability of each selected
slot is at most \(1\,236\,000(9.115\cdot10^{-8})\).
The initial union bound for three slots is then .3379842
before execution risk, even allowing dependence
between the three outcomes. That use of the product
requires a prime-density model for selected candidates.
The proof itself controls a product of marginals.
Arbitrary correlations between sieving primes, short
exponent intervals and information outside that product
can change actual discovery probabilities.

### Period and exceptional indices

The [two sieves](prime_norm_window_wheel_quarticwheelcap.py)
worked with all 12,250 odd primes below \(B\).
One factored each \(p-1\) by its least prime divisor
and the other checked for primes in the progression
one modulo each prime power. Both give 2,334 distinct
prime bases through 65,393, a modulus of 30,726 bits
and \(\log W_0=21297.37477134\). Testing orders by
removing a prime factor whenever the shorter period
still worked gave
\[
 \operatorname{lcm}_{3\le p<B}\operatorname{ord}_p(-2)=W_0/24.
\]
Each final order was checked against removal of every
remaining prime divisor. The first prime missing from
\(W_0\) is 3,833. The full period is used symbolically,
without visiting its residue classes.

Use \(L_0=180000,\ L_1=115000000,\ K=3000\).
Take successive log intervals \((L,L+.1]\) starting
at \(L_0\), ending exactly at \(L_1\). Write
\(x=e^L,\ \Delta=\log((L+.1)/L)\),
\(D_p=\gcd(W,p-1)\) and \(D=\gcd(W,r-1)\) for a uniform
unit \(r\bmod W\). Retain only \(D_p=d\le L/K\),
so \(d\le38333\). For one shift define the proxy
\[
 S_{p,d}=\#\{z\in\mathbb F_p^\times:
 f(g^{b\bmod d}z^d)=0\}\le4d.
\]
The multiplicative group is cyclic. This proxy is
exact for the numerator whenever \(\gcd(WI_p,p-1)=d\),
since both power maps have the same image and kernel
size and \(g^d\) is a \(d\)-th power. A change of gcd
requires a prime \(\ell\mid I_p\) with
\[
 p\equiv1\pmod{\ell^{1+e_\ell}},\qquad
 e_\ell=\nu_\ell(W_0).
\]
Indeed the valuation of \(p-1\) must exceed that of
\(W\), which is at least \(e_\ell\). The prime two
cannot qualify on these blocks because \(2^{16}\mid W_0\)
and \(d<2^{16}\). This condition lets the single
degree-\(4d\) proxy replace a sum over possible indices.

### Exact progression counts through \(P=10^{15}\)

Use the [degree-one estimate (1)](prime_norm_window_wheel_quarticfiniteindex.md)
on each block. Specifically, let \(F_{m,N'}\) be the
compositum of \(\mathbb Q(\zeta_m,g^{1/m})\) with
\(\mathbb Q(\zeta_{N'})\). Use it alone or with the
root field of \(f(g^{b\bmod d}Z^d)\). Require the
stated GRH for these fields, the rational field and
the separate index fields used below. The
[disjointness argument](prime_norm_window_wheel_quarticindex.md)
applies for both parities. Expand the exact gcd
indicator by \(\sum_{r'\mid W/d}\mu(r')
\mathbf1_{dr'\mid p-1}\). Set \(m=1,N'=dr'\) for
the main count. For the loss at odd \(\ell\le P\)
use \(m=\ell,N'=\operatorname{lcm}(dr',\ell^{1+e_\ell})\).
Since \(d\mid W,\ \log W<21343\) and
\(\operatorname{lcm}(d,m,N')\mid W\ell\) in the
latter case, the log root discriminants are below
\(43000<L\) by the binomial and tower bounds.
All primes in the block avoid the exceptional divisors.

As a result the reciprocal sum of the proxy has main
term \(\Delta\Pr(D\le L/K)\). For each exceptional
prime \(\ell\) the same main term calculation removes
the root count and leaves the density of the prescribed
splitting and gcd conditions. Dropping the gcd restriction
in this **unweighted main term** bounds the loss by
\[
 \frac{\Delta}{\ell\varphi(\ell^{1+e_\ell})}.
\]
The radical extension over the cyclotomic field has
degree \(\ell\) for odd prime \(\ell\) by the nonnormal
real-root argument in the general proof. The sum of
these density factors for odd primes through 8,192,
plus \(1/8192\) from summing the ordinary upper bound
\(1/(n(n-1))\) over all larger integers, is
.00017395336 rounded up. Thus all small-index losses
cost less than \(.000174\log(L_1/L_0)\).
The error per block is bounded by
\(10(1+P)38333^2 W L e^{-L/2}<e^{-68000}\),
even counting \(W\) inclusion terms for every \(d\).
The bound is uniform in the shift and survives averaging.

### Remaining factors of the index

Let \(Y=\sqrt x/L^{9/4},\ V=\sqrt x L^{3/4}\).
For the rational prime count at every \(u\ge Y\)
we may use \(\pi(u)\le1.001u/\log u\). For example,
bound primes through \(u^{.9995}\) trivially and use
\(\theta(u)\le u+\sqrt u\log^2 u\) above that cutoff,
where \(\log Y>.499L\ge89820\).

* For \(P<\ell\le Y\) bound the number of splitting
  primes by the **upper** ideal Chebyshev sum at
  \(e^{.1}x\) divided by \(L\ell(\ell-1)\). This uses
  the whole prefix, with no endpoint subtraction.
  The log root discriminant is below \(L\). The
  explicit Grenié–Molteni error after division is
  at most \(.22\sqrt x L\) for each \(\ell\).
  Since \(\pi(Y)\le2.1\sqrt x/L^{13/4}\), the total
  count is at most \(1.106x/(LP)+.47x/L^{9/4}\).
* For \(\ell>V\), bound the order by
  \(J=\lfloor1.106\sqrt x/L^{3/4}\rfloor\).
  The log absolute value of
  \(\prod_{j\le J}(g^j-1)\) is at most
  \((\log 2)J(J+3)/2<.43x/L^{3/2}\).
  Each prime in the block dividing this product
  costs at least \(L\), bounding the count by
  \(.43x/L^{5/2}\).

Pay \(4L/(Kx)\) per such prime for the weighted
reciprocal loss. Summing each decreasing power
\(L^{-s}\) by \(L_0^{-s}+10L_0^{1-s}/(s-1)\) and
counting the constant term over all 1,148,200,000
blocks gives a total below .001244. Including the
small-index cost and \(10^{-6}\) for all other
GRH count errors gives less than .0026.

For \(Y<\ell\le V\), we have \(\ell>W\).
Use the [interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on a class modulo \(W\ell\) for every admissible
unit modulo \(W\), imposing \(p\equiv1\bmod\ell\).
An integer interval starting at \(\lfloor x\rfloor\)
of length \(y=\lceil(e^{.1}-1)x\rceil+1\) covers
the block. Here \(y<.10518x,\ \log(y/(W\ell))>.38L\).
There are \(\varphi(W)\Pr(D=d)\) classes for a
given \(d\), so the count is at most
\[
 .554\frac{x\Pr(D=d)}{L(\ell-1)}.
\]
Partial summation using the prime count above gives
\[
 \sum_{Y<\ell\le V}\frac1{\ell-1}
 \le\frac{1.01(1+3\log L)}{.499L}
 <6.25\frac{\log L}{L}.
\]
The factor 1.01 allows the change from \(1/\ell\)
to \(1/(\ell-1)\). Weighting by \(4d/x\), integrating
the block costs in steps of .1, and bounding the
left-endpoint to right-endpoint ratio of
\(\log L/L^2\) by \((1+.1/L_0)^2\) gives the
coefficient
\(4(.554)(6.25)10(1+.1/L_0)^2<140\).

### Unit expectation and numerical certificate

Every boundary \(A_d=\max(L_0,Kd)\) is on the
log grid. Sum the main terms and the last loss
from \(A_d\) to \(L_1\). For \(A_d\ge L_1\) set
\(G(d)=0\), and otherwise put
\[
 G(d)=\log(L_1/A_d)
 -140d\left(\frac{1+\log A_d}{A_d}
           -\frac{1+\log L_1}{L_1}\right).
\]
This is the integral of \((1-140d\log L/L)/L\)
over the retained range. The integrand there is
nonnegative because \(140\log L_1<K\), decreases
with \(d\), and the range shrinks with \(d\).
Thus \(G\) is decreasing, and
\[
 \sum_{B<p\le e^{L_1}}q_p\ge\mathbb E G(D)-.0026 .
\]

The independent valuation law of the
[unit calculation](prime_norm_window_wheel_quarticsparseindex.md)
allows all exponents of primes in \(W_0\) to be
uncapped for a lower bound. Force the new prime
bases from \(U\) to contribute nothing. There
are at most five since \(3833^6>2^{64}\).
This event is independent of the original factors
and has probability at least \(1-5/3832\).
For each even integer \(d\) supported on the
original primes its uncapped probability is
\[
 \frac1d\prod_{\substack{\ell\mid W_0\\\ell>2,\ \ell\nmid d}}
 \frac{\ell-2}{\ell-1}.
\]
The integer replay rounds this mass including the
extra-prime allowance down at scale \(10^{24}\).
It replaces each \(d\) by \(64\lceil d/64\rceil\),
rounding the benefit down again. The logarithms
are correctly rounded at 50 decimal digits, and
one extra unit at scale \(10^{24}\) is removed
before multiplication. For example the input logs
are below 19 with absolute rounding error below
\(10^{-47}\), and their coefficients in \(G\) are
bounded by two. All integer floors and the wider
fixed precision leave more than 18 decimal digits
of slack within the extra unit.

This gives \(\mathbb E G(D)>2.1098\). An independent
floating-point sieve over multiples gave 2.109801142447
after binning and 2.240900925235 without binning.
Use only the directed lower value. The agent
independently reviewed the index condition, prime
count, block endpoints, unit law and binned
calculation. The lower bound on the strike sum is
therefore 2.1072. By the [TF17 denominator estimate](prime_norm_window_wheel_quarticfiniteindex.md)
and \(\log(1-q_p)\le-q_p\),
\[
 \mathcal C(B,T)
 \le\frac{117\,000\,000}{17\log2}\exp(.023-2.1072)
 <1\,236\,000 .
\]

### Sharpening after the binned replay

The floating pointwise calculation suggests a ceiling
close to the five-slot union threshold. As a separate
follow-up, keep all constants, uncap the same powers
and replace the bins by a directed integer calculation
at each \(d\). Reuse the 16-term positive series after
binary range reduction from the general replay. Use
\(\log L_1<18.57\), certified by 65 nonnegative Taylor
terms for the exponential. Require a lower sum above
2.24 and account for the full .0026 error. Test whether
five times the rounded-up nominal rate times the resulting
ceiling is strictly below .50. This gives sensitivity
to a faster primary or proof without assuming that five
attempts currently fit.

### Directed pointwise result

For \(A=A_d<L_1\) evaluate the same expression as
\[
 G(d)=\left(1+\frac{140d}{A}\right)\log\frac{L_1}{A}
       -140d(1+\log L_1)\frac{L_1-A}{AL_1}.
\]
The coefficient of the first logarithm is positive.
Reduce \(L_1/A\) by powers of two, then round each of
the first 16 positive terms of the log series down
at scale \(10^{24}\) as in the [general replay](prime_norm_window_wheel_quarticfiniteindex.py).
Use 18.57 for the second logarithm, since the sum
of the first 65 terms of \(\exp(18.57)\) exceeds
116,104,360. The final integer at scale \(10^{48}\)
was
\[
 2240735292177017108820390552458540745723781790404 .
\]
Thus the expectation exceeds 2.24. The same loss
and denominator allowances give
\[
 \mathcal C(B,T)
 <\frac{117\,000\,000}{17\log2}\exp(-2.2144)
 <1\,085\,000 .
\]
The last comparison uses the lower log of two and
the 65-term lower exponential at 2.2144 in rational
arithmetic. The agent separately verified the identity,
both directed exponential inequalities, the upward
rounding of the nominal probability and the union
calculation. The corresponding conditional union
ceilings before any debit are **.29669325** for
three, **.395591** for four and **.49448875** for
five attempts. These are upper bounds, with no
evidence that the best ranking can approach them.

### Price, scope and reproduction

For the [paired T4 Horner timings](prime_norm_window_wheel_quarticpair.md),
a shortest primary attempt plus setup, compilation
and handoff takes 50.93342 or 50.96169 days. Use the
[one-year calculation](prime_norm_window_wheel_quarticmargin.py)
with the per-slot build in place of the 634 fixed
builds. The fixed charge includes TF17 over the
218,911,112 raw inputs, transfers, 75 reserve days
and the 108.119-day independent wider base-six proof.
Three attempts take 338.53 or 338.61 days and four
take 389.46 or 389.57. This comparison assumes a
free ranker on 31,627,403 TF17 survivors.

Keep the .500081889 deep queue at **307,966.54
projected years** using the TF17 parity mix and
308,052.53 using the slower price across both.
It uses 2,204,178 slots including 733,270,740,295,798
primary squares and concurrent M4 screening. Its
nominal rate, deeper sieve supply and long-run
transfer of the short T4 prices remain assumptions.
No new primality label, full power or award claim.
A new ranking direction must address the dependence
of several local strikes on the same finite interval,
or use information beyond a common-wheel product.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarticwheelcap.py
~~~

Census, exploratory sum, saturation check, both
certificates and the separate paired price check
used 1.65 CPU and 1.80 wall seconds, peak RSS
44,826,624 bytes on a low-priority M4 thread.
The command reproduces the final certificate.
The clock check uses the two per-slot charge
triples from the [paired replay](prime_norm_window_wheel_quarticpaircost.py)
with the even and odd setup times separately.
No additional GPU or cloud work.
