# A signed comparison for local strike records

Assume Dirichlet GRH. On the [768-segment cubic
draw](prime_norm_window_sampler_thin.md), write \(P_i\) for the
indicator of primality at a fixed address \(i\) and \(S_i\)
for its survival through \(2^{40}\). Give the observer

* the three nonconstant initial coefficients, all movement words,
  wrap decisions, independent training and coins,
* fixed leading and trailing windows of the initial intercept
  totaling at most 100,000 bits,
* all its residues at primes \(2^{20}<p\le 2^g\), and
* complete hits, including simultaneous and repeated strikes,
  through \(2^{40}\) on a local set fixed by this earlier data.

For \(g=24\) and **524,288** local addresses, any real function
\(|f|\le1\) of this information satisfies
\[
 \left|E[(P_i-\theta S_i)f]\right|<2^{-2150},\qquad
 \theta=\frac1{V_{40}\ln Y}<2.146019798\cdot10^{-7},
 \quad Y=8\cdot3^{209590327},\quad
 V_g=\prod_{p\le2^g}(1-1/p).
\]
The target can be anywhere and may also be inspected. Use the
exact same \(\theta\) for all targets, signed tests and support
sets. Thus for \(F=\sum_j a_j f_j\) with possibly different
local sets, the error is at most \(2^{-2150}\sum_j|a_j|\)
and the main term is \(\theta E[S_i F]\). The latter retains
any cancellations on the actual grid. A nonlinear operation on
the combined score needs its own representation.

The [interval replay](prime_norm_window_sampler_signedpanel.py)
gives these sufficient support limits for an error below
\(2^{-1000}\). Include the target once in the support. Each
remaining prime may even use a different set of addresses fixed
by the earlier data. The last two columns give the truncation
and tail exponents at 524,289 total addresses. Through global
TF23, the latter certify error below \(2^{-9900}\) at that size
after the endpoint guard.

| \(g\) | Global residue bits upper | Support for \(2^{-1000}\) | Level at 524,289 | Tail exponent |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 0 | 732,351 | 16,719,892 | 54,205 |
| 21 | 1,545,306 | 787,735 | 16,484,233 | 61,885 |
| 22 | 4,632,698 | 789,730 | 15,555,994 | 57,635 |
| 23 | 10,801,666 | 729,818 | 13,558,010 | 36,055 |
| 24 | 23,130,658 | 542,712 | 9,491,002 | 2,159 |
| 25 | 47,776,108 | 87,788 | — | — |

## Two reference measures with a common target

Freeze the other words and coins. The intercept \(x\) is
uniform on \([0,K)\), \(K=2^{219000000}\). Its wraps cut this
range into at most 768 intervals. Split at high-window
boundaries. Fixing the low \(l\) bits and the early residues
gives one class of step
\[
 Q=2^l\prod_{2^{20}<p\le 2^g}p
\]
inside an interval \(I\). Allow even empty residue classes.
The number of side cells is at most \(2^{10+100000+b}\)
where \(b\) is the second column of the table. These bits use
the rounded-up dyadic lengths of the early primes.

In cell \(C\) the labels have form \(A_i+mx\). With
\(m=8\cdot3^{69863450}\prod_{5\le p\le2^{20}}p\), the original
size bounds give
\[
 0\le A_i+mx-Y<mK2^{60}<Y2^{-364000}
\]
throughout the interval, including the extra upper endpoint.
Take the following measures on cells and the remaining
independent symbols, one residue at every prime in
\((2^g,2^{40}]\).

1. The ordinary comparison \(\nu\) assigns cell mass
   \(|I|/(KQ)\), and uniform symbols.
2. The prime comparison \(\nu_i\) has mass zero at a cell
   forcing the target to be a nonunit modulo \(mQ\).
   Otherwise give it mass
   \[
    \frac1{KQ V_g}\int_I\frac{du}{\ln(A_i+mu)}
   \]
   and remove the target strike residue at every remaining
   prime, using independent uniforms on the allowed symbols.

Both total masses are at most one. Under the first measure
the chance of remaining survival on an eligible cell is
\(V_{40}/V_g\). Its conditional symbol law is exactly that in
the second measure. The size bound on the integral thus gives
\(\|\nu_i-\theta S_i\nu\|_1<2^{-364000}\).

For any product of specified symbol indicators with individual
primes used at most once, the error on a cell between actual
mass and \(\nu\) is at most \(1/K\) by interval counting.
For actual prime mass and \(\nu_i\) it is at most
\(2^{-52903550}\) by the [two-endpoint cyclotomic
estimate](quadratic_line_radius_strip_grh.md) with
\(H=332192840\). Indeed the progression has modulus \(mQd\)
for the product \(d\) of specified primes. Its totient
produces exactly the common integral above and a factor
\(1/(p-1)\) for each specified prime. A forbidden assignment
has zero prime mass. As in the [local progression
comparison](prime_norm_window_sampler_local.md), both endpoints
and rounding fit within \(2^{H/2+30}\) before division by \(K\).
Retain the common integral until the signed expansion is done.

## Truncate by log product

Work separately in each comparison. Write \(D=2^g,\ a=g\ln2\),
\(z=40\ln2\), and \(n\) for the support. A hit at \(p>D\)
reveals one of at most \(n\) distinguished residues. Let \(I_p\)
be the indicator of any such hit and \(r_p\) its reference
probability. In the prime comparison omit the forbidden residue.
Use the [product bounds](quadratic_line_radius_strip_square_budget.md)
and partial summation with \(t_p=\log_2p\) to get
\[
 \sum_{p>D}\frac1p\le A=\ln\frac{z+1/(2z)}{a-1/(2a)},\qquad
 \sum t_p r_p\le M=n(1+1/D)\left(40-g+\frac{80}{2a^2-1}\right).
\]
All sums end at \(2^{40}\). For the second inequality use
\(\sum_{p\le2^t}-\ln(1-1/p)=\gamma+\ln(t\ln2)+e(t)\)
with \(|e(t)|\le1/(2a^2-1)\) on \([g,40]\). Integration
by parts costs at most 80 times this error.

Choose \(M<L<2M\) and let \(s=\ln(L/M)/40\).
For \(t(J)=\sum_{p\in J}t_p\), the polynomial
\[
 e^{-sL}\sum_{t(J)\le L+40}\prod_{p\in J}(e^{s t_p}-1)I_p
\]
majorizes the event \(\sum t_p I_p>L\). At the first crossing
the product of the hit primes has log at most \(L+40\), so
every subset of those hits occurs. The reference mean is at
most \(\delta=\exp(-(L\ln(L/M)-L+M)/40)\), by convexity on
\([0,40]\) and \(1+x\le e^x\). This bounds the tail even
after restricting to a subset of the primes.

For each transcript below this cutoff, enforce its labeled hits
exactly. On the other primes use the [centered blank
square](prime_norm_window_sampler_local.md) with subsets
\(t(J)\le L\) in place of a cardinality cutoff. The sum
\[
 R=\sum_{t(J)\le L}\prod_{p\in J}\frac{r_p-I_p}{1-r_p}
\]
has squared mean norm \(D_*=\sum_{t(J)\le L}\prod_{p\in J}
r_p/(1-r_p)\) by orthogonality, and equals \(D_*\) on a
blank list. Moreover \(D_*\prod(1-r_p)\ge1-\delta\).
Thus \((R/D_*)^2\) majorizes blanks with independent mean
at most their exact probability divided by \(1-\delta\).

For any nonnegative weights \(c_p\),
\[
 \sum_{t(J)\le L}\prod_{p\in J}c_p
 \le 2^L\prod_p(1+c_p/p)\le 2^L\exp\left(\sum_p c_p/p\right).
\]
Use \(c_p=n\) for counting all typical labeled hit lists.
For each centered factor the absolute coefficient sum in
individual residues is at most \(cn\) with \(c=(D+1)/(D-n)\).
The two copies of the blank expansion therefore give an
overall log coefficient charge at most
\[
 3L+(1+2c)nA/\ln2.
\]
The tail costs at most \(L+40+nA/\ln2\) since
\(e^{40s}-1<1\). Collapse duplicate assignments or discard
inconsistent ones. The replay enforces
\[
 10+100000+b+3L+(1+2c)nA/\ln2+100\le52903550-10000
\]
and \(113000000+b+100000+3L+40<H-34\), covering all the
moduli and both sets of endpoint errors. The support column
uses the last passing size on this increasing-cost branch
with \(\delta\le2^{-1024}\), rounding \(L\) down and capping
it at \(1.9M\) when the available level reaches \(2M\).

## Signed conclusion and checks

For either actual measure \(\mu\) and its corresponding comparison
\(\lambda\), summing the majorants over records in an event \(E\)
gives \(\mu(E)\le\lambda(E)/(1-\delta)+\delta+2^{-10000}\).
The constant assignment gives total mass difference below
\(2^{-10000}\). Apply the same upper bound to the complement
to obtain absolute event error below \(3\delta+2^{-9999}\).
Integrating superlevel events for a signed test costs at most
twice this amount. Apply it once to the prime test \(f\), once
to the ordinary test \(S_i f\), then use the common-density
comparison. This proves the displayed bounds. All errors are
averaged over the original uniform intercept, including the
side cells. A particularly rare side cell need not satisfy
these bounds conditionally.

The replay checked 160 weighted patterns, 72 threshold
crossings and 16 signed identities by exact arithmetic.
The low-priority run took .55 CPU seconds, .61 wall seconds
and 73,695,232 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_signedpanel.py
~~~
