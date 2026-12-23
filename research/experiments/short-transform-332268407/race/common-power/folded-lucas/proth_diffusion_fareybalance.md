# Trading prime divisor depth for final proofs

Suppose we could identify every [quadratic pool](proth_diffusion_fareypool.md)
label with a prime factor through \(2^K\), for \(K<u=166\,096\,403\).
Test up to \(r\) distinct unmarked labels in uniform random order,
then repeat a successful Proth proof independently. A detector of
*any* nontrivial divisor through that cutoff gives the same
decisions, since the least such divisor is prime. We need a
nonemptiness test. A zero count modulo a small integer can also
arise by cancellation.

At the [slope cutoff](proth_diffusion_fareycoset.md) \(K=u-33\)
the only composites that pass are products of two different primes
whose smaller member lies in a window at most 65 binary digits wide.
The modeled number of false passes is about \(1.36\cdot10^{-6}\)
using the central density and a continuous uniform-label recipe.
An explicit comparison allowing four times the reference incidence
gives an expected count below \(6.888\cdot10^{-6}\).
The comparison also permits substantially shorter cutoffs.

| Cutoff exponent \(K\) | Bits removed from \(u\) | Trials \(r\) | Assumed multiplier \(c\) | Success floor | Break-even \(c\), rounded down | Seconds per unresolved label |
|---:|---:|---:|---:|---:|---:|---:|
| 166,096,370 | 33 | 1 | 4 | 58.7498% | 223,591 | 1.61575 |
| 163,000,000 | 3,096,403 | 1 | 4 | 51.2921% | 4.693 | 1.61575 |
| 152,000,000 | 14,096,403 | 1 | 1 | 50.2426% | 1.028 | 1.61575 |
| 110,730,957 | 55,365,446 | 8 | 4 | 50.5308% | 4.258 | 0.64996 |
| 88,000,000 | 78,096,403 | 12 | 4 | 50.1033% | 4.047 | 0.09807 |
| 58,000,000 | 108,096,403 | 12 | 2 | 50.1847% | 2.043 | 0.09807 |
| 34,000,000 | 132,096,403 | 12 | 1 | 50.0800% | 1.009 | 0.09807 |

The floors are conditional on the prime-count and false-pass
hypotheses below. The last column is the **required** average
screening time, allowing 1,000 seconds setup and \(r+1\) proofs
at 2,300,000 seconds each in a 365-day year, using the 16,670,209
unresolved labels after the complete trial sieve through \(2^{20}\)
and the earlier thin-prime checks. All screening, selection and
retries must fit the remaining time. At \(K=34\)
million even a 1% increase above the reference false-pass rate
exceeds this guarantee. The millions of exponent bits saved
still leave an exponential direct sieve. Fast screening remains open.
[Arithmetic and controlled factorizations](proth_diffusion_fareybalance.py)

## Exact structure of a false pass

Let \(s_i=3073+6i\), \(0\le i<T=2^{26}\),
\(n_i=1+58(2^u s_i)^2\), \(M=2u+64=332\,192\,870\).
Then \(n_i<2^M\) and \(n_i=2\bmod3\). Since all prime
factors of a passing number exceed \(2^K\), their number with
multiplicity is strictly below \(M/K\). Thus \(3K\ge M\)
forces any composite pass to be a semiprime, and the nonsquare
condition forces distinct factors. For \(K=u-33\) write its
factors as \(p<q\). Then
\[
 2^{u-33}<p<2^{u+32},\qquad q<2^{u+97},\qquad q/p<2^{130}.
\]
Each prime divisor \(p\) has \(\chi(p)=1\), with
\(\chi=(-232/\cdot)\), by reducing \(n_i\) at that prime.
These are the split primes used below.

## A sharp allowance for the number of false passes

Let \(H\) count primes in the pool and \(F\) count composite passes.
Adopt the [two prime-count assumptions](proth_diffusion_fareyhash.md)
\(1.5\le\lambda=\mathbb E H\le2.2\) and
\(\mathbb E[H(H-1)]\le1.1\lambda^2\). No independence between
\(F\) and \(H\) is needed. For fixed \(h,f\) the probability of
finding a prime is zero if \(h=0\). If \(h>0\) it equals
\(1-\binom f r/\binom{f+h}r\) for \(f\ge r\), and one otherwise.
It always exceeds or equals
\[
 \max\left\{\frac{h(5-h)}6,\frac{h(7-h)}{12}\right\}-\beta_r f,
 \qquad
 \beta_r=\frac{2(2r-1)}{3(3r-2)(3r-1)}.                         \tag{1}
\]
Both polynomials are at most one for positive integer \(h\).
At \(h=1\) the larger value is \(2/3\).
For \(h\ge2\), miss probability is largest at \(h=2\).
For \(f\ge r\) the miss at \(h=1\) exceeds that at \(h=2\) by
\(r(f+1-r)/((f+1)(f+2))\le1/4\), covered by the \(1/3\) slack.
The miss probability at \(h=2\) divided by \(f\) is
\[
        \frac{(f+1-r)(f+2-r)}{f(f+1)(f+2)} .
\]
The next value is at least as large exactly when \(f\le3r-3\),
by cross multiplication, so the maximum at \(f=3r-2\) gives (1).

Taking expectations in each polynomial separately gives a floor
\[
 \max\{(4\lambda-1.1\lambda^2)/6,\ (6\lambda-1.1\lambda^2)/12\}
       -\beta_r\mathbb E F.
\]
If \(\mathbb E F\le\lambda R+e\) and \(\beta_r R\le7/120\),
the minimum of this lower estimate is
\(47/80-1.5\beta_r R-\beta_r e\).
Indeed check the endpoints \(1.5,20/11,2.2\) of the two
concave pieces. With \(e=0\) the 50% threshold is
\(R=7/(120\beta_r)\).

This threshold is sharp given just these count bounds for the
uniform strategy. Put probabilities \(33/80,21/80,26/80\)
on \(H=0,2,3\) respectively, giving exactly the two required
moments at \(\lambda=1.5\). Start with \(F=0\). Within the
\(H=2\) outcomes take unconditional mass
\((7/80)/((3r-2)\beta_r)\) and set \(F=3r-2\) on it.
This mass fits since \((3r-2)\beta_r\ge1/3\). Then
\(\mathbb E F/\lambda=7/(120\beta_r)\) and success is exactly
one half. The replay checked 4,452 hypergeometric cases and
all twelve extremal examples.

## Reference incidence and assumptions

For \(x=M/K\) in \([2,10]\), consider all unordered sets of
\(j\ge1\) distinct split primes \(p_i>2^K\), with
\(y_i=\log_2 p_i\), \(L=\sum_i y_i\) and \(L+\max_i y_i\le M\).
Use at most nine primes in the set. Define
\[
 S(K)=\sum_{\text{these sets}}\frac M{M-L}\prod_i\frac2{p_i-1}.
                                                                    \tag{2}
\]
Each squarefree composite pass determines one such set by removing
its largest prime. Conversely a set contributes a hit only when
its product divides a label and the cofactor is a prime larger
than all members. The numerical reference in (2) counts the
two possible local units per split prime, with a relative prime
density \(M/(M-L)\) for the shorter cofactor. This scale follows
heuristically by replacing the common power at each prime by an
independent uniform unit, then applying an inverse-log prime rate.
The coefficient of the polynomial is enormous relative to the
interval. Its actual residues and primality events are fixed.

Assume the aggregate expected number of **squarefree** composite
passes is at most \(c\lambda S(K)\), with the multiplier \(c\)
shown in the table. This single aggregate bound permits correlations
among all labels. For \(3K<M\) also assume the probability of a
square divisor \(p^2\) at each label for \(p>2^K\) is at most
\(2/[p(p-1)]\), as for simple root lifts among uniform units.
Then the expected number of repeated-factor passes is at most
\(2T/2^K<2^{-100}\) by a telescoping sum. Take \(e=2^{-100}\)
in this case and \(e=0\) for \(3K\ge M\). The table uses
\(R=c\) times an upper bound on (2). Its break-even column
uses the sufficient value \((7/120-\beta_r e)/(\beta_r S_{\rm upper})\).
The arithmetic bounds on (2) are unconditional.

## Explicit prime sums at the central cutoff

There are 56 reduced residue classes modulo 232 on which \(\chi=1\).
Let \(\Theta(z)=2\sum_{p\le z,\,\chi(p)=1}\log p\).
Summing the progression estimate \(z/(160\log z)\) over those
classes and doubling gives
\[
             |\Theta(z)-z|\le0.7z/\log z\qquad(z\ge8\cdot10^9).
\]
The estimate uses \(\varphi(232)=112\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

Write \(a=K\log 2\), \(\epsilon=0.7/a\) and
\(\delta=2\epsilon/a+4/(2^{60}-1)\). Suppose \(K\le U'\le A/2\)
and \(W(y)=M/(A-y)\). On \(K<y\le U'\), partial summation gives
\[
 \left|\sum_{\substack{2^K<p\le2^{U'}\\\chi(p)=1}}
  \frac{2W(\log_2 p)}{p-1} - \int_K^{U'}W(y)\frac{dy}{y}\right|
 \le \epsilon\int_K^{U'}W(y)\frac{dy}{y}+\delta W(K).             \tag{3}
\]
Indeed first use \(2/p\) and integrate
\(g(z)=W(\log_2 z)/(z\log z)\) against \(d\Theta(z)\).
It decreases on the indicated range since \(y(A-y)\)
is nondecreasing. For \(X=2^K,\ Z=2^{U'}\), the two endpoint
errors and the integrated error are bounded by
\(\epsilon(Xg(X)+Zg(Z)+\int_X^Z z|g'(z)|\,dz)\),
equal to \(\epsilon(2Xg(X)+\int_X^Z g(z)\,dz)\).
Replacing \(p\) by \(p-1\) in the denominator costs at most
\(2W(U')/2^K\le4W(K)/2^K\), covered by \(\delta\).

At \(3K\ge M\) only \(j=1\) contributes. Set \(A=M,\ U'=M/2\)
in (3). The integral is \(\log((M-K)/K)\). For \(K=u-33\)
the resulting exact numerical bounds are
\[
       7.82677841288\cdot10^{-7}<S(K)<7.82677851025\cdot10^{-7}.
\]
For a more detailed *heuristic* replace \(M\) inside this integral
by \(\log_2 n_i\) and average with uniform label weights. The replay
bounds the monotone function on 4,096 equal blocks by their endpoints,
giving \(7.59426\) to \(7.59477\) times \(10^{-7}\). Multiplying
by the central mean 1.78825 gives \(1.35804\) to \(1.35814\)
times \(10^{-6}\). This is a calculation on the continuous recipe.
The wider common bound in (2) is used for all probability floors.

## Many smaller factors and the Buchstab integral

Remove the distinctness constraint and sum over ordered tuples
with weight \(1/j!\) to upper bound (2). Fix all coordinates
except one. Its admissible interval is \(K<y\le U'\) where,
for \(A=M-\sum_{\rm other} y_i\),
\(U'=\min(A/2,A-\max_{\rm other} y_i)\), or \(A/2\) for one
coordinate. Empty intervals cost zero. Formula (3) therefore
replaces each discrete measure in turn by
\[
        (1+\epsilon)\,dy/y+\delta\,\text{unit mass at }K
\]
for an upper bound, with the closure of the domain at \(K\).
For \(M/10\le K\le M/2\) the replay verifies
\((1+\epsilon)^9<1.000001\) and total one-variable mass on
\([K,M]\) below 3. Since \(M/(M-L)\le j+1\le10\) on the domain,
all mixed terms containing at least one endpoint atom cost at
most \(10e^3\delta<10^{-12}\), using the exponential series
and the \(1/j!\) factors.

For the remaining continuous integral divide coordinates by \(K\).
Let \(I_0(x)=1\) for \(x\ge1\). For \(j\ge1\) let \(I_j(x)\)
be the integral of \(x/(x-\sum y_i)\) against \(\prod dy_i/y_i\)
over \(1\le y_1\le\ldots\le y_j,\ \sum y_i+y_j\le x\).
The ordering absorbs \(1/j!\). Integrate first at \(y_1=t\),
rescale the remaining coordinates by \(t\), and put \(v=x/t-1\).
The prefactor \(x/(x-t)\) times \(dt/t\) becomes \(-dv/v\).
This gives
\[
 I_j(x)=\int_j^{x-1} I_{j-1}(v)\frac{dv}{v},\qquad
 B(x)=\sum_{j\ge1}I_j(x)=\int_1^{x-1}(1+B(v))\frac{dv}{v}.
\]
Integrals with reversed limits here are zero. Thus \(B(x)=x\omega(x)-1\)
for the Buchstab function \(\omega\). Altogether
\[
                     S(K)\le 1.000001 B(M/K)+10^{-12}.
\]
The replay uses the sharper single integral when \(3K\ge M\).
For larger \(x\) it bounds the last integral by steps of \(2^{-15}\),
pairing the lower endpoint of the increasing numerator with the
upper endpoint of the denominator for the lower bound and reversing
them for the upper. Integer arithmetic rounds outwards at 60
fractional bits after each step. It brackets off-grid arguments
by monotonicity and checks the initial range against exact logarithms.

## Complete small controls

Use every label index 1,024 through 1,535 at each integer exponent
in two blocks. Each block has 4,096 inputs. The first contains
593 primes, the second 453. For each \(x\) count composites whose
least prime \(p\) satisfies \(p>n^{1/x}\) by exact powering.
The ratios below include all false passes. The continuous reference
uses \(x\) itself in place of the common envelope \(M/K\).

| \(x\) | Continuous \(B(x)\), rounded | \(u=12\ldots19\) count / ratio to primes | \(u=20\ldots27\) count / ratio to primes |
|---:|---:|---:|---:|
| 2.05 | 0.04879 | 30 / 0.05059 | 21 / 0.04636 |
| 2.50 | 0.40547 | 233 / 0.39292 | 180 / 0.39735 |
| 3.00 | 0.69315 | 397 / 0.66948 | 299 / 0.66004 |
| 3.75 | 1.10426–1.10429 | 606 / 1.02192 | 492 / 1.08609 |
| 5.75 | 2.22836–2.22843 | 1,253 / 2.11298 | 1,028 / 2.26932 |
| 9.75 | 4.47416–4.47430 | 2,452 / 4.13491 | 2,073 / 4.57616 |

FLINT factored each number. The replay multiplied the factors back,
tested primality of every reported factor and verified the strict
multiplicity bound at each cutoff. It also checked the \(x=9.75\)
decisions independently by gcd with a primorial through the exact
integer root. Eight composite passes in the first block at this
cutoff had repeated factors. All other cells had zero repeated
passes. The second block's 9.75 ratio exceeds the continuous
estimate by about 2.3%, already larger than the 0.9% margin of
the \(K=34\) million plan. These controls test the comparison on
small integers and leave target-scale incidence unresolved.

The low-priority single-thread M4 replay used 0.1182 CPU seconds
for the bounds and 11.072 for factorizations and controls,
15.62 seconds elapsed, with 88,375,296 peak resident bytes.
The full factorization run exceeded its initial few-second
estimate. Updating the timing column after the trial sieve took
another 0.0722 CPU seconds for the bounds. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareybalance.py
~~~
