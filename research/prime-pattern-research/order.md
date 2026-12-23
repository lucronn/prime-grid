# How far can power and Lucas order screens reach?

## Protocol · 2026-12-16

Use the [same progression experiment](probe.md) with \(m=166096404\),
\(D=2^m\), \(N=Dk\pm1\) and odd \(m\)-bit \(k\). Grant trial
division through \(2^{84}\) for free. Fix a generic transcript
and a primitive progression of at least \(2^n\) candidates with
\(262144\le n\le m-2\). Allow the same mixtures and observations
as before. Count any prime reached by an exceptional branch among
at most \(2^{40}\) screened proposals.

Test the hypothesis that restricting a modular probe to detecting
orders makes even **10×** fewer full tests impossible in a fixed
component. The competing possibility is that very long chains and
many second-stage factors defeat a bound based on the sizes of
individual tested integers. Cover rational powers and Lucas traces,
including cleared rational parameters, equality collisions and
products of tests. Require an order-killing exponent for each
potential hit after specializing \(k=\mp1/D\). Give the lcm of
the exponents up to \(2^{32}\) bits of logarithmic size, the
individual exponents up to \(n-100000\) bits of logarithmic size,
and the bases and auxiliary integer factors total log budget
\(U=2^{72}\), counting a base once per exponent. Check also a
common first stage and stage-two primes through 1,201,276,440.

Bound the reciprocal mass of detectable primes in each dyadic
band by both order equations and the progressions \(jr\pm1\).
Interpolate at \(1/16\), initially cutting off at 600 bits.
Try exponents \(1/12,1/20,1/24,1/32\) and smaller cutoffs if
the bounds permit. Sum by an Euler product, then use joint
inclusion and exclusion for survival and a hit. Evaluate actual
prime-fraction ceilings and the conditional costs of 50% odds
with complete proof and an independent replay. A valid negative
result requires a finite inequality at the target sizes.

For identity and cost controls exhaust both signs at \(m=10,12,15\).
Use all odd \(m\)-bit multipliers. Sieve through 17 and compare
uniform yield on all survivors with extensions through 97 and 997.
Test gcds from the following bases at \(L=\operatorname{lcm}(1,\ldots,11)\)
and \(13L\), in that order.

* Powers with bases \(2,(k+1)/(k-2)\), target 1.
* Lucas traces with parameters \(3,(k+3)/(k-4)\), target 2.

Check denominators. Stop a candidate at the first proper gcd.
Keep full zeros eligible for subsequent tests. Validate every
probe by a second calculation after substitution. Compare the
stage-one and combined survivor counts, require complete prime
retention, and include all costs through proof replay. Compute
labels by exhaustive trial division and check them against strong
composite witnesses or Proth and Lucas certificates. For the
same bases check orders independently at every odd prime through
4,096 and verify both dyadic estimates. Include degenerate cases,
split and nonsplit roots and signed or collision tests. These are
exhaustive arithmetic checks. No fitted score or holdout is used.

### Refinement after the initial divisor bound

The dyadic estimate gave 7.321× at 600 bits and 6.233× at 488.
Now integrate the cumulative count instead of summing bands.
Use the [progression prime bound](probe.md) for smaller orders
and the unrestricted progression count for the larger ones.
Try to get below 5× for a shared lcm and below 10× for
\(2^{40}\) **arbitrary** order exponents with just the individual
length limit. The latter condition gives \(\log_2 E<2^{68}\).
Use respective cutoff and interpolation pairs \((380,1/17)\)
and \((764,1/34)\). These are analytic optimizations of a
universal bound and do not use empirical labels.

## Result

Within each covered primitive progression, the maximum reduction
in full tests is **4.928×** if the distinct prime support of the
exponent lcm has at most \(2^{32}\) bits of logarithmic size.
For up to \(2^{40}\) arbitrary base and exponent pairs satisfying
the individual limits, the reduction is below **9.889×**.
These are finite ceilings on uniform screening after the common
84-bit sieve, even when the screen is free.

| Other information given to the score | Free bits \(n\) | Twelve-test cap, shared support | Twelve-test cap, arbitrary exponents |
| --- | ---: | ---: | ---: |
| All except one contiguous 32 KiB block | 262,144 | 6.629% | 13.267% |
| All except one contiguous 128 KiB block | 1,048,576 | 1.657% | 3.317% |
| A million adaptive 160-bit Jacobi queries | 6,096,402 | 0.285% | 0.571% |
| Order screens alone | 166,096,402 | 0.01046% | 0.02094% |

The table bounds the **true** prime fraction by counting and uses
the union bound. It grants the twelve complete tests or proofs
and one replay of the 26.11-day parity scenario. Arbitrary scores
may choose their favorite covered transcript, with uniform draws
within it. Nonprimitive components contain only composites.

### From a generic path to a set of prime divisors

Use the [transcript convention](probe.md) with fixed external data
and coins. After specialization let \(a/b\) be a parameter with
\(b\ne0\) and \(H=\max(|a|,|b|)\). A nonzero rational base
uses \(x=a/b\). For a trace, \(x,x^{-1}\) are the roots of
\(Z^2-(a/b)Z+1\) and \(V_i=x^i+x^{-i}\). Define the two kinds
of annihilator
\[
 A_i=a^i-b^i,\qquad A_i=b^i(V_i-2).
\]
The second is integral by the recurrence. Both roots of
\(Z^2-aZ+b^2\) have complex absolute value at most \(H\),
by the real quadratic formula or the conjugate product. Thus
\(|A_i|\le4H^i\). Charge \(2+\lceil\log_2 H\rceil\) per
parameter and positive order-killing exponent. Also charge the
logarithms of all auxiliary nonzero integer factors, including
cleared denominators or any coefficients tested separately.
The combined budget is \(U=2^{72}\). For example a trillion
pairs with \(2^{30}\)-bit numerator and denominator fit even
including a separate gcd with each coefficient.

An equality \(x^e=1\) or \(V_e=2\) modulo an odd prime \(q\)
gives \(x^e=1\), since \((x^e-1)^2=0\) in a field in the
trace case. Targets \(-1\) for the power or \(-2,0\) for
the trace use \(2e,2e,4e\), respectively. A same-parameter
collision \(V_i=V_j\) uses \(|i-j|\) or \(i+j\) by factoring
the difference, omitting identities. Products are covered by
charging their constituents. Count the positive exponents after
these reductions, including any intermediate tests.

Handle zeros and torsion before forming a product. Rational
torsion gives \(x=\pm1\). A rational trace of a root of unity
is an algebraic integer of absolute value at most two, hence
one of \(-2,-1,0,1,2\). These sequences give identities or
differences of absolute value at most four before clearing
denominators. Zero as a rational power base is equally direct.
All other annihilators are nonzero over the integers. Repeated
roots after reduction modulo \(q\) are \(1\) or \(-1\), with
orders 1 or 2. For other trace roots Frobenius fixes or exchanges
the two roots, so the order \(r\) divides \(q-1\) or \(q+1\).
For rational units it divides \(q-1\).

Let \(E\) be the lcm of the order-killing exponents and \(A\)
the product of their nonzero annihilators and the charged
auxiliary integers. Every candidate coprime to \(A\) follows the
generic transcript. The product may overcount deviations.
Each \(\log_2 e\le n-100000\), so
\[
 \log_2|A|\le 2^{n-100000} U=2^{n-99928}.
\]
An exceptional prime input divides \(A\) and costs more than
\(2m-1\) bits in this budget. Trial survival exceeds \(1/64\)
in each primitive progression. Thus the chance of any exceptional
prime in \(2^{40}\) independent screened proposals is below
\(2^{-99910}\), including adaptive selection as in the earlier
transcript proof. A numerical branch on a residue, a chosen
divisor of \(A\), or an exponent derived from hidden bits needs
a different argument.

For the shared case \(\log_2\operatorname{rad} E\le2^{32}\).
For example the lcm through \(B_1=2500000\), multiplied separately
by each prime between \(B_1\) and \(B_2=1201276440\), has joint
lcm dividing the lcm through \(B_2\). The dyadic bound on
\(\psi\) in [probe.md](probe.md) gives
\(\log_2\operatorname{lcm}(1,\ldots,B)\le 2B+\lceil\log_2 B\rceil\)
for the two endpoints. This gives 2,402,552,911 bits jointly and
at most 5,000,053 individually, leaving room for a factor four
in the last two rows of the table. The first two rows require
shorter individual exponents. For arbitrary exponents use
\(\log_2 E\le2^{40}(m-2-100000)<2^{68}\).

### Initial estimate

Write \(X=2^b\) and bound the sum \(\Lambda\) of \(1/q\) over
distinct hit primes \(q>X\). Auxiliary factors cost at most
\(U/(bX)\). For a fixed \(r\mid E\), every order-\(r\) hit
divides the corresponding \(A_r\). The product over all bases
has log size at most \(rU\). In the band \(2^t<q<2^{t+1}\)
this bounds the reciprocal sum by \(rU/(t2^t)\). Independently,
write \(q=jr\pm1\). For each sign, with first eligible \(j=J\),
all indices in this band are less than \(2J\), hence the sum
over both signs is at most \((2+2^{-t})/r\).

For \(0<\alpha=1/d<1/4\) put
\(s=1-2\alpha,\ \sigma=\sum_{r\mid E}r^{-s}\). Bound a minimum
by the product of powers \(\alpha,1-\alpha\) of the two bounds.
Summing the geometric series from \(t=b\) gives
\[
 \Lambda\le \frac U{bX}+
 \frac{2.001^{1-\alpha}\sigma}{1-2^{-\alpha}}
        \left(\frac U{bX}\right)^\alpha .
\]
At \(d=16\) the initial Euler calculation gives
\(\sigma<98285\) and the 600- and 488-bit estimates in the protocol.

### A cumulative count using primality of the factors

For \(y\ge X\), split the count of hit primes \(X<q\le y\) at
\(r=y/2^h\). For larger orders the count is at most
\[
 \sum_{r\mid E,\ r>y/2^h}2.001y/r
 \le 2.001y\sigma (2^h/y)^{2\alpha}.
\]
Integrate against \(dy/y^2\) from \(X\) to infinity to count
reciprocal mass. This part costs at most
\[
 L=\frac{2.001\sigma}{2\alpha}\,2^{2\alpha(h-b)} .
\]

For smaller orders use the [Gram bound for primes in a
progression](probe.md) with \(j=1,\ldots,\lfloor y/r\rfloor+1\)
in \(q=jr\pm1\). The length is at least \(2^h\) and at most
\((1+2^{-h})y/r\). Take \(z^2=2^{h-14}\). All counted primes
exceed \(z\), and the proof there gives raw fraction at most
\((1+(1+\log z^2)2^{-14})r/(\varphi(r)\log z)\). Both signs
together thus cost at most \(cy/\varphi(r)\) where
\[
 c=\frac{4.001(1+(1+(h-14)\log 2)2^{-14})}
           {(h-14)\log 2}.
\]
Also the count at this order never exceeds \(rU/b\). Extend
the integral of the minimum of the two bounds to all \(y\ge X\)
for each \(r\). With \(v=rU\varphi(r)/(bcX)\) this gives
\(cg(v)/\varphi(r)\), where \(g(v)=v\) up to 1 and
\(g(v)=1+\log v\) thereafter. Maximizing \(g(v)/v^\alpha\)
gives \(d\exp(-1+1/d)\). Hence this part costs at most
\[
 S=d e^{-1+1/d} c^{1-\alpha}\left(\frac U{bX}\right)^\alpha
 \sum_{r\mid E}r^{-s}(r/\varphi(r))^{1-\alpha}.
\]
The two integrations partition the count at each \(y\), so
\(\Lambda\le L+S+U/(bX)\).

### Computing the divisor sums

For \(\log_2\operatorname{rad} E\le 2^a\), take
\(Y=(2^{a/2}+a)^2\), \(a=32,68\). The central-binomial
lower bound in [probe.md](probe.md) gives
\(\sum_{p\le Y}\log_2 p\ge Y-\log_2(Y+1)-\sqrt Y\log_2 Y>2^a\).
Replacing the distinct primes by the smallest possible primes
and extending exponents to infinity gives
\(\sigma\le\prod_{p\le Y}(1-p^{-s})^{-1}\). For the weighted
sum in \(S\), the factor at each prime grows by at most
\(1+p^{-s}/(p-1)\). At \(s\ge7/8\) the product of these
increases is below 2.15. Multiply through 256 and bound the
log tail by \((257/256)(8/7)256^{-7/8}\).

Use the functions \(J(x)=\sum_{p^j\le x}\log(p)/p^j\) and
\(F(x)=\sum_{p^j\le x}1/(jp^j)\) from the same derivation.
Write \(T=\log Y,\ \theta=2\alpha,\ z=\theta T\).
Let \(C\) bound \(J(Y)-T\) above. The initial calculation
uses 0.41. The lower bound \(J(x)-\log x\ge-1\) holds all
the way down to 1 by the factorial integral. Therefore
\[
 \log\prod_{p\le Y}(1-p^{-s})^{-1}
 \le \log T+\gamma+\sum_{j\ge1}\frac{z^j}{j\,j!}
       +(1+C)\frac{e^z}{T}-\theta+\frac3{1024}.
\]
Indeed \(F(Y)\le\log T+\gamma+(1+C)/T\) by partial summation.
Changing the exponent from 1 to \(s\) on prime powers through
\(Y\) adds the integral of \(f(v)=(e^{\theta v}-1)/v\)
against \(dJ(e^v)\) on \([0,T]\). Integrating against \(dv\)
gives the series. Since \(f\) increases, the remainder is
at most \(Cf(T)+f(T)-f(0)\), with \(f(0)=\theta\).
For omitted powers \(p^j>Y\) we have \(j\ge2\). Use a geometric
tail per prime below \(\sqrt Y\) and integrate \(x^{-2s}\) above
it. The total is at most
\((1+1/(2s-1))Y^{1/2-s}/(2(1-2^{-s}))<3/1024\)
for \(s\ge5/6\).

For the refinement use \(C=0.11\) at the two endpoints.
The 30-periodic function
\[
 w(v)=\lfloor v\rfloor-\lfloor v/2\rfloor-\lfloor v/3\rfloor
      -\lfloor v/5\rfloor+\lfloor v/30\rfloor
\]
takes values 0 and 1 and equals 1 on \([1,6)\).
Thus \(\psi(x)-\psi(x/6)\le\sum_{p^j\le x}\log(p)w(x/p^j)\).
Expanding into five log factorials bounds this by
\[
 x\left(\tfrac7{15}\log2+\tfrac3{10}\log3+\tfrac16\log5\right)
       +5(1+\log Y)
\]
for \(1\le x\le Y\). Each factorial at \(u\) differs in log
from \(u\log u-u\) by at most \(1+\log Y\) by integration.
Iterate from \(Y\) to below 1 and use
\(YJ(Y)\le\log(Y!)+\psi(Y)\). The [rational calculator](order.py)
checks the constants, bounds series tails geometrically and
rounds the fractional powers up by integer bisection.

| \(a\) | \(b\) | \(d\) | \(h\) | Euler bound | \(S\) bound | \(L\) bound | \(\Lambda\) bound |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 380 | 17 | 152 | 30,707 | 0.055035 | 0.004398 | 0.059432 |
| 68 | 764 | 34 | 264 | 117,528 | 0.052108 | 0.005598 | 0.057705 |

### Conditioning on the trial sieve

Let \(P_t(b)\) be the product over odd primes through \(X\)
omitting primes of the progression step \(t\). Count the
fraction avoiding **all** these primes by Bonferroni at orders
62 and 63. For each additional hit prime \(q>X,\ q\nmid t\)
apply the same upper weight jointly with \(q\mid N\).
The independent main term is then \(P_t(b)/q\), since the
congruences have coprime moduli. The reciprocal sum through \(X\)
is below 7 and \(P_t(b)^{-1}<640\) by the earlier product estimate
for \(84\le b\le1024\). The truncation error is bounded by
\(7^{63}/63!\) for the first estimate and that quantity divided
by \(q\) for the joint estimate. Each intersection costs at
most \(2^{-n}\) in endpoint error. Unique subset products give
at most \(2^{63b}\) terms for each prime and the base estimate.
There are at most \(2^{n-99928}\) extra primes by the product
size. The total relative error is below \(\epsilon=2^{-80}\).

Consequently a fraction at least \(P_t(b)(1-\Lambda-\epsilon)\)
follows the generic transcript and passes the sieve. This
exceeds \(1/512\) in both cases, leaving over \(2^{n-9}\)
inputs per primitive progression. The yield gain is at most
\[
 \frac{(1+\epsilon)(b/84)
       \exp(1.41/(84\log 2)+3\cdot2^{-42})}
      {1-\Lambda-\epsilon}.
\]
For the absolute prime-fraction table use the raw Gram bound
from [probe.md](probe.md) divided by this survival floor. As
there, primes of \(t\) cancel through the cutoff and cost
less than \(2^{-72}\) in the logarithm beyond it. Each
published bound allows for the rare prime branch.

## Costs and controls

Using only the order screens, even disjoint successes need at
least 57,368 or 28,664 full tests respectively to reach 50%,
over 4,101 or 2,049 T4-years with one replay at parity.
The ordinary independent scenario starts at \(e^\gamma84/(2m)\)
per survivor. Giving the screens the entire calculated reduction
for free leaves 312,337 or 155,636 tests and one replay,
about 22,328 or 11,126 T4-years. The current projection stays
at 1,539,058 tests and one replay, about 110,020 T4-years
before overhead.

For scale, \(\binom{2500000}{1250000}\) divides the first-stage
lcm and gives log size greater than 2,499,978. A conventional
addition chain starting at 1 requires at least 2,499,979 steps.
At the historical 6.6899224 ms per square that is 4.65 hours
per input or 815.66 T4-years across the ordinary median if paid
on every input. Actual costs for the two signs, gcds, early
exits, data preparation, TF84, witness finding, restarts and
independent replay have yet to be measured at target size.

Run [python3 -B order.py](order.py) and
[python3 -B order_check.py](order_check.py). The labels cover
each small interval completely.

| \(m\) and sign | Inputs | After 17 | Primes | Stage 1 | Both stages | After 97 | After 997 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 plus | 256 | 94 | 33 | 54 | 51 | 65 | 33 |
| 10 minus | 256 | 94 | 41 | 58 | 52 | 64 | 41 |
| 12 plus | 1,024 | 371 | 127 | 217 | 197 | 257 | 166 |
| 12 minus | 1,024 | 370 | 123 | 230 | 207 | 249 | 162 |
| 15 plus | 8,192 | 2,957 | 799 | 1,687 | 1,563 | 1,967 | 1,333 |
| 15 minus | 8,192 | 2,958 | 762 | 1,702 | 1,578 | 1,958 | 1,306 |

All methods kept all 1,885 primes. The uniform yield gains for
the two stages were 1.73354× and 1.87610×, against 1.50088×
and 2.25058× for the trial extensions. The 51,492 gcds agreed
with cleared powers and matrix traces, including 12 full zeros.
Both mass estimates passed on 10,139 order bands. The 13,475
unit cases included 3,327 split, 3,389 nonsplit and 27 repeated
trace roots, plus 6,732 rational powers. All 60 torsion and
37 nonunit controls were accounted for.

The common sieve, stage one, both stages and the two deeper
sieves took 0.0418, 0.0632, 0.0851, 0.0427 and 0.0533 seconds
respectively including generation, tests, proofs and replay.
Identical candidate tests were timed once and charged to each
method that used them. Separate trial labels, gcd comparison
and order controls took 0.0068, 0.0993 and 0.1852 seconds.
Apple M4, Python 3.14.6, 0.53 seconds wall, 0.50 seconds CPU
and at most 25 MiB peak RSS for the two scripts. Timings are
single-run controls. Independent high-precision evaluation and
proof review confirmed both finite bounds.
