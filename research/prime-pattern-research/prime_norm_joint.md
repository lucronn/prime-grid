# Two positive norm conditions on the same label

## Scope · 2026-12-19

Keep the [reverse two-band sampler](prime_scalar_bands.md),
the wheel \(m\), every acceptance test and the raw slope law
of the [capped reader](prime_norm_saturated.md). Write
\[
 r_3(N)=\#\{x,y>0:4x^2+3y^2=N\},\qquad
 r_6(N)=\#\{u,v>0:u^2+6v^2=N\}
\]
for integer coordinates. The interval count is the sum of
\(r_3(N_i)r_6(N_i)\) over its slots, capped at two.
The witnesses must agree on the slot. Multiplying two
interval totals would also count pairs on distinct labels.

The following bounds can replace (2) and (4) of the capped
reader for this count:
\[
 p_*=.000018,\qquad h=.000004743.
\]
The occupancy estimate is unconditional. The bound on
collisions with a prime uses the earlier Dirichlet GRH
assumption for the first prime marginal. No independence
of the two representations or of different slots is used.

## The prime contributes one

All interior labels are \(31\bmod96\). For a prime \(p\)
in this class both \((-3/p)\) and \((-6/p)\) equal one.
For \(d=3,6\) choose \(r^2=-d\bmod p\). The lattice
\(X=rY\bmod p\) has determinant \(p\). The open ellipse
\(X^2+dY^2<4p\) has area \(4\pi p/\sqrt d>4p\).
Minkowski's theorem gives a nonzero point of norm \(p,2p\)
or \(3p\). Reduction modulo three rules out \(2p\). For
\(3p\) one has \(3\mid X\) and
\[
             3(X/3)^2+(d/3)Y^2=p .
\]
This is impossible modulo three for \(d=6\), and for
\(d=3\) it gives a representation after swapping coordinates.
Neither coordinate of a norm-\(p\) point can vanish. Take
absolute values. For \(d=3\), reduction modulo eight forces
\(X\) even since \(p=7\bmod8\).

Two positive solutions of \(X^2+dY^2=p\) have slopes
\(X/Y\) equal up to sign modulo \(p\), since \(Y\) is
a unit there. Thus \(p\mid XY'\pm X'Y\) for one sign.
Cauchy gives \(|XY'\pm X'Y|\le p/\sqrt d<p\).
Only the difference can vanish, giving equal positive
slopes and equal points. Hence \(r_3(p)r_6(p)=1\).
Conversely, a composite singleton has \(r_3(N)=1\), so
the original allowance for an odd ordinary composite mark
covers it.

## Local factors and a finite harmonic estimate

Use \(D=2^{83048000}\), \(t=\log D>57550000\). Let
\(\chi_1,\chi_2,\chi_3\) be the primitive real quadratic
characters of discriminants \(-3,-24,8\) respectively. Call
a prime bad if it lies off \(m\) and is inert in either
form. Away from 2 and 3 the three signs are all positive
or exactly two are negative, since \(\chi_2=\chi_1\chi_3\).
At a bad prime the corresponding norm congruence forces
both coordinates to vanish modulo that prime. Division by
its square and repetition shows that every bad valuation
of a jointly represented label is even.

Let \(f\) indicate integers supported on bad primes, with
arbitrary powers allowed and \(f(1)=1\). Put
\[
 F(s)=\sum_{n\le e^s}\frac{f(n)}n,\quad
 B(t)=\sum_{n\le D}\frac{f^{*4}(n)}n,\qquad
 G=\sum_{\substack{d\le D\\d\ {\rm squarefree}}}
                           \frac{f(d)}{\varphi(d)} .
\]
Stars denote Dirichlet convolution. Grouping by radical gives
\(F(t)\le G\) as in the [one-form proof](prime_norm_saturated.md).
Write \(b=\chi_1*\chi_2*\chi_3\). The nonnegative correction
\(c_m\) has local series
\[
 c_{m,p}(z)=
 \begin{cases}
 (1-z)^{-3}\prod_{j=1}^3(1-\chi_j(p)z),&p\mid m,\\
 1,&p\nmid m.
 \end{cases}
\]
On the wheel each factor \((1-\chi_j(p)z)/(1-z)\)
has nonnegative coefficients. At each off-wheel bad prime
the local series for \(f^{*4}*b\) is
\((1-z)^{-3}(1-z^2)^{-2}\). At every other prime the
corrected series equals \((1-z)^{-3}\). Thus coefficientwise
\[
             f^{*4}*b*c_m\ \ge\ \mathbf1^{*3}.               \tag{1}
\]

Put \(W^4=\sum c_m(n)/n\). Relative to \((m/\varphi(m))^4\)
the factors of \(W^4\) are \(1-p^{-2}\) at 2 and 3,
\((1-p^{-1})^4\) at \(p=1,7\bmod24\), and
\((1-p^{-2})^2\) elsewhere. Retain every prime through
\(2^{21}\) and bound the remaining factors by one. The
[wheel ratio](prime_norm_budget.py) is below 28.93.
The following upward-rounded product gives \(W<15.377\).

~~~python
limit = 1 << 21
scale = 1 << 56
product = scale
seen = 0
composite = bytearray(limit + 1)
for p in range(2, limit + 1):
    if composite[p]:
        continue
    seen += 1
    for j in range(p*p, limit + 1, p):
        composite[j] = 1
    if p <= 3:
        a, b = p*p - 1, p*p
    elif p % 24 in (1, 7):
        a, b = (p-1)**4, p**4
    else:
        a, b = (p*p-1)**2, p**4
    product = (product*a + b-1) // b
assert (seen, product) == (155611, 5750327034205578)
assert 28930**4 * product < 15377**4 * scale
~~~

Character partial sums have absolute bounds \(B_j=1,4,1\)
by their periods. For \(x\ge1\),
\[
 \left|\sum_{n\le x} b(n)\right|\le48x^{2/3}.
\]
Indeed partition triples by the largest coordinate, resolving
ties in a fixed order. Fixing the other two gives an interval
sum bounded by \(2B_j\). For ordered remaining values \(i\le j'\)
one has \(i\le x^{1/3}\) and \(j'\le\sqrt{x/i}\), giving
at most \(4x^{2/3}\) pairs including the other ordering.
The harmonic tail is at most \(192x^{-1/3}\) by partial
summation. Its full sum is the product \(L\) of the three
\(L(1,\chi_j)\), by continuity from the half-line of absolute
convergence. The values in order are
\[
 \pi/(3\sqrt3),\qquad \pi/\sqrt6,\qquad
 \log(1+\sqrt2)/\sqrt2 .
\]
For the two odd characters pair opposite residues and use
the cotangent partial fractions. For the second the positive
residues are \(1,5,7,11\bmod24\). For the third integrate
\((1-x^2)/(1+x^4)\) on the unit interval. Each value
exceeds .6 and \(L<.484\).

Sum (1) harmonically up to \(e^s\) and average over
\(t-T\le s\le t,\ T=200000\). The lower side is at least
\(s^3/6\) before averaging, since the harmonic measure in
log coordinates has cumulative mass at least the length
from zero. Apply this comparison three times to the simplex.
On the upper side, after fixing the \(f^{*4}\) and \(c_m\)
arguments with product \(a\), the inner harmonic sum of
\(b\) vanishes below \(s=\log a\). Above it the error
from \(L\) is at most \(192 e^{-(s-\log a)/3}\).
Its averaged contribution is at most \(576/T\).
Enlarge the \(c_m\) sum to infinity by positivity. This gives
\[
 \frac{t^3}6\left(1-\frac{3T}{2t}\right)
          \le B(t) W^4 (L+576/T).                           \tag{2}
\]

## The fourfold cutoff

The following elementary estimate suffices for all \(s\ge0\):
\[
 A(s)=\sum_{\substack{p^a\le e^s\\ p\ {\rm bad}}}
                  \frac{\log p}{p^a},\qquad
          |A(s)-3s/4|\le C=64 .                             \tag{3}
\]
Write \(\Lambda\) for the von Mangoldt function.
The central binomial coefficient on successive dyadic scales
gives \(\psi(x)=\sum_{n\le x}\Lambda(n)\le4x\).
Indeed the increment from \(2^{j-1}\) to \(2^j\) is at
most \(2^j\log2\). Expanding \(\log(\lfloor x\rfloor!)\)
and allowing this rounding error gives
\[
 \log x-2\le P(x)=\sum_{n\le x}\Lambda(n)/n\le\log x+4.
\]
For each character the weighted sum of \(\chi_j(n)\log n/n\)
has absolute value at most \(2B_j/e\) by unimodality.
Expand \(\log n=\sum_{d\mid n}\Lambda(d)\) and replace the
inner harmonic character sum through \(x/d\) by its full
value with error at most \(2B_jd/x\). Consequently
\[
 \left|\sum_{d\le x}\chi_j(d)\Lambda(d)/d\right|
      \le (2/e+8)B_j/.6 <20B_j .
\]
Weight \(P\) by \((3-\chi_1-\chi_2-\chi_3)/4\) termwise.
The deviation from \(3s/4\) is then at most \(3+30\).
The weight counts just the odd powers of nonsplit primes
away from 2 and 3, and all powers of 2 and 3. Remove all
wheel terms at cost at most \(P(2^{27})+3<26\), since
every wheel prime is below \(2^{27}\) and higher powers
cost at most \(\sum_{n\ge2}2\log(n)/n^2<3\).
Add the missing even powers off the wheel for less than
three more. This proves (3).

Set \(I(s)=\int_0^s F(v)\,dv\). Expanding \(\log n\)
on the support of \(f\) gives
\[
 sF(s)-I(s)=\sum_{n\le e^s}\frac{f(n)}n A(s-\log n),
 \qquad (s-C)F(s)\le\tfrac74 I(s)\le(s+C)F(s).
\]
Integrate \(I'/I\ge(7/4)/(s+C)\) from
\(v=\max(s,\eta)\) to \(t\), for \(0\le s\le t\)
and \(\eta=50000\). The two inequalities at the endpoints
give
\[
 F(s)\le F(t)\frac{\eta+C}{\eta-C}
              \left(\frac{s+\eta+C}{t+C}\right)^{3/4}.
\]
Extend the right side by using the positive part of the
numerator inside the power. It dominates the cumulative
measure of \(dF\) truncated at \(t\) on the whole real
line. Replace each of the four measures in the simplex
integral for \(B(t)\) by that majorant in turn. For each
fixed choice of the other three coordinates the section is
a lower half-line. Translating by \(\eta+C\) and integrating
the four power densities gives the Dirichlet integral
\[
 B(t)\le F(t)^4\left(\frac{\eta+C}{\eta-C}\right)^4
          \frac{\Gamma(7/4)^4}{6}
          \left(\frac{t+4\eta+4C}{t+C}\right)^3 .             \tag{4}
\]
Log convexity between \(\Gamma(n+1)\) and \(\Gamma(n+2)\)
gives \(\Gamma(7/4)\le(n+1)^{3/4}\prod_{k=1}^n4k/(4k+3)
<.9192\) at \(n=1024\), checked by fourth powers.

Combining (2) and (4) with \(G\ge F(t)\) yields
\[
 \frac1G\le
 \frac{.9192\cdot15.377}{t^{3/4}}
 \left(\frac{.484+576/T}{1-3T/(2t)}\right)^{1/4}
 \frac{\eta+C}{\eta-C}
 \left(\frac{t+4\eta+4C}{t+C}\right)^{3/4}
 <.0000179852.                                               \tag{5}
\]
All factors depending on \(t\) decrease. The last inequality
uses \(t=57550000\) after raising to the fourth power.

## Square exceptions and the actual guard intervals

Let \(\mathcal P\) be the bad primes through \(D\). Use
the [same Selberg weights](prime_norm_saturated.md) on the
squarefree support of \(G\). Put
\(S(Y)=(\sum_{d\mid Y}\lambda_d)^2\), with weights zero
off that support. Its complete mean at a step coprime to
all of \(\mathcal P\) is \(1/G\), with
\(|\lambda_d|\le1\) and \(\lambda_1=1\). For
\(U=2^{40}\) an upper bound for joint occupancy is
\[
 S(Y)+
 \sum_{\substack{p\in\mathcal P,\ p\le U\\p^2\mid Y}} S(Y/p^2)
 +\sum_{\substack{p\in\mathcal P\\p>U}}[p^2\mid Y]
 +\sum_{p,q\in\mathcal P}[p^2q^2\mid Y].                     \tag{6}
\]
The final sum includes \(p=q\). A represented label with
any bad divisor in the sieve has its square as a divisor.
After removing one small square the remaining bad valuations
are still even. Thus either the second sum covers it or
another square remains. The argument only needs divisibility
of the residual integer.

In the second sum the expanded condition is
\(p^2[d,e]\mid Y\), including when \(p\) divides \(de\).
The complete mean of (6) is therefore at most
\[
 \tau=\frac{1+2^{-21}}{G}+2^{-40}+2^{-42}
                           <.000017986 .
\]
Here \(\sum_{n>V}n^{-2}\le1/V\) at integer \(V\), and
every prime through \(2^{21}\) divides \(m\). There are
fewer than \(2^{41}D^2\) terms after expansion.

For a fixed slope the raw anchor progression has step \(m\).
For a distinct pair \(i,j\), hold \(z=a+i\Delta\) fixed,
so the first label is fixed and the second has step
\(7(j-i)m\) on the actual interval of allowable slopes.
The sign is immaterial. All prime divisors of both steps are
on the wheel, since \(0<|j-i|<2^{21}\). At each guard prime
the two forbidden classes have unit coefficients in either
parameter by the [reverse assignment](prime_scalar_bands.md).
Combine coincident classes. Each compatible guard intersection
therefore costs at most \(2^{41}D^2\) in endpoint error by CRT.
Bonferroni through ten failures for (6) and nine for the
passing count, as in (1) of the capped reader, gives on any
interval of length \(T'\) with \(M\) passing positions
\[
 \sum_{\rm passing}[r_3(Y)r_6(Y)>0]
     \le\tau M +10^{-16}T'+2^{265}D^2 .                      \tag{7}
\]
Indeed fewer than \(2^{221}\) intersections occur in each
sum, and \(\tau(.22)^{10}/10!<10^{-16}\).

For \(T'=K\) one has \(M>.803K\), proving the stated
\(p_*\). For the pair bound use (3) of the capped reader,
at most \(2K\) possible first-label indices, total interval
length at most \(KR\), and \(R/D^2=2^{785}\).
With \(l=2^{21}-1,\ v=.26347593000\) the coefficient in
front of \(B-1\) for width \(B\) is at most
\[
 \tau v(1+7\cdot10^{-8})
    + l(10^{-16}+2^{266}D^2/R)/.803 <.000004743 .
\]
This leaves the sampler, prime supply, proof, independent
replay and execution allowances of the capped reader in force.
Equations (1)–(7) are bounds on occupancy and its cost in
lost prime opportunities. An exact algorithm still has to
evaluate the joint interval predicate within its acquisition
budget.
