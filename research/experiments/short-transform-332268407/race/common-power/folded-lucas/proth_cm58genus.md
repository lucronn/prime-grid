# What a perfect square-root decision would buy

For \(n=1+58S^2,\ S=2^{166096403}(3073+6i)\), even a free
answer to whether \(29\) has a square root modulo \(n\) caps the
modeled chance of success in twelve attempts at **0.5353%**.
Adding the analogous tests for \(2,-1,-2\) raises the cap to
**22.6218%**. Both bounds grant the entire collection of rejected
prime-divisor masks, which is more information than one yes/no
decision per label.

In the same model, deciding whether \(x^8=-1\bmod n\) has
a solution would cross 50% in eight attempts at the central
supply. The corresponding time allowance for the complete
selection process is **0.7802 T4 seconds per unresolved label**.
The calculation tests the value of such an oracle. Computing it
at the required cost is open. [Replay](proth_cm58genus.py)

## Which primes matter?

All prime divisors \(p\) of \(n\) split in \(K=\mathbb Q(\sqrt{-58})\),
since \(S^{-2}=-58\bmod p\). The two reduced forms of discriminant
\(-232\) are \(x^2+58y^2\) and \(2x^2+29y^2\). They give two ideal
classes. The extension
\[
          H=K(\sqrt{29})=\mathbb Q(\sqrt{-2},\sqrt{29})
\]
has absolute discriminant \((-8)(29)(-232)=232^2\) by the
biquadratic discriminant formula. Its relative discriminant is
trivial, so it is the Hilbert class field of \(K\).
There is no further unramified quadratic extension over \(H\).
Its normal closure over \(K\) would have an unramified finite
2-group as Galois group. Its abelianization would have order
at most two, so the group would be cyclic by the Burnside basis
theorem and could itself have order at most two.
The real field \(\mathbb Q(\sqrt{29})\) has class number one
by Minkowski's bound \(\sqrt{29}/2<3\) and inertness of 2.
Its unit \((5+\sqrt{29})/2\) has norm minus one, so the narrow
class number is one too.

For \(p\mid n\), quadratic reciprocity gives
\[
 (29/p)=(-2/p)=1\quad\Longleftrightarrow\quad p=1,3\bmod8 .
\]
These are exactly the principal split primes. A square root of 29
exists modulo \(n\) precisely when every prime factor satisfies
this test, since roots lift at each odd prime power. The same
holds for \(-2\). The Jacobi symbol \((29/n)\) is always \(+1\).
Requiring that \(2\) is also a square leaves just \(p=1\bmod8\).
There are only two independent signs here, since
\((29/p)=(-1/p)(2/p)\). The [earlier norm comparison](proth_diffusion_fareybridge.md)
observed primes that split in the extra radical. The decision
oracle here rejects on the complementary class.

For \(m=8,16,32,64,128,29,232,464\), consider the stronger or
alternative requirement \(p=1\bmod m\) for all \(p\mid n\).
Equivalently \(\Phi_m(x)=0\bmod n\) is soluble. The moduli are
coprime to \(n\), so modulo each prime the roots have order
exactly \(m\) and lift uniquely. For powers of two this equation
is \(x^{m/2}=-1\bmod n\). The modulus 232 requires both
\(p=1\bmod8\) and \(p=1\bmod29\).
These rational congruences differ from the higher
[CM conductor tests](proth_cm58.md), which constrain \(y\)
in \(p=x^2+58y^2\). [Conductor-depth calculation](proth_cm58depth.py)

Each requirement covers the largest prime factor as well as the
smaller ones. For the genus test use \((29/n)=1\), and for
the congruences use \(n=1\bmod m\). If every prime up to
\(\sqrt n\) dividing \(n\) passes, then at most one prime can
remain, with exponent one, and it must pass too. In particular
the decision is exact using only rejected-class primes through
\(X=2^{166096435}>\sqrt n\).

## The probability model

Use the [current list](proth_diffusion_fareyboxzeros.md) of
\(N=13\,886\,960\) unresolved labels. Set \(B=2^{24}\).
All trial primes through \(B\) and the extra primes already
checked by the [row](proth_diffusion_fareyjumprows.md) and probe
sieves are visible. They are all below \(Y=2^{33}\).
Use the [shared-unit model](proth_diffusion_fareybudget.md) on
the remaining split primes \(B<p\le X\). Independently for each
\(p\), draw a uniform nonzero \(z_p\bmod p\), shared across labels.
Strike label \(i\) when
\[
   1+58 z_p^2 s_i^2=0\bmod p,\qquad s_i=3073+6i .
\]
The strike probability is \(u_p=2/(p-1)\), or zero for \(p\mid s_i\).
A modeled winner must survive every mask. Give each survivor
an independent acceptance coin calibrated to make the marginal
win probability \(v=\lambda/N\) at every label before these masks.
At the central \(\lambda_0=1.78825\) this is feasible since
the [prior product bound](proth_diffusion_fareybridge.md)
gives \(\prod_p(1-u_p)>1.02358\cdot10^{-7}\cdot1.4008726>v\).
The bound also holds after omitting already checked primes.
We also test \(\lambda=1.5\).

An ideal oracle reports whether any rejected-class prime struck
the label. It reveals neither roots nor additional answers about
the permitted prime classes. The projected upper limits below
allow even the individual rejected-class masks. Terminal tests
return only success or failure. This is a model of factor incidence
with dependence across labels. The actual integers are fixed.

Let \(Q\) be the product of \(1-u_p\) over rejected-class primes
in the new masks. The probability \(Q_i\) of passing satisfies
\[
 Q\le Q_i\le Q B/(B-2).
\]
Only one prime above \(B\) can divide \(s_i<2^{29}\). Even given
all the rejected-class masks, every passing label has success
probability \(v/Q_i\) since the permitted masks and coins are
independent of the revealed masks. Failing labels cannot win.

## Explicit prime-class bounds

For the genus test take \(q=232\). Otherwise put
\(q=\operatorname{lcm}(232,m)\). Let \(\rho\) be the fraction
of the \(\varphi(q)/2\) split classes that the test permits.
For a set representing a fraction \(f\) of the split classes,
write \(\Theta(t)=2\sum_{p\le t,\ p\ \mathrm{in\ set}}\log p\).
For \(t\ge Y\) and all the moduli here,
\[
  |\Theta(t)-ft|\le f\delta t/\log t,\qquad \delta=\varphi(q)/840 .
\]
This follows by summing the explicit progression estimate for
\(q\le10^4\) at \(t\ge8\cdot10^9\).
[Bennett, Martin, O'Bryant and Rechnitzer, (1.10)–(1.12)](https://arxiv.org/pdf/1802.00085#page=4)

Put \(a=\log Y,\ b=\log X\). Partial summation against
\(1/(t\log t)\) gives
\[
 \sum_{\substack{Y<p\le X\\p\ \mathrm{in\ set}}}\frac2p
 \ge f\left(\log(b/a)-\frac{\delta}{a}
 -\frac{3\delta}{2a^2}+\frac{\delta}{b}-\frac{\delta}{2b^2}\right)
 \ge fJ,\qquad
 J=\log(b/a)-\delta/a-3\delta/(2a^2).
\]
The lower endpoint uses the upper estimate on \(\Theta(Y)\).
All these primes are beyond the visible sieves.
Since \(-\log(1-u_p)\ge2/p\), applying the bound first to
rejected primes and then to permitted primes yields
\[
           \frac{\lambda_0}N e^{(1-\rho)J}
           \le z=\frac{\lambda_0}{NQ}\le e^{-\rho J}.
\]
The upper estimate uses the feasibility inequality above.
Thus the central rate on a passing label lies between
\(z(1-2/B)\) and \(z\).

| All prime divisors must pass | Permitted split classes | Central chance per passed label, outward rounded | Twelve-attempt upper |
|---|---:|---:|---:|
| \(\sqrt{29}\) exists | 28/56 | 0.0288–0.0448% | 0.5353% |
| \(p=1\bmod8\) | 14/56 | 1.362–2.115% | 22.6218% |
| \(p=1\bmod16\) | 14/112 | 9.315–14.553% | |
| \(p=1\bmod32\) | 14/224 | 24.13–38.18% | |
| \(p=1\bmod64\) | 14/448 | 38.13–61.84% | |
| \(p=1\bmod128\) | 14/896 | 46.18–78.70% | |
| \(p=1\bmod29\) | 2/56 | 37.12–57.65% | |
| \(p=1\bmod232\) | 1/56 | 48.90–75.93% | |
| \(p=1\bmod464\) | 1/112 | 55.78–87.14% | |

For the first two rows the central marginal gain is below
3,473 and 164,208 respectively. The mod-16 decision exceeds
723,000 in the same comparison. Twelve independent tries would
need 5.6126% each. The finite-supply estimates below also account
for shared masks and the number of labels passing.

## Coupling and finite supply

For at most twelve fixed labels and a prime above \(Y\), the
two strike classes per label are disjoint from those of all
other labels, since \(s_i\pm s_j\) are nonzero and smaller
in magnitude than \(Y\). For \(r\) chosen labels, the distance
in total variation between this strike law and independent
strikes with the same marginals is
\[
              r u_p(1-(1-u_p)^{r-1})\le r(r-1)u_p^2 .
\]
Only singleton outcomes contribute positive differences.
Over primes above \(Y\) the sum is bounded by \(528/(Y-1)\).
Run an adaptive selector on the all-failure transcript after
revealing rejected-class masks and fixing its independent coins.
Success requires a label on this path avoiding all permitted
strikes above \(Y\). The last column of the table uses
\(1-(1-e^{-\rho J})^{12}+528/(Y-1)\). This upper bound
does not require the acceptance-coin assumption.

For the lower estimate choose any fixed order, take up to \(r\)
passing labels, and use their exact proof tests. Conditional on
the rejected masks, the coupled independent model has success
probability at least \(1-(1-v(1-2/B)/Q)^{\min(M,r)}\) for
\(M\) passes. To extend the coupling down to \(B\), each label
pair can overlap at at most two primes, one dividing the sum
and one the difference of their parameters. At an overlapping
prime the probability of any strike under either law is at most
\(12\cdot 2/B\), which bounds their total variation by comparing
their common all-clear mass. At other primes some labels can be
immune, and the same singleton bound applies to the rest. Thus
the total penalty is at most
\[
       \frac{528}{B-1}+\frac{2\cdot66\cdot12\cdot2}{B}<0.000221 .
\]

Let \(\mu=\mathbb E M\). At each prime with a shared strike class,
the joint pass probability divided by the product of the two
marginals is at most \(B/(B-2)\). At other primes it is at most one.
Consequently
\[
 \frac{\lambda_0}{z}\le\mu\le\frac{\lambda_0}{z}\frac{B}{B-2},
 \qquad \operatorname{Var}(M)\le\mu+2.4\cdot10^{-7}\mu^2 .
\]
For each \(1\le h\le r\) and rate \(w=v(1-2/B)/Q\), concavity
on the first \(h\) integers and Cauchy–Schwarz give
\[
 \Pr(\mathrm{win})\ \ge\
 \frac{1-(1-w)^h}{2h}
 \left(\mu+h-\sqrt{\operatorname{Var}(M)+(\mu-h)^2}\right)
 -0.000221 .
\]
Indeed the chord gives a factor \(\min(M,h)/h\) and
\(2\min(M,h)=M+h-|M-h|\). The replay encloses \(z\) by Arb,
covers the interval in bins of width 0.001, rounds \(w\)
and the positive linear term down, bounds the square root
from above using the worst endpoints, and takes the best
valid \(h\) in each bin. The lower bounds use exact rational
arithmetic after choosing the bins. The algorithm has a
fixed attempt limit throughout.

| Test | Central attempts | Central lower | At mean 1.5, attempts | Lower at 1.5 | Central selection seconds per label |
|---|---:|---:|---:|---:|---:|
| 16 | 8 | 50.6880% | 10 | 52.2715% | 0.7802 |
| 32 | 4 | 58.5822% | 4 | 52.1494% | 1.4427 |
| 64 | 3 | 62.6745% | 3 | 56.2777% | 1.6083 |
| 128 | 2 | 55.8235% | 3 | 59.6838% | 1.7740 |
| 29 | 3 | 62.0136% | 3 | 55.5765% | 1.6083 |
| 232 | 2 | 57.5953% | 2 | 50.8291% | 1.7740 |
| 464 | 2 | 61.1108% | 2 | 54.4473% | 1.7740 |

The time allowances use 31,536,000 seconds, 1,000 seconds of setup,
2,300,000 T4 seconds per proof and one independent replay. The
screen would have to cover every survivor within the stated
average budget. An oracle that returns actual roots or discloses
other factor information presents a different selection problem.

## Controls

At \(u=16\) use the first 256 labels surviving prime division
through 128, ending at index 367. Complete factorization gave
548 distinct prime factors. The tests using all factors and only
factors up to the square root agreed at every label. Independent
FLINT and base-three Proth tests proved 48 primes. The principal
genus test admitted 127 labels, mod 8 admitted 87, mod 16
admitted 61 and mod 232 admitted 51. At index zero,
\(2352409774781366273=2089\cdot1126093716984857\)
passes mod 232. Exhaustive enumeration at moduli 929, 45,473
and 156,833 independently checked the root equations.

The model control enumerated the shared units at \(31,37,59,67\),
grouping all 4,134,240 joint choices by strike masks. It verified
the conditional rates on 30 observable masks, including labels
immune at one prime. The final one-thread low-priority M4 replay
used 0.173363 internal CPU seconds, 0.25 elapsed and 28,573,696
peak resident bytes. Exploratory calculations were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58genus.py
~~~
