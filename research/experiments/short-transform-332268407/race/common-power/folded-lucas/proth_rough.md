# How many composites can escape a shallow Proth screen?

At depth seven the model gives **0.170 exceptional composites** across
7,825,962 candidates, about 94% of them semiprimes. At depth one
it gives 3,540. These are expected counts for the [random prime twist](proth_twist.md)
after removing a special family. A composite is exceptional when
**every prime factor of odd multiplicity** is 1 modulo \(2^{h+1}\).
Such a composite admits a perfect hidden-sign predictor. The weaker
twist using just 1 and 3 has a different exception condition.

The screen's character bound on the other composites uses GRH. The
frequency estimates here additionally assume a random model of the
factorizations. The arithmetic of this thin progression could change
those estimates. [Replay and model](proth_rough.py)

## Which candidates enter

Write \(v=1+6j,\ k=5^{24}v,\ n=1+k2^m\), where \(m=332192752\)
and \(0\le j<2^{27}\). The [original pool](../pool.json) requires
\(v\mid\operatorname{lcm}(1,\ldots,2^{20})\). It allows powers of 5
up to \(5^8\). The [first extension](../aggregate-collision/result.json)
removed 311,522 distinct positions and the [joint extension](paired_band.md)
removed another 559,799. The replay reconstructs the Proth masks and
checks their archived SHA-256 hashes at all three cutoffs.

| Trial cutoff | Survivors | Square \(v\) | Fourth powers among squares | Modeled primes after omitting squares | Depth-one exceptions after omission |
| ---: | ---: | ---: | ---: | ---: | ---: |
| \(2^{27}\) | 8,697,880 | 662 | 5 | 1.259028 | 3,732.64 |
| \(2^{28}\) | 8,386,358 | 642 | 5 | 1.258895 | 3,664.97 |
| \(2^{30}\) | 7,826,559 | 597 | 5 | 1.258781 | 3,540.34 |

If \(v=w^D\) for \(D=2,4,8\), then
\(n=1+(5^{24/D}w2^{m/D})^D\). The base has order \(2D\) at **every**
prime divisor. Hence all 597 square multipliers would automatically
meet the depth-one condition and five would also meet the depth-two
condition. There are no surviving eighth powers. Omitting these 597
inputs sacrifices any primes among them. At the common rough-number
rate the expected loss would be 0.000096 primes. The family has its
own arithmetic, so this last estimate is particularly uncertain.
[Order identity](lifts.md)

The calculation below uses the remaining \(N=7,825,962\) inputs.
Exactly 1,781,120 of them have \(5\mid v\). For example \(j=69\)
gives \(v=415\). Since \(5^{24}\) is a square, the test for square
\(k\) is exactly the test for square \(v\). Also
\(m=2^4\cdot151\cdot359\cdot383\), and \(1<k<2^{86}\),
so \(k2^m\) cannot be an odd perfect power of exponent greater than one.

## Conditioning on the product

Set \(Y=2^{30}\), \(u=\log n/\log Y\), and
\(\alpha=1/\varphi(2^{h+1})=2^{-h}\). Model a squarefree survivor
with \(r\) factors by uniform odd residue classes for its factors
modulo \(2^{h+1}\), conditional on their product being one.
The first \(r-1\) classes are independent, and the last is forced.
The conditional chance of all ones is therefore \(\alpha^{r-1}\).
For a semiprime, a single factor in the right class suffices.
Every prime automatically qualifies.

For factor sizes use the density \(dq/\log q\) for primes above \(Y\).
With \(x_i=\log q_i/\log Y\), the factors in this density multiply
to \(Y^{\sum x_i}\prod_i dx_i/x_i\). Condition on \(\sum x_i=u\)
and divide by \(r!\) for ordering. Writing
\(g(x)=\mathbf1_{x\ge1}/x\), the relative \(r\)-factor weight is
\(g^{*r}(u)/r!\), where the star denotes convolution.
Use the same size law after imposing the residue conditions. This
assumes the residual arithmetic of the smooth multiplier and the much
higher congruence \(n\equiv1\bmod 2^m\) gives no extra bias at the
depths studied.

Define
\[
 f_\alpha(u)=\sum_{r\ge1}\frac{\alpha^{r-1}}{r!}g^{*r}(u),
 \qquad H_\alpha(x)=1+\alpha\int_0^x f_\alpha(v)\,dv .
\]
Multiplication of a convolution by \(u\) distributes over its \(r\)
coordinates. Since \(xg(x)=\mathbf1_{x\ge1}\), this gives
\(u f_\alpha(u)=H_\alpha(u-1)\) for \(u\ge1\).
The normalizer is \(H_1(u-1)\). In this continuous model the prime
probability is \(1/H_1(u-1)\) and the composite exception probability
is \((H_\alpha(u-1)-1)/H_1(u-1)\).

### Finite-size check

For \(x>1\), \(H_\alpha'(x)=\alpha H_\alpha(x-1)/x\).
For \(0<\alpha\le1\) the ratio \(R(x)=H_\alpha(x)/x^\alpha\)
decreases. Its limit is \(C_\alpha=e^{-\gamma\alpha}/\Gamma(1+\alpha)\).
Indeed the Laplace transform of \(H_\alpha\) is
\[
 \frac1s\exp\left(\alpha\int_s^\infty e^{-v}\frac{dv}{v}\right).
\]
The integral is \(-\gamma-\log s+O(s)\) as \(s\downarrow0\).
Multiplying by \(s^{1+\alpha}\) and changing variables to \(v=sx\)
gives the limit of \(R\) times \(\Gamma(1+\alpha)\) by dominated
convergence, using \(H_\alpha(x)\le\max(1,x^\alpha)\).

The logarithmic derivative satisfies
\[
 0\le-(\log R)'(x)
 =\frac{\alpha}{x}\left(1-\frac{H_\alpha(x-1)}{H_\alpha(x)}\right)
 \le\frac{\alpha^2}{x}\log\frac{x}{x-1}
 \le\frac{\alpha^2}{x(x-1)} .
\]
The first upper bound follows by integrating
\((\log H_\alpha)'\le\alpha/x\) and using \(1-e^{-v}\le v\).
Integration to infinity gives
\[
 C_\alpha x^\alpha\le H_\alpha(x)\le
 C_\alpha x^\alpha\left(\frac{x}{x-1}\right)^{\alpha^2}.
\]
At \(u=332192833/30\) the replay evaluates this bracket at \(x=u-1\).
For all ten depths its endpoints give counts within 0.0006 of the
leading calculations below. This measures the integral approximation
only. The progression model has a separate uncertainty.

## Expected stages

The leading prime count and nested composite means are
\[
 \lambda=N e^\gamma/u,\qquad
 E_h=\lambda\left(\frac{\exp(\alpha(\log u-\gamma))}
                           {\Gamma(1+\alpha)}-1\right).
\]
The [common prime-density model](coherent_band.md) gives
\(\lambda=1.2587814\) and, with independent prime indicators, a
71.6000% chance of at least one prime somewhere in the retained list.
Using the two bit-size bounds 332,192,813 and 332,192,839 in place of
332,192,833 changes each \(E_h\) by less than 0.0002.

An exception at depth \(h+1\) is always an exception at depth \(h\).
Use \(E_h-E_{h+1}\) for the disjoint group newly covered by the next
depth. The first group of covered composites has mean
\(N-\lambda-E_1\). These groups concern which composites can sustain
the Jacobi signal. A finite statistical test also needs to account for
noise, rejected primes and the cost of generating each label.

| Depth \(h\) | Exceptional composites \(E_h\) | Semiprimes within \(E_h\) | Newly covered at \(h+1\) |
| ---: | ---: | ---: | ---: |
| 1 | 3,540.338 | 10.209 | 3,472.250 |
| 2 | 68.0880 | 5.1044 | 59.9014 |
| 3 | 8.1865 | 2.5522 | 5.9870 |
| 4 | 2.1995 | 1.2761 | 1.3703 |
| 5 | 0.8293 | 0.6380 | 0.4665 |
| 6 | 0.3628 | 0.3190 | 0.1928 |
| 7 | 0.1700 | 0.1595 | 0.0877 |
| 8 | 0.08232 | 0.07976 | 0.04181 |
| 9 | 0.04051 | 0.03988 | 0.02042 |
| 10 | 0.02010 | 0.01994 | 0.01009 |

The two-factor weight relative to a prime is exactly \(\log(u-1)\),
so the semiprime column uses \(\lambda\alpha\log(u-1)\). Conditional
on two factors, the probability that the smaller one is at most
\(Y^v\) for \(1\le v\le u/2\) is
\[
  1+\frac{\log(v/(u-v))}{\log(u-1)}.
\]
The median smaller factor has about **99,799 bits**. Only 4.67%
would be at most 64 bits and 8.94% at most 128 bits in this model.

As a sensitivity check, multiply the assumed conditional probability
per extra factor by 0.9 or 1.1. \(E_1\) moves to 1,620 or 7,718,
\(E_4\) to 1.87 or 2.57, and \(E_7\) to 0.152 or 0.188.
These scenarios vary one assumption at a time and provide no
confidence interval.

## Repeated factors

These nonsquare inputs are \(2\bmod3\). They cannot be prime powers.
For \(n=q^e\) with odd \(e>1\), \((q^e-1)/(q-1)\) is odd, forcing
\(2^m\mid q-1\) even though \(q<2^m\). Repeated factors in a number
with several prime divisors remain possible. For instance an even
multiplicity can hide a prime outside the required class.

Under the additional local model \(\Pr(q^2\mid n)\le1/q^2\) among
survivors for each \(q>Y\), the expected number of positions with
**any** repeated factor is at most \(4N/(30\cdot2^{30})<0.000972\).
For \(x=2^jY\), every prime in \((x,2x]\) divides \(\binom{2x}{x}\),
so there are at most \(2x\log2/\log x\) such primes. Sum their
reciprocal squares over these dyadic intervals and apply the union
bound. The assumed local probabilities on the actual progression
remain unproved.

## Empirical controls

The [archived 29- and 30-bit factors](paired_band.u32le) give 579,469
records across the 559,799 excluded positions. Of these records,
4,480 had \(q\equiv1\bmod256\), versus 4,527 under uniform classes.
At depth ten there were 556 versus 566. This checks the local residue
assumption only on the removed band. The final survivors have larger
least factors.

For two small progressions use \(n=1+25v2^m\), \(v=6j+1\),
\(0\le j<2^{16}\), \(v\mid\operatorname{lcm}(1,\ldots,4096)\).
Omit square \(v\) and any \(25v\) that is a perfect power with odd
prime exponent dividing \(m\). The replay fully factors 32,409 inputs
at \(m=24\) and 32,411 at \(m=28\). Each cutoff below gives \(u<4\).
None of the retained examples had a repeated factor. The three relative
weights through this range are
\[
 1,\qquad \log(u-1)\ \ (u>2),\qquad
 \int_2^{u-1}\frac{\log(x-1)}{x}\,dx\ \ (u>3),
\]
with zero weight below each threshold. For the integral, substitution
\(y=(x-2)/x\) gives \(2\operatorname{atanh}(y)/(1-y)\).
Keeping 32 powers at \(y\le1/3\) costs less than \(2\cdot10^{-16}\)
in truncation error. Normalize the weights separately for each input.

| \(m\) | Cutoff bits | Observed primes / two factors / three factors | Depth 1 observed / model | Depth 7 observed / model | Depth 9 observed / model |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 12 | 3,955 / 4,062 / 367 | 2,135 / 2,120.2 | 40 / 31.6 | 15 / 7.9 |
| 24 | 16 | 3,955 / 2,374 / 0 | 1,194 / 1,197.2 | 31 / 18.7 | 11 / 4.7 |
| 28 | 13 | 3,708 / 3,699 / 381 | 1,900 / 1,975.4 | 32 / 29.4 | 12 / 7.3 |
| 28 | 18 | 3,708 / 2,077 / 0 | 1,038 / 1,036.3 | 17 / 16.2 | 6 / 4.0 |

The two cutoffs per progression overlap, as do the nested exceptions.
The discrepancies at higher depths illustrate the uncertainty when
only a few exceptional inputs remain. The controls do not establish
a bound on the number in the large list.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_rough.py
