# Requiring the residue of an actual prime

On 11,071 reduced inputs, the [equal nonzero mod-three test](proth_cm58forms.md)
retained 1,791 primes and 144 composites. Requiring **one**
in every coordinate modulo three retained the same primes and
only **four composites**. Modulo five the four counts returned
one simultaneously only on primes in this sample. A constructed
469-bit composite passes them all. [Replay](proth_cm58strict.py)

## Rule and proof

For \(n=1+58(2^u s)^2,\ s=1\bmod6,\ u\ge4\), let
\(r_D=\#\{x,y>0:x^2+Dy^2=n\}\). Write
\[
             A=r_2,\qquad H_j=r_{58\cdot4^{j+1}}.
\]
At depth \(0\le k\le3\), require
\[
             A\equiv H_1\equiv\ldots\equiv H_k\equiv1\bmod l.
\]
Depth zero uses \(A\) alone. A prime gives exactly one
representation for each count by the Euclidean norm rule
and the divisor bijection. Every failure proves compositeness.

For squarefree \(n\) with \(h\) prime factors and odd prime
modulus \(l\), the rule is exactly

1. Every factor is represented by \(x^2+58\cdot4^k y^2\).
2. \(h=1\bmod\operatorname{ord}_l(2)\).

Indeed a nonprincipal factor makes \(A=0\). Otherwise
\(A=\tau(n)/2=2^{h-1}\). At the first failed phase level
\(j\), exactly half the divisors have nonzero phase, so
\(H_j=A/2\). If none fails, every count is \(A\). This
also explains the order of two in the second condition.
The parity rule \(A=1\bmod2\) excludes every squarefree
composite immediately. It is the [previous raw parity](proth_diffusion_fareyternary.md).

## Observations and a counterexample

At \(u=9,\ s=3073+6i,\ 0\le i\le11070\) use all inputs.
The nine rules retain all 1,791 primes. FLINT primality and
factorization agreed. An independent implementation combined
roots of \(-D\) by CRT, enumerating primitive points by
Cornacchia at \(n/c^2\) for all \(c^2\mid n\) and rescaling
by \(c\). It reproduced every total. Both methods use the
factors. These are deterministic controls on a previously
studied block.

| Depth | Modulus | Counts | Composite passes |
|---:|---:|---:|---:|
| 3 | 3 | 4 | 4 |
| 2 | 3 | 3 | 22 |
| 3 | 5 | 4 | 0 |
| 2 | 5 | 3 | 0 |
| 1 | 11 | 2 | 0 |
| 1 | 13 | 2 | 0 |
| 1 | 19 | 2 | 0 |
| 0 | 29 | 1 | 6 |
| 0 | 2 | 1 | 16 |

At \(i=357\), \(43609\cdot44017\cdot215417\) has all four
counts equal to four, passing modulo three. At \(i=6246\),
\(31^2\cdot26013861547073\) has \(A=1\) exactly. Increasing
the depth-zero modulus cannot exclude this input.

To challenge the depth-three mod-five result, take \(u=128\)
and force the four primes
\[
 16\,805\,513,\quad16\,821\,913,\quad16\,920\,481,\quad16\,969\,873.
\]
Each is \(p=a^2+3712\). Set \(s=8/(2^u a)\bmod p\) for
each, together with \(s=1\bmod6\). The 24th step after the
least nonnegative solution gives
\(s=11723287314005560951099362145513\). The remaining
cofactor is prime. This is a Proth input with five distinct
prime factors all above \(2^{24}\). Independent root enumeration
gives \(A=H_0=H_1=H_2=H_3=16\). The base-three Proth test
rejects it.

## What the extra condition buys under an incidence model

Use the [current 13,886,957 survivors](proth_cm58support.md)
and the [earlier count assumptions](proth_cm58depth.md).
Keep \(1.5\le\lambda=\mathbb E H\le2.2\) and
\(\mathbb E[H(H-1)]\le1.1\lambda^2\) for the prime count \(H\).
For odd \(l\) make the following **restricted incidence assumption**.
On removing the largest factor of a squarefree composite, let
\(j\) be the number of factors remaining. Assume that the
expected number of squarefree composite passes is at most
\(\lambda\) times the earlier reference sum restricted to
nonempty sets of permitted primes with \(j\) divisible by
\(\operatorname{ord}_l(2)\). A bound on the unrestricted total
alone need not hold in these proportions. Parity requires
no squarefree incidence model.

Let \(\nu,m\) be the permitted-prime mass and log moment in
the earlier estimate. They sum \(2/(p-1)\) and
\(2\log p/((p-1)\log X)\) respectively for
\(2^{24}<p\le\sqrt X,\ X=2^{332\,192\,870}\).
Admitting repetitions in the reference bound and summing only
the allowed sizes gives
\[
 R=\sum_{\substack{j\ge1\\ \operatorname{ord}_l(2)\mid j}}
  \left(\frac{\nu^j}{j!}+
        \frac{m(j+1)\nu^{j-1}}{(j-1)!}\right).
\]
This uses \(1/(1-L)\le1+(j+1)L\) for the deleted log fraction
\(L\), as in the original argument. Set \(R=0\) for parity.
The replay sums through 127 and bounds the full remaining
tail by \(8/7\) times term 128, since \(\nu<8\).
The same prime-sum proof works for \(f=2^k=1,2\), with
trivial slope group for one and addition mod two for two.
The minimum nonprincipal \(L(1)\) was above 1.01925 in both.
The two additional mass and moment bounds are respectively
\(7.890584,0.250006\) and \(3.953089,0.125009\).

### Charging repetitions

Use the same square incidence \(2/(p(p-1))\) above \(B=2^{24}\)
and its higher-power and joint versions where stated. Charge
across all \(T=2^{26}\) raw labels, including earlier exclusions.

* Depth zero. Charge all split-prime squares by the
  [segmented count and wheel tail](proth_cm58partial.md),
  extending the sieve to \(16B\) with 256 bins per octave.
  Split-prime counts were 492,755, 946,391, 1,822,964 and
  3,512,660. The direct bound 0.215721105 plus tail
  0.035857096 is below 0.251579.
* Modulo three with \(k\ge1\). The [first two counts](proth_cm58forms.md)
  already reject every label with at least one exponent two
  and no higher exponent. Any repeated pass has a prime cube.
  The model bound \(2/(p^2(p-1))\) costs at most
  \(2T/B^2<4.77\cdot10^{-7}\) by telescoping.
* Other odd moduli with \(k\ge1\). Charge a fourth power or
  two distinct repeated primes by the [joint lift estimate](proth_cm58theta.md)
  \(2T(B^{-3}+B^{-2})\). Otherwise any repeated pass has a
  repeated permitted prime. Use the earlier lattice bound
  for those primes.

For the last claim odd multiplicities one and three give fair
subset parity at the first failure. With just one exponent
two, a nonprincipal prime of odd multiplicity gives \(A=0\).
If the squared prime alone is nonprincipal, \(A=\tau(n)/6\)
whereas \(4H_1=\tau(n)+\sum_{d\mid n}(-1/d)\) gives
\(H_1/A\in\{3/2,2,3\}\). None is one modulo \(l\ge5\).
With all primes principal, the first failed phase gives ratio
\(H_j/A=1/2\) or \(2/3\), the latter when only the squared
prime supplies a nontrivial phase. Again equality fails.

### Conditional budgets

For \(r\) final attempts in uniform order without replacement
and total repetition allowance \(e\), the earlier lower bound is
\[
 \min_{\lambda\in\{1.5,20/11,2.2\}}
 \left[\max\left(\frac{4\lambda-1.1\lambda^2}6,
                 \frac{6\lambda-1.1\lambda^2}{12}\right)
     -\frac{2(2r-1)}{3(3r-2)(3r-1)}(\lambda R+e)\right].
\]
The time allowance divides the annual T4 seconds left after
1,000 seconds setup and \(r+1\) proof runs of 2,300,000
seconds each, including one independent repeat, by the
survivor count. It covers **all** counts for an input,
data movement, retries and selection. These are requirements
on a future extraction algorithm. The existing direct loops
and factor-based evaluations do not achieve these times.

| Depth | Modulus | Upper \(R\) | Tries | Lower success | T4 seconds per survivor |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 0.659932 | 3 | 52.85% | 1.60834 |
| 2 | 3 | 3.598990 | 10 | 50.32% | 0.44898 |
| 3 | 5 | 0.066924 | 1 | 53.63% | 1.93958 |
| 2 | 5 | 1.067235 | 4 | 51.51% | 1.44272 |
| 1 | 11 | 1.150112 | 4 | 50.54% | 1.44272 |
| 1 | 13 | 0.180381 | 2 | 53.96% | 1.77396 |
| 1 | 19 | 0.000103 | 1 | 51.80% | 1.93958 |
| 0 | 29 | 0.001154 | 1 | 50.30% | 1.93958 |
| 0 | 2 | 0 | 1 | 50.36% | 1.93958 |

The parity row depends only on the prime count moments and
the repeated-factor bound. An increase of 0.010921 in expected
false admissions exhausts its margin. For the depth-three
mod-five row the restricted squarefree assumption is more
consequential. The higher ceiling in time per input relative
to six attempts arises from reducing the number of final tests.

The nice-19 one-thread M4 replay took 0.5222 internal CPU seconds
for controls, 0.0451 for the constructed exception, 1.3711
for estimates, 2.45 elapsed and 45,662,208 peak resident bytes.
The independent checks of controls, sieve and prime sums took
0.3595, 0.2896 and 0.3253 CPU seconds respectively. Pilots
were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58strict.py
~~~
