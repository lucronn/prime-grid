# Do the walk and Williams' method expose the same factors?

**Both calculations gave identical gcds on 616 small Proth inputs.**
Each found 110 proper factors. On the 126 pairs from the [prize-size
search](proth_diffusion_walk.md), both identified the same 110 primes
dividing the walk asymmetry. Of those pairs, 16 passed the prior sieve.
For these 16 the check modulo \(q^2\) independently confirmed that the
candidate is divisible by \(q\) exactly once. The small inputs and
the 126 pairs are separate experiments. [Replay](proth_diffusion_control.py)

## Exact comparison

Write \(a=3+i,\ b=3-i,\ S_e=(a^e-b^e)/(2i)\). The trace of
\(z=a/b\) is \(z+z^{-1}=8/5\). With \(V_0=2,\ V_1=x\) and
\(V_{k+1}=xV_k-V_{k-1}\), Williams' \(p+1\) calculation gives

\[
  V_e(8/5)-2 = z^e+z^{-e}-2 = (a^e-b^e)^2/10^e
             = -4 S_e^2/10^e .
\]

For every modulus coprime to 10, the two tests expose exactly the
same prime divisors. A repeated prime can have a larger exponent in
the Lucas gcd. For example, if \(g=\gcd(n,S_e)\), the Lucas gcd is
\(\gcd(n,g^2)\). The replay checks the identity on 799 odd moduli
below 2,000 coprime to 10, on the squares of the 16 factors, and
checks the gcd formula on every timed case.

This identity extends to any fixed translation-invariant walk on
four positions with integer jump weights \(w_0,w_1,w_2,w_3\).
Evaluating its step polynomial at \(i\) gives \(a=A+iB\) with
\(A=w_0-w_2,\ B=w_1-w_3\). Use \(b=A-iB\),
\(x=2(A^2-B^2)/(A^2+B^2)\) and replace \(10\) by \(A^2+B^2\).
The same comparison holds for moduli coprime to \(2(A^2+B^2)\).
When \(A=B=0\) the asymmetry vanishes for every positive step count.

## Matched cost

Use the same 139-bit step count \(E\) in both tests. The walk uses
Gaussian integer powering. The ordinary method composes the traces
for each prime in the factorization of \(E\), using
\(V_r(V_s(x))=V_{rs}(x)\). The last 26 stages are just \(x^2-2\).
The two implementations issue 278 and 224 modular products respectively,
counting a square as one product and excluding multiplication by small
constants. These are implementation counts.

The first row repeats the original walk inputs. Each further row uses
\(n=1+(2+3t)2^m,\ 0\le t<512\), sieved through 1,024. Each cell reports
median CPU milliseconds over six runs alternating which method runs
first. Both methods include the final gcd. Candidate construction,
the common sieve and verification are outside the timed comparison.

| Exponents \(m\) | Inputs | Proper factors each | Walk ms | Williams ms |
| --- | ---: | ---: | ---: | ---: |
| 31, 61, 127, 251 | 250 | 43 | 14.665 | 9.686 |
| 257 | 122 | 16 | 11.427 | 7.734 |
| 521 | 121 | 23 | 35.060 | 26.950 |
| 1,031 | 123 | 28 | 77.011 | 58.729 |

The matched Lucas implementation took 23–34% less CPU time. A prior
run also favored Lucas in every group. For the large candidates the
search enumerated possible primes \(q\) with \(q+1\mid E\) and solved
one short modular congruence per prime. Both methods can use that
same enumeration. The full-width per-candidate timing remains unknown.

## Would many larger walks help?

For a deliberately generous example, allow \(2^{64}\) shared endpoint
differences. Each walk starts with one path at a single vertex, takes
fewer than \(2^h\) steps, and has nonnegative integer transition
weights with outgoing sum at most \(2^{64}\) per vertex per step.
The graph and weights can change at each step. The differences are
fixed independently of the unknown trial-factor outcomes. This model
uses only the prime exclusions available from gcds of the candidates
with those shared integers. A zero difference returns the entire
candidate and is omitted.

Total path weight grows by at most \(2^{64}\) per step. The product
of all nonzero absolute differences therefore has binary logarithm
at most \(2^{64}\cdot64\cdot2^h=2^{h+70}\). Let \(Y=2^{34}\) and
\(Z=2^{h+76}\). At most \(2^{h+70}/(h+76)\) distinct prime factors
of this product exceed \(Z\).

In the [local trial-prime model](proth_divisor_recurrence.md) assume
independent exclusion with probability at most \(1/(q-1)\) per prime
\(q>Y\), and rescale the prime density by the reciprocal survival rate.
Even with free extraction of all those factors, the log density gain
is at most the sum of \(1/(q-2)\) over them. Through \(Z\), apply
the [prime harmonic estimate](proth_divisor_group.md) and bound the
correction by summing \(2/[q(q-2)]\) over all integers above \(Y\).
That correction telescopes to \(1/(Y-1)+1/Y\). Above \(Z\), use the
factor count and \(Z-2>63\cdot2^{h+70}\). This gives

\[
  \log G\le \log\frac{h+76}{34}+\frac4{\log Y}
                    +\frac2{Y-1}+\frac1{63(h+76)} .
\]

| Maximum step count in bits | Modeled upper bound on prime enrichment |
| ---: | ---: |
| 139 | 7.494× |
| 1,024 | 38.339× |
| 3,155,000 | 109,963× |

The [specific four-state walk](proth_diffusion_walk.md) has a tighter
1.209× upper bound in this model. Observed pool reduction was just
16 of 4,798,662. The larger bounds concern fixed shared integers.
Candidate-dependent denoisers or ranking from other outputs require
separate experiments.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_control.py
~~~

The recorded replay took 3.802 CPU seconds in the script and 4.16
seconds elapsed on one low-priority Apple M4 thread. Maximum resident
size was 111,820,800 bytes. GPU and Colab use was zero.
