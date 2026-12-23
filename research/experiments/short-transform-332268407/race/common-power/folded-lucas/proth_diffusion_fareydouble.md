# Complete sieve through 24 bits and an adaptive threshold

Of the \(67\,108\,864\) numbers \(n_i=1+58(2^u s_i)^2\) with
\(u=166\,096\,403,\ s_i=3073+6i\), there are **53,214,438
verified composite and 13,894,426 unresolved**. The three new
bands give 1,980,989 exclusions beyond the [21-bit snapshot](proth_diffusion_fareysharing.md).
An independent enumeration reproduced all six digests below.
[Replay and latest mask](proth_diffusion_fareydouble.py)

## Measured exclusions

For each prime \(2^{b-1}<p\le2^b\) represented by one of the two
[reduced forms](proth_diffusion_fareypool.md),
\(p=g v^2+(58/g)c^2\), take the two solutions of
\(gv\cdot 2^u s_i=\pm c\bmod p\). Verify them using the alternative
expression \(n_i=1+29s_i^2\,2^{2u+1}\). A progression \(r\bmod p\)
reaches a multiple of \(p^2\) at the unique lift
\[
 r+p\left[-(n_r/p)\big(12\cdot29\cdot2^{2u+1}s_r\big)^{-1}\bmod p\right].
\]
Since \(p^2>2^{26}\), at most one label belongs to this lift.

| Upper bit | Split primes | Hits on all labels | Hits on previous survivors | Distinct new exclusions | Remaining |
|---:|---:|---:|---:|---:|---:|
| 22 | 70,099 | 3,119,722 | 736,437 | 719,652 | 15,155,763 |
| 23 | 134,054 | 2,981,119 | 671,942 | 657,274 | 14,498,489 |
| 24 | 256,966 | 2,855,950 | 616,884 | 604,063 | 13,894,426 |

The only repeated prime power found on a band's incoming survivors
was \(2\,200\,981^2\mid n_{40\,881\,534}\). Direct reduction modulo
the cube gave 2,953,536,696,975,240,451, confirming exact valuation
two. All [29 affine witnesses](proth_diffusion_fareysectionpair.md)
were in the first row. The separate verification used individual
primality tests on every odd modulus, modular square roots,
direct reduction modulo \(p^2\) on each incoming hit, and
descending order for exclusions.

SHA-256 pairs in table order cover the list of prime and progression
start as little-endian 32-bit pairs sorted by prime then start,
followed by the survivor bytes in label order with one for unresolved.

~~~text
ddfde6deea953a5b0d89137f4c358a2065110d48f2b3dd1559afe0ea48ddabb1
4a4d4336ca810a74b980ee63ac1dfbf936399cc9dd2228e1436fcf70f5cf0621
0e0622482ce64bef42401c7c5f72a9a8ca596238c6509896215276185736b91a
ae55b384fdd36a4918a306e53235bdc77d35121bf4089a52676c2b23032ee517
fa3ec6d7b2a14875a58b8954230d0dddf3594a7d1844297640a3fb62a470f688
45f4e3692ade890429dfb67e35f0cfd3b2895727707aae8becd22d20e1843dcb
~~~

## Search cost and modeled group thresholds

Maintaining the central expected supply 1.78825 gives independent
rate \(p=1.78825/13\,894\,426\). With the earlier [timing assumptions](proth_diffusion_fareybelt.md),
5,385,647 direct tests plus one independent replay at 2,300,000
T4 seconds each and 1,000 setup seconds would take 392,788.89
T4-years. Twelve independent guesses would need 436,088 times
the per-test probability to reach 50%. The prime supply and
extrapolated proof speeds remain uncertain.

Under this prior the [adaptive theorem](proth_diffusion_fareyadaptive.md)
gives these optimal success probabilities, assuming exact binary
answers for any requested prime-count parity. Each listed
\(n=K2^d\) fits the population and satisfies \(np\le1\).

| Answers \(d\) | Terminal tests \(K\) | Optimum |
|---:|---:|---:|
| 18 | 12 | 31.45586% |
| 19 | 11 | 47.90271% |
| 19 | 12 | 50.47757% |
| 20 | 5 | 45.11917% |
| 20 | 6 | 50.47757% |

A four-round construction works with the two successful budgets.
Take the first \(6\,291\,456\) survivors by index. Query the left
half, keeping it if odd and the right half if even. Do this
three times. In the resulting block of 786,432 survivors, assign
each consecutive group of \(K\) labels its binary index. Query
all 16 or 17 index bits in parallel. A singleton in this block
identifies its group. Use base-three Proth proofs and repeat an
actual success independently.

Write \(E(c)=(1+(1-2p)^c)/2\). In a subtree let \(S\) be the
probability the selected block is a singleton and \(T\) the
probability of that event jointly with an odd subtree total.
Start at \(m=786\,432,\ S=T=mp(1-p)^{m-1}\). For equal children
of size \(c\), update simultaneously
\[
        S'=T+E(c)S,\qquad T'=2E(c)T.
\]
Indeed one can select a successful left child with odd total,
or a successful right child when the left total is even. For
an odd parent the other child must be even. Double the size
on each update. Three updates give \(S=0.50222775726837\).
An independent enumeration of all 6,561 assignments of the
eight blocks as even, singleton or other odd reproduced it.

For the [raw substitute](proth_diffusion_fareyrounds.md) take
\(X=2^{24}\) and the same square-incidence hypotheses with
conditional prime quotient cap \(1.6\cdot10^{-7}\), slightly
above \(2.2/N\). The error allowance over these 6,291,456
labels is below \(2.080\cdot10^{-8}\). The resulting lower bound
at the central rate is 50.22277%, falling to 45.12328% at the
lower supply 1.5. The [regular interval construction](proth_diffusion_fareyreadout.md)
covers a wider supply range with a different assumption on raw hits.

In one T4-year, with one replay and setup, twelve tests leave
1,635,000 seconds and six leave 15,435,000 seconds. These limits
must include all group arithmetic, transfers and retries.
No runtime for the desired parity answers has been demonstrated.

## Verification and resources

The eight successive block endpoints are 3,795,953, 7,596,024,
11,395,967, 15,198,229, 18,995,705, 22,794,963, 26,597,395
and 30,393,676. The SHA-256 of this prefix of survivor indices
as little-endian unsigned 32-bit integers is

~~~text
00471288fe66607761a90118bb95ea62867130b6405d6564a14e68b68a566d57
~~~

The code checked 48 planted singleton cases on the actual ranks.
The final single-thread low-priority M4 run took 6.6358 internal
CPU seconds including 1.8570 setup and 0.8697, 1.3886 and 2.2947
for the three bands. It used 7.10 seconds elapsed and 241,369,088
peak resident bytes. Independent mask reconstruction took 7.4206
internal CPU seconds, 8.01 elapsed and 209,715,200 peak resident
bytes. Independent probability enumeration took 0.0216 CPU seconds.
Development runs were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareydouble.py
~~~
