# Recovering factor bits by reverse masking

The reverse sampler recovered all 24 blinded balanced semiprimes in 43.416 ms of CPU time. Ordinary Fermat testing with the same modular sieve took 41.698 ms and native FLINT factorization took 1.253 ms. Counting only 179 terminal product tests would hide 4,141,907 sieve positions. The useful pruning came from square congruences.

## Fixed experiment

For odd exponents \(m=25,29,33,37\), shuffle \(0\le t<8192\) with Python seed 20261219. Keep the first six cases per exponent where \(N=1+(6t+5)2^m=pq\) for distinct primes \(p<q\le4p\). FLINT factored 3,153 candidates to build the 24 cases and checked both primes. Only \(N,m\) and the public ratio promise go into the solvers. The private smaller factors are used to verify each method's results. The ordered public problem digest is `e5492206ea2eca3fc04fb7e261117a24cb06a1cdea88544bdae7499c0da656d6`.

The promise gives \(\sqrt N/2\le p\le\sqrt N\). Set \(a=(p+q)/2\) and \(d=(q-p)/2\), so \(a^2-N=d^2\). Since \(q/p\le4\), \(\sqrt N\le a\le5\sqrt N/4\). Both direct trial methods start at their promised lower bound. The Fermat methods start at the smallest feasible half-sum.

## A power-of-two sieve for this family

Here \(N\equiv1\pmod{2^m}\). A feasible \(a\) is odd since for even \(a\), \(a^2-N\equiv3\pmod4\). Write \(a=s+2^v u\) with \(s\in\{1,-1\}\) chosen so \(v\ge2\) and \(u\) odd. Then

\[
a^2-1=2^{v+1}(s u+2^{v-1}u^2).
\]

For these intervals \(m\ge v+4\), checked explicitly by the code. A square modulo \(2^m\) requires even valuation \(v+1\) and odd part 1 modulo 8. These conditions suffice locally by lifting odd squares. Thus \(v=3,5,7,\ldots\), with \(u\equiv5s\pmod8\) for \(v=3\), and \(u\equiv s\pmod8\) thereafter. The allowed half-sums form disjoint progressions

\[
a\equiv \pm41\pmod{64},\qquad \pm33\pmod{256},\qquad
\pm129\pmod{1024},\ldots
\]

Their limiting density is \(\sum_{v=3,5,\ldots}2/2^{v+3}=1/24\). Each progression is further sieved against the non-square values of \(a^2-N\) for the 13 odd primes through 43. Zero is allowed.

## Exact sequential denoising

The relaxed distribution is uniform over the remaining half-sums. A forward step masks the least significant visible bit. Starting from all bits hidden, the reverse process reveals the most significant unknown bit with probability equal to the fraction of still-compatible leaves in each branch. A sorted list and binary splits give the exact counts. Failed leaves are removed without replacement. The PRNG seed is \(20261220+N\). This is an exact reverse kernel for a chosen local relaxation. The actual factorization has a single correct leaf.

Each draw then determines the unordered low bits of the factors. Write \(a^2-N=2^{2w}U\), with \(U\equiv1\pmod8\). Start \(r=1\bmod4\) and \(r^2\equiv U\pmod8\). At step \(k\ge3\), choose between \(r\) and \(r+2^{k-1}\) by matching bit \(k\) of \(U\) to the square. The square changes by \(2^k\) modulo \(2^{k+1}\), so exactly one choice works. After this step the unordered pair agrees with \(a\pm2^w r\) modulo \(2^{w+k}\) for any true solution. Lift until \(2^k>2(a-1)/2^w\). The only possible nonnegative gap is \(d=2^w\min(r,2^k-r)\). Check \((a-d)(a+d)=N\) directly.

Since there is one correct leaf, the exact expected number of terminal tests on a support of size \(S\) is \((S+1)/2\). Observed totals were 179 versus 183.5 expected. The sampler made 912 prefix decisions and 3,929 lift steps.

## Measurements

| Exponent | N bits | Positions after power sieve | Full support | Reverse tests | Ordered square tests on same support |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 37–41 | 58,397 | 8 | 8 | 6 |
| 29 | 41–45 | 214,303 | 27 | 12 | 14 |
| 33 | 45–49 | 733,054 | 63 | 35 | 17 |
| 37 | 50–53 | 3,136,153 | 245 | 124 | 88 |

| Method | Terminal checks | CPU ms across all 24 |
| --- | ---: | ---: |
| Direct odd trial | 39,259,763 | 1,700.219 |
| Direct prime trial, table ready | 4,690,037 | 352.229 |
| Ordinary Fermat | 35,140,474 | 5,234.420 |
| Fermat after power-of-two sieve | 1,464,189 | 605.961 |
| Ordered Fermat after full sieve | 125 | 41.698 |
| Reverse sampler after full sieve | 179 | 43.416 |
| Native FLINT factorization | — | 1.253 |

Both full sieve times include building the support independently. The shared list of 4,101,728 odd primes took an additional 1.531 CPU seconds to prepare. The trial methods count integer divisibility checks, the Fermat controls count integer square tests, and the sampler counts terminal pair products. Timings are single-run implementation measurements. The reverse sampler was 8.11 times faster than the Python loop over precomputed primes. Native FLINT was 34.65 times faster than the sampler. The small timing difference between the two full-sieve methods gives little evidence about relative speed.

The half-sum interval has width roughly \(\sqrt N/4\), giving \(\sqrt N/96+O(\log N)\) byte positions before the odd-prime sieve. Each extra eight bits of \(N\) increases that work approximately sixteenfold at similar relative scale. A hundred-million-digit input would require about \(10^{49,999,998}\) positions even with the balance promise. A small factor of a huge candidate lies outside the promised interval. Failure to recover a balanced pair cannot certify primality.

## Reproduction

```sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_factor.py
```

The Apple M4 run used one low-priority CPU thread and Python FLINT 0.9.0. Total time including truth generation, table preparation and checks was 9.563 CPU seconds over 21.720 seconds elapsed. The script checks progression membership, the sieve and lifted factors against direct arithmetic on four additional inputs, and verifies sampling without replacement on 500 distinct leaves.
