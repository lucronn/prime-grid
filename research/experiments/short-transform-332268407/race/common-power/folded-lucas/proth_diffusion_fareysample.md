# Frequency of factors whose second coordinate has many zero bits

This checks a finite part of the local divisibility model in the
[short layer calculation](proth_diffusion_fareydepth.md) against the
[actual quadratic pool](proth_diffusion_fareypool.md). Work with
\(u=166\,096\,403\) and the original \(A=19\,616\,945\) labels
surviving the \(2^{17}\) sieve.

For \(g=1,29\) enumerate
\[
     p=g b^2+(58/g)c^2<2^{30},\qquad
     b,c>0,\quad b\text{ odd},\quad 2^{10}\mid c,\quad (b,c)=1.
\]
Keep primes only. Compare actual incidences with the local model
\(2A/(p-1)\) per prime. That value follows if the nonzero multiplier
of \(2^u\) is modeled as uniform in the units at \(p\) for a given
nonzero label factor. The multiplier and labels are fixed in the
actual calculation. The three nested cutoffs and three size bands
were selected before running the measurement.
[Factor replay](proth_diffusion_fareysample.py)

| Minimum \(\nu_2(c)\) | Prime interval | Primes | Raw incidences | After sieve | Model after sieve |
|---:|---|---:|---:|---:|---:|
| 10 | below \(2^{26}\) | 1,388 | 9,188 | 2,696 | 2,681.83 |
| 10 | \(2^{26}\) to \(2^{28}\) | 5,417 | 5,068 | 1,490 | 1,478.38 |
| 10 | \(2^{28}\) to \(2^{30}\) | 19,769 | 4,549 | 1,352 | 1,336.67 |
| 12 | below \(2^{26}\) | 190 | 594 | 171 | 174.80 |
| 12 | \(2^{26}\) to \(2^{28}\) | 641 | 549 | 172 | 167.36 |
| 12 | \(2^{28}\) to \(2^{30}\) | 4,011 | 779 | 233 | 231.67 |
| 14 | below \(2^{28}\) | 0 | 0 | 0 | 0 |
| 14 | \(2^{28}\) to \(2^{30}\) | 654 | 117 | 38 | 37.75 |

At depths 10, 12 and 14 the ratios of actual to modeled incidences
are 1.00748, 1.00377 and 1.00668. Only the first three rows
enter the distinct totals. Those rows include 5,538 matches on
5,537 labels. The factor sizes stay below \(2^{30}\),
whereas the depth-39 projection starts beyond \(2^{79}\).
The finite check leaves the extrapolation and correlations at
those larger primes open. These are factor labels. Unknown
candidates receive no primality label.

## Reproduction and scope

For each prime, solve for both label residues using the form
coordinates. Verify the pair against independent modular square
roots from the original multiplier-29 polynomial. Regenerate
the original sieve by its checked digest. On every new label
verify the least listed witness \(p\) is prime and
\[
             1+29\cdot 2^{332192807}(3073+6i)^2\equiv0\bmod p.
\]
The SHA-256 of the sorted pairs of label and least witness,
each as four-byte little-endian integers, is

~~~text
9ee41db5c1cacb5d55a4b3d0380e3bd62eed46c7faf43b546c0dd68950678987
~~~

The new labels have empty intersection with the
[262 earlier exclusions](proth_diffusion_fareygenus.md)
at \(p=145\,829\). Taking the union with the initial sieve
gives **47,497,718 distinct composites and 19,611,146 unresolved**
out of 67,108,864 candidates. This is a selected subset of factors
beyond the initial trial bound. The replay regenerates every
witness on demand.

A low-priority, single-thread M4 run took 1.252 internal CPU
seconds, 3.42 elapsed seconds and 119,603,200 peak resident bytes.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareysample.py
~~~
