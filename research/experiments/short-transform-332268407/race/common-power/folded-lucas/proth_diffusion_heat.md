# Heat diffusion and the exact minimum for the fifth window

For the first Proth label \(1+29\cdot2^{332192807}\), the best
result from both heat diffusion and ordinary greedy search was
13 unresolved terms in one partial parity calculation. Exact
binary elimination and a small-weight search reduced this to
**12** and proved optimality within the specified system.
[Replay](proth_diffusion_heat.py)

## Which choices can change the answer?

The [147-band system](proth_diffusion_wide.md) uses 1,429 band
variables and 226 raw variables. With its original equations,
the 31 leading bytes for \(x<R\) and the first two cancellations,
exactly 166 of 638 uncertified fifth-window coefficients must
equal the target and 472 must vanish. The [rank proof](proth_diffusion_width.md)
explains why the \(2^{839}\) solutions leave the entire projected
table fixed. With the original 101 prime witnesses, arithmetic
[square cancellation and valuations](proth_diffusion_squares.md)
reduce the 166 to 125.

For the optimization keep cap 64, the original raw variables
and profiles, and the 31 leading bytes. Allow the additive constant
to take either value. Drop the equations requiring windows three
and four to vanish. Evaluate the fifth window at \(j=5\), with
\(v=0,\ldots,2048\) and \(E=166096402\). The upper-digit recursion
combines all costs of the same binary weight before expanding its
positive Laurent exponents. Of 7,981 nonzero symbolic labels,
1,668 normalized keys remain after combining square multiples.
We score a formula by the number of normalized, uncertified
coefficients equal to one. Lower is better.

The prefix and profile equations have rank 767. Reduce every form
by descending pivots. Under either witness list below the pending
forms have rank 49 and span the target. Setting the target to one
leaves 48 effective choices, so all attainable outputs are
\(b+Dx\) over \(\mathbb F_2\) with \(x\in\{0,1\}^{48}\).
The initial elimination coordinates use the 49 free positions in
the forms and solve for the highest target bit. Other free positions
can be set to zero. For any selected output, solve upward for all
original pivot variables and verify every constraint.

## Factor scan

For each odd prime \(p<128000000\), compute
\(t=2^{p-1-(E\bmod(p-1))}\bmod p\). For \(A=1,9\), a factor of
\(A+C2^E\) requires \(C\equiv-At\bmod p\). Enumerate positive
solutions through 2,048, retaining the first prime of valuation one
with a verified nonsquare cofactor for each previously open key.
The resulting 282 primes reduce the 459 open coefficients to 124.
For the 147-band formula specifically the count drops from 125
to 31. The replay uses 71 of the primes from the
[three-window solution](proth_diffusion_fifth.py) and the other
211 from its own list. It verifies their primality and the
arithmetic certificates without rerunning the scan.

## Diffusion experiment

Each row \(r_i\) of \(D\) gives the bit \(f_i(x)=b_i+r_i x\bmod2\).
Let each choice flip independently with probability
\((1-\rho)/2\). The exact noise-averaged loss is
\[
 H_\rho(x)=
 \sum_i\frac{1-\rho^{\operatorname{wt}(r_i)}(-1)^{f_i(x)}}2 .
\]
This follows by multiplying the expected signs of the independent
flips. The kernel composes by multiplying the two values of
\(\rho\). Group equal degrees and use integer weights
\(p^d q^{d_{\max}-d}\) for \(\rho=p/q\). Terms independent of
the point do not affect comparisons. At each of
\(\rho=1/2,3/4,7/8,1\) take the best strictly improving single flip,
breaking ties by the lowest position, through 32 moves per stage.
Keep the best true weight visited. The greedy control uses only the
last stage.

The first comparison uses the old formula, the all-zero choice,
and 62 pseudorandom choices with seed 20261217. A second comparison
shuffles the output rows 64 times with seed 20261218. Each time
choose the first 48 independent rows as coordinates and start with
those outputs zero. Both algorithms use identical starts and
coordinates for each comparison. These are optimization tests on
a known exact objective. The scores measure no prime enrichment.

| Prime list | Initial coordinates, median / best on 62 starts | Shuffled coordinates, median / best on 64 starts |
|---|---:|---:|
| 101, greedy | 184 / 147 | 109 / 91 |
| 101, diffusion | 173 / 148 | 109.5 / 91 |
| 383, greedy | 45 / 38 | 17 / 13 |
| 383, diffusion | 42 / 34 | 17 / 13 |

With initial coordinates and all 64 starts, both algorithms retained
the previous formula's 125 or 31 terms. On the shuffled bases,
simply zeroing the 48 selected rows gave medians 155 and 28, with
best scores 103 and 17. Diffusion took extra computation and tied
greedy search at the best score on both lists.

## Proof of the 12-term minimum with 383 prime witnesses

A first pass through radius six on each of two disjoint sets of
48 independent output coordinates checked 28,393,738 patterns.
It found a witness with packed free choice 1997513445916.
Reconstructing it gives 130 bands, 57 raw terms and additive
constant one. Both the word matrices and the symbolic expansion
give the same 2,049 codes and 2,187 odd formal labels. Their 438
normalized keys leave exactly these twelve integers \(A+C2^E\).

| \(A\) | \(C\) |
|---:|---|
| 1 | 39, 109, 177, 402, 447, 460 |
| 9 | 46, 85, 311, 388, 392, 497 |

The replay verifies the witness, then chooses independent output
rows in lexicographic order and removes them before choosing the
second set. Each set uniquely specifies the entire output. An
output of weight at most eleven has weight at most five on one
of the disjoint sets. Both searches through radius five therefore
cover every possible improvement, with
\(2\sum_{i=0}^5\binom{48}{i}=3850714\) patterns checked.
The full weight never falls below twelve.

An independent implementation used ascending pivot substitutions,
separate arithmetic tests and reverse lexicographic order. The
minimum full weights for radii zero through five were respectively
\(27,18,17,15,14,14\) and \(17,15,13,12,14,13\). It recovered
the same witness and additive constant. Additional factors or
different equations can change this optimum. In particular the
[three-window formula](proth_diffusion_fifth.md) uses a shorter
low-weight cutoff.

## Cost

On one low-priority Apple M4 thread, the 383-prime shuffled run
used 0.0285 CPU seconds to choose the bases, then 0.0021 for greedy
descent or 0.0808 for heat diffusion. The final replay used 3.6197
internal CPU seconds, 10.30 elapsed seconds and 57,163,776 bytes
peak resident memory. The independent check used 1.9461 internal
CPU seconds. The original radius-six search took a further 3.1267
CPU seconds for enumeration alone. The factor scan and exploration
were additional. GPU and Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_heat.py
~~~
