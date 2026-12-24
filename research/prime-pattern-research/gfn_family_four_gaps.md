# Does spacing among 13 candidate parameters forecast the next screen?

## Protocol · December 23, 2026

Test a different meaning of a line from the [grid replay](gfn_family_four_lines.md).
Order distinct 36-bit survivors by their numerical parameter z for
$P=(4z^4)^{2^{21}}+1$. Use no grid addresses. A gap measures distance
in z. The later endpoint is the published 40-bit cut. This test
is exploratory because that cut and its aggregate results are public.

* For each center use the previous six and following six parameters
  in this order. Measure nearest gap, full span, reflection mismatch
  and spacing irregularity. For the third score divide the sum of
  absolute differences of the two radii at ranks 1 through 6 by
  the sum of all twelve radii. For the fourth use the sum of squares
  of the twelve successive gaps divided by the square of the span.
  Rank smallest first. Place the twelve edge centers last. Check
  against independent scalar integer or rational calculations.
* Apply exactly the [previous quotas](gfn_family_four_lines.py)
  by height and power of two. Randomize ties once with seed
  20261223108. Record the digest before reading the 40-bit array.
  Check each top half and complement, matched shuffling, a random
  list and the conventional screen. Use the earlier 19,999
  randomizations and 9,999 block resamples. Require at least 1%
  relative enrichment, a lower 95% block limit above one and a
  one-sided tail below .05/8 for further investigation. Retain
  all outcomes. Price no selection credit from screening alone.
* Use one low-priority host thread. Keep all later cuts and
  prime labels sealed.

## Results

The tightest 13-point windows gave the largest apparent lift,
**0.0200%**. Their selected list contained 409.30 more survivors
than the matched expectation, or 1.27 shuffle standard deviations.
The one-sided p value was .1031 and the eight-way Bonferroni
value was .8248. Every interval included equal survival. The
same observations contribute to multiple rules.

The [replay](gfn_family_four_gaps.py) reconstructed 4,542,689
36-bit survivors and grouped them into 343 strata by
$\lfloor z/2^{30}\rfloor$ and $v_2(z)$. Each top list kept
2,271,257 rows. The matched expectation at 40 bits was
2,046,597.70 hits. The 19,999 matched simulations gave mean
2,046,598.54 and standard deviation 321.60. The block intervals
resample 49 height blocks and are pointwise. The randomization
assumes exchangeability within strata. Neighbors can share
axis values and windows overlap.

| Smallest first | Top hits | Recall | Top ratio | 95% block interval | Upper p | Complement ratio | Complement p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Shuffle | 2,045,998 | .49983 | .999707 | .999394–1.000021 | .96965 | 1.000293 | .03060 |
| Nearest gap | 2,046,957 | .50007 | 1.000176 | .999868–1.000479 | .13395 | .999824 | .86655 |
| Span of 13 | 2,047,007 | .50008 | 1.000200 | .999835–1.000556 | .10310 | .999800 | .89755 |
| Mirror mismatch | 2,046,960 | .50007 | 1.000177 | .999902–1.000437 | .13270 | .999823 | .86810 |
| Irregularity | 2,046,711 | .50001 | 1.000055 | .999755–1.000362 | .36665 | .999945 | .63470 |

The direct screen eliminated 449,336 composites. The shortest
windows still selected 224,250 of them, while losing 2,046,346
of the 4,093,353 survivors. Every stratum had enough survivors
to meet its quota using the direct test. This endpoint measures
additional screening only. The original 13 known primes lie on
a different integer grid. These candidate primalities remain
unresolved. Retire the four spacing rankings on this evidence.

### Replay

The [public census](gfn_family_four_even_census.md#replay)
produces the sorted 40-bit file. The script reconstructs the
earlier cut from scratch using the line-study loader, then
discards its coordinates. It checks the two end windows and
1,000 sampled windows against scalar arithmetic. The five
concatenated packed masks in table order have SHA-256
`1f73f69765374d442b4724db49a053c5c0c49d1371fdf9143607a0d6be7e008b`.
One M4 thread took 5.84 CPU and 5.94 elapsed seconds, including
1.57 CPU seconds for ranking. Peak resident size was 665,255,936
bytes. The full [32 to 40 bit screen](gfn_family_four_even_census.md)
previously took 6.98 CPU seconds including compilation. The
timings cover different work and both use released inputs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B gfn_family_four_gaps.py live.bin
~~~
