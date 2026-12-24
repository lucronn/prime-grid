# Do the eight early signs work for the fixed base three?

## Protocol before word extraction · December 23, 2026

The [character sum argument](gfn_family_four_sign_layers.md)
varies the base. Test the **actual three** on a different family
with a canonical eighth root and many certified primes. For the
[fourth-power panels](gfn_family_four_yield.md) take
$P=C^n+1$, $C=4z^4$, $v=n(2+4v_2(z))$, $h=(P-1)/2^v$.
Compute $a=-3^{2^{v-1}}\bmod P$ and $\omega=(2z^2)^{n/2}$.
At a prime, $a^h=1$ since $P\equiv5\bmod12$ and h is odd.
Every input has $\omega^4=-1$. Encode the Jacobi symbols
of $a-\omega^j$ for j = 0 through 7, a negative sign as
bit j, any zero as code 256. Compare with integer powering
and independent reciprocity every 1,024 rows. Count how many
regular words occur among primes and composites at both powers.

* Use the verified 40-bit inventory, repeated 14-bit reduced
  screens and the archived positive digests. Fit only on
  **odd zero-based source indices** for n = 2. Test once on
  the full n = 4 sample, indices divisible by eight. Check
  disjoint z and odd parts. This new pairing is retrospective.
  The prior outcomes have been used in other studies and the
  two sets can share grid axes.
* Fit one table on n = 2. For each word compute observed
  primes divided by expected primes from its members'
  training rates within height and valuation strata. Use
  $(O+1)/(E+1)$ to regularize sparse words. Include zero
  as a separate word and retain all inputs for ranking.
  Take the highest half rounded down within each stratum,
  using the [same height bins](gfn_family_four_square_lines.py).
  Use a uniform tie order from PCG64 seed 20261224200+n,
  also for a matched random selection. Freeze the table and
  n = 4 selections before joining n = 4 outcomes. No refit.
* Report in-sample and transfer performance, missed primes,
  recall, slot yield, relative to conditional expectation,
  one-sided matched 19,999-draw tail, and a 95% percentile
  bootstrap interval over consecutive 4,096-seed blocks using
  9,999 draws. Use seed 20261224300+n. Shuffle tests assume
  within-stratum exchangeability. Bootstrap blocks can share
  axes. Confirm support of every regular prime word directly
  with a second symbol implementation if present.
* Measure feature and label CPU. For an optimistic gate charge
  only v−1 squarings for the prefix, even granting free symbols,
  sorting, training and same-cost continuation. Compare arithmetic
  per found prime with that of the matched random **expectation**
  at full price. Sum full weights $n\log_2 C$ on selected slots,
  and prefix weights on discarded inputs. Also report restart.
  Advance only on transfer lift above one with lower bound above
  one, tail below .025 and a positive free-continuation saving.
  Independent evidence at larger powers, stock and integrated
  device prices would still be required. No changes to any
  proof criteria or search queue. One offline low-priority thread.

### Follow-up after observing the two zero counts

The first run gave 135 and 97 inputs with a zero, all composite.
Check the exact events independently by the product of the eight
arguments. Before looking at local contributions fix a conventional
direct screen from 14 to 22 bits, as in the [earlier zero study](gfn_mixed_checkpoint.md#zero-signs-and-the-matched-sieve).
Test 65,537 as a possible explanation and count every qualifying
prime in that interval on the same inputs. Measure any residual
gain at the deeper baseline and the fraction of work saved by
giving immediate free rejection on all observed zeros at depth 14.
Keep the original sign table frozen.

## Result on the fixed base

All **256 regular sign patterns** occurred among proven primes
and among composites at each power. A table fitted to n = 2
looked 5.55% better than matched expectation on that same data.
On the n = 4 seeds it gave **1.29% fewer** primes per slot.
Even allowing free continuation from the early power, the
test cost **6.99% extra arithmetic** per prime on transfer.
The measured zero events have a different explanation. All
232 disappear under direct screening by six specific primes.

| Quantity | Fit, n = 2 | Transfer, n = 4 |
| --- | ---: | ---: |
| Distinct z | 587,518 | 220,990 |
| Matched strata | 339 | 335 |
| Proven primes | 46,041 | 8,713 |
| Prime count per regular word | 137–228 | 18–49 |
| Composite count per regular word | 1,870–2,385 | 697–898 |
| Zero cases, all composite | 135 | 97 |
| Selected slots | 293,681 | 110,408 |
| Matched uniform expectation | 23,014.40 | 4,353.19 |
| Uniform draw | 23,101 | 4,345 |
| Primes selected by table | 24,292 | 4,297 |
| Primes missed | 21,749 | 4,416 |
| Recall | .52762 | .49317 |
| Yield per selected slot | .08272 | .03892 |
| Yield / matched expectation | 1.05551 | .98709 |
| Average prefix share by weight | 5.432% | 5.600% |
| Work saved with free continuation | +.110% | −6.992% |
| Work saved with restart | −5.036% | −12.663% |

The transfer ratio had a 95% block interval of .96645–1.00795
and upper shuffle tail .89105. Training used its own labels
to choose the table, invalidating its fixed-rule tail as a
test of prediction. The two panels are disjoint by source
index. Since the largest z is below twice the smallest, they
also have disjoint odd parts. Other grid dependencies remain.
The earlier signed-family [eight rotations](gfn_family_four_sign_octants.md)
used a different orientation and fitted a single parity.

The [code](gfn_family_four_early_words.py) verifies all
published positive hashes and checks one prime per word
per power by independent reciprocity. Every rule that
rejects a regular word solely for being absent from the
prime class would fail on these reduced data if it excluded
even one such word. Rules specific to a larger exponent
remain outside this conclusion.

## Explaining all 232 zero readings

At each prime divisor q, $\omega$ has order eight. The
eight roots are distinct and

$$
\prod_{j=0}^7(a-\omega^j)=a^8-1=3^{2^{v+2}}-1\bmod q.
$$

A zero occurs precisely when at least one such q has
$\operatorname{ord}_q(3)=2^k$ for some $k\le v+2$.
If P itself is prime, $a^h=1$ with h odd, so a zero would
force $a=1$. Keep that case eligible. All 232 cases here
satisfy $a\ne1\bmod P$. A separate product calculation
matched the eight-symbol event on every input.

A prime divisor q of $C^n+1$ must satisfy $8n\mid q-1$.
Indeed $2z^2$ has order $4n$, so $q=1\bmod8$ here.
Then two is a square modulo q and $2z^2$ has a square
root of order $8n$. For $2^{14}<q<2^{22}$ satisfying
that progression, checking $3^{2^{22}}=1\bmod q$
identifies all possibilities for power-of-two order.
The five rows below give divisibility counts followed by
the subset contributing a zero.

| q | k | Divisible at n = 2 | Zero at n = 2 | Divisible at n = 4 | Zero at n = 4 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 59,393 | 11 | 84 | 66 | 61 | 41 |
| 65,537 | 16 | 70 | 39 | 49 | 35 |
| 275,201 | 8 | 25 | 21 | 12 | 12 |
| 786,433 | 16 | 6 | 3 | 4 | 4 |
| 790,529 | 12 | 7 | 5 | 9 | 6 |
| Distinct inputs | | 192 | 134 | 134 | 97 |

At n = 4 one input was counted twice. Only one n = 2
zero survived the direct 22-bit screen. Extending just
that case through 26 bits found **8,972,801** at v = 28.
The prime divides the candidate and gives
$3^{2^{30}}=1$ modulo that prime. Thus 65,537 explains
only part of the observation. Even giving free immediate
rejection to all zeros at the 14-bit baseline saves at
most .02298% and .04390% of the respective full power
weights. All six primes are below $2^{24}$. At the
target exponent $n=2^{21}$, the progression above excludes
every one of them before any screen. Larger primes can
still produce zeros. The reduced rates give no basis for
projecting their frequency after the full screen.

## Reproduction and costs

Build [live.bin](gfn_family_four_even_census.md#replay) and use
the [one-thread environment](prime_thirteen_survival.md#reproduction).

~~~sh
run13 gfn_family_four_early_words.py live.bin
~~~

The fitted table digest on the M4 was
`94ebd792e3655e9ea3f8f8e2a69ef3531093981d9db4cc60ee521953f5f83a6c`.
The ordered n = 4 selection digest was
`8aabf8b71d1a249a76889ba9510a3676ee1f31d1a6ae9cf8c027462318aff735`.
The original run used 38.78 CPU / 38.81 wall seconds with
296,747,008 bytes peak RSS. Feature CPU was 4.161 and
3.786 seconds, selection .031 and .011 seconds, and
full-panel label recovery 15.057 and 12.899 seconds.
The zero follow-ups used 12.67 CPU / 12.81 wall seconds
and 6.57 CPU / 6.59 wall seconds. The integrated replay
also rechecks the $a\ne1$ condition. No accelerator,
target-scale test or campaign savings.
