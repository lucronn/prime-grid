# Can the highlighted groups guide a short search?

The [group calculation](grid_parallel_sqjointmarks.md) gives 157,282
disjoint classes, each containing a solution of \(2\cdot3^E-t^2=p s^2\).
The [size bound](grid_parallel_sqjointsize.md) gives at least 192,114,381
digits for each underlying prime. The exponent \(E=3^{201326595}\)
itself has 96,057,198 digits. We still need the value of one prime and
a reproducible primality proof. [EFF rules](https://www.eff.org/awards/coop/rules)

I checked two ways of using the pattern.

* **Uniform sampling in the guaranteed classes.** The fraction of
  coordinates giving any prime times a square in each class is below
  \(10^{-96057185}\). The calculation allows refining the class to
  a combined modulus of up to a million bits and conditioning on
  divisibility by primes through four million.
* **Ranking positions on the [random strip](grid_parallel_sqjointpick.md).**
  The chance that 14 selected survivors contain even one prime, or
  one prime times a square with a prime of at least 100 million digits,
  is below **0.003082%**. The strip uses a different, feasible-size
  exponent. This bound is over its uniform random start, conditional
  on the constructed factors, the chosen cell and every prime-divisibility
  flag through four million. The list of positions can use all those inputs.
  A 50% chance would require at least **227,170** positions with this
  information. This is a necessary count, with no guarantee of success
  at that count. A single device processing that many positions in
  365 days would have at most **138.83 seconds per position** on
  average, including setup and verification.

The second result is a bound on a specified selection rule. It leaves
open a calculation that learns which smaller subset contains a mark,
or a selector using additional information about the start. Screening
a new random strip and then reading a mark directly would use such
additional information. The bound concerns coverage of positions.
The cost of testing a position and the discovery time are separate
unknowns. [Replay](grid_parallel_sqjointaudit.py)

## Check on actual grid selections

I reran the two integer walks, the independent sieve using the installed
Prime Grid, and the modular period checks. They reproduced 157,307
source marks and 25 inherited marks. In the first resulting class,
\(t=1\) gives \(2\cdot3^E-1=423\bmod47^2\). This excludes the first
representative because the required prime exceeds 47. At least 90,452
of the 157,282 first representatives fail the analogous small-divisor
check. This tests one position per class.

The [two fixed Lucas strips](grid_parallel_sqjointmarks.md) are a
separate experiment. Across 482,132 positions, 4,513 were highlighted.
The comparison below starts after trial division through 65,536.

| Exponent | Eligible | Highlighted | All through 4 million | Highlighted through 4 million | Random mean |
|---:|---:|---:|---:|---:|---:|
| 231,211,027 | 7,612 | 82 | 5,562 | 60 | 59.92 |
| 231,211,031 | 68,205 | 937 | 49,889 | 682 | 685.37 |

For each row use the hypergeometric distribution obtained by sampling
the indicated number uniformly without replacement. The sum has mean
745.2913 and standard deviation 14.0532. The observed 742 is 0.2342
standard deviations below that mean. This is a descriptive comparison
of survival under trial division. Primality of the survivors is open.
On the smaller tests with exact prime checks, the two selections gave
308 and 19 primes against corresponding reference means 312.34 and
16.86. Neither fixed Lucas strip is covered by the random-start bound.

## An upper bound from residue counts

Use \(T=2\cdot3^e\) for odd e and \(n(t)=T-t^2\). Let t be uniform over
H consecutive terms of an arithmetic progression with step Q. Write
\(C=4000000\). For primes \(q>C\) with \(q\nmid Q\) and six a quadratic
residue, \(n(t)\) has two simple roots modulo q and two modulo \(q^2\).
Call these primes eligible. The two possible events at each prime have
the following exact means over a period.

| Event | Mean \(\delta_q\) | Period |
|---|---:|---:|
| Divisibility by q | \(2/q\) | q |
| Valuation exactly one | \(2(q-1)/q^2\) | \(q^2\) |

Use one event type throughout a calculation and write \(I_q\) for its
indicator. For squarefree d composed of eligible primes include
\[
 W_d(t)=\prod_{q\mid d}\frac{\delta_q-I_q(t)}{1-\delta_q},
 \qquad g(d)=\prod_{q\mid d}\frac{\delta_q}{1-\delta_q},
 \qquad G=\sum_{d\le R}g(d).
\]
The index 1 contributes one. At positions avoiding every event through
R, \(\sum_{d\le R}W_d=G\). Over a complete joint period,
\(W_d W_f\) has mean zero for distinct indices and \(g(d)\) when they
agree, by the Chinese remainder theorem. Thus the squared sum has
mean G. The replay checks this identity entry by entry on complete
periods of length 2,185 and 9,025.

For an incomplete period, the count of each residue differs from its
mean by at most one. With ordinary divisibility the sum of absolute
local weights over a prime period is 4 for a single factor and
\(2+4/(q-2)\le4\) for two factors. Hence the sum of absolute values
of \(W_d W_f\) over its period is at most
\(4^{\omega(df)}\le(df)^{1/10}\), since \(C>4^{10}\). Summing the
errors over at most \(R^2\) pairs gives the first bound below.
For valuation one each product has absolute value at most one and
period at most \(R^4\). Using \(G\ge1\) in the errors gives
\[
 \Pr(\text{no event through }R)\ \le\
 \begin{cases}
  1/G+R^{2.2}/H&\text{ordinary divisibility},\\
  1/G+R^6/H&\text{valuation one}.
 \end{cases}
\]

## Lower bound for the denominator

Let \(\chi\) be the quadratic character of six modulo 24, positive at
\(1,5,19,23\), negative at \(7,11,13,17\) and zero elsewhere.
Every nonempty initial sum of \(\chi(k)/k\) exceeds 0.83.
The first trough at 17 is \(70662/85085\). From each trough the
four positive terms precede and exceed the next four negative terms
in absolute value, so successive troughs increase. For
\(a(n)=\sum_{k\mid n}\chi(k)\), this gives
\[
 \sum_{n\le R}\frac{a(n)}n
 =\sum_{m\le R}\frac1m\sum_{k\le R/m}\frac{\chi(k)}k
 \ge0.83\log R .
\]
All \(a(n)\) are nonnegative by multiplicativity. Associate to n
the product d of eligible primes occurring **exactly once** in n.
Their contribution to \(a(n)/n\) is \(\prod_{q\mid d}2/q\le g(d)\)
for either event type. Sum the remaining factors without the size
constraint to obtain an upper bound.

* The primes 2 and 3 contribute at most 3 together. Inert primes
  contribute at most \((1-2^{-2})(1-3^{-2})\zeta(2)\), for a
  combined factor of \(2\zeta(2)\).
* For split primes through C the product of \((1-1/q)^{-2}\) is
  less than 8.094. The visualizer and an independent sieve agree
  on all 283,146 primes, including 141,525 split primes. The replay
  uses an exact integer product comparison.
* All excluded split primes above C together are allowed
  \(\sum 2/(q-2)\le 1/40\), so their factor is at most
  \(\exp(1/40)\). The allowance covers the prime divisors of a
  modulus up to \(2^{1000000}\), the 216,697 primes of 512 bits
  used below, a number up to \(10^{555}\), and one more prime.
  Indeed there are at most \(1000000/21+555\log(10)/\log C+1\)
  such primes outside the 512-bit list.
* At each eligible prime the higher powers contribute at most
  \(\sum_{k\ge2}(k+1)q^{-k}\le4/q^2\) in addition to one.
  Their product is at most \(\exp(4/C)\).

Combining gives
\[
 0.83\log R\le G\,2\zeta(2)\cdot8.094\exp(1/40+4/C)
 \quad\Longrightarrow\quad 1/G<33/\log R.
\]

## The feasible-size strip

Fix any construction satisfying the [strip conditions](grid_parallel_sqjointpick.md).
Here \(e=209592651,\ M=2^b3^h\le2^{1000000}\) with \(b,h\ge1\),
and F is the product of the accepted primes. For
\(0\le j<2^{27}\) take \(t_j=A+MFj\), where A is uniform among
more than \(2^{54149000}\) consecutive starts of the specified
progression of step MF. The construction guarantees \(n(t_j)=1\bmod F\)
and \(3T/4<n(t_j)<T<10^{100001109}\).

Condition on A modulo the full primorial through C. These residues
determine divisibility by every prime through C, so a rule using just this
information, the cell and the construction can fix its list of j's
here. Independent randomness of that rule can also be fixed. For each
j the remaining \(H_0\) possibilities form a progression of step
\(\operatorname{lcm}(MF,C\#)\). The primorial uses 5,766,919 bits, so
\(H_0>2^{54149000-5766919-1}\).

If a surviving position gives \(n(t_j)=p s^2\) with p prime of at
least 100 million digits then \(s<10^{555}\). Either \(s=1\) or
all its prime factors exceed C. Also s is coprime to the step.
There are at most \(\tau(s)\) roots modulo \(s^2\), since there are
at most two per prime power. Each root leaves
\(H_0/s^2\) positions up to a rounding error of one. In every
such progression the new length H has \(\log H>33500000\).
Take \(\log R=15000000\). Since \(p>R\), every eligible prime
through R must miss the label. Primes dividing s are excluded by
the new step. Ordinary divisibility bounds the conditional fraction by
\(33/15000000+\exp(-500000)\).

Sum over the roots and s. Rounding multiplies the result by at most
\(1+\exp(-33500000)\), since \(s^2/H_0\) is smaller than the second
term. The weight from the possible s is at most
\[
 1+\sum_{s>C}\frac{\tau(s)}{s^2}
 \le1+\frac{2(2+\log C)}C .
\]
The inequality follows by partial summation from
\(\sum_{s\le x}\tau(s)\le x(1+\log x)\). The resulting bound is
below **0.000002201 per selected survivor**, even including eligible
prime cores with a square multiplier. The union bound over a fixed
list needs no independence among its positions. It also covers a
list tested until its first success. Feedback beyond the stated
information could change which positions are chosen.

## The guaranteed classes at the enormous exponent

At \(e=E=3^{201326595}\) take any full signed residue class with
modulus at most \(2^{1000000}\), including the sign and oddness
requirements. Optionally fix its residue modulo \(C\#\) as well.
Throughout \(|t|<\sqrt T\) the resulting progression has
\(H>\exp(0.54E)\) terms. Put \(\log R=E/20\). A number \(ps^2\)
has **at most one** prime of valuation one.

Apply the valuation-one bound for no events. For exactly one event
at q, exclude q when defining the weights and multiply the square by
\(I_q\). The main term now has an additional factor \(\delta_q\)
by the Chinese remainder theorem. The period in the rounding error
gains at most \(q^2\le R^2\), with at most R choices of q. Thus
\[
 \Pr(n(t)=p s^2)\le
 \frac{33}{\log R}\left(1+2\mathrm e\log(1+\log R)\right)
       +\frac{R^6+R^9}{H}<10^{-96057185}.
\]
Here \(\sum_{q\le R}1/q\le\mathrm e\log\zeta(1+1/\log R)
\le\mathrm e\log(1+\log R)\) with the sum over primes.
The estimate also covers uniform sampling among screen survivors
by averaging over their compatible primorial residues.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointaudit.py
~~~
