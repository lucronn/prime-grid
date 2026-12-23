# Can a quadratic predict Mersenne prime exponents?

**One curve matched six of the 43 recorded exponents from #10 through #52.** Even allowing arbitrary integer-valued quadratics of either sign and arbitrary integer inputs, no curve matched seven. On #29 through #52 the maximum drops to three.

The unique best curve up to translating or reversing the index is
\[
                    f(n)=11n^2+3n+89 .
\]

| Input n | Exponent p | GIMPS index |
|---:|---:|---:|
| 0 | 89 | 10 |
| −2 | 127 | 12 |
| −7 | 607 | 14 |
| −14 | 2,203 | 16 |
| −17 | 3,217 | 18 |
| 338 | 1,257,787 | 34 |

Fitting only records #10–18 picked the same curve. In the next 32 records through exponent 80 million it matched once. There were 1,686 prime exponents on the curve in that later interval. At prize size the curve supplies 178 candidates in the [census](grid_census.md). The 13 shortest tests fit 365 days at the benchmark rate. Reaching 50% that year would require multiplying their baseline log miss rates in magnitude by **about 137,464**. The historical results give little support to such a gain.

[Replay](grid_exponent_curves.py) · [GIMPS records](https://www.mersenne.org/primes/) · [Saved records](../../ll-prefix/primes.html.gz) · [Prime Grid](<../../../../../../Explore Prime Grid.html>)

## Rechecking Euler's pattern

Wright's preprint reports seven exact matches on #10–52 for \(C(n)=n^2+n+41\). Exact membership requires \(4p-163\) to be an odd square. Only **2,203 and 9,941** match. The nearest integer to the inverse is \(\lfloor\sqrt{p-41}\rfloor\), since the rounding boundary for n is \(p=n^2+40.75\). The two examples in the abstract give \(C(2640)=6,972,281\) and \(C(11673)=136,270,643\), missing their targets by 312 and 9,198. For records #30–52 the mean absolute error is 2,604.696, agreeing with the note under Table 1. [Preprint v1](https://arxiv.org/pdf/2603.06579#page=1)

The distance below 0.1 rule selects six of the 43, including both exact hits. Generating p from integer n first makes the inverse distance zero for every generated p. In Table 7 the proposed exponent \(174,253,241=53\cdot3,287,797\) is composite, and \(C(15477)=239,553,047\), two below the listed value. [Candidate algorithm and table](https://arxiv.org/pdf/2603.06579#page=5)

## Exhaustive search without a coefficient bound

Every rational quadratic taking integer values on every integer has the form
\[
              F(n)=(A n^2+B n)/2+C,\quad
              A,B,C\in\mathbb Z,\quad A\ne0,\quad A+B\equiv0\bmod2 .
\]
This follows by evaluating at 0 and ±1. For each triple of distinct records \(p<q<r\), translate the input at p to zero and reflect so q occurs at \(u>0\). Allow the input v for r to have either sign. Then \(C=p\) and
\[
  s=2(q-p)/u=Au+B,\quad t=2(r-p)/v=Av+B,\quad
  A=(t-s)/(v-u),\quad B=s-Au .
\]
Enumerating the divisors u and v covers every possible triple. Discard nonintegral and degenerate cases and apply the parity requirement. Translations change B by multiples of \(2A\) and reflections change its sign. Keep \(0\le B\le |A|\) and use the invariant \(B^2-8AC\) to recover C. A curve covering at least three records appears through every triple of its records, so taking their union gives its complete coverage.

| Records used | Exactly 3 | Exactly 4 | Exactly 5 | Exactly 6 |
|---|---:|---:|---:|---:|
| #10–18 | 2,093 | 21 | 1 | 0 |
| #10–28 | 23,819 | 110 | 1 | 0 |
| #10–52 | 393,579 | 191 | 0 | 1 |
| #29–52 | 65,152 | 0 | 0 | 0 |
| #39–52 | 11,245 | 0 | 0 | 0 |

The full run considered 37,320,214 input pairs. An independent calculation translated the **largest** record of each triple to zero, tried 49,230,004 intersections and tested membership by square discriminants. The same 393,771 curves and histogram resulted. A separate search for monic integer quadratics used \(q-p=(x-y)(x+y+b)\) with b reduced to 0 or 1. Only \(n^2+n+101\) and \(n^2+n+4241\) attained four records, and none reached three on #29–52.

## Applying the curves on the grid

The installed viewer checked both reflected addresses for every curve value. Its small-prime test agreed with FLINT. Restrict the prize interval to \(332192807\le p<450000000\). The first available f exponent in the snapshot is \(f(5504)=333250777\), shown at zero-based column 5,997 and row 6,213 in the upper half. PrimeNet reported trial screening to 78 bits and no primality test on December 19 UTC. [Live record](https://www.mersenne.org/M333250777)

| Curve | Distinct values | Prime exponents | Listed | Lower prime neighbor listed | Upper prime neighbor listed | Reference upper tail |
|---|---:|---:|---:|---:|---:|---:|
| C | 2,987 | 1,000 | 407 | 367 | 410 | 0.1762 |
| f | 1,801 | 445 | 178 | 160 | 163 | 0.1008 |

Compare each prime exponent with the adjacent primes. The triplets are disjoint within each row. Conditional on k listings in a triplet, an exchangeable target has probability k/3 of being listed. Independent triplets for f give the reference \(25+\operatorname{Binom}(182,1/3)+\operatorname{Binom}(122,2/3)\). Listing requires an unassigned, unfactored and untested candidate in the snapshot. This comparison measures selection into that list. The status of the corresponding giant numbers remains open.

## How strong would the selection effect have to be?

For historical prime exponents use the [coarse rate](principal_mersenne.md#discovery-budget) \(u_p=e^\gamma\log_2(p)/p\). The independent model gives a 12.35% chance of at least one prime among the 1,686 curve exponents above 3,217 and below 80 million. Restricting to \(100000\le p<80000000\) gives 1,606 prime exponents with a 2.24% chance of at least one. Both intervals include the same single hit. The cutoff matters. These are retrospective comparisons, since I inspected the full list before choosing the splits. The GIMPS ranking of #52 remains provisional. Both comparison intervals end below #51.

For the 178 prize candidates use the [individual screening rates and T4 timing](grid_census.md#costs-and-assumptions). Only 62 fit the measured transform. Grant the same 6.690 ms step time to every candidate. The 13 shortest runs take 338.97 days and the 14 shortest take 365.50 days before proof costs. At baseline, the best 13 by modeled chance give **0.000504%**, and all 178 give **0.006005%**.

As a sensitivity check, use \(h_p=-\log(1-u_p)\) and give curve positions independent miss probabilities \(\exp(-\lambda w_p)\) for \(w_p=h_p(p/10^8)^\alpha\). A positive \(\alpha\) lets the advantage grow with exponent size. For the 1,606 historical inputs the probability of at most one hit is
\[
           e^{-\lambda\sum w_p}\left(1+\sum_p(e^{\lambda w_p}-1)\right).
\]
I solved for the coefficient making this probability 5% and checked it by updating zero-hit and one-hit probabilities directly. For the annual ceiling grant the 13 largest weights regardless of cost. The coefficient needed for 50% is \(\log 2\) divided by their sum.

| Growth α | λ needed for 50% in 13 | λ at historical 5% tail | Chance in 13 at that tail | Chance in all 178 at that tail |
|---:|---:|---:|---:|---:|
| 0 | 137,464 | 210 | 0.106% | 1.25% |
| 0.5 | 74,915 | 1,847 | 1.69% | 19.55% |
| 1 | 40,826 | 7,055 | 11.29% | 80.45% |
| 1.5 | 19,425 | 15,191 | 41.84% | 99.90% |

The 5% comparison is specific to these assumptions about transfer between screens and exponent sizes. It gives a way to stress-test the rule without treating the six retrospective matches as a prospective hit rate. The short list alone supplies no verified improvement in time to discovery.

The offline run took 7.67 seconds elapsed on a low-priority Mac process with one arithmetic thread and a peak resident size of 392 MB. It used the existing HTML viewer and saved PrimeNet data.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_exponent_curves.py
~~~
