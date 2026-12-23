# What a perfect small-factor screen would need to cost

A single screen across the 5,262,516 eligible labels would need to reject every number with a prime factor through about \(2^{10{,}037{,}461}\) to put 13 final tests at 50% modeled odds. The screen could spend **0.3122 seconds per label**. Repeated screening at gradually increasing depths gives a much larger allowance for the deepest calls.

One example uses 13 stages, then tests up to five randomly ordered survivors. The modeled lower estimate is **52.539%**, with an allowance of **2.463 milliseconds per cutoff bit per call** if cost grows linearly in the bit depth. A call at the final depth would get over 33 hours. The missing step is a filter that achieves the required coverage at those prices. Each depth \(b\) means ruling out **every prime divisor up to \(2^b\)**. In particular, ordinary trial division grows exponentially with the charged depth. These budgets describe requirements for a different algorithm.

## Inputs and time

Use \(N=5{,}262{,}516\) after the verified 31-bit sieve. Model survival at depth \(b\) by \(s=31/b\), the ratio of the usual rough-number densities. Every prime survives. For a label's initial prime probability use \(p=e^\gamma\,31/332192807\), approximately 166.20843 parts per billion, and also check 165 and 167 parts per billion. These assumptions extrapolate the rough density to very large cutoffs. They carry more uncertainty than the integer precision of the calculations. [Selection](proth_eta_band31.md) · [Density and dependence assumptions](proth_eta_histogram.md)

Reserve 1,000 seconds of setup in 365 days, leaving \(Y=31{,}535{,}000\) seconds. Charge \(T=2{,}256{,}001\) for each base-three Proth test and \(V=564{,}000\) once for independent verification of a success. The verification figure rounds up the earlier binary certificate projection of 563,987.76 seconds. The alternative full repeat uses \(V=T\). All budgets are for one serial T4 at the projected rate. Additional overhead consumes the filter allowance. [Test cost](shift_budget.json) · [Verification](mixed_suffix.md)

## Finite pool and immediate tests

First assume independent identically distributed labels. The chance that a survivor is prime is \(r=p/s\). To fit each \(j\)-th proof attempt after charging \(c\) seconds per filtered input, it must appear among the first

\[
n_j=\min\{N,\lfloor(Y-V-jT)/c\rfloor\}
\]

inputs. Test survivors as they arrive, stopping at a success or the time limit. Then the probability of a verified success in at most \(h\) attempts is

\[
P=\sum_{j=1}^{h}r(1-r)^{j-1}\Pr[\operatorname{Bin}(n_j,s)\ge j].
\]

Terms with \(n_j<j\) vanish. When the full screen fits alongside all attempts, set \(n_j=N\) throughout. Equivalently, condition on the exact survivor count \(D\sim\operatorname{Bin}(N,s)\) and average \(1-(1-r)^{\min(D,h)}\). Increasing the depth at fixed price can only remove composite attempts under nested screening, so integer bisection finds the crossing.

| Initial prime rate, parts per billion | First depth at 50%, 13 tests | Expected survivors |
|---|---:|---:|
| 165 | 10,135,566 | 16.096 |
| 166.20843, central | 10,037,461 | 16.253 |
| 167 | 9,974,899 | 16.355 |

With unlimited survivors the central crossing would be 9,684,209. The finite pool sometimes runs out before 13 attempts. Reserving all 13 leaves 1,642,987 seconds to screen the pool. With a full independent repeat, 12 attempts fit, the central cutoff rises to 10,897,520 and the screen can spend 0.41938 seconds per input.

Charging 3.742 seconds per input and testing immediately makes a deeper filter possible. The central crossing becomes 19,927,302 bits and the 165-part-per-billion crossing becomes 20,260,806. At the central crossing this allows 187.8 nanoseconds per cutoff bit, compared with 31.1 nanoseconds when the full pool must fit with 13 attempts. This example uses a fixed total price per label for the bisection.

## Increasing the cutoff in stages

Set \(b_j=31\cdot3^j\) for \(j=1,\ldots,13\). Start each stage on the preceding survivors and charge the full price from scratch each time. The final cutoff is 49,424,013 bits and the modeled mean final count is 3.301. The total expected charge at linear prices is

\[
\sum_{j=1}^{13} N\,3^{1-j} b_j=6{,}362{,}381{,}844
\]

cutoff bits. For a growth ratio \(a>1\), the approximate cost to reach a fixed depth scales as \(a/\log a\), minimized at \(e\). Three gives simple integer stages.

For the deadline, set \(L=\log(12/0.005)\) and \(\mu_j=N/3^j\). For \(j=1,\ldots,12\) stop and charge a failure if the survivor count exceeds

\[
\left\lfloor \mu_j+L/3+\sqrt{2\mu_jL+L^2/9}\right\rfloor.
\]

The modeled probability of any such stop is at most 0.005. This needs, at each depth, joint survival for any \(k\) distinct inputs bounded above by \(s^k\) for every \(k\). Indeed, expanding the exponential moment at \(u>0\) in powers of \(e^u-1\) bounds it by \((1+s(e^u-1))^N\), so the binomial Bernstein tail applies. A union bound suffices across stages. For the shared-residue model, each further prime can eliminate only one of the distinct multipliers below \(2^{31}\). Independent choices across primes give local joint upper bounds by the product of marginal survivals. Applying the stated numerical \(s\) as an upper bound is an additional assumption.

The stage input caps are

~~~text
5262516  1759400  587743  196652  65977  22239  7556
2602     916      334     129     53     25
~~~

This limits all runs to 7,906,142 calls and 7,994,582,622 charged cutoff bits. The following independent-label estimates use 165 parts per billion and already subtract 0.005.

| Final test slots | Modeled floor | Filter seconds with binary verification | Milliseconds per bit | Milliseconds per bit with full repeat |
|---:|---:|---:|---:|---:|
| 3 | 50.304% | 24,202,997 | 3.0274 | 2.8158 |
| 4 | 54.724% | 21,946,996 | 2.7452 | 2.5336 |
| 5 | 56.567% | 19,690,995 | 2.4630 | 2.2514 |

For other prices \(c_j\), sum each input cap times \(c_j\). A constant price permits 2.49059 seconds per call with five slots and binary verification. For resumable filters, use the actual incremental price at each stage.

## A check with weaker dependence assumptions

For the initial prime events use the [shared-residue joint bounds](proth_eta.md) through degree 13, with \(l=165/10^9\), \(u=167/10^9\), \(Z=2^{28}\). Write \(p_i\in[l,u]\) for individual probabilities. Compare the first 12 inclusion-exclusion terms with independent events of probabilities \(p_i\). The independent union is at least \(1-(1-l)^N\), itself bounded below by its first 12 terms. The degree-13 independent term bounds the first truncation error, and the joint lower bounds charge losses on the odd terms. The resulting probability of at least one eligible prime is at least

\[
\sum_{i=1}^{12}(-1)^{i-1}\binom Ni l^i
-\binom N{13}u^{13}
-\sum_{i=1,3,\ldots,11}\binom Ni u^i\frac{\binom i2}{Z-i-1}
>0.58034200.
\]

Before stage caps, let \(D\) be the final survivor count. If a prime exists, a random shuffle misses one designated prime in \(h\) slots with probability \(f(D)=\max(0,1-h/D)\), setting \(f(0)=0\). For any \(1\le j\le h\), the unconditional loss is at most

\[
\max_{d>h}\frac{1-h/d}{(d)_j}\;(N)_j s^j ,
\]

where \((d)_j\) denotes a falling factorial. This uses only the order-\(j\) joint survival upper bound for the final count. The ratio first stops increasing at the least integer \(d>h\) with \(jd^2+(j-h-jh)d-h\ge0\), obtained by comparing adjacent terms.

* At 14,000,000 bits and \(h=13,j=4\), the ratio peaks at 16. The modeled one-stage floor is **50.1196%**.
* At 49,424,013 bits and \(h=5,j=3\), the ratio peaks at 6 and equals \(1/720\). Charging the missed prime and the 0.005 stage allowance gives **52.5394%**. This derivation allows arbitrary dependence between prime events and survivor counts subject to the stated assumptions.

## Offline replay

~~~sh
rtk proxy nice -n 19 python3 -B proth_eta_stages.py
~~~

The [replay](proth_eta_stages.py) checks both finite-pool formulas around all three 13-test crossings at 55-digit working precision. It exhausts 16,384 seven-label outcomes for each of six schedules and computes the weaker-dependence bounds with rational arithmetic. To price a proposed implementation, call `stage_cost(cutoffs, prices)` with increasing cutoff bits and one nonnegative per-input price in seconds for each stage. It returns the input caps, nominal expected cost and capped total. Add setup, test and verification reserves separately.
