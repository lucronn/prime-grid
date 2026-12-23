# Selection among products of archived Mersenne primes

Extending the [archive screen](grid_inspector_transfer.md) through
65,536 left **691** labels at the first qualifying exponent sum and
**690** at the next sum. The advantage for omitting the smallest input
reversed on the second panel. All 1,381 surviving primality decisions
remain open. [Replay](grid_inspector_bias.py)

## Two exact panels

Write \(P_s=2^s-1\) for each of the 43 listed Mersenne primes with
\(61\le s\le82589933\). Use \(Q_A=\prod_{s\in A}P_s\) and
\(N_A=1+(8Q_A)^4\). If \(k=\min A\), the smallest exponent occurs
once, so \(Q_A=\pm1+2^k\bmod 2^{k+1}\). In particular
\(\nu_2(N_A-4097)=k+14\). Omitting the 61 input increases the number of
fixed low bits from 75 to at least 103. The odd-prime effects can be
checked directly.

| Exponent sum | Minimum | Total | Clear through 4,096 | Clear through 65,536 | Conditional survival |
|---|---|---:|---:|---:|---:|
| 83,048,200 | 61 | 1,250 | 439 | 311 | 70.84% |
| 83,048,200 | above 61 | 1,315 | 500 | 380 | 76.00% |
| 83,048,201 | 61 | 1,273 | 447 | 338 | 75.62% |
| 83,048,201 | above 61 | 1,283 | 476 | 352 | 73.95% |

The direct scan uses all 1,614 possible primes \(p=1\bmod8\) in
range. A second check takes every 257th label in each panel and
compares the whole hit product to a gcd against all primes through
65,536. The uniform-unit model at p has four forbidden values among
\(p-1\) since \(8Q_A\) must have order eight. Its product of survival
fractions is 0.350394 at 4,096 and 0.264169 at 65,536. This predicts
677.6 and 675.2 final survivors in the two panels, respectively.

## How much can shared congruences buy?

For comparison with the [paired grid](grid_parallel_pelldiskmiddenserectsignsample.md)
assume a hypothetical common direct screen through \(T=2^{44}\).
For a set of eligible primes above T the local model prices complete
avoidance at the product of \((1-4/(p-1))^{-1}\). The bounds on this
product below are deterministic. Its interpretation as a prime-yield
multiplier assumes independent local survival and the same conditional
prime rate for survivors. At this depth we have no actual archive
screen.

Put \(S=580224705\), the sum of all exponents, and \(M=2^{43}\).
Grant each candidate free avoidance of every eligible p satisfying
even one of these conditions anywhere in the archive.

* Any two different subsets, including the empty subset, have
  \(N_A=N_B\bmod p\).
* \(2^j=\pm1\bmod p\) for any \(1\le j\le S\).
* Any \(N_A\) is congruent to any integer of magnitude at most a
  million. Use only differences that are nonzero as integers.

The local multiplier for the union is **below 2.304**. To see this,
cancel common factors in the first condition. No eligible p can
equal a listed Mersenne prime, since these are seven modulo eight.
Each remaining condition is divisibility of a nonzero
\(Q_U^4-Q_V^4\) with disjoint U,V. Unique factorization gives
nonvanishing. There are at most \((3^{43}-1)/2\) unordered pairs of
disjoint subsets. The base-two log of the product of all nonzero
integers in the three tests is bounded by
\[
 H=\frac{3^{43}-1}2(4S+1)+2(S+1)^2+2000001M(4S+16).
\]
The second term pays for both signs and every exponent. The last
pays for all residue choices. Hence at most \(H/100\) distinct
primes above \(2^{100}\) occur. Each contributes at most
\(4/(2^{100}-5)\) to log gain. For smaller primes use the entire
progression as follows.

### Pricing an interval of eligible primes

With \(\theta(x)\) the sum of log primes through x in the class one
modulo eight, use \(|\theta(x)-x/4|\le x/(840\log x)\) for
\(x\ge T\). [Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

Write \(a=\log T,\ b=w\log2\). For \(w>44\), the log multiplier
through \(2^w\) is at most
\[
 L(w)=\log(b/a)+\frac4{840}
 \left(\frac1a-\frac1b+\frac3{2a^2}+\frac1{2b^2}\right)
 +\frac{20}{T-5}.
\]
Indeed each log contribution is at most \(4/(p-5)\). Replacing
that by \(4/p\) costs at most \(20/(T-5)\) summed over all integers
by a decreasing integral. Partial summation of \(4/(x\log x)\)
against \(\theta\) gives the main log. Endpoint errors cost
\(4(a^{-2}+b^{-2})/840\), the integral error costs
\(4(1/a-1/b+1/(2a^2)-1/(2b^2))/840\).

The union bound on the product is therefore
\(\exp(L(100)+4H/(100(2^{100}-5)))<2.304\).
Even allowing arbitrary direct avoidance through \(2^{4839100}\)
gives a multiplier below 109,998. A 110,000-fold increase from
this source would need coverage beyond that point.

## Information from every other subset

A separate stochastic calculation lets each target observe every
other nonempty subset's divisibility at all primes in a fixed finite
list beyond T. Draw independent uniform units for the 43 factors
at each p, independent across primes. Retain a prior prime rate by
assigning survivors independent final draws with probability equal
to that rate divided by the modeled local survival probability.
Require the quotient to be at most one.

For any two different nonempty subsets the products are independent
uniform units. One input in their symmetric difference randomizes
one product after fixing the other, which is itself uniform.
Thus at a given eligible p, target and any companion strike are
pairwise independent with chance \(a_p=4/(p-1)\). The complete
companion vector V can have higher correlations.

Given V let \(b_p\) be the conditional target strike chance.
The log posterior multiplier is bounded by the sum of
\(Z_p=(a_p-b_p)_+/(1-a_p)\). Bayes' rule gives
\[
 E Z_p=\frac{a_p}{1-a_p}\,
 \operatorname{TV}(\mathcal L(V\mid\text{target hit}),\mathcal L(V)).
\]
Both distributions put at least \(1-Ma_p\) mass on the vector of
all misses by pairwise independence and a union bound. Thus the
distance is at most \(\min(1,Ma_p)\).

Pay \(L(45)\) up front and set \(Y=2^{45}\). At larger p,
\(Z_p\le B=4/(Y-4)\) and the mean sum is bounded by
\[
 \mu=16M\left(\frac Y{Y-5}\right)^2
       \frac{1/4+3/(840\log Y)}{Y\log Y}.
\]
For this, sum \(16M/((p-1)(p-5))\) by bounding the sum of
\(1/p^2\) with partial summation against \(\theta\), using weight
\(1/(x^2\log x)\). The main term is at most \(1/(4Y\log Y)\).
The endpoint error is at most \(1/(840Y\log^2Y)\).
Integrating the derivative of the weight times the error costs
at most twice this, by integration by parts with the upper
envelope \(x/(840\log Y)\).

For \(x=\log(1.057)-L(45)>\mu\), use the exponential moment
chord bound for independent \(Z_p\) in \([0,B]\). A union bound
over all targets gives
\[
 M\exp((x-\mu-x\log(x/\mu))/B)<10^{-40000000}.
\]
Thus the **1.057×** threshold applies simultaneously to each
target's posterior from its own permitted observations under this
model. A selection decision using a target's own strike via another
table would expose additional information. The model randomizes
the fixed archive residues and gives no unconditional bound on
actual primality.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_bias.py
~~~
