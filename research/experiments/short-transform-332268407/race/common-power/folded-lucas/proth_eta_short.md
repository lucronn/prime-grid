# Two shared short primes and one root count per probe

For the [clean list](proth_eta.md), two independent auxiliary primes below
\(2^{96}\) suffice in the [five-bit test](proth_eta_lambert.md) under
quadratic GRH. The probability that **any** composite passes both is
below **0.0896%** over fresh random draws. No assumptions on the
factorization of these inputs enter this bound.

I computed which equation to use for both probes on all 5,826,647
positions in **8.8 CPU seconds** on one low-priority Mac process.
Counting the roots of the selected equations at full size is open.
[Replay](proth_eta_short.py)

## Choosing one equation

Let \(n=1+2^m(2+3t)\) with \(m=332192807\) and \(0\le t<2^{26}\).
For an auxiliary prime \(P\) drawn as below, a zero residue \(n\bmod P\)
gives a proper factor since \(P<n\). Otherwise take
\[
 s=(n/P),\qquad
 D=\begin{cases}-P & s=1,\\ -3P & s=-1.\end{cases}
\]
Keep the position if the following count equals 1 modulo 29.
\[
 C_D(n)=\#\{x:0<x<n/2,\ x^2\equiv D\bmod n\}.
\]
Only \(2^m\bmod P\) is needed to obtain the residues for all \(t\).
Since \(n=17\bmod24\), reciprocity gives \((-P/n)=s\) and
\((-3P/n)=-s\). Only the equation with Jacobi symbol +1 can have
a solution. At a prime it has two opposite roots, so exactly one
lies in the interval.

To see the equivalence with the masked sum, for each prime \(p\mid n\)
write \(w_p=(-P/p)\), \(z_p=(3/p)\). For either unit radicand every
root modulo \(p\) lifts uniquely to each higher power of \(p\) by
Hensel's lemma. CRT and pairing opposite roots give
\[
 2C_D(n)=\prod_{p\mid n}(1+w_p)+\prod_{p\mid n}(1+w_p z_p)
  =2\!\!\sum_{\substack{d\mid n,\ (3/d)=1}}\!\!\mu^2(d)(-P/d).
\]
The first equality uses the fact that the unselected product vanishes.
Here \(P\) may be 3 modulo 4 since the identity only uses odd
denominators. An equivalent seed 1 modulo 4 is then \(3P\).

## Bias and early exit

Use the [integer-weighted prime sampler](twist_all.md) with
\(b=96,\ X=2^b\). Sample independently twice, once for each round,
sharing each prime across the whole list. In the sampler reject
nonprimes, then accept with probability \(A_P/(bX/4)\) using the
[rounded weight](twist_all.py). The weights of 2 and 3 vanish.
A draw dividing a given label rejects that label directly. Conditioning
on a unit for **that label only** therefore gives exactly the law
in the character bound. The common primes need no resampling.

For a composite with \(r\) distinct prime factors the only nonzero
count is \(2^{r-1}\). The family contains no proper prime powers
and 2 has order 28 modulo 29, so a collision requires \(r\ge29\).
For such a permitted \(r\), divide the masked sum by \(2^{r-1}\)
over the rationals to get the indicator of a pass. There are
\(2^{r-1}\) terms. The term at \(d=1\) is 1. Every other term is a
constant sign times the nonprincipal quadratic character \(P\mapsto
(P/d)\) on the units modulo \(n\). Its conductor divides \(n\).
By the smoothed character estimate under GRH for these characters,
the pass probability per composite is at most
\[
 \alpha=2^{-28}+\operatorname{bias\_bound}(96)
 <0.000012396 .
\]
Allowing a nonunit draw can only reduce this probability. For
\(N=5826647\) the expected number of composites needing round two
is at most \(N\alpha<72.226\). Independence of the two primes at a
fixed label and a union bound give \(N\alpha^2<0.000896\) for any
composite to pass both. Dependence between labels is allowed.

Stop at the first double pass and attempt the base-three Proth
proof and its independent repetition. Cap round-two calls at
100,000. If a prime exists, exceeding the cap before reaching
a double pass requires at least 100,000 composites to pass the
first round. Markov's inequality charges at most
\(N\alpha/100000<0.000723\) for this event.

Under the separate [density and joint assumptions](proth_eta.md),
the Bonferroni estimate for a prime in the list exceeds 0.58028.
Subtracting both losses with unrounded bounds leaves **57.866%**
as a conditional discovery floor. At 4.5 seconds per root count
including overhead, 1,000 setup seconds and two projected proof
slots of 2,256,001 seconds the budget is 31,182,913.5 seconds.
A root-count algorithm meeting this requirement is missing.

## Checks

The deterministic replay uses Python Random(290096) for reproducibility.
The example primes are 69212907821854823143701929701 and
15016380861814790011307389423. Fresh independent draws are required
for the probability calculation. For every clean label, store one
byte with the low two bits marking the negative signs in order. The
four counts are 1,456,733, 1,456,913, 1,457,703 and 1,455,298.
The SHA-256 of the bytes in label order is
`c75edb880bbeb5ce71214f8a9b0810a4cd68ff42da85c11c46edaa9644496bf4`.
Both signs were checked by Euler's criterion every 8,192 labels.

At small size, direct half-interval enumeration matched the masked
divisor sum in 1,248 cases including 85 with repeated factors. There
were 116 additional gcd exits. Four constructed 29-factor examples
produced genuine aliases for the chosen primes and both radicands.
Their counts used the local root formula.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_short.py --full
~~~
