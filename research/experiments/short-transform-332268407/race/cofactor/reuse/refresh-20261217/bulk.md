# Extracting many divisors with one GCD

For a composite Mersenne number \(M=2^p-1\), the GCD of \(M\) and a product of differences \(3^a\pm3^b\) extracts every prime divisor hit by at least one difference. This can recover the entire product needed for a prime complement in one operation. For example, with \(p=29\), \(M=233\cdot1103\cdot2089\) and \(D=(233-1)(1103-1)\), the GCD of \(M\) and \(3^{1+D}-3\) is \(233\cdot1103\). Testing the remaining cofactor for primality remains necessary.

**Under the order assumptions below, the estimated chance of hitting any prime divisor above \(2^{2048}\) is below \(5.47\times10^{-13}\)** across the archive. This grants free full powers, every pairwise comparison and free GCDs. Separately, the [archive model](proof.md) gives a 3.415–3.424% discovery estimate even granting every factor through \(2^{2048}\) across all 3,477 unfactored parents. The 2,092 verified PRP records give 2.017–2.021%. The model for the large factors concerns a specific family of GCDs. The small-factor model estimates the chance of a prime complement after complete removal.

## Scope and assumptions

* Use a preset list of at most \(2^{33}\) exponents per parent. For each unequal pair take \(E=2|a-b|\), with bit length at most \(2^{33}\). This includes a single power minus one by setting \(b=0\). One comparison covers both signs. Each multiplication of two signed powers increases the maximum exponent bit length by at most one. The fastest checked T4 step gives 4,717,184,765 updates in 365.25 days rounded up. Even a separate year per parent fits the cap starting with exponents through \(2^p\) for this archive. [Measured steps](../../../broad-screen/cuda/summary.json)
* For each prime \(q=2pk+1\), assume a probability of divisibility \(q\mid M\) at most \(1/k\). This is motivated by drawing 2 as a uniform quadratic residue modulo \(q\), where \(p\) of the \(pk\) elements satisfy \(x^p=1\). The actual base is fixed. The estimate assumes this envelope continues to apply after the selection of parents and exponents.
* Conditional on divisibility, model 3 as a uniform unit modulo \(q\) for the preset comparison. The calculation allows dependence between comparisons. It leaves open adaptive selection using factor information, systematic order correlations for the actual bases, and more general algebraic tests.
* The [public PRP reports](sparse.json) used here supply low residue words and certification metadata. Evaluating a GCD modulo \(M\) by this route requires the full powers or an equivalent computation. Comparisons modulo **already known** divisors require only small powers.

## Derivation

If \(q\mid M\), then \(q=2pk+1\) because 2 has order \(p\) for prime \(p>2\). A collision of either sign implies \(3^E=1\bmod q\). In a cyclic group of order \(2pk\) its modeled fraction is

\[
\frac{\gcd(E,2pk)}{2pk}\le\frac{\gcd(E,k)}{k}.
\]

For \(q>2^B\) use \(K=2^{B-32}\), since \(2p<2^{32}\). Sum over all integers \(k\ge K\), granting composite \(2pk+1\) the same weight. For \(s=3/34\), multiply each term by \((k/K)^s\ge1\), expand \(\gcd(E,k)=\sum_{d\mid E,\ d\mid k}\varphi(d)\), and extend positive sums. This yields

\[
\sum_{k\ge K}\frac{\gcd(E,k)}{k^2}
\le K^{-s}\zeta(2-s)\sum_{d\mid E}\frac{\varphi(d)}{d^{2-s}}
\le K^{-s}\zeta(2-s)
  \prod_{\ell\ \mathrm{prime},\,\ell\mid E}(1-\ell^{s-1})^{-1}.
\]

Let \(X=2^{34}\). For \(t=1/(2\log X)\), natural logarithms give

\[
\sum_{\ell\le X,\ \ell\ \mathrm{prime}}\ell^{-1}
\le\log\zeta(1+t)+t\sum_{\ell\le X,\ \ell\ \mathrm{prime}}\frac{\log\ell}{\ell}
\le\log(1+2\log X)+1.
\]

Here \(1-\ell^{-t}\le t\log\ell\), \(\zeta(1+t)\le1+1/t\), and \(\log(X!)\ge(X/2)\sum_{\ell\le X}\log(\ell)/\ell\) over primes by retaining \(\lfloor X/\ell\rfloor\) multiples. For small primes use \(\ell^s\le8\). At most \(2^{33}/34\) primes above \(X\) can divide \(E\). Bound the higher terms of each logarithm by \(-\log(1-z)-z\le z^2/[2(1-z)]\) with \(z=\ell^{s-1}\), then sum over all integers from 2 by integration. The log of the Euler product is at most

\[
8[1+\log(1+2\log X)]+\frac4{34}
+\frac1{2(1-2^{s-1})(1-2s)} < 40.405584.
\]

Using \(\zeta(2-s)\le1+1/(1-s)\) gives the following union estimates. Both include the 3,533 distinct archive parents, including those already factored.

| Assumed comparisons per parent | Divisor size | One comparison on one parent | Across archive |
|---|---:|---:|---:|
| One | \(q>2^{1024}\) | \(3.316\times10^{-9}\) | \(1.172\times10^{-5}\) |
| Up to \(2^{66}\) | \(q>2^{2048}\) | \(2.097\times10^{-36}\) | \(5.47\times10^{-13}\) |

## Offline replay

~~~sh
rtk proxy nice -n 19 python3 -B bulk.py
~~~

[Replay](bulk.py) evaluates the estimates with 60 decimal digits of working precision, checks 14,329 totient sums, and compares 684 signed GCDs of five fully factored small Mersenne numbers against direct divisibility. It finds 41 proper GCDs, including two with several factors.

The separate record check runs on all 63 listed divisors of 56 archived parents plus the 346 [recent records](recent.csv). Each passes \(q-1=2pk\), \(2^p=1\bmod q\) and \(3^{q-1}=1\bmod q\). These identities allow direct reduction of exponents for each listed divisor. For each of the 409 records the replay checks both signs on all pairs from \(0,1,p,2p,2^{\lfloor p/2\rfloor},2^{p-1},2^p-2,2^p\). Across 11,452 comparisons, all seven collisions occur on \(q=679179863\), where \(p=339589931\) and \(k=1\). These controls test the arithmetic. The largest listed divisor has 138 bits, so the large-factor estimates rely on the assumptions above.
