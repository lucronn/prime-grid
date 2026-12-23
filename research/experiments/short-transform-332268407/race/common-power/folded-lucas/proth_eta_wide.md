# A wide binomial probe for the fixed Proth batch

A random index with **166,096,452 bits** detects any fixed composite in the [34-bit selection](proth_eta_band34.py) with probability at least **99.9573537%**. The upper argument is always the candidate minus one. Seven independent indices shared across the 4,798,678 eligible labels bring the chance of even one composite passing all seven below \(2^{-56}\). This bound holds for the fixed labels, including repeated prime factors. An initial failure ends testing of that label.

A shuffled prefix of 3,840,000 labels has a **50.0633% modeled lower estimate** for discovery and verification in one T4-year if each comparison costs at most **7.0372 seconds**. A separate 14-stage plan allows 2.826 ms per bit of index width by starting with 139-bit indices. These targets require a fast algorithm for deciding the modular comparison. The replay verifies the bounds and small arithmetic examples. Obtaining even the first 139-bit-index comparison by expanding its binomial would typically involve about \(2^{138}\) terms. [Replay](proth_eta_wide.py)

## One index can cross many powers of a factor

For \(n=1+2^{332192807}(2+3t)\) and \(0\le k<n\), keep a label on the test
\[
 A_n(k)=(-1)^k\binom{n-1}{k}\equiv1\pmod n .
\]
A prime always passes by the product formula. A failure proves compositeness. Reserve the full base-three Proth test and an independent repeat for a finalist.

Fix \(p^e\parallel n\), \(m=n/p\), \(K=\lfloor k/p\rfloor\). In the product \(\prod_{i=1}^k(1-n/i)\), the factors with \(p\mid i\) combine **over the rationals** to the integer \(A_m(K)\). The remaining denominators are units, so \(A_n(k)=A_m(K)\bmod p^e\) even at \(k\ge p^2\). This extends the range of the [random-index tests](proth_eta_jumps.md) by using the [full quotient identity](proth_eta_binomial.md).

Call \(K\) good if \(A_m(K)=1\bmod p^e\). For two good positions \(K,K+h\) with \(1\le h<p\), use the integer recurrence
\[
 A_m(K+h)\prod_{i=1}^h(K+i)=A_m(K)\prod_{i=1}^h(K+i-m).
\]
The two products agree modulo \(p^e\). Their difference as a polynomial in \(K\) has all coefficients divisible by \(m\), with \(v_p(m)=e-1\). Consequently every such \(K\) is a root modulo \(p\) of
\[
 \frac{\prod_{i=1}^h(K+i-m)-\prod_{i=1}^h(K+i)}m .
\]
This has degree \(h-1\) and leading coefficient \(-h\), nonzero modulo \(p\). The argument works when a \(K+i\) is itself divisible by \(p\), because the recurrence multiplies by the whole denominator. Each gap therefore admits at most \(h-1\) starting residue classes.

## A sliding-window bound

Suppose \(2^a<p\le2^b\). Draw \(k\) uniformly from \(0,\ldots,X-1\) with \(X=2^{b+w}<n\) and \(w\ge a\). Write \(L=X/p\), \(J=\lceil L\rceil\) and let \(z\) count good positions in \(0,\ldots,J-1\). The pass probability is at most \(z/L\) since each quotient occurs at most \(p\) times.

Pad the good-position indicator by zeros. Count every length-\(D\) window meeting the interval, including windows extending beyond either end, where \(D<p\). The \(J+D-1\) counts sum to \(Dz\). A pair at gap \(h<D\) appears in \(D-h\) windows. Cauchy–Schwarz and the gap bound give
\[
 \frac{D^2z^2}{J+D-1}
 \le Dz+2\left\lceil\frac Jp\right\rceil
    \sum_{h=1}^{D-1}(D-h)(h-1)
 =Dz+\left\lceil\frac Jp\right\rceil\frac{D(D-1)(D-2)}3.
\]
Now \(\lceil J/p\rceil=\lceil X/p^2\rceil\). Dividing it by \(L\) gives at most \(1/p+p/X\), a convex function whose larger endpoint value is at most \(2^{-a}+2^{-b}\) for \(w\ge a\). Also \((J+D-1)/L\le1+D2^{-w}\). Thus a positive \(\rho\) is a sufficient pass bound if
\[
 \rho^2>(1+D2^{-w})\left[
 \frac{\rho}D+\frac{(D-1)(D-2)}{3D}(2^{-a}+2^{-b})
 \right].
\]
The replay checks this inequality using exact rationals. The first window length lies near \((6\cdot2^{34})^{1/3}\), obtained by optimizing the leading terms.

| Lower depth \(a\) | Coverage depth \(b\) | Extra bits \(w\) | Window \(D\) | Pass upper bound |
|---:|---:|---:|---:|---:|
| 34 | 105 through 166,096,418 | 34 or more | 4,688 | 0.000426463 |
| 240 | 166,096,418 | 256 or more | \(2^{81}\) | \((9/8)2^{-80}\) |

Keep \(X<n\) in both rows. The second row works in particular with 20,000 extra bits. All composites have a least prime divisor below \(2^B\), \(B=166096418\), since \(n<2^{332192835}<2^{2B}\). The eligible inputs have no factor through \(2^{34}\). With the first row at \(b=B,w=34\), write \(\rho=0.000426463\). Across the entire selection the bound \(N\rho^r\) is \(0.00037220\) at \(r=3\), \(1.588\times10^{-7}\) at \(r=4\), and \(1.232\times10^{-17}\) at \(r=7\), rounded up. This uses independent draws across rounds, allowing arbitrary dependence among labels.

## Seven probes with early stopping

Select a uniform subset of \(s\) current labels. Independently shuffle it and draw seven shared indices. Run each label until its first failure, proceeding to proof at the first all-pass label. The computational budget is 365 days less 1,000 seconds of setup and two 2,256,001-second [proof slots](shift_budget.json), leaving 27,022,998 seconds.

For a fixed subset let \(U\) be the total extra comparisons beyond the first for every composite, even those beyond the stopping point. Its expectation is at most \(s\eta\), where \(\eta=\sum_{j=1}^6\rho^j\). For example, 5.5 seconds per call gives a cap of 4,913,272 calls. With the full batch, \(E[U]\le2047.34\). Markov's inequality at \(4{,}913{,}272-N-6+1\) gives at most 0.01787 probability of a budget overrun on a path to a prime.

A sharper bound uses the shuffle. If the subset contains a prime, designate one before shuffling. Given the probe results, its rank \(R\) is uniform on \(1,\ldots,s\). Outside the event that a composite passes every probe, the first prime is reached by \(R+6+U\) calls. At cap \(s+6\), at most \(U\) ranks run late. Therefore, for **every subset containing a prime**, the success probability is at least
\[
 1-\eta-s\rho^7 .
\]
The fixed comparison capacity and this bound include the six additional calls on a prime. The shuffled rule needs no assumption on roughness rates beyond the verified trial depth.

### Transferring the prior prime-count comparison

The [new sieve](proth_eta_band34.py) excludes 463,838 of the prior 5,262,516 eligible labels by divisibility, leaving \(N=4{,}798{,}678\). It preserves the actual number \(K\) of primes in that eligible set. The 440 separately tracked special cases are outside this calculation. Use the earlier [degree-13 prime-count model](proth_eta_stages.md) for this unchanged count. Retaining its estimates after the sieve is a modeling assumption. The underlying screening error bound does not depend on it.

Write \(z=s/N\). Sampling without replacement misses all \(K\) primes with probability at most \((1-z)^K\) by multiplying the \(K\) conditional probabilities of omission. Hence the subset hit probability is at least the expectation of \(1-(1-z)^K\). This latter expression corresponds to thinning the original prime indicators independently with probability \(z\). It scales each inclusion-exclusion term of degree \(j\) by \(z^j\). The earlier lower comparison therefore applies with rates \(165z\) and \(167z\) parts per billion on the **original** 5,262,516 positions. Multiply the result by the shuffle bound above.

| Current labels selected | Maximum comparisons | Modeled floor | Seconds per call | Nanoseconds per index bit |
|---:|---:|---:|---:|---:|
| 3,832,985 | 3,832,991 | 50.0000036% | 7.0501 | 42.445 |
| 3,840,000 | 3,840,006 | 50.06337% | 7.0372 | 42.368 |
| 4,798,678 | 4,798,684 | 58.00944% | 5.6313 | 33.904 |

The first row is the numerical crossing of this model. Prime-density uncertainty is larger than its margin. The shuffled-prefix price assumes uniform all-in cost and includes all data movement. Seven shared indices require 1,162,675,164 independent bits before generating the subset and shuffle.

## A reduced-width schedule for linear cost

Use one independent shared index at each of 14 stages. Take \(b_j=35\cdot3^j\) for \(1\le j\le13\), and \(b_{14}=B\). The widths are \(b_j+34\) for the first 13 and \(B+256\) at the end, totaling **249,799,021 bits**. Every composite whose least prime factor is at most \(2^{240}\) has been in range since stage 2, hence passes all stages with probability at most \(\rho^{13}\). A larger least factor has final pass probability below \((9/8)2^{-80}\) from the second window bound. The batch error is below \(4.466\times10^{-18}\).

To price this schedule, define an ideal path for each label ending at the first stage covering its least prime divisor, or the last stage for a prime. A random probe can discard a composite even before its ideal crossing. For the ideal total cost \(C\), assume the [joint entry model](proth_eta_gates.md) with rates \(\min(1,1.10\cdot34/a)\) at the preceding cutoff \(a\). Charge one unit per full index bit. With moment parameter \(1.125\) divided by the sum of stage widths, the probability that \(C\) exceeds **9,264,565,143** units is at most 0.05.

Conditional on the fixed inputs, a composite surviving \(j\) extra stage boundaries has probability at most \(\rho^j\), and successive index widths increase by at most a factor of three. Therefore the expected excess charge is at most \(C\alpha\) for \(\alpha=3\rho/(1-3\rho)\). Markov's inequality bounds the loss at \(25C\alpha\) by 0.04. This separates the model for the ideal inputs from the actual random probe errors. The adjusted cap of **9,561,269,312 index bits** permits **2.826 ms per bit**. The resulting modeled discovery floor, including the full independent repeat, exceeds
\[
 (0.58034200-0.05)(1-0.04)-4.466\times10^{-18}>0.50912 .
\]
This budget charges fresh evaluations at every stage. It assumes the required comparison can be computed within a cost linear in its index bit length.

## Offline replay

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_wide.py
~~~

The replay checks 4,568 direct binomial residues including 3,449 cases with \(k\ge p^2\), 102 gap sets and the sliding-window second moments. It also checks 72 finite-population sampling comparisons and all 720 shuffles of six labels across 13 budgets. [Code](proth_eta_wide.py)
