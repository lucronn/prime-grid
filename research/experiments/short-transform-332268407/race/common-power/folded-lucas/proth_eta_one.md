# One signed binomial comparison per candidate or batch

One random multiplier and one random index suffice to reject all composites among the [4,798,678 eligible candidates](proth_eta_band34.md) with probability of any false pass below \(7.94\cdot10^{-18}\). Every prime always passes. This is a reduction in the number of coefficients needed. Computing even one coefficient at this width within budget remains open. [Checks](proth_eta_one.py)

## Parameters

Let \(W=2^m,\ m=332192807\) and \(n_j=1+W(2+3j)\) for \(0\le j<2^{26}\). All prime factors of the eligible labels exceed \(2^{34}\). A shared factor would have to divide \(3(j-i)\) for two distinct labels, so the inputs are pairwise coprime.

There are no proper powers among them. An even power is impossible modulo 3, since \(n_j=2\bmod 3\). If \(n_j=q^d\) with \(d>1\) odd, the odd geometric sum in \(q^d-1\) forces \(q=1\bmod W\). Then \(q^2>n_j\). Thus each composite has at least two distinct prime factors, and has some full prime power \(p^e\parallel n_j\) below \(2^B\), \(B=166096418\), since \(n_j<2^{m+28}<2^{2B}\).

Choose any partition into batches before sampling. In each batch let \(P\) be the product of its inputs. Use the same independent uniform draws
\[
  1\le t\le 2^{20000},\qquad 0\le k< X=2^{B+20000}
\]
across all batches. Compute
\[
 A_{tP}(k)=(-1)^k\binom{tP-1}{k}\bmod P.
\]
Keep label \(j\) when this equals 1 modulo \(n_j\). Any prime label exceeds \(k\), making each factor \(1-tP/i\) one modulo that prime. Fix a composite label and one of its small full prime powers as above. Write \(u=P/p^e\), a unit modulo \(p\).

## Small primes

For \(p\le 2^{240}\), the first \(e\) base-\(p\) digits of \(tP-1\) are maximal. The next 80 are the low digits of \(tu-1\). Lucas' theorem requires each of these to dominate the corresponding digit of \(\lfloor k/p^e\rfloor\) for a pass. With independent uniform words the probability is
\[
 \left(\frac{p+1}{2p}\right)^{80}.
\]
The multiplier interval splits into periods of \(p^{80}\), and the index interval into periods of \(p^{e+80}\). Their incomplete parts cost at most \(2^{-800}\) each since \(p^e<2^B\). The total is below \(2^{-79}\).

## Large primes

For \(p>2^{240}\), charge \(p\mid t\) at probability at most \(1/p\). Otherwise put \(M=tP/p\) and \(K=\lfloor k/p\rfloor\). Retaining just multiples of \(p\) in the product gives \(A_{tP}(k)=A_M(K)\bmod p^e\). The retained product is an integer and the omitted denominators are units. Two passing quotients at distance \(1\le h<p\) require
\[
 \frac{\prod_{i=1}^h(K+i-M)-\prod_{i=1}^h(K+i)}{M}=0\bmod p.
\]
Indeed cross multiplication in the binomial recurrence gives divisibility of the numerator by \(p^e\), while \(v_p(M)=e-1\). This polynomial has degree \(h-1\) with leading coefficient \(-h\), giving at most \(h-1\) starting residues. [Gap proof](proth_eta_wide.md)

Let \(L=X/p\ge2^{20000}\), \(J=\lceil L\rceil\), \(H=2^{80}\). Split the \(J\) possible quotients into blocks of at most \(H\) consecutive terms. Each block contributes at most one pass plus the number of passing pairs it contains. Summing the gap bound gives at most
\[
 \lceil J/H\rceil+\lceil J/p\rceil(H-1)(H-2)/2
\]
passes. Each quotient has probability at most \(1/L\). Including the charge for \(p\mid t\) gives probability below \(2^{-79}\). A union bound over labels proves the stated error with no independence assumption between labels.

## Cost of the missing step

This uses 20,767,053 shared random bytes after rounding up. The proof and independent repeat use the [existing T4 budget](proth_eta_stages.md). After setup this leaves 27,022,998 seconds for the entire screen. Under the [prior prime-count model and uniform subset calculation](proth_eta_wide.md) the following lower estimates include the false-pass allowance.

| Labels | Modeled probability | Available seconds per label |
|---:|---:|---:|
| 4,798,678 | 58.0342% | 5.63134 |
| 3,840,000 | 50.0847% | 7.03723 |

The model assumes these costs are achievable. The index itself has up to 166,116,418 bits. Direct multiplication requires an average of \((X-1)/2\) terms. A dense product of all inputs would occupy about 199 TB. [Recovering the prime product](proth_eta_prime_product.md) analyzes a larger index with a simpler output.

The replay checks the inequalities using rational arithmetic, exhausts 39,228 digit pairs, computes 17,289 direct binomial values, compares 25,956 Lucas residues and checks 4,992 digit boundaries.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_one.py
~~~
