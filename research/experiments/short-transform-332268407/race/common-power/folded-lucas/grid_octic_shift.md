# A common divisor list and a 26-bit location code

A single ordinary divisor list suffices to count the prime labels in **any subset** of the [5,504,563 remaining positions](grid_octic_layers.md). If exactly one prime is present, **26 normalized bits** identify its position. The [replay](grid_octic_shift.py) verified the decoder at every surviving position using simulated single hits. Reducing this code by one bit leaves **429,508 pairs** indistinguishable.

The valuation argument in the [quadratic-field calculation](grid_octic_second.md) suggests a simpler multiplicative weight made from ordinary divisor counts. It covers all groups at once. Its direct implementation still visits exponentially many terms. The 26 bits describe the output after division. Input precision and computing the sums remain the bottleneck.

## Three integer sums

Take \(M\) to be the product of any batch of [screened candidates](grid_octic.md). Fix a subset of the batch and let \(G\) be its product. Set \(\chi(d)=(d/7)\), let \(\tau\) count ordinary positive divisors and put
\[
 a_G(d)=\nu_2\tau(\gcd(d,G)),\qquad C_G(z)=\sum_{d\mid M}\chi(d)d\,z^{a_G(d)}.
\]
The three integers used below are \(C_G(1), C_G(1+2^{k-1})\) and \(C'_G(1)\). In particular \(C_G(1)\) is common to all masks, and the derivative uses the weight \(a_G(d)\) itself. To compute the latter directly, count how many entries of the same divisor list divide both \(d\) and \(G\), then count trailing binary zeros.

With \(k=124572225\), \(h=110730944\) and \(b=k-h-46=13841235\),
\[
 \begin{aligned}
 \#\{\text{selected prime labels}\}
 &=\nu_2 C_G(1)-\nu_2 C_G(1+2^{k-1}),\\
 -2^k C'_G(1)/C_G(1)
 &\equiv\sum_{\text{selected prime labels}} v^{-3}\pmod{2^b}.
 \end{aligned}
\]
For negative inputs take the valuation of the absolute value. In the ratio, cancel powers of two before inverting the odd denominator. For just the parity, the second line needs one normalized bit.

## Local proof

The function \(a_G\) is additive on coprime arguments. For \(p^e\parallel M\) put \(f=\nu_p G,\ x=\chi(p)p\). The associated factor of \(C_G\) is
\[
 C_p(z)=\sum_{j=0}^e x^j z^{\nu_2(1+\min(j,f))}.
\]
This formula permits shared and repeated prime factors, including partial overlap with the selected subset.

For a proper prime component, \(C_p(1)\) is odd if \(e\) is even. Otherwise the valuation is
\(\nu_2(1+x)+\nu_2(e+1)-1\). The [proper-divisor gap and multiplicity bound](grid_octic_row.md) give \(\nu_2(1+x)<h,\ e<2^{47}\), so the valuation is at most \(h+45\). The shift by \(2^{k-1}\) preserves that valuation. The integer derivative makes \(-2^k C'_p(1)/C_p(1)\) zero modulo \(2^b\).

A prime label \(p=N_v\) occurs once in the batch, has \(\chi(p)=-1\), and satisfies
\[
 1-p=2^k D_v,\qquad D_v\equiv v^3\pmod{2^{R-2}},\qquad R=41524074.
\]
If unselected, its factor is the constant \(1-p\). If selected, its factor is \(1-pz\). Its valuation drops from \(k\) to \(k-1\) at the shifted point. Its contribution to the normalized logarithmic derivative is \(p/D_v\equiv v^{-3}\bmod 2^b\). Summing the valuations and logarithmic derivatives proves both identities.

## Decoding one hit

For a single prime let \(r\) be the ratio in the second line reduced modulo \(2^{26}\). Since the odd units have exponent \(2^{24}\), raise \(r\) to \((-3)^{-1}\bmod2^{24}\) to obtain \(u=v\bmod2^{26}\). Then
\[
 j=\frac{u-134217731}{2}\cdot 7^{-1}\bmod2^{25}.
\]
All original indices lie in \([0,28758602)\), below \(2^{25}\). At 25 bits, indices separated by \(2^{24}\) have identical codes. For instance the two surviving inputs 134,217,885 and 369,098,909 both give 5,804,557. The replay counted all such pairs in the packed survivor list.

The ratio alone also detects existence for batches of at most 159,094 possible hits. For \(m\ge1\) hits, clear the odd denominator \(\prod v^3\) in the reciprocal sum. Its positive numerator is below \(m2^{87(m-1)}<2^b\) for \(m\le159094\). Hence a zero residue excludes all hits in such a batch. Splitting the survivors into 35 such batches suffices for this bound. Computing the two unnormalized sums is still expensive.

## Checks

Direct scans with no supplied factors at \(t=4,-24,32\) returned counts 1, 0 and 1. Using [small verified components](grid_octic_row.py) to generate two fixed divisor lists, all 32 masks at \(R=93\) and all 16 masks at \(R=3\) gave the correct counts. The normalized ratios matched to 91 bits and one bit respectively under their scaled bounds. The second list includes a shared factor and a square factor. All 5,504,563 simulated single-hit decodes matched their true grid indices.

One explicit full-grid list has at least \(2^{688071}\) entries even by the bound of eight labels per prime. The replay's nested divisor counting is slower still. A practical algorithm needs to compute the sums without materializing this list.

~~~sh
python -B grid_octic_shift.py
~~~
