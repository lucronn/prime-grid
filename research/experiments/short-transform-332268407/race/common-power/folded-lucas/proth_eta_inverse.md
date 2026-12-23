# Computing a fresh interval from the candidate formula

Five more eligible numbers have verified factors above \(2^{34}\). The completed interval ends at **17,180,262,912**. The new count is **4,798,673 eligible**, with 440 separate unresolved special cases and 62,309,751 proven composites among the 67,108,864 positions. [Code and replay](proth_eta_inverse.py) · [Prior mask](proth_eta_band34.md)

| Position \(t\) | Verified divisor of \(1+(2+3t)2^{332192807}\) |
|---:|---:|
| 19,256,909 | 17,179,977,611 |
| 24,715,624 | 17,180,007,469 |
| 60,101,531 | 17,180,149,871 |
| 31,152,630 | 17,180,188,471 |
| 33,866,630 | 17,180,188,693 |

Two calculations use the existing roughness mask and the candidate formula. The first found these five witnesses before the reference scan. The second processes every original position in **13 polynomial multiplications** plus scalar work after building a short interval's prime product. It reproduced the two nearby hits in a selected positive control and cleared a separate previously untested interval of 512 integers. This reduction in work over the label range still requires covering the entire range of possible factors.

## A prime product from smaller binomials

For \(4\le X<Y\le2X\), let \(H=Y-X\), \(s=\max(H,\lfloor\sqrt Y\rfloor)\), and define
\[
 B(X,Y)=\binom{Y}{H},\qquad
 V=\prod_{X<p\le Y}p .
\]
The product defining \(V\) runs over primes. Compute \(B\) by an integer rising factorial and exact division. Remove every power of each prime through \(s\) by taking repeated gcds with the primorial of \(s\). Each remaining prime \(p\) occurs exactly once, since \(p>H\), \(p^2>Y\) and its unique multiple lies in \((X,Y]\).

To remove the remaining \(p\le X\), form
\[
 E=\prod_{\substack{q\ \mathrm{prime}\\q\le \lfloor Y/(s+1)\rfloor}}
        B(\lfloor X/q\rfloor,\lfloor Y/q\rfloor).
\]
Equal endpoints give the factor 1. For each unwanted \(p\), write the unique multiple as \(kp\), \(k\ge2\). Some prime \(q\mid k\) occurs in this product. Its interval contains \(kp/q\) and has length at most \(H<p\), so \(p\) divides the corresponding binomial. Conversely every numerator in \(E\) ends at or below \(\lfloor Y/2\rfloor\le X\). Dividing out the gcd with \(E\) leaves exactly \(V\). This construction lists only smaller auxiliary primes. It handles composite multiples even when they contain several small prime factors.

At the real exponent \(m=332192807\) compute one root
\[
 z=(-2-2^{-m})/3\bmod V.
\]
Every \(p\mid V\) divides the input at position \(t\) precisely when \(z=t\bmod p\). As \(p>2^{34}\), there is at most one such position in the original range. For the larger windows, recursively restrict \(V\) to a left half by taking its gcd with the left half's binomial. The complementary divisor gives the right half. Reducing \(z\) modulo these divisors needs no new power. At width 1,024 or below check possible odd divisors directly, discarding multiples of 3, 5 and 7. A match requires both an eligible offset and divisibility of the local product by the trial divisor. A composite divisor of that product would exceed the top of the interval.

## Thirteen multiplications over a composite ring

Another route finds the common factors without scanning individual possible divisors. For a short interval evaluate
\[
 F_d(i)=\prod_{r=0}^{d-1}(z-di-r)\bmod V .
\]
The values at \(i=0,\ldots,d\) determine this polynomial in \(i\). Begin with \(d=1\), values \(z,z-1\). For \(j>d\) use ordinary Lagrange interpolation
\[
 F_d(j)=\frac{j!}{(j-d-1)!}
   \sum_{i=0}^d
   \frac{(-1)^{d-i}F_d(i)}{i!(d-i)!(j-i)}\pmod V .
\]
One truncated polynomial multiplication by the series of reciprocal integers gives the sum at every needed index. All denominators are units because the largest index is 16,383. One inverse factorial and a backwards pass supply the inverses. Pair consecutive values via \(F_{2d}(i)=F_d(2i)F_d(2i+1)\) for the next level. The first 12 doublings retain \(2d+1\) samples, and the last retains 8,192, covering exactly \(8192^2=2^{26}\) positions.

The gcd of \(V\) with the product of all final values retains every prime hitting any raw label. Intersect with individual block values to locate the affected blocks. For a block divisor \(g\), if \(z\bmod g\) lies inside the block, all its primes hit that same label. Otherwise split by gcds with \(z-t\) in the affected block. Keep only eligible positions. The final product \(G\) of the retained divisors is the product of the distinct eligible hits.

The work for \(N\) consecutive positions with \(N\) a power of four uses polynomial lengths \(O(\sqrt N)\) and one convolution at each successive doubled length. In a low-priority M4 run, a separate monic product and multipoint remainder tree agreed on all 8,192 block values in each test. The interpolation code also passed 378 small direct block checks. On the two intervals below it computed the block values **4.56–4.70 times as fast** as the tree. The alternate tree timings exclude constructing \(V,z\) and extracting the matches.

| Window \((X,X+512]\) | \(V\) bits | Root and product | Interpolation | Extraction and word | Alternate tree | Eligible hits |
|---:|---:|---:|---:|---:|---:|---:|
| 17,180,262,400 | 715 | 0.00764 s | 0.16102 s | 0.00420 s | 0.75727 s | 0 |
| 17,180,188,416 | 783 | 0.00767 s | 0.21295 s | 0.00716 s | 0.97071 s | 2 |

The first window was held out until the polynomial calculation. The second was chosen after the larger scan to test two nearby hits, 222 apart. The polynomial method gave \(G=295158879713083158403\) on the second window.

## Reading the fraction from the product alone

Let \(P\) be the product of all eligible labels at entry. Both endpoints below are even and lie between \(2^{34}\) and \(2^{35}\). By the [harmonic identity](proth_eta_fraction_bit.md) the fractional part
\[
 \left\{-\frac{\binom{P^2-1}{Y}-\binom{P^2-1}{X}}{P^2}\right\}
 =\left\{\sum_{p\mid G}\frac1p\right\}
\]
depends only on new hits in this interval. Each contributing prime has only one multiple at or below \(Y\). The following readout works with \(G\) alone. It neither requires the individual factors as input nor constructs \(P\).

If \(G=1\) the sum is zero. Otherwise determine the unique possible count \(k\) with \(X^k<G\le Y^k\), subdividing when ambiguous. For \(k=1\) the sum is \(1/G\). For \(k=2\) and \(H^2<X\), writing the two primes as \(X+i,X+j\) gives their sum as \(X+\lfloor G/X\rfloor\). The desired fraction is this integer divided by \(G\). The two-hit example gives the 64-bit approximation **2,147,443,724** in units of \(2^{-64}\).

In general let \(A\) and \(M=G^{-1/k}\) be the arithmetic and geometric means of \(1/p\). Taylor's theorem for \(\log x\) around \(A\), with \(x\in[1/Y,1/X]\), gives
\[
 0\le\log(A/M)\le Y^2\operatorname{Var}(1/p)/2
   \le H^2/(8X^2).
\]
Use the variance bound by a quarter of the squared range. Since \(A\le 1/X\) and \(1-e^{-v}\le v\), one obtains
\[
 0\le\sum_{p\mid G}1/p-kM \le kH^2/(8X^3).
\]
An integer \(k\)-th root of \(\lfloor(k2^{72})^k/G\rfloor\) supplies the lower endpoint to 72 fractional bits. Choose the 64-bit grid point nearest the enclosure midpoint and check **both** endpoints for absolute error below \(2^{-64}\). When the bound is too loose, split the interval. On the first 393,216 integers above \(2^{34}\) with five hits, the enclosure width is at most 0.355469 units and the recovered word is **5,368,636,234**. The replay checks all three results against independent exact rational sums.

## Independent scan and scaling

The two larger intervals had prime products of 186,219 and 382,229 bits. The combined construction and tiled search took 1.692 CPU seconds, 3.097 seconds elapsed. Scanning all **16,740 primes** in the full 393,728-integer interval independently by FLINT primality and positive powers took **0.101 CPU seconds**. It found 65 raw hits, five eligible hits and zero new special cases. For each hit the positive power modulo the square confirmed exact multiplicity one. The replay checks the interval formula against 4,180 small prime products. The resulting low-bit-first mask has SHA-256 27af87a741d109490ca17c15e292be118fc0a2678bc6d06f89cc7802b983d8db. The function updated_mask() replays the verified exclusions from the prior mask.

The 0.173–0.228 CPU seconds per 512-integer window apply to tiny parts of a single depth increment. The next full increment would require **33,554,432** windows of that width. Even using the faster observed price throughout takes 67 CPU-days for one increment. The prime-product method is slower than the direct sieve on this interval.

More fundamentally, the combined bit lengths of explicit prime products for a whole interval \((X,2X]\) grow at least linearly in \(X\). For \(X\ge2^{34}\) a power of two, the central binomial coefficient exceeds \(2^{2X}/(2X+1)\). Primes at most \(\sqrt{2X}\) contribute at most \(\sqrt{2X}\log_2(2X)\) bits by the factorial valuation formula. Larger primes up to \(2X/3\) contribute at most \(4X/3\) bits by the elementary primorial bound. Primes strictly between \(2X/3\) and \(X\) contribute zero. Thus primes above \(X\) contribute over \(0.66X\) bits. Splitting into windows reduces peak memory while retaining this total. The [forward blocked calculation](proth_eta_strassen.md) avoids writing the prime product and has a different exponential cost.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_inverse.py
~~~
