# What can 23,300 extra square-count periods recover?

All 23,300 larger periods gave zero highlights at all **6,291,456** positions, both on the original grid and on the grid made entirely of composites. The smaller periods give identical masks on the two grids. Their combined observations still allow every label to be composite, even though the least common multiple of the larger periods exceeds \(2^{13619899007}\).

On fresh draws, choosing 14 positions from these observations gives a discovery probability below **0.005070%** under the information model below. Reaching 50% would require at least 138,074 guesses. This bound concerns the specified way of compressing square counts. Computing the exact count parities directly remains an open computational problem at prize size. [Replay](grid_parallel_pellfold.py) · [Fixed-point arithmetic](grid_parallel_pellfold.cpp) · [Original labels](grid_parallel_pellrows.md) · [Composite copy](grid_parallel_pellcheck.md)

## When the two lists cancel

Use \(b=166096405,\ R=2^b,\ n=2Y_i^2-z_{ij}^2\), with \(d=8\) or 16 as in the original grid. The target is the parity of positive odd pairs \(x^2+d y^2=n\). The cyclic version replaces equality by congruence modulo \(m=2^r u\), with r at least seven and u odd. It counts the first R odd x and the first \(R/4\) odd y.

For x, put \(T=m/4\). The square sequence has period T. Negation of the coordinate modulo \(m/2\) pairs every term with an equal term in reverse order, with no fixed odd coordinate. Each complete period vanishes modulo two. A prefix and its complementary suffix have equal parity tables. Reversing the suffix leaves a prefix of the same length. The two shortened lengths are therefore
\[
 s=\min(R\bmod T,(-R)\bmod T),\qquad
 s_y=\min((R/4)\bmod(T/d),(-R/4)\bmod(T/d)).
\]
The second formula applies the same argument to modulus \(m/d\). Since \(4\mid d\) and \(4\mid s\), \(s_y\le s/4\).

Consider every such calculation with \(s\le2^{45}\). An empty list gives zero. Otherwise \(r\le47\), \(32\mid s\), and \(u\mid R\pm s\). A highlight requires a short sum
\[
 1<t=x^2+d y^2<8s^2\le2^{93},\qquad t=9\bmod16,\qquad n=t\bmod u .
\]
At \(b=12\) the full and shortened cyclic convolutions agreed at every bin for both d, \(r=7\), and \(u=2^h\pm1,\ 2\le h\le5\). The tables had 1,592 odd bins in total.

## All periods with \(u=2^h\pm1\)

For \(h>45\) the residue of \(2^{b-r+2}\) modulo u is a signed power of two with exponent \((b-r+2)\bmod h\). Its distance to a multiple of u can meet the length limit only via a power giving \(s=2^a\), with \(5\le a\le45,\ h\mid b-a,\ 7\le r\le a+2\). The only alternative, the complement of \(2^{h-1}\) for the minus sign, is already too large after multiplying by \(2^{r-2}\). These conditions also suffice.

For \(h\ge128\) this gives 698 distinct h and 23,300 periods counting both signs and every allowed r. Their least common multiple contains \(2^{2(b-a)}-1\) for each a, using both signs at \(h=b-a\). Bound its log base two from below by summing \(2(b-a)-1\), then subtracting \(\gcd(2(b-a),2(b-a'))\) for each pair of distinct indices. This uses the gcd identity for powers of two minus one and gives 13,619,899,007.

For \(h<128\), all relevant periods divide the [preserved modulus](grid_parallel_pellcheck.md#the-full-size-control) because \(2^h+1\) divides \(2^{2h}-1\). For larger h, a single divisor \(2^g\pm1\) with \(g\ge128\) can rule out every short sum for many periods at once. Use the smallest \(g\mid h\) at or above the cutoff, requiring \(h/g\) odd for a plus target. For a minus target take a plus divisor if the quotient is even. This gives 273 checks.

Eight divisors shared a factor at least \(2^{93}\) with the wheel P. Both grids equal one modulo P, so a short sum greater than one is impossible there. Of the other 265 divisors, 98 divide the preserved modulus by the same small-h test. The two scans therefore needed \(432\cdot6291456=2717908992\) position checks.

## Checking a huge modulus with short arithmetic

For \(v=2^g+\epsilon\) and each of the six integer coefficients c of the quadratic \(n_{ij}\) in i and j, use
\[
 \frac{c}{v}=\sum_{k\ge1}(-\epsilon)^{k-1}c\,2^{-gk}.
\]
Read just the 96 bits below each cut in \(|c|\), keep the fractional part, restore the sign and use 64 fractional bits for the result. There are fewer than \(2^{22}\) windows since the coefficient sizes are below \(2^{29}\) bits. Each truncation costs less than \(2^{-96}\), and all omitted terms beyond the last window together cost less than \(2\cdot2^{-96}\). Each coefficient is within two units of \(2^{-64}\) on the circle.

Advance the quadratic by first differences in i using unsigned arithmetic. The worst combined rounding allowance is
\[
 2(1+1535+4095+1535^2+1535\cdot4095+4095^2)=50833412
\]
units. A short match has distance to an integer at most \(2^{\max(0,158-g)}\) units before rounding. Every minimum cleared both allowances.

| Grid | Divisor giving least clearance | Minimum rounded distance | Clearance after allowances |
|---|---|---:|---:|
| Original | \(2^{47977}+1\) | 1,037,290,503 | 986,457,090 |
| Additional copy checks | \(2^{133733}+1\) | 3,952,610,724 | 3,901,777,311 |

A separate calculation reduced the original coordinates at each of these two divisors, evaluated six positions by direct division, and interpolated the grid with quadratic differences. It located near-minima at zero-based row and column (316, 2736) and (1196, 865). Direct evaluation at those positions gave distances 1,033,056,144 and 3,954,683,604 rounded down. Twenty-four small test scans also agreed with direct arithmetic within their error budgets, including forced hits and a case where the modulus exceeded the input by 500 bits. The full replay took 23.78 CPU seconds excluding the compiler.

## All sufficiently large odd parts on a fresh draw

This step also covers odd parts outside the two power families. Use the [fresh sampling law](grid_parallel_pellrows.md#fresh-sampling-and-the-50-calculation). Condition on valid q and K. Write \(M=8qP<2^{135903557}\). The probability of even one short match anywhere over **all** \(u\ge2^{2048}\) is below \(2^{-196}\). The proof counts matches before any cancellation, so it applies when periods are chosen after seeing earlier answers.

For a fixed odd divisor \(D\mid u\) with \(2^{2048}\le D\le2^{10000000}\), the probability of \(n_{ij}=t\bmod D\) is at most \(2\tau(D)/D\). If D shares a factor of q, equality is impossible since that factor has 512 bits and the label equals one there. Otherwise, count pairs modulo \(\operatorname{lcm}(M,D)<2^{145903557}\). The [cone boundary estimate](grid_parallel_pellrows.md#fresh-sampling-and-the-50-calculation) costs less than a factor of two. The translation to column j preserves every original local condition.

For \(p^e\parallel D\) outside M, when two is a square modulo p the norm becomes a product of two coordinates by an invertible linear change. Grouping by valuation of the first gives at most \((e+1)p^e\) preimages. In the nonsplit case, a unit target has \((p+1)p^{e-1}\) preimages by the finite-field norm and smooth lifting. A nonzero target of valuation \(2j\) forces both coordinates divisible by \(p^j\) and gives the same bound after removing that power. Odd valuations are impossible and the zero target has at most \(p^e\) preimages. At primes of P only units are allowed, each with probability \(1/\varphi(p^e)\le(e+1)/p^e\). Multiplication proves the claimed estimate.

Each possible D divides \(N=R+s\) or \(R-s\). Rankin's inequality gives
\[
 \sum_{\substack{D\mid N,\ D\ {\rm odd}\\D\ge2^{2048}}}\frac{\tau(D)}D
 \le 2^{-512}\prod_{\substack{p\mid N\\p>2}}(1-p^{-3/4})^{-2}.
\]
Counting all odd primes in dyadic bands below \(2^{24}\), taking the largest cost in each band, bounds the product's log base two by 85.375 there. At most \((b+1)/24\) larger primes divide N, costing another 76.176 bits. Sum over two signs, at most \(2^{40}\) lengths, \(2^{89}\) possible t and fewer than \(2^{23}\) positions.

Any larger u with no divisor in the indicated range has a prime above \(2^{5000000}\), by multiplying factors up to the lower cutoff. At most 34 such primes divide each N. For each permitted residue pair modulo M, there are at most \(2R/M+1\) possible Y and at most \(2(2R/(Mp)+1)\) possible z per Y, since the translated quadratic has at most two roots modulo p. Dividing by the cone population at that residue gives at most \(64(1/p+M/R)\). Including these giant primes, the union bound is below \(7.30\cdot10^{-60}\).

For the two power families, all remaining useful h are at most 2,048. Take the union of 1 through 45 and the divisors of the 41 values \(b-a\) through 2,048. The product of \(2^{2h}-1\) over this set times \(2^{47}\) has at most 200,683 bits. Supply the selector every row start modulo that common modulus, plus the [previous public data and binary feedback](grid_parallel_pellcheck.md#combining-observations-on-fresh-grids). Simulate all larger tables by zero, charging any disagreement to the union bound above. The progression sieve with \(L=29992064,\ e=200683\) gives a per-position ceiling below \(3.621261\cdot10^{-6}\). Fourteen attempts, the short-interval loss and the union bound give the stated probability. Direct access to the full row starts is outside this model.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellfold.py
~~~
