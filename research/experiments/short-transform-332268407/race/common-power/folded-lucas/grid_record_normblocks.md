# Exactly which extra points can short binary blocks find?

The [addition tree](grid_record_normscan.md) associates a point to each of our 100-million-digit candidates. A second primitive point at the same value proves compositeness. I constructed a second point for every one of the **2,912,127** new factor records. The calculation used 0.704 CPU seconds in one low-priority thread, given the divisors. Each coordinate used just two shifted integers and one division.

The converse limits this shortcut. With any common denominator through 536,838,145, even **17 arbitrarily placed signed 64-bit blocks** per coordinate at shared positions can detect **zero further composites** among the 13,075,787 remaining candidates. The same holds for 250,146 positions on a regular grid of any positive integer stride. The result applies to this representation of a point. The full tree also has points with other encodings.

[Replay](grid_record_normblocks.py) · [Full-scale point construction](grid_record_normblocks.cpp) · [Different restriction from dyadic phases](grid_record_phasepair.md) · [Rank of a general linear reader](grid_record_normrank.md)

## Points and denominators

Put
\[
 r=166096393,\quad T=2^r,\quad c=2^{27},\quad
 J=189812531,\quad Z=536838145 .
\]
For the [signed strip](grid_translate_family.md) take odd \(|j|\le J\) in the four eligible classes modulo 12 and set
\[
 \gamma=1+(j+c\sqrt2)T,\qquad N=-\gamma\bar\gamma=2(cT)^2-(1+jT)^2 .
\]
A point means \(\alpha=x+y\sqrt2\) with \(0<x<y\), \(\gcd(x,y)=1\), \(\alpha\bar\alpha=-N\). The known point comes from reducing \(\gamma\) by a unit and choosing the signs. This reduction identifies conjugates.

Each distinct prime dividing \(N\) splits in the Euclidean ring \(\mathbb Z[\sqrt2]\). The primitive condition puts its entire exponent on one of the two conjugate ideals. This gives \(2^{\omega(N)-1}\) points by [unit reduction](grid_record_pellstrip.md). No candidate is a proper power. It is 7 modulo 8, and if \(N=a^k\) for odd \(k\ge3\), then \(2T\mid N+1\) implies \(2T\mid a+1\). This gives \(a^k\ge(2T-1)^3>2c^2 T^2\).

The least positive denominators of
\[
                    \alpha/\gamma,\quad \alpha/\bar\gamma
\]
are coprime and multiply to \(N\). In fact, a prime power \(q^e\parallel N\) occurs in exactly one denominator, the one with the opposite choice of ideal. Thus each reduced point corresponds to an unordered pair \(d,N/d\) with \(\gcd(d,N/d)=1\). The known point corresponds to \(1,N\).

**Exact criterion.** A second point can be written
\[
          D\alpha=\sum_{\nu=1}^{17}(a_\nu+b_\nu\sqrt2)2^{e_\nu},
 \quad 1\le D\le Z,\quad e_\nu\ge0,\quad |a_\nu|,|b_\nu|<2^{64}
 \tag{1}
\]
if and only if the smaller denominator of that point is at most \(Z\). Zero coefficients are allowed. Consequently the factor screen exhausts this entire search. On a survivor, every nontrivial denominator has a prime divisor greater than \(Z\).

## Constructing two blocks

Suppose \(d\le Z\) is the smaller denominator, conjugating \(\alpha\) first if needed. Then \(\eta=d\alpha/\gamma\) is integral of norm \(d^2\). We have \(d\alpha=\eta+\eta(j+c\sqrt2)T\). To bound both coefficients use the two real embeddings. For any reduced point each absolute embedding lies between \(\sqrt N/(1+\sqrt2)\) and \((1+\sqrt2)\sqrt N\). For \(\gamma\) the larger absolute embedding divided by \(\sqrt N\) is at most
\[
   \frac{\sqrt2 c+J+1}{\sqrt{2c^2-J^2-1}} <(1+\sqrt2)^{12}.
\]
It follows that each coordinate of \(\eta\) is bounded by \(Z(1+\sqrt2)^{13}<2^{48}\). Since \(0<x<y<\sqrt N\), each high coefficient has magnitude at most \(Z\sqrt2 c+1<2^{58}\). This proves sufficiency, even with a pair of 58-bit blocks.

For a [recorded divisor](grid_record_normhits.u32le) \(p\), the [independent verifier](grid_record_normcheck.cpp) established \(p\parallel N\). Write \(w=-(j+T^{-1})/c\bmod p\). Use consecutive Euclidean remainders of \(p,w\) until the first \(u<\sqrt p\), writing \(u=vw\bmod p\). The preceding remainder and the two continued-fraction denominators give \(|v|<\sqrt p\). Hence \(u^2-2v^2\) is a nonzero multiple of \(p\) strictly between \(-2p\) and \(p\), so equals \(-p\).

Now \(\beta=u+v\sqrt2\) satisfies \(p\mid\beta\gamma\) in the ring, and \(\beta^2\gamma/p\) exchanges the chosen ideal at \(p\). All other primes keep their orientation. This is a second primitive point after reduction. Multiplication by \(3\pm2\sqrt2\) reduces it in at most seven steps, since the unreduced embedding ratio to \(\sqrt N\) is below \((1+\sqrt2)^{14}\) in either embedding.

For the two [highlighted pixels](<../../../../../figures/Sixteen steps in Prime Grid.png>), write \(px=x_0+x_1T,\ py=y_0+y_1T\).

| \(p\) | \(j\) | \(x_0\) | \(y_0\) | \(x_1\) | \(y_1\) |
|---:|---:|---:|---:|---:|---:|
| 522,987,967 | 6,226,743 | −551,278,209 | −123,270,536 | 29,657,514,813,581,129 | 73,223,734,760,744,904 |
| 522,463,679 | −99,300,415 | 1,159,420,323 | 731,876,762 | 81,330,753,109,939,427 | 82,939,095,354,629,914 |

The replay checks both divisions, reduction, the three norm coefficients and the nontrivial denominator on all 2,912,127 records. The largest observed coefficient magnitude was 101,678,430,506,756,398. The records cover 2,721,213 previous trial survivors plus 190,914 previously known composites. On the actual viewer curve \(2^{29}-z^2\) the two denominators matched every coprime factor pair on 7,662 labels, including 1,447 primes and 15,135 additional points. Direct enumeration checked all points for 145 of these labels.

## Lifting an arbitrary sparse point

For necessity adapt the [shifted-grid determinant argument](principal_norm_offsets.md) to a target whose known norm representation already exists. If \(D\) is even, divide out its power of two and shift the terms down. The terms now below exponent zero have an integral sum because all the others are integral. Merge them at zero. This preserves the bound of 17 positions and the coordinate-wise sum of absolute coefficients \(\le17(2^{64}-1)\). The remaining denominator is odd, so \(x\) odd forces support at zero.

Expand \(\operatorname{Norm}(D\alpha)-D^2\operatorname{Norm}(\gamma)=0\) using (1). Its exponents are pair sums of the shifts and the three target exponents \(0,r,2r\). Keep separate contributions even at equal exponents. The total absolute coefficient mass is at most
\[
 3\big(17(2^{64}-1)\big)^2+Z^2(1+2J+2c^2)<2^{138}.
\]
Split the ordered list at gaps greater than 138. Each cluster vanishes separately. Across a cut, the lower subtotal has magnitude below the first power of two on the right and is divisible by that power.

Vary the at most 16 nonzero shifts and \(r\) over the rationals, preserving differences of consecutive exponents in every cluster. There is a homogeneous variation with nonzero component at \(r\). Otherwise the \(r\) column of these linear equations is independent of the other columns. Take \(k\le16\) independent other columns spanning those others and select \(k+1\) rows giving an invertible minor with the \(r\) column. Each row on the other columns is a sum of two differences of coordinate vectors, allowing a zero vector. Every \(k\)-row determinant there has magnitude at most \(2^k\), by expanding into incidence minors, each of magnitude at most one. The right sides are at most 138 in absolute value. Cramer's rule forces
\[
                 r\le(k+1)2^k\cdot138\le153747456,
\]
contrary to the actual \(r\).

Scale the variation to integral entries \(h_\nu\) at the shifts, with the component \(t\) at \(r\) positive. Attach \(X^{h_\nu}\) to each term of \(D\alpha\), giving a Laurent polynomial \(F(X)\) over \(K=\mathbb Q(\sqrt2)\). The cluster cancellations persist since the new exponent is common within each cluster. With conjugation fixing \(X\),
\[
 F\bar F=D^2(1+T(j+c\sqrt2)X^t)(1+T(j-c\sqrt2)X^t).
\]

Both binomials are irreducible over \(K\). For the binomial irreducibility criterion, \(a=-1/[T(j\pm c\sqrt2)]\) has negative field norm, excluding squares and \(-4K^4\). If \(a\) were an odd prime \(\ell\)-th power, its valuation at \(\sqrt2\) is \(-2r\), forcing \(\ell\mid r\). Removing the power of two and inverting gives \(j\pm c\sqrt2=(u+v\sqrt2)^\ell\) with \(u,v\) integers by integral closure. The norm is odd so \(u\) is odd. The coefficient of \(\sqrt2\) divided by \(v\ne0\) is an odd positive integer at least \(\ell\), by the binomial expansion. This contradicts \(c=2^{27}\).

The two factors are distinct conjugates. Therefore \(F\) is one of them times \(A X^m\). Comparing the least exponents of the norm gives \(m=0\). Its constant coefficient \(A\) is integral. Evaluating at one now proves that one denominator of \(\alpha\) divides the remaining \(D\), as required.

## Many regular positions

Suppose the allowed shifts are \(v_1s_1+\cdots+v_ks_k\) with \(v_i\) nonnegative integers, \(\sum_i v_i\le L\), and arbitrary nonnegative integer strides \(s_i\). The zero position is available even if its coefficient vanishes, so here one may keep the original \(D\). Put \(m=\binom{k+L}k\) and let \(H(m)\) be the bit length of the coefficient bound above with \(m\) in place of 17. Each row is a sum of \(2L\) incidence rows. The same necessity result holds whenever
\[
                     (k+1)(2L)^kH(m)<r .
\]
For one stride the largest allowed \(L\) in this bound is 250,145, yielding 250,146 positions including zero. For two strides it is 293. The conclusion concerns finding additional points in these layouts. Deciding the parity of all primitive points without producing them remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_normblocks.py
~~~
