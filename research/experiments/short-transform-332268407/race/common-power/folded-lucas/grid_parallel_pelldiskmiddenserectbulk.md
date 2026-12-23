# A prime count from positive and negative point counts

For every subset of the [5,560,602 surviving labels](grid_parallel_pelldiskmiddenserectcatalog.py),
one 44-bit residue determines the exact prime count. Two additive sums
with seven nested widths give nodes at both positive and negative
integers. Repeated prime factors cancel automatically.

A proposed shortcut was to evaluate the combined expression at a
small list of shared frequencies. For any mask containing a prime p,
exact rational quadrature preserving nonzero total weight at p requires
**all p−1 unit frequencies**. The [replay](grid_parallel_pelldiskmiddenserectbulk.py)
agreed with FLINT on 8,192 small masks. Direct evaluation was slower.
No prize-scale label was classified.

## What the elliptic signs tell us

First try the curve \(y^2=x^3+1\). Every prime q dividing a
[grid label](grid_parallel_pelldiskmiddenserectangle.md) n is one modulo
six, so \(F=x^3+1\) has three distinct roots over that prime.
For any monic cubic splitting into three distinct roots at every q,
\[
 \sum_{x\bmod n}\left(\frac{F(x)}n\right)
 \equiv\#\{x\bmod n:\gcd(F(x),n)=1\}
 =\prod_{q^e\parallel n}q^{e-1}(q-3)\pmod4.
\]
Indeed, over q let R be the three roots. For each root a, the product
of \(x-a\) off R equals \(-1/\prod_{b\ne a}(b-a)\), where b runs
through the other two roots. Multiplying the three expressions gives
the inverse square of the Vandermonde product. Thus an even number of
unit values have negative quadratic sign. An odd exponent e repeats
each local sign \(q^{e-1}\) times, and an even e removes all negative
signs. The Chinese remainder theorem multiplies the sums.

A prime label is one modulo four, giving two modulo four. Every
composite label has at least two distinct prime factors by the
[proper-power exclusion](grid_parallel_pelldiskmiddenserectmoment.md),
giving zero. Thus the full cubic sign test returns just the count of
unit values at this precision.

For squarefree n the Hasse bound gives absolute mean sign at most
\(2^{\omega(n)}/\sqrt n\) by multiplication. On this mask every q
exceeds \(2^{28}\) by the [complete sieve](grid_parallel_pelldiskmiddenserectshear.md),
so this is at most \(n^{-13/28}<2^{-154232377}\).
For one uniform hidden x, replacing each nonzero sign by a fair coin
while retaining zeros changes the output distribution by half the
absolute mean. This calculation concerns a single label and a hidden
argument.

## Two primitive additive sums

Let \(F_d(x)=\prod_{j=0}^{d-1}(x-j)\), \(e_n(t)=\exp(2\pi i t/n)\),
\(U_n=(\mathbb Z/n)^\times\), and \(1\le d\le7\). Use the two sums
\[
 A_d(n)=\frac1n\sum_{h\in U_n}\sum_{x\bmod n}e_n(hF_{d+1}(x)),
 \qquad
 B_d(n)=\frac1n\sum_{h\in U_n}\sum_{x,y\bmod n}e_n(h(yF_d(x)-1)).
\]
The first zero set has \(d+1\) points over q. The second has \(q-d\),
one y at every x off the d roots. Relative to one point and q points,
the excesses are \(d\) and \(-d\). In fact for \(r=\omega(n)\),
\[
                  A_d(n)=\mu(n)^2d^r,\qquad
                  B_d(n)=\mu(n)^2(-d)^r.
\]
For the first sum, primitive orthogonality over \(q^e\) gives
\[
 \sum_{h\in U_{q^e}}e_{q^e}(ht)
 =q^e[q^e\mid t]-q^{e-1}[q^{e-1}\mid t].
\]
All q exceed seven. There are exactly \(d+1\) roots modulo each
positive power of q, so summing over x and dividing by \(q^e\)
gives d for \(e=1\) and zero otherwise. The Chinese remainder theorem
multiplies these results because the units in each component are
permuted. For the second sum, summing over y first leaves
\([n\mid F_d(x)]e_n(-h)\). There are \(d^r\) admissible x, and
the sum of \(e_n(-h)\) over units is \(\mu(n)\).

## Count extraction

Use
\[
 \begin{aligned}
 L&=360360,\qquad M=(7!)^2=25401600,\\
 (\beta_1,\ldots,\beta_7)&=(315315,-105105,35035,-9555,1911,-245,15).
 \end{aligned}
\]
For any selected mask S take the least residue
\[
       T=\sum_{n\in S}\sum_{d=1}^7\beta_d(A_d(n)-B_d(n))\bmod LM.
\]
Then \(T/L\) is its exact prime count. The full modulus is
9,153,720,576,000. Nonsquarefree labels and those with even r give zero.
For the rest put \(H(X)=\sum X^{(r-1)/2}\). Its constant coefficient
counts primes. Divide H by \(\prod_{j=1}^7(X-j^2)\). The remainder
has integral coefficients and the same constant term modulo M.
Lagrange interpolation of the remainder at zero uses coefficients
\[
          \prod_{j\ne d}\frac{j^2}{j^2-d^2}=\frac{2d\beta_d}{L}.
\]
This proves the count because \(|S|<M\). Using just six pairs gives
\((6!)^2=518400\) by this argument. The
[positive windows](grid_parallel_sqfactorial.md) used eleven widths
with a different cost per term. Here the extra primitive-frequency
sum is expensive. For singleton masks the same formula weighted by
one-based ordinals among survivors locates the prime. A proposed
winner still admits the [base-five proof](grid_parallel_pelldiskmiddenserectangle.md).

## Cost of shared rational quadrature

For each unit frequency the combined contribution is
\[
 G_n(h)=\sum_{d=1}^7\beta_d
 \left(\frac1n\sum_x e_n(h F_{d+1}(x))
      -\sum_x [n\mid F_d(x)]e_n(-h)\right).
\]
One can run h up to the largest label and include n only for
\(1\le h<n,\ (h,n)=1\). Consider instead any rational linear combination
of the \(G_n(h)\), including frequencies chosen adaptively. If it is
rational, then **at every prime p in S all effective coefficients
of \(G_p(h)\) are equal**. Coefficients of repeated frequencies are
combined. A nonzero total weight at p thus requires every unit frequency.
This addresses rational quadrature in the ordinary cyclotomic field.
Direct modular extraction and other representations remain open.

To see this, write every label as \(1+Du\) with
\(u=16^i81^j<2^{84694}\) and \(D>2^{332192812}\). A prime label p
cannot divide a second label since it would divide the difference
of two u values. Thus for every unit k modulo p an automorphism of the
common cyclotomic field takes \(e_p(1)\) to \(e_p(k)\) and fixes all
terms from other labels. Writing \(w_h\) for the effective coefficients
at p, rationality forces \(R(k)=\sum_h w_hG_p(kh)\) constant.

At p the second sum in \(G_p(h)\) equals \(d e_p(-h)\). For any
nontrivial multiplicative character \(\chi\bmod p\), extended by
zero at zero, a Gauss sum gives
\[
 \sum_{h\in U_p}\chi(h)G_p(h)=\frac{\tau(\chi)}p
 \left(\sum_d\beta_d\sum_x\bar\chi(F_{d+1}(x))
              -p\,180180\,\bar\chi(-1)\right).
\]
Here \(|\tau(\chi)|=\sqrt p\). Each polynomial has \(d+1\)
distinct simple roots, so the Weil bound for the corresponding
character sum is \(d\sqrt p\). Since
\(\sum d|\beta_d|=679980\), the displayed Fourier coefficient has
absolute value at least \(180180\sqrt p-679980>0\) for \(p\ge17\).
Consequently every nonconstant Fourier coefficient of w vanishes
when R is constant.

The same estimate quantifies approximation over all conjugates.
Normalize \(\sum w_h=1\), put \(N=p-1\), and use at most t frequencies.
The mean of R is \(L/N\). Parseval and \(\sum|w_h|^2\ge1/t\) give
\[
 \frac1N\sum_k|R(k)-L/N|^2
 \ge\frac{(180180\sqrt p-679980)^2}{N}\left(\frac1t-\frac1N\right).
\]
For \(t\le N/2\) the relative RMS error is at least
\(\sqrt p/2-679980/L\). This bound averages over embeddings and allows
a small error in an individual embedding.

## Replay

The seven reduced grid labels were 13, 193, 15,553, 49,153, 78,733,
248,833 and 786,433. Six extra labels included three with repeated
prime factors. All 8,192 masks and 104 synthetic full-size histograms
gave the expected counts. The signed sums used the transform of the
unit indicator with each rounded value checked against exact divisor
orthogonality. For labels through 193 the replay also evaluated the
two-variable surface directly. The checked computation took 0.171 CPU
seconds for 1,229,537 residues against 12 microseconds for FLINT
primality on the 13 numbers in one run. This measures the direct replay,
including its checks. The cubic identity passed on 263 split labels.

At p equal to 13, 17, 97 and 193, the conjugates of \(pG_p(1)\)
had respective rational ranks 12, 16, 96 and 192. The replay reduces
the integral coefficient matrices in the basis
\(e_p(1),\ldots,e_p(p-1)\) modulo 1,000,000,007. Full rank there
certifies full rank over the rationals. This also covers the small
example 13 outside the numerical Weil cutoff.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectbulk.py
~~~
