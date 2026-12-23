# Shorter verification for the 100,000,088-digit candidate

I reconstructed the [diagonal candidate](grid_parallel_pelldiagonal.md) from its polynomial. It has 332,193,100 bits and the same byte digest as the construction from two squares. The repeated prime screen found no divisor through \(2^{30}\). **Primality remains open.** The following criterion reduces the binary squarings needed to check a supplied witness by 13.46%. Preparing that witness still takes most of a full test. [Replay](grid_parallel_pellorder.py)

## Work for the actual number

Use \(k=11{,}922{,}315,\ t=5^k,\ n=n(t)\). Write
\[
 a=\left\lfloor(7k-26)/13\right\rfloor=6{,}419{,}706,\quad
 f=4k-a=41{,}269{,}554,\quad F=5^f .
\]
For any \(0\le s\le a\), prepare \(w=c^{(n-1)/5^{f+s}}\bmod n\). A verifier with only \(w\) and the candidate parameters checks
\[
 x=w^{5^{f-1}}\bmod n,\qquad x\ne1,\qquad x^{5^{s+1}}=1\bmod n.
\]
The argument below proves that acceptance implies primality. At a prime, for a uniform nonzero base, failure means \(c^{(n-1)/5^{s+1}}=1\). The fraction of such bases is \(5^{-(s+1)}\) by cyclicity. With \(s=60\) this is \(2.306\cdot10^{-43}\). This probability concerns the choice of a witness conditional on primality. The chance that this particular number is prime remains unknown.

| Left-to-right binary operation | Squarings | Other multiplications |
|---|---:|---:|
| Earlier full test including the last fifth power | 332,193,098 | 166,091,910 |
| Earlier supplied witness, including the last fifth power | 110,731,032 | 55,366,179 |
| Prepare new witness at \(s=60\) | 236,368,022 | 118,175,257 |
| Check supplied witness through \(x\) | 95,824,934 | 47,924,330 |
| Check final power | 141 | 76 |
| Prepare and check | 332,193,097 | 166,099,663 |
| Direct calculation with \(s=60\), including final power | 332,193,098 | 166,112,232 |

The earlier supplied witness is \(c^{(n-1)/t^4}\) with the [earlier order and gcd check](grid_parallel_pelldiagonal.md#a-power-of-five-in-the-order). Each exponent \(e\) costs \(\lfloor\log_2 e\rfloor\) squarings and \(\operatorname{popcount}(e)-1\) multiplications. The full-size replay calculated the exponents and verified their product. It left the modular powers unevaluated. Multiplication by a small base can cost less than multiplication by a full-size witness. The table excludes gcds and setup.

## Why the weaker order suffices

Use the same polynomial
\[
 4(n-1)=t^4(t^4D+E),\quad
 D=9t^4+216t^3+1902t^2+6744t+5009,\quad
 E=-12288t^3+3068t^2+1360t-516 .
\]
Let \(q,g\) be positive odd integers with \(g\ge2^{60}q^6\) and \(t=qg^2\equiv5\bmod8\). Put \(r=qg,\ F=t^4/r\). For the full candidate take \(q=5^{917097},\ g=5^{5502609}\). Then \(g/q^6=5^{27}\) and \(F\) has 95,824,937 bits.

**Claim.** If a prime divisor of \(n\) equals one modulo \(F\), then \(n\) is prime. For the witness test, \(5\nmid n\). A root of \(X^{5^{s+1}}=1\) which reduces to one modulo a prime divisor lifts uniquely to one modulo every power of that prime, by its nonzero derivative. Since \(x\ne1\bmod n\), some prime divisor sees \(x\ne1\) and the order of \(w\) there is divisible by \(5^f\). Thus the claim suffices.

Suppose instead that \(n=(1+Fu)(1+Fv)\) with \(1\le u\le v\). Such a product would follow from that prime divisor since \(n\equiv1\bmod F\). There is an integer \(m\) with
\[
 4(u+v)=mF+rE,\qquad 4uv=r^2D-m .
\]
From \(E<0,\ D<10t^4,\ u+v\le uv+1\) we get \(0<m<11r^3\).
Write \(j=m-12288q\). The first equation becomes
\[
 4(u+v)=jF+r(3068t^2+1360t-516).
\]
The positive tail divided by \(F\) is less than \(3069/g^2\), so \(j\ge0\). At \(j=0\) the discriminant
\[
 (u-v)^2=r^2[(767t^2+340t-129)^2-D]+12288q
\]
is 12 modulo 16 since \(D=8\bmod16\) and the quantity squared inside the bracket is 2 modulo 4. This is impossible.

For \(j>0\), \(v\ge jF/8\) implies \(W=ju<20r^3\). Define integers
\[
 L=(jg^2+3068)u-r(9t^2+216t+1902),\quad
 h=W-9r^3-216qr,\quad K=jh+27612q^2r .
\]
Substitution gives
\[
 L=\frac{6744r-1360u}{t}+\frac{5009r+516u}{t^2}
      +\frac{4u^2-m}{rt^2},
\quad g^2h=1902r-3068u+L ,
\]
\[
 g^2K=r(1902j-662688q)+jL-3068h .
\]
In particular \(r^3/g^2=q^2r\) accounts for the power of \(q\) in \(K\). The replay verifies these and the identities in both cases below as multivariate polynomial identities with the residual \(4uv-r^2D+m\) retained.

### Small positive j

Assume \(j<g/(10^5q)\), whence \(m<g\). Using \(u<20r^3/j\) gives
\[
 |L|\le7000/g+30000qr/j+1600q^2r/j^2,\qquad
 |h|\le2000q/g+62000q^2r/j .
\]
Consequently
\[
 |K|\le1902jq/g+692688q^2/g+7000j/g^3+
 190217600q^3/(jg)+6136000q/g^3<0.020 .
\]
So \(K=0\), \(h=-27612q^2r/j\) and \(T=W-9r^3\) satisfies \(|T|\le27828q^2r\).
Multiplying the equation for \(g^2K\) by \(j/r\) and inserting \(L\) gives
\[
 0=1902j^2-674928qj+84713940q^2+\mathcal E ,
\]
\[
 \mathcal E=\frac{6744j^2}t-\frac{1360jT}{rt}+
 \frac{5009j^2}{t^2}+\frac{516jW}{rt^2}+
 \frac{4T(W+9r^3)-mj^2}{r^2t^2}.
\]
The sum of the absolute values is bounded above by
\[
 \frac{6744}{10^{10}q^3}+\frac{379}{g}
 +\frac{5009}{10^{10}q^4g^2}+\frac{0.104}{qg}
 +\frac{3228048q^2}{g^2}+\frac{1}{10^{10}q^6g^3}<7\cdot10^{-7}.
\]
The integer part must vanish, yet it is \(6j^2+4\bmod8\), which is nonzero.

### Large j

For \(j\ge g/(10^5q)\), the integer \(I=767qL-340h\) satisfies
\[
 \frac gq I=4525968-\frac{340L}r+
 \frac{767(5009+516u/r)}{t}+\frac{767(4u^2-m)}{r^2t}.
\]
The bounds for \(u,L\) above still hold, using \(m<11r^3\) for the last term of \(L\). Then
\[
 340|L|/r\le340(7000/t+30000q/j+1600q^2/j^2)<1,
\quad
 767(5009+516u/r)/t\le767(5009/t+10320q/j)<1.
\]
Also \(767m/(r^2t)<8437/g\) and \(3068u^2/(r^2t)<1227200q^3g^2/j^2\le1.2272\cdot10^{16}q^5\).
This forces \(0<(g/q)I<2^{54}q^5\), so \(0<I<1/64\). This rules out the last case.

## Reduced tests

For \(t=p^{2d+1}\), use \(q=p,\ g=p^d,\ F=p^{7d+3}\). I deliberately selected four positive controls, and tested the adjacent \(d-1,d+1\) for each as negatives. The order check with base two and \(s=1\) accepted the four primes and rejected the eight composites. Each positive also passed the earlier cube-root certificate, each negative failed a Fermat congruence, and FLINT independently classified the three base-five cases.

| \(p\) | \(d\) | Prime bits |
|---:|---:|---:|
| 5 | 34 | 1,924 |
| 6,269 | 18 | 5,602 |
| 11,213 | 12 | 4,038 |
| 19,541 | 18 | 6,331 |

At \(p=5,d=34\), base ten fails the full-order check and succeeds at \(s=1\). Median CPU times over nine runs were 0.823 ms to prepare, 0.362 ms to check, and 1.164 ms for the direct calculation. This sample tests correctness and the cost split. The [yield comparison](grid_parallel_pelldiagonal.md#does-the-fixed-point-improve-the-yield) uses other inputs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellorder.py
~~~
