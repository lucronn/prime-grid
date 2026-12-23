# Generating a prime from the intersection of Lucas sequences

Two short calculations can jointly identify and certify a prime. A search over small rational traces produced **47 distinct primes**, including **28** from opposite signs in the two order conditions. The largest was 6,257. Independent quadratic-ring multiplication verified all 16,558 orders used in the successful comparisons.

I tested whether taking common factors of many explicitly computable integers could replace the long modular power. Suppose a prime q with at least 100 million digits divides all the integers. If each primitive value has absolute value below \(2^{332200000}\), then the least common multiple L of the orders satisfies **\(\log_2 L<105451680\)**, even with arbitrary rational traces and exponents. The cube-root threshold requires \(\log_2 L>110730935\). Larger expressions evaluated only modulo a candidate or a different use of the information require separate analysis.

For Mersenne primes the bound is stronger, even with the cap raised to \(2^{500000000}\). At the two benchmark exponents L divides integers of just **173 and 1,663 bits**, respectively, assuming the candidates are prime. Their primality remains open.

[General calculation](principal_lucas_orders.py) · [Mersenne computation](principal_lucas_mersenne.py) · [Earlier rational-base calculation](construction_variable.md)

## A mixed-sign certificate

Write \(\Phi_n(X)=X^{\varphi(n)/2}\Psi_n(X+X^{-1})\) for \(n\ge3\), and take coprime integers \(s,t\) with \(t>0\). The integer used is
\[
 F_n(s,t)=t^{\varphi(n)/2}\Psi_n(s/t).
\]
For an odd prime r dividing this integer, \(r\nmid t\) by monicity. If \(r\nmid n\), a root z of \(X^2-(s/t)X+1\) has order n, since \(\Phi_n\) has precisely the primitive roots modulo r. Frobenius either fixes z or inverts it. Consequently \(r=1\) or \(-1\bmod n\). The sign may change between traces. This includes the usual quadratic Lucas recurrence with roots \(\alpha,\beta\), sum P and product Q, by taking \(z=\alpha/\beta\) and \(s/t=(P^2-2Q)/Q\). Its primitive factor before reducing the fraction is \(\Phi_n(\alpha,\beta)=Q^{\varphi(n)/2}\Psi_n((P^2-2Q)/Q)\).

In the example
\[
 F_9(230,47)=10746613,\qquad
 F_{13}(-194,99)=245130729661,\qquad
 \gcd(F_9,F_{13})=2287 .
\]
The GCD is coprime to \(2\cdot9\cdot13\). Every prime divisor must be 1, 53, 64 or 116 modulo 117. The smallest integer above one allowed by this list is 53 and \(53^2>2287\), proving primality. The two signs are positive and negative respectively, and both orders are below the cube root of 2,287.

The separate search paired indices (7,11), (9,13), (11,17), (13,19) and (17,23) with \(1\le t\le12,\ |s|\le32\) and omitted rational torsion traces. Each of 1,161,620 GCDs was tested using just the sign classes and coprimality. For every certificate the code checked trial division, FLINT primality and the first return of X to 1 in the quadratic ring. It also verifies the polynomial substitution defining \(\Psi_n\).

## How large can the orders get?

Let q be a single prize-size prime. Take any collection of nonzero \(F_n\) divisible by q with \(|F_n|<2^B\). Let L be the LCM of their orders, allowing 2 for free. Rational torsion traces \(0,\pm1,\pm2\) supply orders dividing 12 and can be included in the small-prime count. We may replace z by \(-z\) to use positive s. This exchanges \(n\) and \(2n\) for odd n, halves n when \(n=2\bmod4\), and preserves multiples of four. Absolute primitive values and odd order factors are preserved. The prime-power bounds below apply before and after this sign change.

Use the complex root on the unit circle or the real root of greater magnitude, and put \(A^2=t|z|\). For nontorsion traces \(A\ge\sqrt2\). In the real case \(|1-z^{-j}|\ge1/A\) for \(j\ge1\), using \((1-|z|^{-1})^2=(|s|-2t)/A^2\). In the complex case \(\gamma=z^{-1}\) has degree two and logarithmic height \(\log A=\frac12\log t\) by its primitive polynomial. For \(j\ge2\),
\[
 \log |1-\gamma^j|\ge -3800(\log j)^2\log A
\]
by applying the degree-two estimate to \(t,t\gamma\) and dividing out \(t^j\). Here \(81.97(2\log6)^3<3800\). For \(j=1\), \(|1-\gamma|^2=(2t-s)/t\ge1/t\). All logs without a base are natural. [Voutier, *Primitive divisors of Lucas and Lehmer sequences, II*, Lemma 3(ii), pp. 5–6](https://arxiv.org/pdf/1211.3107#page=5)

Möbius inversion of the cyclotomic value gives
\[
 \log|F_n|\ \ge\
 [\varphi(n)-2^{\omega(n)}(3800\log^2 n+2)]\log A.
\]
Indeed the correction terms are \(\mu(n/j)\log|1-z^{-j}|\) for \(j\mid n\), and \(\log2\le2\log A\). For a prime power m dividing n, put \(h=n/m\). Prime by prime,
\[
 \varphi(n)\ge\varphi(m)\varphi(h),\qquad
 \frac{2^{\omega(h)}}{\varphi(h)}\le 2\min(1,(6/h)^{1/3}).
\]
For primes \(r\ge5\) use \(2/(r-1)\le r^{-1/3}\). For \(m\ge67,000,000\), the function \(h^{-1/3}\log^2(mh)\) decreases for \(h\ge6\). Thus
\[
 \log |F_n|\ge \varphi(h)
 [\varphi(m)-4(3800\log^2(6m)+2)]\log A .
\]
Using \(\varphi(m)\ge m/2\), or \(m-1\) when prime, gives strict cutoffs.

| B | Each prime below | Each prime power below |
|---:|---:|---:|
| 332,200,000 | 680,000,000 | 1,360,000,000 |
| 500,000,000 | 1,010,000,000 | 2,100,000,000 |

In each case the bracket exceeds \(2B\) at the cutoff and increases thereafter. This also proves \(q\nmid n\).

## The narrow range of possible large factors

Now take \(B=332200000,\ B_0=332192806\), so \(|F_n|\ge q>2^{B_0}\). Suppose a prime \(\ell>X=67000000\) divides n and put \(h=n/\ell\). The bracket exceeds 60,919,990, giving \(\varphi(h)\le10\). Thus \(h\le30\), by enumerating through 200 using \(\varphi(h)\ge\sqrt{h/2}\). In particular \(n<2^{35}\) and \(\ell\nmid h\).

For real traces the at most 16 correction terms give \(\log |F_n|\ge(\ell-17)\log A\). Hence \(H=A^2<967\). Since \(s=H+t^2/H\), we have
\[
 1\le t<967,\qquad 2t<s\le 967+t^2/967.
\]
There are 189,485 coprime pairs. For fixed q each pair gives one order, because the roots are inverses, and this order can include at most one prime above X.

For complex traces let \(T=t^{\varphi(h)}\). The exact identity
\[
 |F_n|=T^{(\ell-1)/2}
     \left|\frac{\Phi_h(z^\ell)}{\Phi_h(z)}\right|
\]
uses \(\ell\nmid h\). The absolute ratio is at least \(|1-z^n|2^{-h}\), by bounding the complementary factors of \(X^h-1\) and the denominator. Applying Voutier just once, with \(\log n<25\), gives
\[
 (\ell-1-3800\cdot25^2)\tfrac12\log_2 T < B+30 .
\]
Consequently \(t\le T<1245\).

For all **941,626** reduced pairs with \(2\le t<1245,\ 0<s<2t\), the code used Arb interval arithmetic and Euclidean division to verify a reduced fraction \(a/b\) for \(\theta=\arccos(s/(2t))/(2\pi)\) with
\[
 2^{38}<b<2^{70},\qquad |b\theta-a|<2^{-36}.
\]
For every \(1\le j<2^{35}\), \(ja-bk\) is a nonzero integer for all integers k. Thus \(\|j\theta\|>1/(2b)\) and \(|1-z^j|\ge4\|j\theta\|>2^{-69}\). The largest verified denominator was 3,105,136,189,348,557,787.

For the upper bound on the ratio, \(|\Phi_h(z)|\ge T^{-1/2}\) by integrality of \(F_h\), with \(h=1,2\) following from \(|1\mp z|^2=(2t\mp s)/t\). The numerator is bounded by \(2^{\varphi(h)}\). Rounding outwards yields
\[
 B_0-18 < (\ell-1)\tfrac12\log_2 T < B+120 .
\]
Hence \(2\le T<967\). Across all these short intervals there are 96,258 possible prime positions counting overlaps. The number of complex traces sharing each T no longer enters the count.

The product of primes through X costs at most 96,758,179.095 bits by the earlier dyadic AM–GM prime-count calculation. Each larger prime costs at most 30 bits. Additional powers can only occur at the 3,910 primes through \(\lfloor\sqrt{1360000000}\rfloor\), costing at most 31 extra bits apiece. Therefore
\[
 \log_2 L\le 96758179.095+30(189485+96258)+31\cdot3910
 <105451680<B_0/3.
\]
The all-positive sign choice always leaves the integer \(1+L\) admissible under the bare sign congruences, well below \(\sqrt q\). Additional arithmetic restrictions could use other information.

## A stronger bound for the Mersenne candidates

Take \(q=2^p-1\) prime, \(p\le500000000\) odd and the larger bit cap. Every order divides \(q-1\) or \(q+1\), so
\[
 L\mid q^2-1=2^{p+1}(2^{p-1}-1).
\]
Only 30 binary factors are possible under the prime-power cutoff. For each odd prime r below 1,010,000,000, the allowed power is the largest \(r^e\le2100000000\) with \(2^{p-1}=1\bmod r^e\), including 1. This computes an upper multiple of L using small moduli.

| Exponent p | Odd primes in the multiple | Bit length including \(2^{30}\) |
|---:|---:|---:|
| 136,279,841 (known prime control) | 15 | 247 |
| 332,268,407 | 8 | 173 |
| 337,223,773 | 83 | 1,663 |

The replay groups r by \(d=\operatorname{ord}_r2\mid p-1\). For \(d\le2048\) it removes factors shared with d from \(\Phi_d(2)\). The remaining prime factors have exact order d. To test blocks of \(kd+1\) it evaluates \(\prod_{j=1}^{b}(X+jd+1)\) at \(X=ibd\) by modular multipoint evaluation. Only blocks with nontrivial GCD require inspection. For larger d it tests the progression by vectorized modular powers and checks exact orders. Both methods agreed with 51,904 smaller comparisons.

A separate calculation checked the two prize-size rows by factoring \(p-1=A\prod f\) with \(A=2,\ f=73,109,20879\) and \(A=36,\ f=37,409,619\), respectively. Every possible r either divides \(2^A-1\) or is 1 modulo one of the \(2f\). Sieving these six progressions and testing powers recovered the same bit lengths and odd prime counts.

For a uniform bound over the whole window, the contribution in bits from first powers of order d is at most \(\varphi(d)+2\), since their product divides \(\Phi_d(2)\). The correction in the cyclotomic formula is bounded above by the reciprocal of \(\prod_{j\ge1}(1-2^{-j})\ge(1/2)(3/4)(1-1/4)>1/4\). For \(d\ge77998\), every possible \(r=kd+1\) exceeds 13. Excluding multiples of the six primes through 13 by inclusion-exclusion gives the alternative bit bound
\[
 \frac{C}{\varphi(d)}+1920,\qquad
 C=30\cdot1010000000\prod_{r\le13,\ r\text{ prime}}(1-1/r)
   =5817600000000/1001.
\]
A prime dividing d imposes no restriction on k and already contributes its factor to \(\varphi(d)/d\). The rounding allowance is \(30\cdot2^6\). Together the bounds give at most 78,000 bits per d.

Pair d and \(e=(p-1)/d\), so \(\varphi(d)\varphi(e)\le250000000\) since \(p-1\) is even. If the larger totient exceeds 63,000, the smaller is below 3,969. Otherwise use 63,000 and \(\sqrt{250000000}\). Both cases cost at most 82,000 bits per pair, including half weight for a self-pair. Sorting prime exponents in decreasing order on consecutive primes minimizes the integer for each divisor count. Exhausting these patterns gives at most 1,152 divisors up to 500 million. The uniform bound is therefore
\[
 \log_2 L<30+576\cdot82000+4746\cdot31=47379156 ,
\]
where 4,746 counts primes through \(\lfloor\sqrt{2100000000}\rfloor\).

The two final replays took about 3.85 and 1.29 CPU seconds at low priority, peaking below 73 MB. Development and independent checks were additional. No GPU sessions were used.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_lucas_orders.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_lucas_mersenne.py
~~~
