# A 51,353-bit gap in the valuation of the unit count

For \(M=332192807,\ s=3073+6i,\ 0\le i<2^{26}\), let
\(k=29s^2,\ n=1+k2^M\). On the **entire** interval,
including inputs with repeated prime factors,
\[
 \begin{aligned}
  n\text{ prime} &\implies \nu_2(\varphi(n))=M,\\
  n\text{ composite} &\implies \nu_2(\varphi(n))\le M-51353 .
 \end{aligned}
\]
For a composite the odd part of \(\varphi(n)\) exceeds
\(2^{51415}\), improving the [periodic squaring bound](proth_diffusion_fareyordersplit.md)
of \(2^{22800}\). This gives a [normalized count](proth_cm58renew.md)
for an arbitrary subset. Evaluating the count from the indices
efficiently remains open. [Certificate and independent check](proth_cm58gap.py)

## Restricting possible prime factors

For every proper prime divisor \(p=1+a2^b\), \(a\) odd, we have
\[
                    b\le6460\log_2 a\quad(a>1).
\]
For \(a=1\) the sum of all possible exponents is at most 31.

Here is the reduction to a finite calculation. The
[divisor restriction](proth_diffusion_fareyordersplit.md)
gives \(b\le65+\sqrt{M\log_2 a}\). To recall its proof,
write \(M=qb+r,\ 0\le r<b\). We have \(b<M\), since otherwise
the nontrivial cofactor is also one modulo \(2^M\) and their
product is too large. The two multiples of \(p\)
\[
         a^q+(-1)^q k2^r,\qquad
         2^{b-r}a^{q+1}+(-1)^{q+1}k
\]
are nonzero. The second is odd. Vanishing of the first requires
\(r=0,\ q\mid M,\ q>1,\ k=a^q\). The least prime factor of
\(M\) is 31, so \(29\mid a\) forces \(k\ge29^{31}>2^{63}\).
If \(b>\max(64,q\log_2 a+1)\), the first multiple gives
\(b-r<64\) and the second gives \(b<q\log_2 a+65\).
This proves the stated bound, including the complementary
range of \(b\).

With \(a=1\), primality requires a power of two for \(b\).
The cases 32 and 64 have factors 641 and 274177, leaving
\(1+2+4+8+16=31\). For \(\beta=\log_2 a\ge8\),
\((65+\sqrt{M\beta})/\beta\) is decreasing and its value at
eight is below 6460. This leaves \(3\le a<256\), odd. Put
\(L=\lfloor\log_2(a^{256})\rfloor\). Search the inclusive range
\[
  1+\lfloor6460L/256\rfloor\le b\le
             65+\lfloor\sqrt{M(L+1)/256}\rfloor .
\]
All 501,801 pairs have \(b\ge10220\). Drop \(p\) divisible by
a prime through 257. Also require \(p\) a nonzero square modulo
29. Indeed \(p\mid1+58(2^{166096403}s)^2\) requires \((-58/p)=1\),
and \(p=1\bmod8\) gives \((-2/p)=1\) and \((29/p)=(p/29)\).
Sieving exponents along the orders of two leaves 50,188 pairs.

## Up to six short windows at each pair

For \(q,r\) as above the second multiple implies
\[
   k\equiv (-1)^q 2^{b-r}a^{q+1}\pmod p.
\]
Consequently, for a real number \(z\) depending on the pair alone,
\[
 z=\frac{2^{b-r}a^{q+1}}p
   =\sum_{j\ge0}(-1)^j a^{q-j}2^{-r-bj},\qquad
   \operatorname{dist}(z,\mathbf Z)<2^{63-b}
\]
is necessary for **any** label. The replay takes just 32 fractional
bits from each term. With \(W=2^{32}\) the integer used for term
\(j\) is \(\lfloor W a^{q-j}2^{-r-bj}\rfloor\bmod W\). Cache
the powers for each fixed \(a\). The first omitted \(j=J\) satisfies
\[
            (q-J)(L+1)\le 256(r+bJ-32).
\]
The alternating tail times \(W\) is at most one. If \(A\) is
the signed sum reduced into \([0,W)\), then
\[
    W\operatorname{dist}(z,\mathbf Z)
               \ge\min(A,W-A)-J-1 .
\]
The minimum certified value was **112,019** at \(a=109,b=47426\).
The required value is below one. The 50,188 checks used 62,632
windows, at most six apiece. These are windows of powers with
at most about 52,000 bits. A window count alone is not a time
estimate for arbitrary inputs.

An independent recheck rebuilt the exponent sieve by taking
gcds modulo the primorial of odd primes through 257 and testing
Euler's criterion modulo 29. For every surviving pair it took
the exact integer remainder of \(2^{b-r}a^{q+1}\) modulo \(p\).
Both distances from zero and from \(p\) exceeded \(2^{63}\),
and the integer distances confirmed all the window bounds.

## Summing the exponents

For composite \(n\), put \(Y=\varphi(n)/2^v,\ v=\nu_2(\varphi(n))\).
The formula \(Y=\prod_{p^e\parallel n}p^{e-1}a_p\) gives
\[
                     v\le31+6460\log_2Y .
\]
The bound \(n/\varphi(n)\le\omega(n)+1<2^{29}\) follows by
ordering the prime divisors and bounding the \(j\)th by
\(p_j\ge j+1\). Since \(2^{28}<k<2^{63}\),
\[
  M-1<\log_2\varphi(n)\le31+6461\log_2Y .
\]
Here \(6461\cdot51415+31<M-1\), so \(\log_2Y>51415\).
Therefore \(v<M+63-51415=M-51352\), as claimed.
This bound is independent of the [new low-exponent sieve](proth_cm58lowpart.md).

## Cost

The final nice-19 M4 replay took 1.207 CPU seconds for the
certificate and 7.024 for the independent checks. Elapsed
time was 8.44 seconds with 51,052,544 peak resident bytes.
An earlier replay of the same sieve took 7.291 CPU seconds.
Experiments choosing the window method were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58gap.py
~~~
