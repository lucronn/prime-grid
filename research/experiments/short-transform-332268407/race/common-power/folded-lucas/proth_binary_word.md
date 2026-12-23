# A common reference word for the binary prime test

The [binary phase family](proth_binary_phase.md) admits a single 32-bit
reference shared by **all 8,994,752 labels**. Every prime agrees.
On six million labels the expected number of composite matches is below
**0.00280489** over one random draw shared across the labels. This is
a bound for the actual integers, independent of any prime-density model.

The unresolved operation is reading the word far into each binary
expansion. The [replay](proth_binary_word.py) computes it directly on
small cases. At prize size the ordinary method uses modular powering
on each denominator, retaining the expensive part of a primality test.

## One word at one offset

Write \(B=2^m,\ m=125000000,\ n=1+Bh\). The binary phase proof
gives \(2^{332192839}<n<2^{332192882}\) and a common exponent \(E\)
with \(2^E\equiv-1\bmod n\) for primes and \(\gcd(2^E+1,n)=1\)
for composites. For \(b=32,\ L=2^b\), define
\[
 D_j(t,n)=\left\lfloor L\{2^jt/n\}\right\rfloor .
\]
This is the block of \(b\) binary digits after skipping \(j\)
fractional bits, using the terminating representation at dyadics.

Draw an integer \(t\) uniformly in \([0,T)\) with \(T=2^{332192890}\).
Put \(P=B/L,\ G=2^{51}\). Redraw if \(t\bmod P<G\).
Accept a label for verification precisely when
\[
                   D_{E-m}(t,n)=D_0(t,B).
\]
The right side is a slice of \(t\), computed once.

Indeed \(ht/n=t/B-t/(Bn)\). The correction is less than \(G/B\)
since \(T/n<G\). The guard keeps \(t/B\) at least \(G/B\) above
its preceding word boundary. Thus \(D_0(ht,n)=D_0(t,B)\).
Furthermore
\[
 B(2^{E-m}-h)=2^E+1-n.
\]
Since \(B\) is invertible modulo \(n\), primes satisfy the test exactly.
For composites \(2^{E-m}-h\) is a unit modulo \(n\).

The guard excludes every multiple of \(n\). If \(t=jn\), then
\(0\le j<G<P\) and \(t\bmod P=j\) since \(n\equiv1\bmod P\).
A composite match therefore requires
\[
            0<\left\|t(2^{E-m}-h)/n\right\|<1/L
\]
where the norm denotes distance to the nearest integer.

## Error bound

For any reduced fraction \(c/d\) with \(1\le d\le n\),
exactly \(2\lfloor(d-1)/L\rfloor\) residues modulo \(d\)
give \(0<\|tc/d\|<1/L\). Each occurs at most \(\lceil T/d\rceil\)
times before rejection. Since \(P\mid T\), the acceptance fraction
is \(1-G/P\). The probability on accepted draws is bounded by
\[
 \frac{2\lfloor(d-1)/L\rfloor\lceil T/d\rceil}{T(1-G/P)}
 \le\frac{2(1+d/T)}{L(1-G/P)}
 <\frac{2(257/256)}{2^{32}(1-2^{-128})}
 <4.675\cdot10^{-10}.
\]
Here \(d=n\) in the one-word test. Summing the unrounded bound
over the whole family gives fewer than **0.00420487** expected
composite matches. The same bound applies to the probability of
any composite match by the union bound. The individual proof remains
the binary phase family's \(2^{(n-1)/4}\equiv-1\bmod n\) check.

## Two offsets for the 26-factor family

For the separate [26-factor family](proth_divisor_order.md), put
\(m=332192816,\ B=2^m,\ n=1+Bh,\ h\mid H\), with \(H\) the odd
3225-bit product. Set \(k=\lceil(m+3225)/2\rceil\),
\(E_h=2^{m-1}H,\ E_l=2^{k-1}H\). Use the same \(b,L,P\) and
guard rule with \(T=2^{m+3225+8},\ G=2^{3233}\).
Require both
\[
 D_{E_h-m}(t,n)=D_0(-t,B),\qquad
 D_{E_l-m}(t,n)\ne D_0(-t,B).
\]
Now \(-ht/n=-t/B+t/(Bn)\), and the guard leaves at least \(G/B\)
before the next boundary. For either offset the discrepancy uses
\(2^{E-m}+h\), with \(B(2^{E-m}+h)=2^E-1+n\).

For a composite \(n\), a prime divisor \(p\equiv1\bmod 2^k\)
would force its cofactor into the same class, giving \(n>2^{2k}\),
impossible. Thus the order of 2 modulo \(p\) has 2-part at most
\(2^{k-1}\). If \(p\mid2^{E_h}-1\), the order divides \(E_l\).
At that prime the geometric quotient
\((2^{E_h}-1)/(2^{E_l}-1)\) equals \(2^{m-k}\) modulo \(p\), a unit.
Hence the two gcds with \(n\) agree even with repeated factors.
Both discrepancies have the same reduced denominator \(d\). If the
high discrepancy is integral, the low one is integral too, precluding
selection. The preceding nonzero-distance bound covers false positives.

For a prime \(n\equiv1\bmod8\) Euler's criterion gives the high
congruence. The low congruence fails exactly when
\(v_2(\operatorname{ord}_n(2))\ge k\). Only these **active** primes
can pass. Their low discrepancy has denominator \(n\), so the guard
excludes the zero case and the same bound covers misses.
The rate of active primes in this family remains unknown.

## Direct digit controls

For \(m=8,\ x=1,\ W=65\) and \((u,s)=(1,1),(3,1)\), the common
exponent is 37,440. Direct integer division at \(b=3\) accepted
all 22,528 guarded draws for the prime 3,329 and matched 2,813
for the composite 11,521. The second control uses \(m=8,k=6\)
and \(H=105\). Across 2,048 guarded draws, the inactive prime 257
passed zero times and the active prime 769 passed 1,791 times.
The composites 1,281 and 1,793 passed zero and 171 times.
Both controls exhaust their draw ranges and check the bounds at
the actual scaled parameters.

~~~sh
rtk proxy nice -n 19 python3 -B proth_binary_word.py
~~~
