# Screening the small odd parts of \(p+1\)

The [previous mask](proth_cm58wrapcipolla.md) loses **865 more
verified composites**. Of \(2^{26}\) labels, **12,823,799 remain
unresolved** and 54,285,065 have verified exclusions.
[Replay and mask function](proth_cm58wrapplus.py)

Write \(B=2^{26},\ M=332192807,\ U=(M-1)/2,\ s_i=3073+6i\)
and \(n_i=1+29s_i^2 2^M\) for \(0\le i<B\). This screen covers
every prime in
\[
 B<p<2^{64},\qquad p=a2^b-1,\qquad 1\le a<2^{16},\quad a\text{ odd}.
\]
It complements the [earlier \(p-1\) search](proth_cm58lowpart.md).

## Enumeration and reciprocity

For \(11\le b\le64\) the exact interval for \(a\) is
\[
 \lfloor(B+1)/2^b\rfloor<a\le\min(2^{16}-1,2^{64-b}).
\]
The second enumeration fixes odd \(a\) and uses
\(27-w\le b\le64-w\), with \(w=\lceil\log_2 a\rceil\).
This gives 38 terms per odd part including \(a=1\), where \(w=0\).
Both enumerations used FLINT primality checks and produced the
same prime list.

All the primes are \(7\bmod8\). Quadratic reciprocity gives
\[
 \left(\frac{-58}p\right)=
 \left(\frac{-1}p\right)\left(\frac2p\right)\left(\frac{29}p\right)
 =-\left(\frac p{29}\right).
\]
The lookup by squares modulo 29 matched a direct Jacobi symbol
at every prime. For a positive sign set
\(x=-(29\cdot2^M)^{-1}\bmod p\). One root is \(x^{(p+1)/4}\).
The independent root calculation used
\((-58)^{(p+1)/4}58^{-1}2^{-U}\bmod p\). Both gave the same
pair of roots for \(s_i\). Each index residue
\((\pm\sqrt{x}-3073)6^{-1}\bmod p\) gives at most one index
since \(p>B\). Every hit also passed direct substitution into
\(1+58s_i^2 4^U\bmod p\).

| Count | Result |
|---|---:|
| Odd-part and exponent pairs | 1,245,184 |
| Primes | 84,587 |
| Positive signs | 42,392 |
| Distinct primes hitting a label | 3,420 |
| Prime-index incidences | 4,749 |
| Distinct indices | 4,749 |
| Newly excluded indices | 865 |
| Distinct prime witnesses for those indices | 812 |

## Separate primality certificates

Each of the 812 new witnesses was also certified by a Lucas trace.
Factor \(p+1\) by removing powers of two and trial dividing the
small odd part. For a trial integer \(t\), write
\(V_j=z^j+z^{-j}\) where \(z+z^{-1}=t\). Evaluate by
\(V_{2j}=V_j^2-2,\ V_{2j+1}=V_jV_{j+1}-t\) modulo \(p\).
The replay found \(3\le t\le65\) for each witness such that
\[
 V_{p+1}=2\bmod p,\qquad
 \gcd(V_{(p+1)/q}-2,p)=1\quad\text{for all primes }q\mid p+1 .
\]
For each prime \(\ell\mid p\) a root of \(z^2-tz+1\) in
\(\mathbf F_{\ell^2}\) has exact order \(p+1\): a trace equals
two precisely when the corresponding power equals one.
Frobenius fixes \(z\) or sends it to \(z^{-1}\), so its order
divides \(\ell-1\) or \(\ell+1\). This forces \(\ell\ge p\).

| Index | Verified prime divisor |
|---:|---:|
| 384,183 | 3,851,091,967 |
| 8,034,371 | 220,880,437,247 |
| 67,072,368 | 147,996,671 |

The sorted new witnesses use a four-byte unsigned index followed
by an eight-byte unsigned prime, both little-endian. Their SHA-256
and the SHA-256 of the updated one-byte-per-index mask respectively
are

~~~text
b587f1f96cb81ba69edd075266434bf06ce83047637abdefd681bcf42ccf10ac
8f44f1ff899a711e5f39d703c64d165ffa47d5b7ed7b77b0093020d55d0d84cc
~~~

The mask function reconstructs the result from the prior 8 MiB
archive and these computed exclusions.

## An upper bound beyond 64 bits

For a possible divisor \(p=a2^b-1\) of any label put
\(k=29s_i^2,\ M=qb+r,\ 0\le r<b,\ A=a^q\). Since
\(a2^b=1\bmod p\), both positive integers
\[
                 A+k2^r,\qquad aA2^{b-r}+k
\]
are multiples of \(p\). If \(A,k<p\), multiplying their respective
lower bounds on the power-of-two terms gives
\[
 (p-A)(p-k)\le Ak(p+1),\qquad
                    a2^b=p+1\le(A+1)(k+1).
\]
The last inequality also holds if \(A\) or \(k\) is at least \(p\).
Since \(k+1<3\cdot2^{61}\), the cases \(a=1\) or \(q=0\)
force \(b\le63\). Otherwise \(A\ge3\) gives
\[
 b<63+(q-1)\log_2 a,\qquad b\le16q+46.
\]
In particular \(b<64+\sqrt{M\log_2 a}\). With the exact floor
\(q=\lfloor M/b\rfloor\), the integer inequality already fails
at 72,927 and all larger \(b\).

The 227 values \(72700\le b\le72926\) can be excluded together.
Their quotients run from 4,555 through 4,569 and both \(r\) and
\(b-r\) are at least 907. Also \(16(q-1)-b\le388\).
The positive integer \(t=(A+k2^r)/p\) would satisfy
\[
 t\le 2a^{q-1}2^{-b}+2k2^{r-b}/a<2^{390},\qquad
                  t\equiv-a^q\bmod 2^{448}.
\]
The smallest least nonnegative residue over all 32,768 odd
parts and 15 quotients had 430 bits. This proves \(b\le72699\).
The unsearched portion of this family has \(p\ge2^{64}\),
\(a\ge3\), \(49\le b\le72699\).

## Cost

Under the [previous model](proth_cm58wrapcolumn.md) with 1.78825
expected primes spread independently over the survivors, the
50% threshold is 4,970,659 tests. At 2,300,000 T4 seconds each
plus one verification and 1,000 seconds of setup, the estimate
is 362,522.77 T4-years.

The final low-priority single-thread replay used 0.368 CPU seconds
for the prime band, 1.020 for the root comparisons, and 1.126
for the mask, second enumeration and remaining checks. With the
prior mask the total was 2.615 internal CPU seconds, 3.51 seconds
elapsed and 198,557,696 peak resident bytes. A preliminary run
was additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapplus.py
~~~
