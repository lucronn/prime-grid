# Two large divisors from comparing seven-step candidates

All 850,860 pairs of the [1,305 original candidates](<../../../../../figures/Seven-step candidates.csv>)
are coprime. A necessary condition for sharing a divisor exposed
**two composites** when it held on just one side of a pair. This leaves
1,303 of the original rows before other screens. The largest modulus
in the pair check was 4,928 bits. [Replay](grid_record_ternary_sharing.py) ·
[Starting grid](grid_record_ternary_alignment.md)

| Original CSV line | Source prime | Upper pixel | Proven divisor \(q\) of extension | \(N/q\bmod q\) | Comparison line |
|---:|---:|---|---:|---:|---:|
| 454 | 100,426,759 | (20480, 13318) | 6,747,007 | 5,541,939 | 1221 |
| 1187 | 487,817,527 | (1186, 1496) | 7,018,949,911 | 3,424,433,237 | 1241 |

Line numbers include the header. FLINT proved both divisors prime.
Direct matrix powering modulo \(q^2\) proved each occurs exactly once.
For each \(q\) all other 1,304 rows have nonzero remainder modulo \(q\).
Moreover both quotients are **2 modulo 5**, so neither is a square.
An odd [representation mark](grid_translate_family.md#reading-the-labels)
would force \(N=p s^2\) for a prime \(p\), hence \(p=q\) by the odd
valuation. The two exclusions therefore also settle the marks as zero.

## Primitivity from a small invariant

For a row write \(v=(x,y,z)\), \(s=x+y+z\), \(h=2^{(e-1)/2}\) and
\[
 Gv=(2z,x-y,x+3y),\qquad (X,Y,Z)=G^kv,\quad k=169513344.
\]
The inner product has diagonal \(1,3,1\). The input norm squared is
\(2^e=2h^2\), and
\[
 N=X^2+3Y^2=2^{e+2k}-Z^2,\qquad X+Y+Z=2^k s.
\]
The odd common divisor \(d=\gcd(X,Y)\) satisfies
\(Z\equiv2^ks\bmod d\), hence \(d\mid s^2-2^e\).
This difference is nonzero for odd \(e\). Computing \(X,Y\) modulo
its absolute value gives the **exact** gcd. The largest such modulus
is 2,173,738,048 and every gcd is one. At a prime divisor of \(N\)
the final \(Y\) is therefore invertible. All prime divisors have
both \(-3\) and \(2\) as quadratic residues and are 1 or 7 modulo 24.

## Four small integers for a possible shared divisor

The map \(G/2\) preserves the inner product and the coordinate sum.
For two inputs \(i,j\), put
\[
 L=x_i x_j+3y_i y_j+z_i z_j,\qquad H=2h_i h_j.
\]
Suppose an odd prime power \(r\) divides both outputs. Work modulo
\(r\) with all final coordinates divided by \(2^k\), denoted by
lowercase primes. For a square root \(t^2=2\) one has
\(z_i'=h_i t,\ z_j'=\epsilon h_jt\), where \(\epsilon=\pm1\).
The two ratios \(x'/y'\) are roots of \(-3\). They are equal or
opposite because the prime differs from 2 and 3.

If equal, \(x_i'x_j'+3y_i'y_j'=0\), giving \(r\mid L-\epsilon H\).
If opposite, this planar inner product is \(6y_i'y_j'\), while
\((x_i'+y_i')(x_j'+y_j')=4y_i'y_j'\). Thus
\[
 2(L-\epsilon H)=3(s_i-h_i t)(s_j-\epsilon h_jt)\pmod r.
\]
Eliminating \(t\) shows \(r\mid B_\epsilon\), where
\[
 B_\epsilon=(2L-5\epsilon H-3s_i s_j)^2
              -18(h_i s_j+\epsilon h_j s_i)^2.
\]
Each exact common prime power divides at least one of the four
integers, so
\[
                 \gcd(N_i,N_j)\mid (H^2-L^2)B_+ B_-.
\]
The replay checks that every product is nonzero and at most 194 bits
on this CSV. Both observed divisors came from \(B_+\). The two
corresponding values are 981,709,500,867,739,648 and
3,540,544,309,205,241,856.

## Checking the outputs without constructing them

Let \(T_0=2,\ T_1=-3/2,\ T_{j+1}=T_1 T_j-T_{j-1}\).
The final coordinate satisfies
\[
             7Z/2^k=3s+2(z-3y)T_k-2(3y-x)T_{k+1}.
\]
Indeed both sides satisfy the recurrence of \(G/2\) with characteristic
polynomial \((U-1)(U^2+3U/2+1)\). At \(k=0,1,2\) both give seven
times \(z,(x+3y)/2,(2z+3x-3y)/4\), respectively.

For each row group the other inputs in blocks of up to 32. Multiply
the odd parts of the pair products in each block to get \(M\). The
trace recurrence uses \(T_{2a}=T_a^2-2\) and
\(T_{2a+1}=T_a T_{a+1}+3/2\) modulo \(M\). The gcd of \(M\) and
\(49\cdot2^e-(7Z/2^k)^2\) detects every possible shared prime other
than seven. Check seven independently on every row. Testing both
directions took 53,505 block gcds and found just the two one-sided
hits. For each hit a separate calculation used the original matrix.

Pairwise coprimality implies that the least common multiple equals the
product for **every subset**. For a dense residue preserving all 1,305
moduli by CRT, the [digit bound](grid_record_ternary_alignment.md)
gives a size above 55.30 decimal GB. The saving from shared integer
factors is exactly zero. The short trace generating \(Z\) still works
at any individual small modulus.

## How much order information is readily available?

If \(N\) is prime, the six possible traces for the elliptic curves
with \(j=0\) over \(\mathbf F_N\) come from the Eisenstein associates
of \(X+Y\sqrt{-3}\). Multiplication by the six units gives
\(\pm2X,\ \pm(X+3Y),\ \pm(X-3Y)\). We checked the portions of the
six resulting group sizes and of the multiplicative and norm-one
group sizes supported on primes through 257.

| Size | Largest 257-smooth divisor on the original list | Bits |
|---|---:|---:|
| \(N-1\) | 63,329,705,442 | 36 |
| \(N+1\) | 442,576,117,760 | 39 |
| \(N+1+2X\) | 131,173,895,788 | 37 |
| \(N+1-2X\) | 24,000,103,764 | 35 |
| \(N+1+X+3Y\) | 434,149,702,441 | 39 |
| \(N+1-X-3Y\) | 429,002,337,231 | 39 |
| \(N+1+X-3Y\) | 80,178,733,243 | 37 |
| \(N+1-X+3Y\) | 2,695,743,781 | 32 |

One matrix power modulo \(R^{32}\) for \(R=\prod_{p\le257}p\)
suffices for all rows. Each gcd divides \(R^{31}\), so these figures
include the entire small-prime part. The maximum two-adic valuations
of \(N-1,N+1\) are respectively 1 and 14. These parts alone fall
far short of even a cube-root bound for a primality proof. Larger
prime divisors of the group sizes remain outside this calculation.

## Replay

The small controls used every 31st input and all lengths from 0 through
22. Direct iteration checked 989 planar gcds including 36 nonprimitive
ones. Among 19,292 primitive pairs, 4,220 had a shared divisor.
Every pair satisfied the divisibility formula. Direct integers also
verified every corresponding modular trace gcd. The full replay used
11.26 CPU seconds and about 51 MB peak memory on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_sharing.py
~~~
