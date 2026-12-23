# How much of the next square can a compressed checkpoint predict?

On **12,564,754** prize-size inputs the replay recovered two consecutive
64-bit residue words per cell. Both streams matched the recorded digests.
Changing the starting integer by \(2^{64}\) preserved every first word
and changed **all 12,564,754** second words. The first words alone
therefore cannot determine the next square for general inputs. The
specific base and exponent may carry extra information.

These are steps 23 and 24 on one ordering of a chain that needs
209,590,368 cubings and 32,768 squarings just to reach X. Establishing
primality still requires the [endpoint test](grid_eisenstein_slice.md)
or another proof. The replay achieved no measured reduction in full
test time.

[Word replay](grid_eisenstein_window.py) · [Information bound](grid_eisenstein_ambiguity.py) · [Original input mask](grid_eisenstein_bias.md) · [Further exclusions](grid_eisenstein_strikes.md)

## Two sets of low words

Write \(P=209590369,\ Q=209667649,\ J=16384,\ U=3^P\) and
\[
 K=2^{64},\quad d=4^j3^{p-P},\quad D=Ud,\quad N=D+1,
 \quad W=4^J3^{Q-P}.
\]
Each d divides W. Seven cubings and sixteen squarings give
\(T=5^{2^{16}3^7}=5^{143327232}\). The next square gives \(T^2\).
The output words are \((T\bmod N)\bmod K\) and \((T^2\bmod N)\bmod K\).

For \(H=K^2W,\ H_2=K^2W^2\), the three retained integers are
\[
 A=\lfloor KT/U\rfloor\bmod H,\quad
 B=\lfloor KT^2/U\rfloor\bmod H,\quad
 C=\lfloor KT^2/U^2\rfloor\bmod H_2.
\]
Their combined capacity is 77,676 bytes, excluding the mask, temporary
arithmetic and program memory. Arb intervals at 602,844 and 1,205,496
bits gave unique floors for A and C. B required an exact division of
full-size integers, cached in [19,423 bytes](grid_eisenstein_window.bin).
The original run used about 9.5 CPU seconds. Replaying the saved B,
including the additional comparison below, used 1.01 CPU seconds.

Divide A and B by d and C by \(d^2\), rounding down and taking each
result modulo \(K^2\). Call these integers a, b, c. They equal the
corresponding scaled floors with denominator D, D and \(D^2\) modulo
\(K^2\), since the discarded multiples divide through exactly. For
each new row the decoder divides by \(3^{\Delta p}\) or \(3^{2\Delta p}\).
Within a row a bit shift selects each column.

The gap between \(KT/D\) and \(KT/N\) is below one. The replay
checks that the low half of a is positive. The high half therefore
gives \(\lfloor T/N\rfloor\bmod K\). For the square use
\[
 KT^2/N=KT^2/D-KT^2/D^2+KT^2/(D^2(D+1)).
\]
The final term lies between zero and one. After accounting for the
discarded fractions, the difference from the corresponding integer
floor difference lies strictly between −1 and 2. Whenever the low
half of \(b-c\) is in \([1,K-2]\), its high half modulo K gives
\(\lfloor T^2/N\rfloor\bmod K\). Every cell passed both checks.
Subtract the quotient word times N from the known power modulo K.

## Direct challenge

Set \(T'=T+K\). The floors underlying A and C stay constant by the
bounds below. The first residue word is identical. The middle floor
increases by \(\lfloor 2K^2T/U\rfloor\) plus 0, 1 or 2. The replay
uses the lower estimate and tightens the square guard to \([1,K-4]\).
This allows for either additional unit even at a modular wrap.
It checked that every square word changed. Direct large-integer
arithmetic independently reproduced the following endpoints.

| p | j | First word | Square word | Square after adding K |
|---:|---:|---:|---:|---:|
| 209590369 | 6 | 13105251491499948967 | 3842978225063737914 | — |
| 209667649 | 16374 | 9078902125811979223 | 15056274319882285349 | 11459898530562472856 |

FLINT checked the first row of the table. GMP checked the last by
forming \(r=T\bmod N\), \(s=r^2\bmod N\) and
\((s+2Kr+K^2)\bmod N\). The [replay](grid_eisenstein_window.py)
checks both SHA-256 digests of the unsigned little-endian words in
increasing p, then increasing j order.

## Tight information bound for nearby inputs

Vary \(T_k=T+kK\) for integer \(0\le k<F=2^{155390}\).
With A, C and \(T\bmod K\) fixed, the smallest fixed-width index
distinguishing the possible vectors of square words is **155,306
bits**. This holds on either the 12,564,754 original positions or
the 11,554,713 left by the period screen. It concerns arbitrary
nearby integers. Only k=0 is needed by this base-five search.

The interval checks give \(T<2^{332795527}\), \(U>2^{332192875}\)
and a gap above \(2^{-40}\) to the next integer for both original
floors before projection. Since \(kK<2^{155454}\), the increases in
\(KT_k/U\) and \(u_k=KT_k^2/U^2\) are each below \(2^{-300000000}\).
Thus the full floors for A and C are fixed. The same bounds give
\(KT_k^2/U^3<1\) and \(k^2K^3/U<2^{-300000000}\).

### Reaching every middle value

Write \(v_k=(KT_k^2/U)\bmod H\) as a real number in \([0,H)\).
Then
\[
 v_k/H=\{\beta+k\alpha+k^2K^3/(UH)\},\quad
 \beta=KT^2/(UH),\qquad \alpha=2K^2T/(UH).
\]
The certificate uses a 320,000-bit fractional enclosure of alpha.
For scale S and \(m=\lfloor S\alpha\rfloor\bmod S\) it verifies
coprimality and bounds the error \(|q\{\alpha\}-n|\) by
\((|qm-nS|+q)/S\) for two approximations.

| Denominator | q/H | Verified error below |
|---|---:|---:|
| \(8H<q_1<32H\) | 20.413456 | \(1/(8H)\) |
| \(F<q_2<2048H\) | 1947.216984 | \(1/(2F)\) |

For any integer B in \([0,H)\), take the point \(kn_1/q_1\bmod1\)
nearest \((B+1/2)/H-\beta\) with \(0\le k<q_1<F\). The grid error
is at most \(1/(2q_1)\). Replacing the rational by alpha adds less
than \(1/(8H)\), and the quadratic term adds less than \(1/(8H)\).
The sum is below \(1/(2H)\). Hence every B occurs as \(\lfloor v_k\rfloor\).

### Lower bound from the actual cells

The quotient word for a cell is exactly
\[
 \left\lfloor\frac{v_k-u_k/(d+1/U)}{Kd}\right\rfloor\bmod K .
\]
This follows by subtraction and \(K^2d\mid H\). N is odd and the power
modulo K is fixed, so equal residue words imply equal quotient words.
For two inputs with identical output vectors, their integer difference
\(\Delta B\) lies within \(Kd+2\) of a multiple of \(K^2d\) for every
observed d. The allowance covers the fractional part of v and the
tiny change in u.

Choose \(d_0=4^{16374}3^{Q-P}\) and subtract the nearest multiple of
\(K^2d_0\) from \(\Delta B\). All observed d with \(j\le16374\)
divide \(d_0\), so their modular conditions still apply. A subset of
20 screened rows occupies 47,724 distinct integer bins
\(\lfloor\log_2d\rfloor\) from 12 through 155,233. The largest gap is
42. Hence descending from \(d_0\) to \(d_{\min}=4096\) uses ratios below
\(2^{60}\). At each smaller d the previous bound is below
\(K^2d-(Kd+2)\). The only possible multiple is zero. The remainder
therefore has absolute value at most \(L=Kd_{\min}+2\).

The extra cell \(d_*=4^{16384}3^{Q-12-P}\) also survives. The two
multiples at \(d_0,d_*\) must coincide because their difference is at
most \(L+Kd_*+2<K^2\gcd(d_0,d_*)\). Their common period is H.
Thus all B yielding one output have pairwise circular distances at
most L. Lift them around one representative to \([-L,L]\). Since
\(H>3L\), their ordinary span is at most L, giving at most \(L+1\)
integer possibilities. At least \(H/(L+1)>2^{155305}\) distinct
outputs occur.

### Upper bound on the same family

For \(0<e<F\), the distance of \(en_2/q_2\) to an integer is at least
\(1/q_2\). Replacing the rational by alpha costs less than
\(1/(2q_2)\). After the negligible quadratic adjustment the circular
separation of distinct v values exceeds \(1/8192\). That dominates
every change of u. Sort the inputs by v and append the first one with
v increased by H. In the exact quotient formula each floor before
reduction is nondecreasing and increases by exactly \(H/(Kd)\) over
this turn. Each change of output requires at least one increase.

The first row has j=6 followed by j=15. The next row starts at
\(p=P+10\). Even allowing every later column and every later integer
exponent gives the upper bound
\[
 \sum_d H/(Kd) \le (H/K)
 (4^{-6}+4\cdot4^{-15}/3+1/(2\cdot3^{10})) < 2^{155306}.
\]
Together the two bounds fix the required index width. This counts
possible outputs, without assigning a cost to computing an index.

## Reproduction

Run each command from this directory with the verified input mask.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_window.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_ambiguity.py
~~~
