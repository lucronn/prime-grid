# Transferring the prime grid to a base-three test

One constant moves every [screened label](grid_sphere_orbitsigns.md)
to a new 100-million-digit candidate. The shift preserves the trial
screen through **110,000,000**. The resulting primality proof uses
at most **332,192,839 modular squarings** and triples the result
for each additional one bit of the exponent.
In the earlier [same-sphere translation](grid_sphere_bandtransfer.md),
the explicit displacements inherited a screen through 33,554,432
and used at least 525,804,531 products with its stated Lucas ladder.

I constructed the full common constant in 2.03 CPU seconds on one
low-priority thread. There are at least \(2^{7406706}\) disjoint
bands, each with 12,266,645 translated labels. For a uniformly chosen
band in this range, the chance that **fewer than 11 million** pass the
full trial screen through 759,250,124 is below \(2^{-188}\).
This is a bound on small factors. The prime status at the target
height remains open. [Replay](grid_sphere_bandrotate.py)

## A diagonal with 1,318 prime pixels

The first prime above the transfer cutoff is **110,000,017** at
upper pixel **(15186, 13026)**. In the [viewer](<../../../../../../Explore Prime Grid.html>),
move one pixel up and left to add 32,768. Five steps reach
110,163,857, another prime. The entire upward-left diagonal from
the start contains 13,027 positions through row zero, including
1,318 primes. The replay checks the viewer coordinates and small-factor
function in both halves against FLINT.

Let Q be the product of these primes, with 37,054 bits. Let
\(C=C_0+kL\) be the coefficient described below. At \(j=-189812517\),
the [first saved survivor in class three](grid_sphere_bandtransfer.md),
the original candidate is coprime to Q. Write
\(a=2+C_0 2^{R+60},\ u=L2^{R+60}\). The replay computes two indices
modulo Q, using their least nonnegative representatives.

| Index | Residue modulo 110,000,017 | Effect on the band |
|---|---:|---|
| \(-a/u\) | 71,913,315 | Every original residue modulo every prime on the diagonal is preserved. |
| \(-(a+N_j)/u\) | 97,946,899 | All 1,318 primes divide the new value at this one label. |

Indeed u is invertible modulo Q, and both indices fit far inside
the allowed range. The first choice extends the shared screen
to those additional pixels for the entire list. The second shows
that even the next prime can defeat a different choice transferring
the same lower primes.

## A single constant changes the sign of the certificate

Set \(r=R=166096393,\ b=27,\ T=2^r,\ s=2b+6,\ d=2T\).
For the [screened strip](grid_translate_family.md), use odd
\(|j|\le J=189812531\), \(3\nmid1+Tj\). Put
\[
 A_j=2^{2b+1}-j^2,\qquad N_j=T^2 A_j-2Tj-1.
\]
Choose an odd C satisfying
\[
  0<C<2^{r-s-1},\qquad 2^{r+s}C=-1\bmod 3 .
\]
The same translation applies to every position.
\[
 \boxed{\quad N'_j=N_j+2+2^{r+s}C=1+d h_j,\qquad
 h_j=2^{r-1}A_j+2^{s-1}C-j.\quad}
\]
Here \(N'_j=17\bmod24\) and \(h_j\) is odd. With \(E=2r+2b+1\),
\[
 10^{100000000}<N_j<N'_j<2^E .
\]
The last inequality follows since the added amount is below
\(2+T^2/2<(T-1)^2\). Also \(h_j=-j\bmod2^{s-1}\) fixes the
signed j uniquely by its size. Thus all positions across all C
are distinct. The shared translation preserves every difference
between original positions.

### Constructing the band

Take \(L=\prod_{p\le110000000}p,\ P=L/6\). Require
\(2^{r+s}C=-2\bmod P\) to keep the old residues at every prime
from five through the cutoff. At two and three the new numbers
are automatically units. There is a unique class \(C_0\bmod L\)
from this condition, oddness and the condition at three.

To compute it put \(m=r+s-1\), and find \(0<i<2^m\) with
\(Pi=1\bmod 2^m\) by Newton lifting. From precision t to
\(t<u\le2t\), subtract
\[
     2^t\left( i\frac{Pi-1}{2^t}\bmod 2^{u-t}\right)
\]
from i modulo \(2^u\). Then \((Pi-1)/2^m\) is the desired
representative modulo P. Add at most five copies of P to pick
the required residue modulo six. For cutoffs much smaller than
the binary precision the replay instead uses direct modular
exponentiation.

| Quantity | Measured size |
|---|---:|
| First positive \(C_0\) | 158,689,625 bits |
| Primorial step L | 158,689,626 bits |
| Low 64 bits of \(C_0\) | 0x55f65405303ea977 |

All \(C=C_0+kL,\ 0\le k<2^{7406706}\) satisfy the height bound.
The script exports band(r,b,cutoff) for the two integers \(C_0,L\).
Use coefficient(r,b,cutoff,index) for a single checked coefficient.

## Why the scalar test is exact

For every such C, whether or not it transfers any trial primes,
\[
                  N'_j\text{ prime}\quad\Longleftrightarrow\quad
                  3^{(N'_j-1)/2}=-1\bmod N'_j.
\]
This also works for scaled \(b\ge1,\ r\ge2b+9\) under the same
coefficient and index conditions, using \(J=\lfloor\sqrt{2^{2b+1}}\rfloor\).

For prime input, quadratic reciprocity gives \((3/N'_j)=-1\)
because \(N'_j=5\bmod12\). Conversely, if the congruence holds,
the order of three at each prime divisor p has 2-part d. Thus
\(p=1\bmod d\). In fact no proper divisor above one can be 1 modulo d.

For such a divisor and its cofactor write
\[
 N'_j=(a d+1)(c d+1),\qquad a,c\ge1.
\]
Then \(ac<2^E/d^2=2^{2b-1}\), so \(a+c<2^{2b}\).
But \(h_j=acd+a+c\) and the displayed form of \(h_j\) gives
\[
                  v_2(h_j+j)=s-1.
\]
This forces \(a+c+j=2^{s-1}\bmod 2^s\), impossible since
\(|a+c+j|<2^{2b}+2^{b+1}<2^{s-1}\). This argument uses only
the low bits of \(h_j\), even with a very large C.

The leading bit of the exponent starts the residue at three. For
each remaining bit square modulo \(N'_j\), then triple for a one.
The tripling uses a shift and an addition. Its result below
\(3N'_j\) can feed the next square directly since the exponent ends
in r zero bits. This gives at most \(E-2=332192839\) full squares
and \(E-2-r=166096446\) triplings. The large C makes the modulus
denser than the original three-term form. Fast modular reduction
and the cost of moving the residues still matter.

## How many positions retain the deeper screen?

Take a uniform k on the guaranteed range above and all
\(M=12266645\) original positions. For every prime
\(Y=110000000<p\le Z=4J=759250124\), let \(X_p\) be one quarter
of the number of labels struck by p. The quadratic in j has at
most two roots modulo p. Each root can occur at most twice because
all j are odd and \(2J<4p\). Thus \(0\le X_p\le1\).

For each label, k enters with coefficient \(L2^{r+s}\) coprime
to p, so a uniform residue of k modulo p gives mean \(M/(4p)\)
for \(X_p\). The product of any \(l=9000\) distinct primes in the
range has fewer than 270,001 bits. Each residue of that product
has probability at most twice uniform. As in the
[simultaneous screen](grid_sphere_bandtransfer.md), the Chinese
remainder theorem therefore gives for the elementary symmetric sum
\[
         \mathbb E e_l(X) \le
       \frac{2}{l!}\left(\frac M4\sum_{Y<p\le Z}\frac1p\right)^l
       <\frac{2\cdot307600^l}{l!}.
\]
The last inequality uses
\[
 \sum_{Y<p\le Z}1/p\ \le\
 \log\!\left(\frac{\log Z+0.2/\log Z}{\log Y-0.2/\log Y}\right)
< 0.1003044 .
\]
It follows by taking logs of the ratio of the upper and lower
Mertens product bounds. [Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

If fewer than eleven million labels remain, the total number of
strikes exceeds \(M-11000000\), possibly counting some labels more
than once. Hence \(\sum X_p\ge A=316661\). Concentrating this mass
on A coordinates minimizes \(e_l\), so \(e_l\ge\binom{A}{l}\).
To see this, discard excess mass, then move mass between fractional
coordinates until one reaches zero or one, decreasing their product
at fixed sum. Markov's inequality and pairing opposite factors in
the falling product yield
\[
   \Pr[\text{fewer than 11 million survivors}]
     \le 2\left(\frac{307600^2}{A(A-l+1)}\right)^{l/2}
     <2^{-188}.
\]
The random choice is over bands, with no distributional assumption
on primality. Identifying which translated labels survive still
requires applying the higher primes or a separate calculation.

## Replay

The scalar test agreed with FLINT and independent modular powering on
1,575 scaled labels. The original and translated screens had exactly
the same small prime divisors on each label. There were 720 survivors
and 28 primes. Five-run median CPU times on two smaller survivors
were as follows.

| r | Original Lucas | Translated base-three test |
|---:|---:|---:|
| 1,023 | 16.06 ms | 15.27 ms |
| 2,047 | 118.43 ms | 117.17 ms |

The original test already needs about 332 million products. At full
size the replay constructed \(C_0,L\) and checked the diagonal and
the probability bound. It used 5.28 CPU seconds excluding Node.
A complete 100-million-digit primality test remains unmeasured.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_bandrotate.py
~~~
