# One smaller Proth seed and a screen through 109 million

All **5,120,000** labels now clear every prime through **109,000,000**. The single seed dropped from 72,125,690 bits to **7,383,161 bits**, preserving the [minimum common exponent length](grid_heritage_compact.md) of 332,192,832 bits. I built the full coefficient and verified all the prime exclusions in 7.88 CPU seconds including the reduced tests. Primality remains unresolved for the large labels.

Under the same rough-integer model this saves **4.21%** of long tests. A dense implementation of the common power would still require over 6,618 years of writes for the modeled median. [Executable replay](grid_heritage_seedlink.py)

## Center the signed quotient

Use \(X=10^{100000000},\ k=5120000,\ R=2k-1,\ h=166096417\). Write \(P(x)\) for the product of the odd primes through x. Take
\[
 a=\text{smallest odd integer above }2\sqrt{P(R)}\text{, plus }24,
 \qquad g=a^2-4P(R).
\]
The choice of offset was made by a search for coprimality. An exact gcd check gave \(\gcd(g,P(109000000))=1\), also required for the inverse in the replay. The difference of squares makes g about half the bit length of \(P(R)\). It is five modulo eight, and it is a nonzero square modulo every odd prime through R.

Let \(C=2^h W u\) with W and u odd, \(2C=-R\bmod g\). For every odd d through R let
\[
 N_d=1+C/d,\qquad E=C/2.
\]
The construction below ensures \(d\mid W\), \(RX<C<2^{2h-1}\). For each label, \(N_d\equiv(2d-R)/(2d)\bmod g\). The signed numerator is odd and nonzero with absolute value at most R. By reciprocity every odd positive integer through R has Jacobi symbol one modulo g. The same holds for its negative since g is one modulo four. Since \((2/g)=-1\), this proves \((g/N_d)=-1\) for every label, including composite ones.

## Use a single copy of each large quotient prime

Set \(A=950000,\ Y=109000000\) and
\[
 W=P(Y)P(A)\prod_{j=2}^{23}P(\lfloor R^{1/j}\rfloor).
\]
For each odd prime through A the exponent in W exceeds that in any d. Every prime in \((R,Y]\) divides W and none divides d. These primes are automatically excluded from every label. The only remaining primes have \(A<p\le R\). Each occurs in W once because \(A^2>R\). Such a p can divide \(N_d\) only at \(d=pm\), where m is odd and \(m\le R/p<p\). There the exact condition is
\[
              C+pm=0\bmod p^2.
\]

Take the largest odd u with \(2^hWu<2^{2h-1}\) and \(2^{h+1}Wu=-R\bmod g\). Successive alternatives decrease u by \(2g\). For each p above and each permitted m there is just one bad offset class modulo p since the coefficient of the offset after division by p is a unit. Within the first \(T=2^{32}\) offsets the number excluded is at most
\[
 \sum_{A<p\le R}\left\lfloor\frac{\lfloor R/p\rfloor+1}{2}\right\rfloor
    \left\lceil T/p\right\rceil=1,487,664,386<T.
\]
All these offsets leave \(C>(7/8)2^{2h-1}>RX\), since the upper limit on u exceeds \(2^{40}g\). Interval logarithms check the second inequality.

In fact the **first offset worked**. For \(J=\prod_{A<p\le R}p\) the replay reduces \(2^hW\) modulo \(gJ^2\), solves the inverse modulo g, then sends C modulo \(J^2\) down a product tree. At each of the 604,554 primes it checked the unique possible m from \(-C/p\bmod p\). Every residue was even or outside the permitted range. W and u have 158,617,943 and 7,478,474 bits respectively. The SHA-256 of the minimal little-endian byte encoding of \(C/2^h\) is bb2848b9461d3e992581bcd927a31a352bba4e045a143e61d02bf9f03cb858ed.

## Proof and cost

The labels have 100,000,001 through 100,000,008 digits. A shared prime between distinct labels would divide the nonzero difference of their quotients, smaller than Y. For any subset with product H,
\[
          \gcd(H,g^E+1)=\prod_{N_d\ \mathrm{prime\ in\ the\ subset}}N_d .
\]
At a prime the ratio of E to its Euler exponent is odd d. Conversely any prime divisor q of the gcd satisfies \(2^h\mid q-1\) by the order of g. The complement \(N_d/q\) is also one modulo \(2^h\). If nontrivial the two factors would exceed the available size when multiplied. Thus q equals the full label.

On 48 reduced rows containing 896 labels, the remainder tree matched direct gcd screening on every attempt including 17 rejected rows. The single Euler gcd recovered exactly the 31 primes independently certified by FLINT. The first reduced row sizes use R equal to 15, 31 and 63, with h from 192 through 207 in each case.

Under independent outcomes with heuristic prime probability \(e^\gamma\log Y/\log N_d\), the endpoints give 4,842,023 to 4,842,024 tests for 50% discovery, down from 5,054,885. The full row has a modeled 51.95% chance. Neither the odds nor independence are established at this size. Even the smaller test count, a single dense write per multiplication, 332,192,832 multiplications and 320 GB/s give over 6,618 years on a 365-day basis. This limits explicit dense powering. Efficient extraction of the prime product from its implicit form remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_seedlink.py --full
~~~
