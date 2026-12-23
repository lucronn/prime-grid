# A threshold-aligned 64-bit Proth row

The ordinary [dense theta sweep](grid_parallel_pelldiskmiddense.md#one-series-spanning-the-whole-row)
can use **17,159,689 times fewer dyadic root lifts** on a new
\(2^{27}\)-position progression. The multiplier fits an unsigned
64-bit word. Every label has 100,000,001 digits and uses base three
for the Proth proof.

The new sweep still needs about \(2^{166096393.81}\) lifts.
[Band interpolation](grid_parallel_pelldiskmiddensebranch.md)
has a smaller exponent on the earlier grid. This comparison concerns
the number of lifts in the direct sweep. The prize-depth marks and
the distribution of primes on the new row are unknown.

[Replay](grid_parallel_pelldiskmiddensealign.py) ·
[Reduced sweeps](grid_parallel_pelldiskmiddensealign.cpp)

## The row and proof

Set \(q=332192746,\ Q=2^q,\ H=2^{27}\), and for \(0\le j<H\) take
\[
 \begin{aligned}
 W&=7\cdot11\cdot17\cdot19\cdot23\cdot31\cdot47=833452081,\\
 k_j&=12942375426059314249+25003562430j=k_0+30Wj,\\
 N_j&=1+Qk_j.
 \end{aligned}
\]
The last multiplier is 16,298,296,742,316,510,859. Ball arithmetic
gives \(100000000<\log_{10}(N_j-1)<100000000.101\).
Since \(Q=64\bmod120\) and \(k_j=19\bmod30\), all labels are 17
modulo 120. For prime N in this progression, quadratic reciprocity
gives \((3/N)=-1\). The congruence
\(3^{(N-1)/2}=-1\bmod N\) also suffices for primality since every
prime divisor would be one modulo \(Q>\sqrt N\).

The [same verification schedule](grid_parallel_pelldiskmiddenseproof.md#why-the-certificate-proves-primality)
applies with \(b=64\) and \(q=1\bmod3\). The sufficient order
parameter s is 83,073,987 at descent limit 805. Full generation and
the independent check take 415,266,794 squares and at most 63
triplings. This is 7,516 more squares than the old upper count.

## An exact pooled read

Use the existing product \(F=S_{24,1}S_{10,1}\) over the binary field.
Write \(b=(Qk_0-16)/120,\ D=QW/4\). Each mark
\[
       m_j=[z^{b+Dj}]F(z)
\]
counts positive solutions of \(5x^2+12y^2=N_j\) modulo two.
By the [representation criterion](grid_parallel_pelldiskmidtheta.md#choosing-the-form-with-residues-at-3-and-5)
every prime marks. The whole-row parity is
\[
 \bigoplus_{j<H}m_j=[z^{b+D(H-1)}]F(z)(1+z^D)^{H-1}.
\]
All H binomial coefficients are odd. More generally XOR the desired
label weight once per solution. The following restriction preserves
every individual solution and hence every such pooled answer.

## Enumerating only allowed vertical rows

Choose the unique sign \(y=1+10v\) of the positive vertical coordinate,
with v integral. For every prime \(p\mid W\), all labels have one
nonzero residue n modulo p. Choose \(k_0\) so \(n/12\) is a nonsquare
at each p. Thus the conic \(5x^2+12y^2=n\) has no solutions with
\(x=0\bmod p\). Its total number of points is
\(p-\chi_p(-60)\), where \(\chi_p\) is the quadratic character.
Indeed summing \(1+\chi_p((n-12y^2)/5)\) over y uses
\(\sum_y\chi_p(y^2-c)=-1\) for nonzero c. The latter follows by
counting pairs with \((y-u)(y+u)=c\).

Every admissible y therefore has two x residues. Since
\(v\mapsto1+10v\) permutes the residues, exactly
\(r_p=(p-\chi_p(-60))/2\) of them survive. Allowing \(n/12\) to be
a square would add one residue. For the seven primes in order the
counts are \(4,6,8,9,11,15,23\). The Chinese remainder theorem gives
\[
                R=\prod_{p\mid W}r_p=6557760
\]
admissible classes modulo W. The replay generated them one block
at a time and checked every member against all seven local tables
in 0.082 CPU seconds.

For each class step v by W within \(12y^2\le N_{H-1}-5\). Solve
\[
                x^2=(1+Q-12y^2)/5\bmod 2Q .
\]
The right side is one modulo eight. The two classes modulo Q are
opposites, and \(0<x<Q/2\) permits only the smaller representative.
Check the norm range and its exact progression index. No root lift
is needed on the other vertical classes.

For \(Y=\sqrt{(N_{H-1}-5)/12}\), each progression in signed y has
step \(10W\). Its count differs from \(Y/(5W)\) by at most one.
Thus the new count is \(RY/(5W)\) up to an additive error of R.
Compared with the original width and exponent, the ratio of leading
counts is
\[
 \frac WR\sqrt{\frac{2^{66}(1+30(H-1))}{k_{H-1}}}
    \ \simeq\ 127.0940\cdot135015.7129
    \ \simeq\ 17159689.72 .
\]
Replacing \(N_{H-1}-5\) by \(N_{H-1}-1\) in this calculation and
rounding the counts together change the ratio by less than
\(10^{-6}\), since both counts exceed \(2^{100}\) and \(R<2^{23}\).

## Choosing the stride

For 64-bit positive odd multipliers the smallest feasible q is
332,192,746. At this exponent the multiplier threshold
\(T=\lceil10^{100000000}/Q\rceil\) is
12,942,375,426,059,313,646. The replay takes the first integer at
least T that is 19 modulo 30 and passes the seven nonsquare tests.

The comparison fixes \(H=2^{27}\), the norm form and orientation,
and steps \(30W\) with W squarefree and coprime to 30. Require
nonzero norm residues modulo its primes. With
\(U=2^{64}-1,\ \Delta=30W(H-1)\), necessarily \(\Delta<U\).
Eight primes already exceed this allowance. With at most six,
\(W/R\) is at most the product of \(2p/(p-1)\) at the first six
primes above five. This is below 104.33 even with the best possible
signs. The chosen row has \((W/R)\sqrt{T/k_{H-1}}>113.25\).

For every seven-prime set let s be the least nonnegative integer
with \(2^s(U-\Delta)\ge T\). Any such row starting above threshold
must have exponent at least \(q+s\) and terminal norm minus one
at least \(Q(T+2^s\Delta)\). Cross multiplication with the minimum
local residue counts rules out every other set among the 6,725
tested. For the chosen set, one extra residue or one higher exponent
also loses, and the selected start is the least with the minimum
counts. This optimizes the leading count of ordinary root lifts
within the stated family.

## Reduced experiments

At width 256 the original exponent is reduced to 44. Set the lower
digit threshold to the same fraction of \(2^{44}\) that
\(10^{100000000}\) is of \(2^{332192812}\). The next three rows
use that threshold. All times include constructing the local classes
and running the same native root loop on a single low-priority thread.

| q | First k | Step | CRT restriction | Root lifts | Hits | Marks | Primes | CPU ms |
|---:|---:|---:|:---|---:|---:|---:|---:|---:|
| 44 | 1 | 30 | None | 21,181,581 | 198 | 28 | 25 | 160.420 |
| 22 | 735,709 | 30 | None | 101,945 | 219 | 39 | 36 | 0.767 |
| 22 | 735,739 | 2,310 | None | 136,095 | 237 | 41 | 41 | 1.365 |
| 22 | 735,739 | 2,310 | 7, 11 | 42,419 | 237 | 41 | 41 | 0.541 |
| 25 | 92,603 | 39,270 | None | 1,063,197 | 226 | 32 | 32 | 15.409 |
| 25 | 92,603 | 39,270 | 7, 11, 17 | 155,947 | 226 | 32 | 32 | 2.608 |

The original mask agreed with the independent dense sweep. Each CRT
mask matched the entire unrestricted mask on its progression. Direct
base-three Proth tests on all 1,024 labels confirmed every prime was
marked. The q=22 stride-2,310 sweep used 499 times fewer lifts than
the q=44 reference and ran about 296 times as fast in this test.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensealign.py
~~~
