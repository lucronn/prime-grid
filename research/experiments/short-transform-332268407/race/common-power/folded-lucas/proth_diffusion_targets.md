# Direct evaluation of the 26 requested positions

Removing two slopes from the [common block](proth_diffusion_gap.md)
lets all 26 requests share one packed product. The 104 checked
positions match ordinary bivariate multiplication. Table space
still grows by a factor approaching four for each extra bit of
the cut index. [Replay](proth_diffusion_targets.py)

Put \(Q=2^I\), with \(I=166096401\) for the actual exponent, and
\[
 D(z,Y)=\prod_{v\ge1}\mathcal E(zY^v)^{-8^{w(v)-1}L(1)L(v)} .
\]
Here \(w\) counts the one bits, \(L(2v)=L(v)\), and \(\mathcal E\)
is the binary Artin–Hasse series. For \(u=5,21,29\) we need
\[
 [z^R Y^S]D,\quad R=\ell Q-3,\quad S=uQ/2-\ell,
 \quad 1\le\ell\le\lfloor u/2\rfloor .
\]
These recover the contribution with all outside factors fixed
to the choices specified in the common block.

## Two slopes give an invertible system

The first two factors are \(\psi(zY)\) and \(\psi(zY^2)\) where
\(\psi(x)=\mathcal E(x)^{-L(1)^2}\). Every remaining slope is
a multiple of four or has weight at least two. Its monomials
have \(Y\) degree divisible by four. Write the remaining product
as \(\sum_j C_j(z)Y^{4j}\). Every monomial of \(C_j\) has degree
\(t\le4j/3\) since all slopes are at least three.

For each such term the unique possible degrees from the two
removed factors are
\[
 n_1=2R-S+4j-2t,\qquad n_2=S-R-4j+t .
\]
The answer is the XOR over \(j,t\) of
\([z^t] C_j\cdot\psi_{n_1}\psi_{n_2}\) with out-of-range
coefficients zero. Reverse and separate the even and odd
coefficients of \(\psi\). Each row now takes two shifts, bit masks
and a parity calculation. When packing the product in a single
integer, every term in any retained row fits its allocated width
by the slope inequality. Each multiplication has positive shifts,
so terms exceeding the final row can be discarded immediately.

## Measurements

| \(I\) | Active tail factors | Packed bytes | 26 requests in CPU seconds |
|---:|---:|---:|---:|
| 3 | 11 | 145 | 0.000795 |
| 4 | 16 | 580 | 0.000854 |
| 5 | 23 | 2,320 | 0.003598 |
| 6 | 33 | 9,048 | 0.006171 |
| 7 | 47 | 36,192 | 0.022556 |
| 8 | 66 | 143,840 | 0.116558 |
| 9 | 91 | 575,360 | 0.801077 |

At \(I=3,4,5,6\) all positions also received a plain
two-variable product check. At those depths the 12 sums over
\(\ell\) matched direct expansion of the individual odd indices
\(d=1+Qv\) before common-series substitution. At \(I=9\)
the 26 bits in increasing \(u,\ell\) order were
~~~text
01111000101011101001010010
~~~
giving three ones after summing.

At \(I=166096401\) the largest \(S\) is \(29Q/2-1\).
The table has \(\lfloor S/4\rfloor+1\) rows with at least
\(\lfloor S/3\rfloor+1\) bits each. It would exceed
\(2Q^2=2^{332192803}\) bytes. The [sparse frontier bound](proth_diffusion_frontier.md)
also rules out explicitly keeping the surviving prefixes of a
descending Euler product. The [one-coordinate projection](proth_diffusion_joint_witt.md)
reduces algebraic degree but leaves a series to evaluate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_targets.py
~~~

One low-priority local thread used 1.0861 CPU seconds inside Python,
2.73 seconds elapsed and 52,084,736 bytes peak resident memory.
GPU and Colab use was zero.
