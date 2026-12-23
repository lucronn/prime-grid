# A group prime test from the estimated length of a count

One estimate of the binary length of an integer, with absolute
error up to ten bits, decides whether a group of candidates has
a prime. Two estimates using a larger parameter give the number
of primes and, for a single prime, its index. Both estimates are
of the same type and use the product of the candidates.
[Replay](proth_cm58wrapbitlength.py)

The missing operation is an efficient way of estimating that
length from the unfactored product. Direct divisor enumeration
recovered all 37 primes in 64 small inputs. It cost **8.877 ms
versus 0.068 ms** for direct Proth tests in the recorded run.
The large-domain tests below are simulations of the readout.

## One count for any subset

Use the [verified live list](proth_cm58wrapkernel.md),
\(M=332192807,\ n_i=1+k_i2^M,\ k_i=29(3073+6i)^2\).
Put multipliers in two bands \(2^l\le k_i<2^{l+18}\).

| \(l\) | Raw indices, inclusive | Remaining |
|---:|---:|---:|
| 28 | 0 to 259,108 | 43,124 |
| 46 | 259,109 to 67,108,863 | 11,143,592 |

Let \(H\) be the product of any subset of one band, including
the empty product. Take the [zero-product kernel](proth_cm58wrapkernel.md)
on residues modulo \(H\). Define
\[
 I_H(x)=\#\{e\bmod H:e^2=e,\ e x_j=0\bmod H\ (1\le j\le d)\},
 \qquad Z_{d,t}(H)=\sum_{x\in(\mathbf Z/H)^d} I_H(x)^t.
\]
The idempotent is taken modulo the entire product. The
[other count](proth_cm58wrapmoment.md) takes it modulo the GCD.
For every full prime power \(q=p^a\parallel H\), the component
of \(e\) can always be zero. It can also be one exactly when
all entries of \(x\) vanish modulo \(q\). The all-zero tuple
therefore contributes \(2^t\) and each other tuple contributes one.
By CRT,
\[
                    Z_{d,t}(H)=\prod_{q=p^a\parallel H}(q^d-1+2^t).
\]

## Separating large and small components

Set \(a=M+l-4,\ d=8,\ t=da\). Write \(h\) for the number of
prime labels in the chosen set and \(\omega\) for the number
of distinct prime factors of \(H\). Then
\[
 \log_2 Z_{d,t}=\omega t+
     d\sum_{i:\,n_i\ {\rm prime}}(\log_2 n_i-a)+\epsilon,
 \qquad 0\le\epsilon<0.004.                                      \tag{1}
\]

The labels are pairwise coprime, and a composite label has two
or more distinct prime factors. An even power is excluded modulo
three. For an odd proper power \(n=b^r\), the odd geometric sum
forces \(2^M\mid b-1\) and then \(b^r>n\). Consequently the full
powers \(q\) on a composite are each smaller than \(n_i/2^{29}\),
by the sieve. Split them into two nonempty groups. The sum of
their eighth powers in either group is at most the eighth power
of their product, which in turn is at most \((n_i/2^{29})^8\).
As \(n_i<2^{a+22}\), the log error per composite from replacing
each factor by \(2^t\) is bounded by \(2\cdot2^{-56}/\log 2\).
For a prime \(n_i>2^{a+4}\), the error from replacing the
factor by \(n_i^8\) is at most \(2^{-32}/\log 2\).
Multiplying the sum of these bounds by 11,186,716 gives less
than 0.003758.

The sum after the first term of (1) is at least 32 for one or
more primes and less than \(176N+1<t-32\) for \(N=11186716\).
Take an estimate of \(\lfloor\log_2 Z\rfloor\) accurate to
within ten, reduce it modulo \(t\), and measure its distance
to the nearest multiple of \(t\). The distance exceeds 15
exactly when \(h>0\). This test handles errors of either sign
and the empty subset.

## Recovering the positions

For \(D=2^{36}\), use \(d=D\) and \(t=Da\) or \(D(a+1)\).
The same calculation gives error less than 0.004, since even at
the upper threshold the prime margin is three times \(D\) in
the exponent. Reduce the two estimates as before, replacing
residues at circular distance at most ten from zero by zero.
Call the resulting nonnegative values \(R_0,R_1\). Each is
within 12 of the corresponding sum in (1), and
\[
 h=\operatorname{round}((R_0-R_1)/D),\qquad
 R_0\simeq\sum_{\rm prime} D(\log_2 n_i-a).
\]
The first relation holds for every count. The largest possible
exponent fits in 112 bits by \(\omega\le N(M+63)/29\).

For a singleton, binary search the monotone list of scores
\(s(i)=D(\log_2 k_i-l+4)\). Replacing \(n_i/2^M\) by \(k_i\)
changes a score by less than \(2^{-58}\) even at reduced
exponent 67. Adjacent scores differ by more than 2,954.
Indeed for \(S=402656251\), the smallest gap is at the top
of the whole list and exceeds
\[
        \frac{D(12S-36)}{(S^2+1)\log 2}.
\]
This follows from \(\log(x/y)\ge (x-y)/x\) for \(x\ge y>0\).

For \(2\le h\le12\), cut at the mean \(R_0/h\). The exact mean
of distinct scores lies at least half the minimum spacing from
each extreme. Thus both pieces contain a prime. Query the left
piece twice and subtract its count and total from the parent
to get the right piece. Each node's total combines at most
twelve original estimates, with error below 144 plus less than
one per rounded individual score. The decoder uses a tolerance
of 256. Every split remains interior to the unknown prime set,
and the singleton search is unambiguous. This takes \(2h\)
estimates in a nonempty band, including its first two. Two
estimates also determine an empty band. A larger count can be
partitioned before applying the sparse decoder.

## What the count would cost

The exact integer can have an enormous number of digits even
though its exponent is small to store. Uniform samples almost
always see \(I_H(x)=1\). With \(d=8\), the probability of any
additional idempotent is bounded by
\(\sum_{p\mid H}p^{-8}<1.14/(948967414)^7\), using the
[shared support bound](proth_cm58wrapkernel.md). The direct
implementation instead visits divisors through the square root
of every individual label, exceeding \(2^{166096417}\) trial
positions per prize input.

There is a limit on extending the required approximation to all
parameters. Suppose an algorithm estimates the binary exponent
within ten for every \(d,t\) given in binary. For any distinct
odd primes \(p<q\), input \(n=pq\) and set
\[
 d=2^{\operatorname{bitlength}(n)+6},\qquad
 t=\lfloor(d/2)\log_2 n\rfloor.
\]
As \(p^d<2^t<q^d\), the true log lies between
\(t+d\log_2 q\) and \(t+d\log_2 q+2\). The first inequality
follows already from \((q/p)^{d/2}>2\). From an estimated
integer exponent \(E\), round \(2^{(E-t)/d}\) to get \(q\).
The absolute error is at most \(q(2^{12/d}-1)<1/2\) since
\(d>64n\). This reduction uses parameters beyond the fixed
ones required in (1). A method specialized to the sparse
candidate products and thresholds could avoid it.

## Verification

* Direct tuples and idempotents, divisor-class counts and the
  prime-power formula agreed in 78 cases. A separate implementation
  checked 66 such identities.
* The divisor test used five pools of exponents 11 through 19,
  odd, with \(64\le k<256\) and the sieve through 64. For
  groups of at most three the scaled threshold \(t=8(m+4)\)
  gives a gap of at least 16 per prime and a sum below 97.
  The complete scan used 91 group decisions. Times above
  include building the divisor tables and splitting the groups.
* The 16 selected exponent-67 controls have factors above the
  prize sieve limit. All 510 nonempty within-band subsets passed
  the presence test at each integer error from −10 through 10.
  The location decoder recovered every prime on the same subsets
  in 2,108 estimated exponents. These exponents used the known
  component factors. The estimates discarded terms bounded by
  \(2^{-100}\) per component before rounding and injected an
  error of nine in either direction.
* A separate calculation on two six-label pools at exponent
  45 checked 64,512 perturbed decisions and counts, including
  independent errors on both estimates. All 812 extreme-error
  roundings in the general semiprime test passed.
* The replay rebuilt the actual live mask, then simulated observations
  with twelve planted positions per band. Each list was recovered
  in 24 observations. Another 84 synthetic groups covered empty
  sets, both endpoints and overflow. These are decoder tests.
  The true exponents for the prize-size products are unknown.

The recorded replay with the mask took 4.011 internal CPU seconds,
6.54 seconds elapsed and 204,636,160 peak resident bytes.
Exploration and independent checks were additional. All runs used
low-priority CPU threads and zero Colab or GPU time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapbitlength.py --mask
~~~

