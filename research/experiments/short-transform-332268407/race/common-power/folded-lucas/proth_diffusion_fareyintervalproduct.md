# A 117-bit prime-product readout for the whole quadratic interval

One residue of a gcd suffices to locate **both** prime labels
whenever there are one or two in the pool. The two operands
have a common description over the complete interval. The
candidate product is a quadratic rising product and the other
operand uses three modular multiplications per additional
square multiplier after the shared Proth power. The 117-bit
readout uses the square shape of the multipliers to recover a
pair without factoring its product.

Under the independent model on the [13,894,426 survivors](proth_diffusion_fareydouble.md),
the probability of exactly one or two primes is **56.6512%**
centrally and at least **51.1910%** for mean 1.5 to 2.2.
This calculation uses the exact prime indicator, so it requires
only the prime model. One selected label would still need a
Proth proof and independent verification.

The [replay](proth_diffusion_fareyintervalproduct.py) computes
both operand residues on the full interval. Their gcd is 1.
A verified example with identical operand residues and different
numbers of primes shows why that observation cannot decide the
search. Computing the short residue of the **true gcd** without
carrying the huge operands remains open.

## One pair of integers

Take \(M=332192807,\ s_i=3073+6i,\ n_i=1+29\cdot2^M s_i^2\).
For any consecutive interval \(I=[a,a+\ell)\) in
\(0\le i<2^{26}\), and any positive odd \(d\), define
\[
 A_I=\prod_{i\in I} n_i,\qquad X=3^{29d\,2^{M-1}},\qquad
 H_I=\prod_{i\in I}(1+X^{s_i^2}),\qquad
 G_I=\gcd(A_I,H_I).
\]
Then
\[
                 G_I=\prod_{i\in I,\ n_i\ {\rm prime}} n_i.        \tag{1}
\]
Indeed every prime label is 17 modulo 24, hence three is a
quadratic nonresidue. Its corresponding term in \(H_I\) vanishes
by Euler's criterion and oddness of \(d\). Conversely, if a
prime \(p\mid n_i\) divides **any** term of \(H_I\), three has
order with two-part exactly \(2^M\) modulo \(p\).
Thus \(p=1\bmod 2^M\) and \(n_i/p=1\bmod2^M\).
Since \(n_i<2^{2M}\), the cofactor is one. This is the
[transferable order test](proth_diffusion_fareysharing.md).
It implies that shared factors of composite labels never
contaminate the answer. Each selected prime occurs just once
in \(A_I\) by the same cofactor argument.

Writing \(C=2^{(M-1)/2}\sqrt{-58}\), the first product is
the norm of
\[
              (6C)^\ell\left(\frac{1+Cs_a}{6C}\right)_\ell
\]
where \((x)_\ell=x(x+1)\cdots(x+\ell-1)\).
For the second, after computing \(X\bmod A_I\), start at
\(T=X^{s_a^2},\ V=X^{12s_a+36}\) and set \(J=X^{72}\).
Multiply the running product by \(1+T\), then update
\((T,V)\leftarrow(TV,VJ)\) modulo \(A_I\).
This follows from \(s_{i+1}^2-s_i^2=12s_i+36\).
The full interval thus avoids forming the lcm of all odd multipliers.
This identity does require arithmetic with a large modulus.

## Recovering the labels from a folded product

Let \(D=2^{57}\) and
\[
 \begin{aligned}
 m&=105668803878544275025398887025581565\\
  &=3\cdot5\cdot17\cdot47\cdot30269\cdot291280009243618888211558641.
 \end{aligned}
\]
The factors are distinct primes. This 117-bit \(m\) divides
\(2^{184}-1\), and \(184\mid M+57\), so \(2^M D=1\bmod m\).
Let \(z=G_I\bmod m\) and suppose there are at most two prime labels.

* One hit gives \(z=2\bmod3\). Then
  \(Dz\bmod m=D+29s^2\) as an ordinary integer, recovering \(s\).
* Two hits give \(z=1\bmod3\). For their multipliers \(s,t\), put
  \(B=(D+29s^2)(D+29t^2)\). We have
  \(B=D^2z\bmod m\) and \(B=(D+29)^2\bmod232\), since both
  multipliers are odd. Also \(\gcd(m,232)=1\) and
  \((D+29\cdot402656251^2)^2<232m\). Therefore CRT gives \(B\)
  exactly.
* Zero hits give \(z=1\). The two-hit case excludes this residue
  by the square check below.

For two hits compute
\[
       V=\frac{B-D^2}{29}=D(s^2+t^2)+29(st)^2 .
\]
Odd squares are one modulo eight, so
\(29(st)^2=V-2D\bmod 2^{60}\).
Lift the odd roots by one bit at a time. They agree up to sign
modulo \(2^{59}\) because for odd \(x,y\) one of \(x-y,x+y\)
has valuation exactly one. Hence there is at most one positive
root below \(2^{58}\). It must be \(st\), since
\(st\le402656251^2=162132056469375001<2^{58}\).
At \(z=1\) the least root is \(194156349264995121\), too large.
This proves the zero-hit claim.

Now \((V-29(st)^2)/D=s^2+t^2\). Adding and subtracting \(2st\)
gives the squares of \(s+t\) and \(s-t\), recovering both
multipliers and labels. Three or more primes fall outside this
guarantee. A practical reader could ignore malformed proposals
and prove any selected candidate before claiming a discovery.

## Why reducing the inputs loses the answer

Choose \(d=\prod_{p\mid m}\operatorname{oddpart}(p-1)\).
At any of \(M=127,311,332192807\), \(X=0\bmod3\) and \(X=1\)
modulo every other prime of \(m\), by Fermat's theorem.
Thus \(H_I=1\bmod3\) and \(H_I=2^\ell\bmod(m/3)\)
independently of the exponent. Also \(2^M D=1\bmod m\)
in all three cases, so \(A_I\bmod m\) is identical at matching
intervals.

For \(I=[0,12)\), the operand residues are
\((74641148335430402829211205625340222,4096)\).
The replay used modular powering **before** the gcd, then reduced
its output, and separately checked the labels for primality.

| \(M\) | Prime indices | \(G_I\bmod m\) |
|---:|---|---:|
| 127 | 8, 11 | 77618728660053543874929287040576169 |
| 311 | none | 1 |

In particular no function of just the two operand residues
always gives the desired projection. This leaves methods using
the full exponent or other information available for study.

For the full target interval the operand residues are
\[
     A_I=39463018900003294046243558353447831\bmod m,\qquad
     H_I=65536\bmod m.
\]
To compute the first one, form the polynomial
\(\prod_{j=0}^{b-1}(1+29D^{-1}(x+6j)^2)\bmod m\)
and evaluate it at the initial multiplier of each successive
block of length \(b\). Block widths 4,096 and 8,192 gave the
same product. At each width the first, middle and last blocks
also agreed with direct multiplication.

## Probability and cost

For \(N=13894426,\ p=\lambda/N,\ q=1-p\), the probability served
by the one- or two-hit guarantee under independent flags is
\(Np q^{N-1}+\binom N2p^2q^{N-2}\).
Its derivative in \(p\) is
\(Nq^{N-3}(q^2-\binom{N-1}2p^2)\), negative throughout the
specified range. The replay gives 0.58571669523084782 at 1.5,
0.56651286955394262 at 1.78825 and 0.51191060668692873 at 2.2.

At the [assumed proof cost](proth_diffusion_fareyreadout.md)
of 2,300,000 T4 seconds, setup of 1,000 seconds and a successful
proof plus replay leave 26,935,000 seconds for selection.
The ordinary full modulus \(A_I\) requires at least
2,786,635,238,342,656 bytes in binary. At 320 GB/s the selection
budget allows at most 3,093 full-length writes even with every
other cost free. Writing a dense residue once per shared square
for \(M-1\) squares alone would take more than 91,730 years.
This cost concerns that explicit implementation.

The small checks used 32 intervals of length 16 at \(M=127,311\).
Eighteen had no primes, nine had one, four had two and one had
three. Every true gcd matched independent primality testing.
All 31 intervals in the promised range decoded exactly, along
with 4,096 planted sets at the prize spacing. The final nice-19
one-thread M4 replay used 0.6936 CPU seconds for controls and
0.2095 for the two target folds, 1.72 elapsed and 85,753,856 peak
resident bytes. Small exploratory calculations were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_diffusion_fareyintervalproduct.py
~~~
