# Linear recurrences for the projected quadratic product

In the [interval product](proth_diffusion_fareyintervalproduct.md)
put \(M=332\,192\,807,\ s_i=3073+6i,\ 0\le i<2^{26}\), and
\[
 n_i=1+29s_i^2 2^M,\qquad A=\prod_i n_i,\qquad
 F(Y)=\prod_i(1+Y^{s_i^2}),\qquad G=\prod_{n_i\ {\rm prime}}n_i.
\]
Write \(m=105668803878544275025398887025581565\) for the
squarefree 117-bit readout modulus. There are three different
linear recurrence questions for the same gcd.

| Consecutive input | Returned sequence | Required linear width |
|---|---|---:|
| Exponent \(k\) | \(\gcd(A,F(3^k))\bmod m\) | \(\ge 2^{332\,192\,806}\) if \(G\ne1\bmod m\) |
| Base \(b\) | \(\gcd(A,F(b^{29d2^{M-1}}))\bmod3\) for fixed odd \(d>0\) | Exactly \(G\) |
| Raw argument \(Y\) | \(\gcd(A,F(Y))\bmod3\) | \(\ge 2^{27\,040\,552}\) unconditionally on the full pool |

The first condition holds whenever the pool contains exactly one
or two primes, by the interval decoder. These widths apply to a
fixed linear transition with linear initialization and readout
\(u^{\mathsf T}T^j v\) over the stated residue ring. They also
bound the denominator degree of a rational generating series
with invertible constant denominator coefficient. A finite
initial transient is harmless since every sequence here is
periodic. The bounds leave open nonlinear recurrences, reading
binary digits of the index and evaluation at the single desired
exponent. In particular a large width of the projected sequence
does not imply a large arithmetic circuit for the input product.
[Replay](proth_diffusion_fareypowerprojection.py)

## Fixed base three

Let \(h(k)=\gcd(A,F(3^k))\). For \(p^e\parallel A\) write
\(a_p=\nu_2(\operatorname{ord}_{p^e}(3))\). The order exists
since every candidate is 2 modulo three. If \(a_p\ge M\) then
\(p=1\bmod2^M\). The cofactor of \(p\) in any \(n_i\) it divides
is also 1 modulo \(2^M\), and \(n_i<2^{2M}\) forces \(p=n_i\).
Each prime label occurs just once in \(A\) and has \(a_p=M\)
since it is 17 modulo 24 and three is a nonsquare.

Take \(L\) the odd part of \(\operatorname{ord}_A(3)\), or any
odd multiple of it. This step is used to prove a lower bound.
Computing it efficiently would be a separate problem. Now \(3^L\)
has order \(2^{a_p}\) both modulo \(p\) and modulo \(p^e\),
since the reduction kernel has odd size. All \(s_i^2\) are odd,
so a local factor vanishes exactly when \(3^{Lt}=-1\bmod p^e\).
In all other cases every factor is a unit at \(p\). Thus for
\(t\ne0\bmod 2^M\),
\[
       h(Lt)=D_{1+\nu_2(t)},\qquad
       D_a=\prod_{p^e\parallel A,\ a_p=a}p^e,\qquad D_M=G .
\]
At \(t=0\bmod 2^M\) the value is one. Writing \(B=2^{M-1}\),
the half-period difference on \(\mathbb Z/(2B)\) is
\[
        h(L(t+B))-h(Lt)=(G-1)([t=0]-[t=B]).
\]
When \(G\ne1\bmod m\) choose a prime \(q\mid m\) on which
the difference survives. Its first \(B\) translates have disjoint
support and are independent over \(\mathbf F_q\). A width-\(r\)
linear realization over \(\mathbb Z/m\) would give one of width
\(r\) over \(\mathbf F_q\), with transition \(T^L\) and starting
vector \((T^{LB}-I)v\) after decimation and differencing. All
translates then lie in a space of dimension at most \(r\).
This proves the first bound. The proof also covers a single
odd-power factor in place of the entire polynomial after the
decimation, since the local calculation uses only oddness.

## Variable base and an exact convolution

For fixed \(K=29d2^{M-1}\), a prime dividing both \(A\) and
\(F(b^K)\) must be a prime label by the same order argument.
For such a label \(p=n_i\), Euler's criterion on its own term
shows that it contributes exactly when \(b\) is a nonsquare
modulo \(p\). For a square the order lacks the required two-part,
and for \(p\mid b\) every term is a unit. Since \(p=-1\bmod3\),
\[
 f(b)=\gcd(A,F(b^K))\bmod3
     =\prod_{p\mid G}f_p(b),\qquad
 f_p(b)=\chi_p(b)+[p\mid b]
\]
where \(\chi_p\) is the Legendre symbol including zero.

Take counting convolution on \(\mathbb Z/p\) with coefficients
in \(\mathbf F_3\), and write \(\delta\) for the point mass at
zero. The elementary correlation of a quadratic character gives
\(\chi_p*\chi_p=p\delta-\mathbf1\), since \(\chi_p(-1)=1\).
Indeed at a nonzero shift \(t\), \(x/(t-x)\) runs over all
field elements except \(-1\) as \(x\ne t\) varies. Using
\(p=-1\bmod3\) and \(\chi_p*\mathbf1=0\) gives
\[
 f_p^{*2}=-\chi_p-\mathbf1,\qquad
 f_p^{*4}=\mathbf1-\delta,\qquad f_p^{*8}=\delta .
\]
By CRT, on \(\mathbb Z/G\) the fourth convolution is the unit
indicator, and the eighth is the identity for convolution. Hence
all \(G\) translates of \(f\) are independent. Its period \(G\)
also supplies a width-\(G\) realization, including \(G=1\).

Frobenius in the group algebra gives \(f^{*3}(3x)=f(x)\).
Extending the fourth convolution to the known period \(A\) gives
\[
       \sum_{x\bmod A} f(x) f(t-3x)
          = (A/G)[\gcd(t,G)=1]\pmod3.
\]
At \(t=\prod_{i\in J} n_i\) the sum vanishes exactly when the
subset \(J\) contains a prime. Direct use would need the values
of the unknown projected gcd and a sum over \(A\) residues.

## Raw polynomial argument on the full target pool

The following bound already applies before taking the large power.
Each of the [13,894,426 survivors](proth_diffusion_fareydouble.md)
has a prime \(p=2\bmod3\) of odd valuation, because \(n_i=2\bmod3\).
Such \(p\) exceeds \(2^{24}\) and \((-58/p)=1\) from
\(n_i=1+58(2^{(M-1)/2}s_i)^2\).

By the [shared-factor formula](proth_diffusion_fareysharing.md)
a prime dividing two labels divides \(|i-j|\) or
\(3073+3(i+j)\). The latter is 1 modulo three, so if \(p=2\bmod3\)
its multiplier is at least two. Therefore any shared \(p\) of
interest is at most \(402\,656\,251/2\). It can reach at most
\(2\lceil 2^{26}/p\rceil\) labels in its two progressions.

| Upper endpoint | Cumulative split primes \(p=2\bmod3\) | Label cap per prime since previous row |
|---:|---:|---:|
| \(2^{24}\) | 269,543 | |
| \(\lfloor2^{26}/3\rfloor\) | 352,824 | 8 |
| \(2^{25}\) | 516,056 | 6 |
| \(2^{26}\) | 989,348 | 4 |
| 201,328,125 | 2,787,088 | 2 |

The replay sieves integers starting at two by least prime factor.
At the distinct quotients \(\lfloor n/j\rfloor\) it maintains
counts in classes 1 and 2 modulo three and their sums of the
completely multiplicative character \((-58/\cdot)\). The initial
sums use period 696. When removing multiples of \(p\) above
\(p^2-1\), the cofactors at a bound \(x\) are the sieve survivors
through \(\lfloor x/p\rfloor\) less the surviving integers below
\(p\). Descending updates keep those counts available. Multiplication
by \(p\) permutes the two classes and scales each character sum by
\((-58/p)\). Multiples of three were omitted from the start. Finally
half the sum of the second count and its character sum, after
subtracting two for primes 2 and 29 inside the numerator, counts
the desired primes.

The table charges at most 7,134,288 labels even when counting
every hit in these bands as shared. At least **6,760,138** labels
therefore supply distinct private primes of odd valuation in \(A\).
For each such \(p^e\parallel A\) the local response
\(\gcd(p^e,F(Y))\bmod3\) equals one at zero and minus one at
\(-1\). Its Fourier transform over \(\overline{\mathbf F}_3\)
has a nonzero coefficient at a nontrivial character. Frobenius
carries it around an orbit of length at least
\(\operatorname{ord}_p(3)\ge16\), since \(3^{15}<2^{24}<p\).
Fourier support size equals the rank of the cyclic translates
because \(3\nmid A\). By CRT the global response is a tensor
product of the local responses. Ranks multiply, and every other
factor has rank at least one because its value at zero is one.
This yields \(16^{6\,760\,138}=2^{27\,040\,552}\). This last
argument only needs \(F(0)=1,\ F(-1)=0\).

## Replay

The twelve-label controls at \(M=127,311\) reproduced the common
input residues \(74641148335430402829211205625340222,\ 4096\),
and true outputs \(77618728660053543874929287040576169,\ 1\).
Independent primality tests found labels 8 and 11, then none.
Direct gcds agreed with Legendre selection for all tested bases.

For reduced multipliers \(s=1,7,13,\ldots,\ 29s^2<2^M\) the
replay checked every one of 10,912 decimated exponent positions
at \(M=5,7,9,11,13\). The half-period differences had ranks
16, 0, 0, 1,024 and 4,096, computed via polynomial gcd with
\(x^{2^M}-1\). A separate CRT control used modulus
\(7\cdot41\cdot89\) and factors \(1+b^{20},1+b^{44}\).
All 25,543 seeds gave a cyclic sequence of rank 3,649, and the
fourth and eighth convolutions matched. Five small prime-count
endpoints were independently checked by direct enumeration.

The final one-thread nice-19 M4 replay used 0.6196 internal CPU
seconds, 0.81 elapsed seconds and 43,106,304 peak resident bytes.
Small exploratory checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareypowerprojection.py
~~~
