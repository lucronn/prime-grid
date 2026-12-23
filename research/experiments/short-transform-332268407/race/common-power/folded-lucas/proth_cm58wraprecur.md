# A cubic inverse recurrence and two bounds on compressing it

For the [quadratic family](proth_cm58wrapshared.md) write
\[
 M=332192807=2u+1,\quad s=3073+6i,\quad 0\le i<2^{26},
 \quad S=2^u s,\quad N=58S^2,\quad n=1+N .
\]
An exact inverse test replaces the shared binomial product by
three modular additions per divisor position after initialization.
It still needs exponentially many positions. The [replay](proth_cm58wraprecur.py)
was about eleven times slower than direct trial division on small inputs.

Two possible compressions have explicit limits. Even on one
progression near \(\sqrt n\), after sieving through \(2^{26}\),
the inverse residues or their differences from the target quotients
require over \(2^{166096342}\) monotone pieces or over
\(2^{166096379}\) pieces given by a floor of an affine function
modulo \(N\). These bounds concern consecutive pieces of the
specified sequences. They allow other ways of detecting a zero.

## The recurrence

For \(2\le d\le\sqrt n\), discard \(d\) sharing any prime with
\(N\). For other \(d\) let \(U(d)\) be its least positive inverse
modulo \(N\). Since \(dU(d)=1+kN\) and \(k\ge1\),
\[
 d\mid n\quad\Longleftrightarrow\quad dU(d)=n
 \quad\Longleftrightarrow\quad U(d)-\lfloor n/d\rfloor=0.
\]
Indeed if \(d\mid n\) the cofactor lies below \(N\) and is the
required inverse. A composite always has such a divisor.

Take \(A=29s\,2^{\lceil M/4\rceil}\). On the progression \(d+Az\)
the coprimality decision is constant. As \(N\mid A^4\), putting
\(v=U(d)\) gives
\[
 U(d+Az)\equiv v-Av^2z+A^2v^3z^2-A^3v^4z^3\pmod N.
\]
The successive forward differences of orders zero, one and two
each advance by adding the next order modulo \(N\). The third
is constant. This also works for any multiple of \(A\).
Even just the seeds \(1+232sj\) strictly between 1 and \(A\)
number \(2^{83048199}-1\), all coprime to \(N\).

## A progression with many survivors

Set \(q=696s,\ L=2^{u-8}=2^{166096395}\), and for \(L\le j<2L\)
write
\[
 d_j=1+qj,\qquad U_j=U(d_j),\qquad V_j=U_j-\lfloor n/d_j\rfloor .
\]
Then \(2S<d_j<\sqrt n\), all \(d_j\) are coprime to \(N\), and
\(d_j=1\bmod232\) satisfies the quadratic splitting sign.
Retain indices with no prime divisor of \(d_j\) through \(B=2^{26}\).
Every prime \(p\le B\) not dividing \(q\) excludes one residue
class. Inclusion-exclusion gives the retained count
\[
 K\ge L\prod_{2<p\le B}(1-1/p)-2^B>L/2^{14}.
\]
The error allows one rounding unit per subset. The squared product
is at least \(1/(B-1)\) by including every odd integer from 3
through \(B-1\) and replacing one copy of each factor by the
smaller factor for the preceding even integer. Both proofs below
work for any retained set this large.

## Failure of modular affine floors

For three retained indices \(j,j+a,j+a+b\) with \(a,b>0\) and
\(a+b\le H=2^{16}\), put
\(D(f)=b f_j-(a+b)f_{j+a}+a f_{j+a+b}\).
Clearing denominators gives
\[
 D(U)\equiv \frac{q^2 ab(a+b)}{d_jd_{j+a}d_{j+a+b}}\pmod N.
\]
The numerator has 2-adic valuation at most 54, so the result
is nonzero modulo \(N\). Its distance to the nearest multiple
of \(N\) is at least \(\gcd(q^2,N)=64\cdot29s^2>2^{34}\).

In contrast \(D(\lfloor\alpha j+\beta\rfloor)\) has absolute
value less than \(a+b\) for any real coefficients. The affine
part cancels and the positive and negative weights each have
mass \(a+b\). For \(f_j=n/d_j\) the same cleared-denominator
identity over the reals gives
\[
 0<D(f)=\frac{nq^2 ab(a+b)}{d_jd_{j+a}d_{j+a+b}}<1
\]
since \(n<59S^2,\ q<2^{39}\). Thus a floor of an affine function
modulo \(N\) matching either \(U\) or \(V\) at the three retained
points would put \(D(U)\) within \(2H+1\) of a multiple of \(N\).
This is impossible.

Split the raw interval into \(L/H\) equal windows. Any partition
into \(R\) consecutive pieces on the retained indices refines with
these windows to at most \(R+L/H-1\) pieces. Each intersection
can contain at most two points for a modular affine floor.
Consequently \(R>K/2-L/H>L/2^{16}\).

## Large jumps on every dense subsequence

Write \(e(x)=\exp(2\pi i x)\), \(J=2^{35}\).
For every \(1\le h\le H,\ 1\le\lambda<J\), the complete raw
interval satisfies
\[
 \left|\frac1L\sum_{j=L}^{2L-1}
 e\left(\lambda\frac{U_{j+h}-U_j}{N}\right)\right|
 <2^{-20762000}.                                              \tag{1}
\]
Here \(U\) continues beyond the interval by the same inverse rule.
To see (1), divide \(j\) into classes modulo \(2^c\) with
\(c=\lceil M/4\rceil-3=83048199\). Each class has length
\(T=2^{83048196}\). With step \(A'=2^c q\) in the denominators,
the inverse identity makes each phase a cubic \(P(z)\).
Six times its leading coefficient has reduced denominator
\[
 Q=2^r,\qquad r=M-3(c+3)-6-\nu_2(h\lambda)
              \in[83048144,83048195].
\]
Indeed \((A')^3\) cancels the odd part of \(N\), and
\(\nu_2(d_{j+h}^4-d_j^4)=5+\nu_2(h)\) by factoring the difference
of fourth powers, using \(d_j=1\bmod8\). The six gives one
further power of two. In particular \(Q\mid T\).

For completeness let \(Z=\sum_{0\le z<T}e(P(z))\) and let
\(m/Q\) be the reduced coefficient just computed. Expanding
\(|Z|^2\) by differences, using Cauchy-Schwarz, and expanding
each resulting squared sum by differences once more gives
\[
 |Z|^4\le 2T\sum_{|a|,|b|<T}
 \min(T,1/(2\|mab/Q\|)).
\]
Here \(\|x\|\) denotes distance to the nearest integer and
the bound is \(T\) at zero. Each innermost sum is geometric
on an interval of length at most \(T\).
For fixed \(a\), the sum over \(b\) is at most
\(2T(T/Q_a+1+\ln Q)\) with \(Q_a=Q/\gcd(Q,a)\), by summing
over periods and bounding a harmonic sum.
The average of \(1/Q_a\) on \(0\le a<T\) equals \((1+r/2)/Q\)
by grouping by 2-adic valuation. Thus
\[
 |Z/T|^4\le 8((1+r/2)/Q+(1+\ln Q)/T)
          \le16(1+r)/Q<2^{-4\cdot20762000}.
\]
Averaging the class bounds proves (1).

The Fejér kernel \(J^{-1}|\sum_{t=0}^{J-1} e(tx)|^2\) has mean
less than two on the differences \(x=(U_{j+h}-U_j)/N\)
by (1). It is greater than \(J/4\) when \(\|x\|\le1/(2J)\),
by the sine formula. Thus fewer than \(8L/J\) raw indices for
each \(h\) have such a small circular jump.

Among adjacent retained pairs fewer than \(L/H\) have gaps
larger than \(H\), and fewer than \(8LH/J=L/2^{16}\) more
can have small circular jumps. At least \(L/2^{15}\) pairs
therefore have absolute jumps greater than \(N/2^{36}\).
The total variation of \(U\) exceeds \(LN/2^{51}\).
Subtracting the decreasing quotient costs at most \(N\),
so the total variation of \(V\) still exceeds \(LN/2^{52}\).
Both sequences are in \([0,N)\). A partition into \(R\) monotone
pieces gives variation at most \((2R-1)N\), counting transitions
between pieces. Therefore \(R>L/2^{53}\).

## Arithmetic checks

On 17 smaller inputs the cubic traversal found all 23 nontrivial
divisors below the square root and agreed with FLINT on the four
primes. Direct division scanned 275,369 odd integers in 0.01062
CPU seconds. The recurrence used 39,872 seeds and 248,696 total
positions in 0.12168 CPU seconds. The separate progression checks
used 34,944 points at three scales, 27,948 triples, and 2,016
cubic rows with their reduced leading denominators. For \(u=23\)
and \(s=3073\) the unfiltered variation divided by \(N\) was
10,921.799 over 32,768 points.

The low-priority single-thread replay used 0.331 internal CPU
seconds, 0.54 elapsed and 30,146,560 peak resident bytes.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wraprecur.py
~~~
