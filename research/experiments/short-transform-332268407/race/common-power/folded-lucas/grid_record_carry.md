# Sparse endpoints and the missing carry

For the [two surviving offsets](grid_seven_record.md), one polynomial
composition skips a long interval when computing the low digits of
a proposed witness calculation. The witness itself depends on the
high digits. At the record exponent even the sign, size bounds and
first \(2^p\) low digits of the endpoint in radix \(64P\) together
leave every possible witness value compatible with those data.
[Replay](grid_record_carry.py) · [Shared powers](grid_record_powers.md)

Take \(p=136279841,\ P=2^p-1,\ j\in\{-6,7\}\). Put
\[
 A=192-252j^2,\quad B=192-252j,\quad
 N=64P^3+AP^2+BP+1,\quad K=(N-1)/P.
\]
Use the unit base \(R=64P\). A nontrivial \(z=R^K\bmod N\) with
\(z^P=1\bmod N\) certifies a prime. Direct binary powering to
produce \(z\) needs \(2p+5=272559687\) squarings and additional
multiplications since \(32\cdot2^{2p}<K<64\cdot2^{2p}\).
The following computations study generation. Verification takes
another \(p\) squarings using \(z^{2^p}=z\).

## An exact endpoint formula

Define the monic polynomial
\[
 F(X)=X^3+AX^2+64BX+4096,\qquad
 T_m(X)=X^m\bmod F(X),\qquad F(R)=4096N.
\]
The coefficients \(c_i\) of the reciprocal
\(1/(1+Au+64Bu^2+4096u^3)\) satisfy
\[
 c_0=1,\qquad
 c_i=-Ac_{i-1}-64Bc_{i-2}-4096c_{i-3}\quad(i>0),
\]
with negative indices zero. In both cases
\(8000c_{i-1}\le c_i\le16384c_{i-1}\) by induction. Indeed
\(-A\) is 8880 or 12156, while the other two terms together have
magnitude at most
\((|64B|/8000+4096/8000^2)c_{i-1}\).

For \(m\ge3\) the quotient in polynomial division is
\(\sum_{i=0}^{m-3}c_i X^{m-3-i}\). The remaining Laurent tail gives
\[
 T_m(R)=4096N\sum_{a\ge1} c_{m-3+a}R^{-a},
 \qquad
 \underbrace{\frac{4096N}{R}8000^{m-2}}_{L_m}
 < T_m(R) <
 \underbrace{4R^2\,16384^{m-2}}_{U_m}.
\]
The upper bound uses \(4096N<2R^3\) and \(R>2\cdot16384\) for
\(p\ge17\). After taking \(t\) fractional terms, the unreduced
error in \(R^K/N\) is \(T_{K+t}(R)/(NR^t)\). For this positive
tail to be below one already requires
\[
                (t+1)\log_2 R>(K-2)\log_2 8000 .
\]
Counting those terms one by one would be prohibitively expensive.

There is a way to skip them. Let \(m=K+t\) and put
\[
 I_t=\sum_{a=1}^t c_{K-3+a}R^{t-a}.
\]
Polynomial division gives
\[
 R^t T_K(R)=4096N I_t + T_m(R).
\]
Since \(N\) is coprime to \(R\), the whole fractional interval
reduced modulo one turn has numerator
\[
        A_t=4096 I_t\bmod R^t
            = -T_m(R)N^{-1}\bmod R^t.
\]
Here residues use their least nonnegative representatives. Choose
the sparse endpoint \(m=256P^2\). Then \(t>192P^2\) and
\(2U_m<R^t\), since \(14m+2p+16<(p+5)t\) for \(p\ge17\).
Consequently \(0<T_m(R)<R^t/2\). The integer
\((N A_t+T_m(R))/R^t\) is positive, at most \(N\), and congruent
to \(R^K\bmod N\). As \(R\) is a unit, this integer is below \(N\).
Thus
\[
                 \boxed{z=\operatorname{round}(N A_t/R^t)}.
\]
A direct high-digit formula for \(A_t\) with a sufficiently small
error would be useful. Computing its full expansion would require
precision of order \(Kp\) bits at this endpoint.

## A jump for low digits

For any fixed \(h\ge1\), use coefficients modulo \(P^h\) and form
\[
                  g(X)=X^P\bmod F(X)^h,\qquad Y=g(X)\bmod F(X).
\]
In the quotient by \(F\), \(F(Y)\equiv F(X)^P=0\bmod P\) by
Frobenius. Thus \(F(Y)^h=0\bmod P^h\), allowing substitution into
the first remainder identity. This yields
\[
           g(Y)=Y^P=X^{P^2},\qquad T_m=g(Y)^{256}\pmod{F,P^h}.
\]
Only the first power has an exponent of bit length \(p\). Its
polynomial modulus has degree \(3h\). The final power costs eight
squarings. Merely using \(F\) in the first step lost precision in
all twelve scaled cases with \(h>1\).

Evaluating this polynomial at \(R\) gives \(T_m(R)\bmod P^h\),
and hence \(A_t\bmod P^h\) for \(h\le t\). Rounding requires
information at the other end of \(A_t\). In fact even with the
stronger data \(T_m(R)\bmod R^h\) and the full size interval
\((L_m,U_m)\), every value of \(T_m(R)R^{-t}\bmod N\) remains
possible when
\[
                        (p+6)(h+3)\le12(m-2).
\]
Indeed \(R^h N<R^{h+3}<2^{12(m-2)}<L_m\) and \(2L_m<U_m\).
By the Chinese remainder theorem, for each desired residue modulo
\(N\) there is a compatible integer in this interval with the given
low digits. This ambiguity concerns those data alone. The exact
cubic recurrence makes additional constraints available.

## Reconstructing a different exact endpoint

Changing the algebraic base or rescaling by a denominator also
has a limit. For either offset \(F\) has no root modulo 19, so
is irreducible over the rationals. Its signs at
\(-64,0,64,16384\) are \(-,+,-,+\). For any root \(\theta\),
the field \(\mathbf Q(\theta)\) therefore has three real embeddings,
all sending \(\theta\) inside \((-2^{14},2^{14})\).

Take any \(\eta\in\mathbf Q(\theta)\) other than \(0,1,-1\).
Write an exact power as
\[
               \eta^K=U(\theta)/V(\theta)
\]
with integer polynomials of degree at most two and \(V(\theta)\ne0\).
Let \(H\) be the maximum absolute coefficient in this representation.
Then
\[
                        \log_2 H>K/15-29.
\]
Every conjugate of either polynomial value has magnitude below
\(2^{29}H\). If \(\eta\) is an algebraic integer, its nonzero norm
has magnitude at least one. By arithmetic-geometric mean,
\(\operatorname{Tr}(\eta^2)\ge3\), and equality would force each
real conjugate to be \(1\) or \(-1\). The trace is integral, so
some conjugate has magnitude at least
\(\sqrt{4/3}>2^{1/5}\). At this embedding the denominator has
magnitude above \((2^{29}H)^{-2}\), since its norm is a nonzero
integer. Hence \((2^{29}H)^3>2^{K/5}\).

If \(\eta\) is nonintegral, choose a prime ideal with negative
valuation on \(\eta\), normalized to have integer values.
Integrality of \(U(\theta)\) forces the valuation on \(V(\theta)\)
to be at least \(K\). Its absolute norm is thus at least \(2^K\),
giving an even stronger estimate.

For the record \(K\), the lower bound exceeds \(2^{2p}\) bits in
a single coefficient. This excludes full reconstruction of such
exact algebraic powers as a practical route. Direct modular reduction
throughout the calculation, or an algorithm extracting selected high
digits without reconstructing coefficients, lies outside this bound.

## Checks

The replay compared 56 Laurent intervals from direct integer
recurrences against polynomial division and modular endpoints.
It recovered all 14 scaled residues at the long cutoffs, and built
five different compatible residues from the same low digits for
each offset. Independent direct modular powers checked all 16
lifted compositions for \(p=17,89\) and \(h=1,2,4,8\).
At \(p=17,j=7\), the chosen base certified a prime. The other three
scaled labels were composite. The smallest scaled endpoint bound
was over 73 billion bits, versus 39 direct modular squarings at
\(p=17\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_carry.py
~~~
