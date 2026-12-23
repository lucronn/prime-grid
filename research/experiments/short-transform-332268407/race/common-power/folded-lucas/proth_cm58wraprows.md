# Removing the full diagonal loop for fixed partition rows

The new calculation sums **every allowed diagonal** \(m\) in
the [rational part of (2)](proth_cm58wrapbatch.md) for each of
\(r=1,\ldots,231\), simultaneously on all 67,108,864 inputs.
The tables took 5.90 CPU seconds and have 13,689 entries. A
[separate check](proth_cm58wraprows_check.py) verified their
rational identities and 1,054,321 component entries.
[Implementation](proth_cm58wraprows.py)

The original calculation with the same table size used just \(m=58\).
The new sum subsumes that rational slice and also takes every other
applicable \(m\). It gives a prefix of one part of the answer. The
number of rows remaining still grows linearly in the candidate itself.

## An exact row with no large period from the diagonal step

Let \(n=4H+1=17\bmod24\) and \(W=H-1\).
Use binary arithmetic for coefficients and all sums of bits.
Write
\[
 \begin{aligned}
 P_r(X)&=(1+X^r)(1+X^{r+3})\prod_{j=2}^r(1+X^j),\\
 D&=\deg P_r=(r+1)(r+4)/2,\\
 t(m)&=m(n+r)-rH-(r+1)(r+2)/2\\
     &=(m-r/4)(n+r)-D/2.
 \end{aligned}
\]
The last equality places the lower endpoint in a gap of a
periodic sequence. Let \(c(t)=[X^t]1/P_r(X)\) for \(t\ge0\).
The row and complete answer are
\[
 U_r(n)=\sum_{m=\lfloor r/4\rfloor+1}^{H-1} c(t(m)),\qquad
 [\omega(n)=1]=1+S(n)+\sum_{r\ge1}U_r(n).
\]
Here negative indices in the original sum are zero. The
[square-grid proof](proth_cm58wrapsquare.md) gives
\(S(n)=\sum_{p^e\parallel n,\ p\equiv7\bmod12}\lceil e/2\rceil\bmod2\).
The value of \(S\) still requires information about the factors.
The left side is the prime bit on the Proth family in use.

For a sufficiently divisible \(T\), \(P_r\mid 1+X^T\).
The numerator of the corresponding periodic sequence is
\((1+X^T)/P_r\) of degree \(T-D\). Thus the periodic continuation of
\(c\) vanishes at every integer strictly between \(-D\) and zero.
For every \(m>r/4\), \(t(m)>-D/2\). This permits using the
continuation even for the first indices of a long row, with no
explicit cutoff or adjustment. In particular one can sum by
periods **before** determining whether a coefficient index
is positive. The zero gap holds for the complete sequence.
Individual component sequences can be nonzero there.

This also works for the formally reversed interval when
\(H\le\lfloor r/4\rfloor\). Use the XOR over
\(H\le m\le\lfloor r/4\rfloor\) in that case. Then
\(t(m)\le-D/2\) and \(t(m)+D\ge t(H)+D=Hn+r+1>0\).
The whole result is zero as required. For an ordinary row the
last index is \(Wn-1-2r-r(r+1)/2\). Consequently a sufficient
row cutoff is
\[
       R_n=\left\lfloor(\sqrt{8Wn+17}-5)/2\right\rfloor .
\]
Even this is asymptotic to \(n/\sqrt2\). For prize inputs the
direct enumeration through \(R_n\) would use more than
\(2^{332192834}\) rows for each input, since
\(n>29\cdot3073^2\cdot2^{332192807}\) and \(R_n>n/2\) at this size.
This is a cost of this expansion, with no general lower bound on
algorithms that sum several rows together.

## Computing and combining the components

For each odd order \(d\) appearing in \(P_r\), let \(e\) be
the sum of \(2^{\nu_2(j)}\) over parts \(j\) divisible by \(d\),
including every occurrence of the extra parts \(r,r+3\).
Put
\[
     F=\Phi_d^e,\qquad P=d2^{\lceil\log_2 e\rceil},\qquad
     B=\left((P_r/F)^{-1}\bmod F\right)(1+X^P)/F .
\]
Here \(\Phi_d\) is the binary cyclotomic polynomial. The partial
fraction \(B/(1+X^P)\) supplies the repeated-pole contribution
of order \(d\), with \(\deg B<P\). Indeed after multiplying the
partial fractions by \(P_r\), the numerator is one modulo each
primary component \(F\) and has degree below \(D\).

For each component, stepping \(m\) by one advances the coefficient
index by \(n+r\) modulo \(P\). The period of these samples divides
\(P\), even for a nonunit step. Reducing the sum length modulo
\(2P\) suffices because any two complete periods cancel. Thus the
answer only needs \(n\bmod8P\). There is no factor of size \(n+r\)
in the period. The code uses cyclic bit rotations to double a
progression, then takes the binary dot product with the bits of \(B\).

On the actual progression,
\(H=29\cdot2^{332192805}(3073+6i)^2\).
Since the power of two in \(2P\) is absorbed, \(H\bmod2P\)
depends only on \(i\bmod d\). The same holds for the entire
component contribution to a row. Accumulate the contributions of
every \(r\) with the same odd period in one table of length \(d\).
For \(r\le231\) the largest full period was 1,792. The 13,571
component calculations combined into 117 tables indexed by odd
\(d\le233\). Of these tables 111 were nonconstant.

The [finite period lower bound](proth_cm58wrapwave.md) for the
first 2,048 rows constrains compressing these tables further.
The [matching construction](proth_cm58wrapmatch.md) gives
different full answers for the same initial rows across a
larger Proth family.

## Validation and cost

* For \(n=17,41,65,89,113\), direct geometric product expansions
  agreed on every one of 295 rows. The five complete sums with
  the finite terms matched literal product diagonals.
* For the prize tables, the independent verifier checks
  \(P_r\mid\prod_d(1+X^{P_d})\) by root multiplicities.
  It expands the periodic words through the sum of their lengths,
  multiplies by \(P_r\) using XOR shifts, and checks the constant
  one through that length. This suffices since both fractions
  have proper numerators over that common denominator. It then
  uses the original coefficient indices on representative small
  moduli and literal progressions, and expands all final tables
  over the full interval by repeated bit copies.
* In order of increasing odd period and then increasing residue,
  the final table SHA-256 was
  `43a7254168357174ef39bcc9e36050955cf5373a80204fe7c7d46364beb95a25`.
  The XORs in consecutive eighths of the list were 1, 0, 0, 1,
  0, 0, 0, 0. The complete interval gave zero. All raw labels
  are included. These numbers refer only to the first 231 rows.

The final single low-priority thread run used 6.36 internal CPU
seconds including controls, 6.78 elapsed seconds and 45,613,056
peak resident bytes. The independent replay used 5.54 CPU seconds,
6.03 elapsed and 114,606,080 peak bytes. Development trials were
additional. GPU and Colab use was zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraprows.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraprows_check.py
~~~
