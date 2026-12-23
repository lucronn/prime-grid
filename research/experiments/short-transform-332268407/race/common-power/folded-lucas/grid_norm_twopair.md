# Excluding small two-pair norms with even coefficients

Let \(R=2^m\), \(\zeta\) be a primitive R-th root of unity,
\(T_i=\zeta^i+\zeta^{-i}\), and let N be the **signed** norm to
\(\mathbf Q\) from \(\mathbf Q(T_1)\) of
\[
       \alpha=1+2cT_1+2dT_j,\qquad
       1<j<R/4,\quad 1\le |c|,|d|\le1024 .
\]
For every **\(m\ge256\)** and every such j, the bound is
\[
                         |N|>2^{m+138}.
\]
In particular, for \(m\ge332192697\) the absolute norm cannot equal
any grid label \(1+(2+3t)2^{332192807}\), \(0\le t<2^{26}\), since
every label is below \(2^{332192807+28}\). This concerns equality
to the entire label. A larger norm can still have a label as a divisor.
[Replay](grid_norm_twopair.py) · [Real norm construction](grid_parallel_realnorm.md)

## Indices with no short relation

Take precision \(P=160\) and cutoff \(L=170\). Suppose
\[
        i+kj\equiv0\pmod{R/2},\quad |i|+|k|\le L
        \quad\Longrightarrow\quad i=k=0.
\]
Write \(B=cT_1+dT_j\). The trace of B vanishes, so expanding the
product of \(1+2B\) over conjugates gives \(N\equiv1\bmod4\).
The convergent 2-adic logarithm gives
\[
  \frac{\log N}{2^m}=
  \sum_{n\ge1}\frac{(-1)^{n+1}2^{n-2}}n
                \frac{\operatorname{Tr}(B^n)}{2^{m-2}}.
\]
The normalized trace equals the average over odd powers of \(\zeta\)
in the full field. The average of \(\zeta^a\) is zero unless
\(a=hR/2\), in which case it is \((-1)^h\). Each normalized trace
is therefore integral. Each term for \(n\ge171\) has valuation
at least \(n-2-\lfloor\log_2 n\rfloor\ge160\).

Through the cutoff only balanced powers in each pair contribute.
Odd moments vanish. At \(n=2r\) the multiplicity with p copies each
of \(\zeta,\zeta^{-1}\) and \(r-p\) copies each of
\(\zeta^j,\zeta^{-j}\) is
\((2r)!/(p!^2(r-p)!^2)=\binom{2r}r\binom rp^2\).
In particular the factor two at \(n=2\) clears the possible
denominator, so \(v_2(\log N)\ge m\). On \(1+4\mathbf Z_2\),
\(v_2(\log N)=v_2(N-1)\) and
\(v_2(\log N-(N-1))\ge 2m-1\). For \(m\ge P+1\) this proves
\[
 \frac{N-1}{2^m}\equiv
 -\sum_{r=1}^{L/2}\frac{2^{2r-2}\binom{2r}r}{2r}
          \sum_{p=0}^r\binom rp^2 c^{2p}d^{2r-2p}
          \pmod{2^P}.
\]
The same argument works at \(P=120,L=128\) and \(P=16,L=32\).

Every sign choice and ordering is covered by the 524,800 pairs
\(1\le c\le d\le1024\). For each precision the table gives the
least positive residue and the least positive magnitude of a
negative representative. There were zero vanishing residues.

| Bits | Sign | Magnitude | c | d |
|---:|:---:|---:|---:|---:|
| 120 | + | 1381520363839897478211990267056 | 548 | 1016 |
| 120 | − | 48087109653705000060161459591 | 135 | 592 |
| 160 | + | 360230930055572841508274765063258984587977 | 431 | 592 |
| 160 | − | 422155992680846397166935659755689989157327 | 156 | 611 |

The 160-bit minimum exceeds \(2^{138}\). Hence
\(|N|\ge 2^m(2^{138}+1)-1>2^{m+138}\).

## Indices with a short relation

Choose any nontrivial relation from above. Necessarily \(k\ne0\).
Put \(q=2^{v_2(k)},\ r=2q,\ K=k/q,\ I=i/q,\ Q=R/r\).
Then \(q\le128\) divides i, K is odd and
\(\zeta^{Kj}=\xi^h\zeta^{-I}\) with \(\xi=\zeta^Q\) of order r.
Applying the automorphism with exponent K to \(\alpha\) gives
\(\zeta^{-D}F(\zeta)\), where \(D=\max(|K|,|I|)\) and
\[
 F(X)=X^D\left[1+2c(X^K+X^{-K})
                  +2d(\xi^h X^{-I}+\xi^{-h}X^I)\right].
\]
The leading and constant coefficients are nonzero multiples of two
in \(\mathbf Z[\xi]\). Cancellation at an endpoint would require
\(|I|=|K|\) and \(\xi^h=\pm1\), forcing
\(j\equiv\pm1\bmod R/2\), outside the specified range.
At any root of unity \(\omega\), \(F(\omega)/\omega^D\) equals one
plus twice an algebraic integer and cannot vanish.

For each of the q automorphisms \(\sigma_a:\xi\mapsto\xi^a\), all
Q extensions send \(\zeta\) to the roots of \(X^Q-\xi^a\).
Taking absolute values of products gives
\[
 |N|^2=
 |\operatorname{Norm}_{\mathbf Q(\xi)/\mathbf Q}
        (\operatorname{lc}F)|^Q
 \prod_a\ \prod_{\beta:\,F^{\sigma_a}(\beta)=0}|\beta^Q-\xi^a|.
\]
The leading factor is at least \(2^{qQ}=2^{R/2}\). For each root
choose \(w=\beta\) if \(|\beta|\le1\) and \(w=1/\beta\) otherwise.
Then \(|\beta^Q-\xi^a|\ge|w^R-1|/r\), by factoring the difference
of r-th powers of \(w^Q\) and \(\xi^{\pm a}\), whose moduli are at
most one.

For the height bound use \(H=\prod_aF^{\sigma_a}\in\mathbf Z[X]\).
Its degree \(2Dq\le340\) counts the roots including multiplicity,
and \(\|H\|_1\le8193^{128}\). The primitive minimal polynomial of w
divides H or its reciprocal over the integers. Its maximum coefficient
is at most \(2^{340}M(H)\le2^{340}8193^{128}<\exp(2^{11})\) by
multiplicativity of Mahler measure and expansion over roots.

Take b nearest to \(R\arg(w)/(2\pi)\) using principal arguments.
Then \(\Lambda=R\log w-2b\log(-1)\ne0\), since w is nonzero and
not torsion. The two-logarithm Baker–Wüstholz inequality with
degree at most 340, height bounds \(\exp(2^{11}),e\), and coefficient
bound \(2R\), gives
\[
       \log|\Lambda|>-(32\cdot340)^8\,2^{11}\log(2R)
                        >-2^{123}(m+1).
\]
[Ouaknine and Worrell, Appendix A, Theorem 7](https://arxiv.org/pdf/1309.1550v3#page=16)

For \(\Lambda=-x+iy\), \(x\ge0,\ |y|\le\pi\),
\(|1-e^\Lambda|^2=(1-e^{-x})^2+4e^{-x}\sin^2(y/2)\).
For \(x\le1\) use \(1-e^{-x}\ge x/2\) and
\(|\sin(y/2)|\ge |y|/\pi\). For \(x>1\) the first term suffices.
Thus \(|1-e^\Lambda|\ge\min(1,|\Lambda|)/4\). The base-two log
loss per root is less than \(2^{124}(m+1)\), including division by
\(r\le256\). Using all roots and taking a square root gives
\[
       \log_2|N|>R/4-2^{133}(m+1)>m+138 .
\]
The last inequality holds at \(m=256\) and persists by doubling
the exponential term at each step.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_norm_twopair.py
~~~

The scan removes powers of two from each denominator and inverts the
odd part. Nested Horner evaluation in \(d^2,c^2\) uses four 40-bit
limbs, so the product by \(c^2\le2^{20}\) plus coefficient and carry
fits in 64 bits. The lower three limbs give the 120-bit scan.
The replay independently sums rational terms for the four extrema.
It also computes signed norms by Laurent Graeffe products modulo
\(2^{m+P}\). It checked 62 small signed resultants and 22 norm
congruences, including the four extrema with coefficients swapped
and one sign reversed. At \(m=18,j=2,c=d=1\) the generic formula
fails as expected from the short relation.
