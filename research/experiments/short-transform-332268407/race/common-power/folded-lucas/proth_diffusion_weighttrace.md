# Summing every path with a given power of two in its weight

For the screen at \(1+29\cdot2^{332192807}\), all the positive
weights in the [two-digit calculation](proth_diffusion_highdigits.md)
can be grouped into signed integer frequencies. Each frequency needs
one coefficient of a Laurent polynomial in the odd-square series.
The 256 polynomials together have binary rank **20**. For weights
divisible by four the coefficient also equals a sum over specified
divisor classes. The first two levels require a different calculation.

Of the 1,948 frequencies in the ten highest contributing levels at
the prize exponent, 702 are certified zero by the divisor formula
and the 383 saved primes. The full screening bit is open. Even
allowing every height through 64 at all eight offsets, cancelling
equal coefficient requests leaves at least \(2^{166096371}\)
distinct arguments of the reciprocal odd-square series.

[Trace construction](proth_diffusion_weighttrace.py) ·
[Target checks and limits](proth_diffusion_weighttracecheck.md) ·
[Independent replay](proth_diffusion_weighttracecheck.py)

## From digit weights to frequencies

Work over the binary field. Write
\[
 m=332192807,\quad L=166096401,\quad R=2^L,\quad
 H=2^{m-6}=R^2/2,\quad M=4H.
\]
Let \(J_a(h)\) be positive odd/even two-square parity at
\(a^2+2^m h\), for \(a=1,3,\ldots,15\) and \(1\le h\le64\).
A prime of this form requires a one. A positive screen still
requires a primality proof. Use
\[
 T=\Delta(q)=\sum_{k>0\ {\rm odd}} q^{k^2},\quad
 S=\sum_{i\ge0}T^{4^i}=\sum_{k>0}q^{k^2},\quad
 \Theta(Q,z)=\sum_{u\in\mathbb Z}Q^{u^2}z^u.
\]
Define \(C\) to keep the even degrees and halve them. It commutes
with substitution of \(T=\Delta(q)\), since \(T\) is odd.
Using the [theta ratios](proth_diffusion_highdigits.md), put
\[
 B_a=S\frac{A_{3,a}A_{4,a}}{A_{5,a}^2}
     = S\frac{\Theta(q^4,q^a)}{\Theta(q^{64},q^{4a})},
 \qquad R_{j,a}=C^{j+2}B_a .
\]
The complete answer is \([q^{hM}]S\Theta(q^4,q^a)\), by expanding
\((8i+a)^2+(4k)^2\). The odd coordinate has exactly one sign
congruent to \(a\bmod8\). After taking two sections this is
\([q^{hH}]R_{0,a}\Theta(q^{16},q^a)\).

In the [digit identity](proth_eta_split.md), write
\[
 X(Q,z)=\sum_{i\in\mathbb Z}\frac{zQ^{2i}}{(1+zQ^{2i})^2},
 \qquad W=1/X,\qquad
 \sum_{x\ge0}D_x(\Delta(Q))W^x=\Theta(Q,z).
\]
Every Laurent exponent of \(z\) in \(W\) is odd. Indeed the
constant term of \(X\) in \(Q\) is \(1/(z+z^{-1})\), and
multiplying \(X\) by \(z+z^{-1}\) gives a unit in \(Q\) with
only even Laurent exponents. Thus for \(x>0\) all exponents
in \(W^x\) have valuation exactly \(\nu_2(x)\) by Frobenius.
The constant frequency comes only from \(x=0\). Consequently
for a power of two \(\delta\),
\[
 \boxed{\displaystyle
 \sum_{\delta\mid x}D_x(\Delta(Q))W^x
       =\Theta(Q^{\delta^2},z^\delta).}                         \tag{1}
\]
The divisibility condition includes zero. This step is a projection
in the independent variable \(z\), before the specialization
\(Q=q^{16},z=q^a\) in the twice-sectioned expression.

For the exact level \(j=\nu_2(x)\), the frequencies are \(u=\delta t\)
with \(\delta=2^j\) and \(t\) any signed odd integer. Define
\[
 n=\frac{hH}{\delta}-16\delta t^2-at,\qquad r=a^{-2}n\bmod64 .
\]
For \(2\delta\mid hH\), the argument \(n\) is odd. At prize size
this condition includes every contributing frequency, since
\(16u^2+au>hH+4\) for \(|u|\ge 2^{m-6}\). The exact answer is
\[
 \boxed{\displaystyle
 J_a(h)=[q^{hH}]R_{0,a}+
   \bigoplus_{\substack{j\ge0,\ 2\delta\mid hH\\
                         t\ {\rm odd},\ n\ge-1}}
                [q^n]P_{j,r}(\Delta(q)).}                     \tag{2}
\]
Here the first term uses the empty path in the **remaining** digits.
For it take \(v=\nu_2(hH)\) and read \(R_{v,a}\) at the odd part
of \(hH\) by the same table. For the target \(a=1,h=29\) it
is zero, since both divisors 1 and 29 are marked at the odd level
\(v=m-6\). The lower endpoint in (2) matters on smaller models.

## An exact trace for all eight offsets

Let \(F_{j,a}\) agree with \(R_{j,a}\) at odd exponents. To
construct it, take \(j+2\) [symbolic even sections](proth_diffusion_trunc.md)
of \(B_a\). The only term containing \(S\) is \(S\) at even \(j\)
or \(S^2\) at odd \(j\). Replace it by \(T\) or zero respectively.
The recurrence gives the same monomial set at steps 8 and 10,
so \(j=6,7\) repeat for all subsequent even and odd levels.
The check uses equality of symbolic states before evaluation.

Write \(\Pi_r\) for projection onto \(q\)-degrees \(r\bmod64\)
without changing their exponents. Let \(E_5\) be the degree-eight
[cyclic theta field](proth_eta_field.md) over \(k(T)\), where
\(k=\overline{\mathbf F}_2\). The automorphism \(\sigma_a\)
multiplies the theta indices by \(a\), in particular taking
\(A_{i,1}\) to \(A_{i,a}\) for \(i\le5\). Put
\[
 P_{j,r}=\operatorname{Tr}_{E_5/k(T)}\Pi_r F_{j,1}
         =\sum_{a=1,3,\ldots,15}\Pi_{a^2r}F_{j,a}.             \tag{3}
\]
The eight projections on the right have **disjoint** supports for
odd \(r\), since the eight squares are distinct modulo 64.
This lets (2) retrieve the desired single coefficient from a trace.

For the projection rule, decompose \(F=F_{j,1}\) uniquely as
\(\sum_{i=0}^{63}T^i(\Lambda_i F)^{64}\), using six binary
sections in \(T\), with bit one implemented as \(C(T^{-1}F)\).
These sections stay in the field and commute with \(\sigma_a\)
by uniqueness. Then
\[
 \Pi_r F=\sum_{i\ {\rm odd}}(\Lambda_i F)^{64}\Pi_r T^i .
\]
Each set bit \(b=0,1,2\) of \(i\) contributes the
\(2^b\)-th powers of the theta series \(Y_{5-b,c}\) for the
odd square residues modulo \(2^{6-b}\), one representative
per sign. Higher bits have fixed residue \(2^b\) modulo 64.
Thus every factor is in \(E_5\), and applying \(\sigma_a\)
multiplies the selected degree by \(a^2\) modulo 64. This proves
(3), including for Laurent inputs.

All the root factors and their inverses are integral away from
\(T=0,\infty\) by their monic quadratics and root products.
The same holds for the sections in the calculation. Hence (3)
is a Laurent polynomial. At zero \(B_a\) has order at least
\(-13\), so after two sections no term below \(-3\) is possible.
The replay retains degrees from \(-4\) and finds no term below
\(-1\) in any trace.

Normalize the pole of \(T\) at infinity to one. The bounds for
\(A_3,A_4,A_5\) are \(1/2,3/2,7/2\) from the quadratics. Each
root has the same pole order as its sibling, so inverse powers
use the negative of that order. For \(Y_i\) the order is
\((4^{i-1}-1)/3\) from the theta quadratic. The six possible
costs in \(\Pi_r T^i\) are therefore \(85,42,20,8,16,32\).
For every monomial in \(\Lambda_i F\) add 64 times its pole
order to the sum for the selected bits. The maxima give rigorous
degree bounds, allowing triangular recovery by \(T=q+O(q^9)\).

| \(j\) | Bound | Highest power | Rank of the 32 rows | Residues using \(T^{-1}\) |
|---:|---:|---:|---:|---|
| 0 | 299 | 67 | 16 | 15, 31 |
| 1 | 331 | 79 | 20 | 31, 39 |
| 2–7 | 223 | 65 | 9 per level | none |

The 24 exponents in the combined table are
\[
 -1,1,3,5,7,9,11,13,15,17,19,21,23,25,27,31,33,37,47,63,65,67,69,79.
\]
For example \(P_{0,15}=T^{-1}+T^{15}+T^{23}+T^{63}\) and
\(P_{0,31}=P_{0,15}+T^7\). The coefficients in (3) are binary
by their series expansions. The rank 20 refers to these Laurent
polynomials across all levels. The arguments \(n\) in (2) vary.

## Divisor formula from the third level on

At odd \(n>0\), let bit \(i\) of a hexadecimal mask select
positive divisors of \(n\) congruent to \(\pm a(2i+1)\bmod32\),
\(0\le i<8\). The coefficient in (2) is the parity of the
number selected by the following mask.

| \(j\) | \(n=1\bmod8\) | \(3\) | \(5\) | \(7\) | Zero \(r\bmod32\) |
|---|---|---|---|---|---|
| 2 | 4d | 8e | d4 | e8 | 11, 21 |
| 3 | aa | cc | aa | cc | 3, 13 |
| 4 | 69 | 69 | 69 | 69 | 13, 19 |
| 5 and even \(j\ge6\) | f0 | f0 | f0 | f0 | 3, 29 |
| odd \(j\ge7\) | 0f | 0f | 0f | 0f | 3, 29 |

For the proof use the [Lambert identity](proth_diffusion_fareycomplete.md)
that the odd part of the divisor progression for \(b\) equals
\(T A_{5,b}^2\). Its projected trace has degree at most 319
by the same six sections, uniformly for the conjugates. Matching
the two finite Laurent polynomials proves the identities for all
odd inputs in the selected class. The replay checks all 192
traces including both eventual parities. The zero columns follow
also by pairing each divisor with its complement.

The first two levels have a concrete obstruction to this type of
extension. At \(a=1\), both \(j=0,1\) give different answers at
the primes 7 and 263. Each has the same multiset of ordered
divisor pairs modulo 256. Thus even assigning arbitrary binary
weights to the two divisor residues modulo 256 fails for these
levels. A [separate bound](proth_diffusion_weighttracecheck.md)
handles finer projections onto polynomial powers of \(T\).

## Bounded digit trace used as a control

For \(N\) a power of two and \(H_N(z,w)=\sum_{x<N}D_x(z)w^x\),
\[
 H_{2N}(z,w)=\sum_{\ell^2+\ell=zw}\ell^{4N-1}
                     H_N(z^4,w^2/\ell^4).
\]
Indeed fixing the suffix weight \(u\) gives the power sum of
the two roots at exponent \(4N-1-4u\). Its coefficient at
\((zw)^d\) is \(\binom{4N-2-4u-d}{d}\) modulo two by the quadratic
recurrence. For \(d<2N-2u\), negative binomial reflection modulo
\(4N\) gives \(\binom{2d+4u+1}{d}\) modulo two. This is exactly
the subset condition \(d\subseteq2x+1\) for \(x=2u+d\).
The recurrence stops at \(d=2N-2u-1\). The replay agrees with
all literal rows at dyadic lengths through 256, including 105,580
nonzero weight and cost pairs at the last length. The projection
(1) uses complete valuation classes in place of finite prefixes.
