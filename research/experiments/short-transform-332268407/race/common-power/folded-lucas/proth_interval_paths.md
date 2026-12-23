# Sharing powers on polynomial subfamilies

At the 29-bit binary prefix of the [interval exponent](proth_binary_interval.md),
one affine ratio on a quadratic family can represent the power for **at
most six labels**. This allows each coefficient a full 332,192,842 bits.
At the six-bit prefix, 64-bit coefficients allow only one label. These
bounds permit regrouping at every step. They apply to representing the
powering states. A direct computation of the final match bit remains open.

Use \(A_j=6j+5,\ n_j=1+Y/A_j,\ E=Y/2,\ Y=2^m h,\ h=L^2\).
The \(n_j\) are pairwise coprime and prime to three. Write
\(\lambda=332192815,\ U=332192842,\ N=50331647\), so
\(2^\lambda<n_j\) and \(Y+N<2^U\).
At a binary prefix \(k\) of \(E\) a group \(I\) uses integers \(z_j\)
and a nonzero common polynomial \(H\) of degree \(e\ge1\) such that
\[
 n_j\mid H(z_j),\quad \|H\|_1<2^U,\qquad
 3^k=P(z_j)/Q(z_j)\pmod {n_j}.
\]
Here \(\|\cdot\|_1\) sums absolute coefficient values, \(P,Q\) have
integer coefficients of magnitude below \(2^w\) and degrees at most
\(D\ge1\), and each \(Q(z_j)\) is a unit. A family \(A_j=f(z_j)\)
with \(\|f\|_1\le N\) gives \(H=Y+f\). All polynomials are integral.

## A single prefix

At \(D=1\) the following bounds apply to the [7,398,429 surviving
labels](proth_interval_mirror.md). The bit charge bounds the logarithm
of the product of moduli in one group.

| Tag relation | Prefix \(k\) | \(w\) | Bit charge | Labels per group | Groups needed |
|---|---:|---:|---:|---:|---:|
| Any \(H\) of degree at most two | 731,529,395 | \(U\) | 3,315,526,714 | 9 | 822,048 |
| \(H=Y+f\), quadratic \(f\) | 365,764,697 | \(U\) | 2,156,052,620 | 6 | 1,233,072 |
| \(H=Y+f\), quadratic \(f\) | 43 | 64 | 332,193,112 | 1 | 7,398,429 |

Factor \(H=a\prod_g g^{u_g}\) over the integers with primitive
irreducibles. Call \(g\) relevant when some \(g(z_j)\) shares a prime
with \(n_j\). Such a \(g\) cannot divide \(P\) or \(Q\), by the unit
conditions. Let \(W=P-3^k Q\). If no relevant \(g\) divides \(W\), then
\[
 \prod_{j\in I} n_j\ \mid\
 a\prod_{g\ {\rm relevant}}\operatorname{Res}(g,W)^{u_g}\ne0 .
\]
Indeed \(n_j\mid W(z_j)\), so \(\gcd(n_j,g(z_j))\) divides the resultant
by Bézout's identity. At each prime add the contributions of the content
and factors in \(H(z_j)\), truncating each at the valuation in \(n_j\).
Pairwise coprimality permits multiplying over labels.

Write \(M(g)=|\operatorname{lc}(g)|\prod_{g(\rho)=0}\max(1,|\rho|)\).
This Mahler measure is multiplicative and \(M(H)\le\|H\|_1\) by
averaging \(\log|H|\) on the unit circle. The root formula gives
\(\left|\operatorname{Res}(g,W)\right|\le M(g)^D\|W\|_1^{\deg g}\).
Consequently with \(b=\lceil\log_2(D+1)\rceil\),
\[
 |I|\lambda < DU+e(w+b+1+\lceil1.585k\rceil).
\]
The replay checks \(1.584<\log_2 3<1.585\).

To verify nonvanishing in row one, for any relevant \(g\) form
\(S(T)=\operatorname{Res}_z(g,P-TQ)\). The root product shows
\[
 0<\|S\|_1\le M(g)^D\big(2(D+1)2^w\big)^{\deg g}
              <2^{DU+e(w+b+1)} .
\]
At that prefix \(3^k\) exceeds the bound. An integer root would divide
the first nonzero coefficient of \(S\), so \(g\nmid W\).

In rows two and three \(W\) is a nonzero affine polynomial since
\(3^k>2^w\). A common root \(x\) would be rational with denominator
at most \(N\) by the rational root theorem for \(Y+f\). For a relevant
factor \(Q(x)\ne0\). In row two, \(|x|^2\le N|x|+Y+N\) gives
\(|x|<2^{U/2+1}\), hence
\[
 3^k=|P(x)/Q(x)|\le N2^U(1+|x|)<2^{U+U/2+28},
\]
contradicting \(1.584k>U+U/2+28\).
In row three the coefficients of \(W\) have magnitude below \(2^{134}\),
so \(|x|<2^{134}\) and \(|f(x)|<2^{294}<Y\).

## A late block with fixed tags

Keep the group, \(H\) and tags fixed but allow new \(P,Q\) at every
state. Take \(q=1+\lfloor\log_2 e\rfloor\), starting just before the
last \(q\) bits of odd \(h\), and follow those bits by \(\ell-q\)
of the \(m-1\) trailing zeros. For \(q<\operatorname{bitlength}(h)\)
and \(0\le\ell-q\le m-1\), the implication is
\[
 \frac{2^\ell\log_2 3}{e\,2^q}>DU+e(w+b+1)
 \quad\Longrightarrow\quad
 |I|\lambda<3DU+e(3w+3b+2).
\]
For \(e=2,D=1,w=U\), 33 updates starting with 01 give at most nine labels.
This uses the actual late states even if the early ones are skipped.

For each update \(k\mapsto2k+\epsilon\), put
\(W_s=P_{s+1}Q_s^2-3^\epsilon P_s^2Q_{s+1}\).
If a relevant \(g\) divides every \(W_s\), take a root \(\rho\) over
the 3-adics. All \(\alpha_s=P_s(\rho)/Q_s(\rho)\) are defined and
nonzero. With \(v\) the integer encoded by the updates,
\(\alpha_\ell=3^v\alpha_0^{2^\ell}\). The normalized valuation
\(\nu_3(\alpha_0)\) has denominator at most \(e\) since the field
degree is at most \(e\). As \(v/2^\ell\) has reduced denominator
\(2^q>e\), we get \(|\nu_3(\alpha_\ell)|\ge 2^\ell/(e\,2^q)\).
But \(\alpha_\ell\) is a root of the final \(S(T)\). Two terms must
tie for minimal valuation, so \(|\nu_3(\alpha_\ell)|\le\log_3\|S\|_1\),
a contradiction.

Thus for each relevant \(g\) choose a transition \(W_s\) it does
not divide. The earlier product divisibility holds with this
factor-specific choice because every transition vanishes modulo
every \(n_j\). Its degree is at most \(3D\) and coefficient sum at
most \(4((D+1)2^w)^3\), giving the stated inequality.

## Counts and checks

Write \(A_j=a z_j^2\) with \(a\) squarefree and \(z_j>0\). The saved mask
has 6,781,027 nonempty classes, including 6,511,995 singletons. The four
largest have 941, 626, 500 and 444 labels at \(a=5,11,17,23\).
The 16,428 classes exceeding six members contain 210,304 labels.
Summing the ceilings of class size divided by six requires at least
**6,808,841 groups** if each uses one such square class.

[The replay](proth_interval_paths.py) verifies the mask checksum, builds
the full \(h,Y\), checks the prefix and block inequalities and counts
the square classes. Two three-label controls construct affine ratios
by CRT over 33 updates. The second has nontrivial content, a repeated
factor and different nonzero transitions for the two distinct factors.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_interval_paths.py
~~~
