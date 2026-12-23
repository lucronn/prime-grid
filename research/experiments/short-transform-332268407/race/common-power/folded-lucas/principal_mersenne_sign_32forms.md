# Four norm forms for the Mersenne progression \(q=32p+1\)

Let p be an odd prime such that \(q=32p+1\) is also prime.
Four integer norm representations with dimensions 2, 4, 8 and 8
suffice to decide \(q\mid2^p-1\). The calculation starts from a
primitive sixteenth root modulo q and recovers the final sign from
counts at order 16. It uses three modular square roots and small
integer lattices. The [replay](principal_mersenne_sign_32forms.py)
checked all 172 eligible pairs with \(p\le12000\) and 14 prize-size
controls. Direct modular powering remains cheaper for this progression.

## The last bit from order 16

Choose a primitive sixteenth root z modulo q by taking three
successive square roots starting at \(-1\). Fix a primitive generator
g with \(g^{2p}=z\) for the proof. It exists since every odd exponent
modulo 16 lifts to a unit modulo \(32p\). Let \(i(t)\) be the index
of t to base g and let \(\ell=i(2)\bmod32\). The algorithm uses
neither g nor a table of indices. Since the subgroup of order p
consists of powers of \(g^{32}\), the required condition is \(\ell=0\).

Put \(H=\langle g^{16}\rangle\) and define
\[
 N_j=\#\{t\in H\setminus\{1\}:i(1-t)\equiv j\bmod16\},
 \qquad 0\le j<16 .
\]
Pair t with its inverse. Their two indices differ by \(16-i(t)\)
modulo 32, since \(i(-1)=16p\equiv16\bmod32\). Both entries therefore
lie in the same bin. The only fixed element is \(-1\). The unique odd
bin \(j_*\) gives \(\ell\bmod16\). After removing this entry the weight
is \(W=\sum_j jN_j-j_*\). Of the remaining inverse pairs, exactly
\((p-1)/2\) lie in \(\langle g^{32}\rangle\), and only these need an
additional 16 when lifting the sum from the recorded indices. Evaluating
the derivative of \(X^{2p}-1\) at 1 and removing the factor from \(-1\)
gives
\[
 \prod_{t\in H\setminus\{1,-1\}}(1-t)=p=-1/32\bmod q .
\]
Thus
\[
 \boxed{\ell=5^{-1}\left(16-W-16(p-1)/2\right)\bmod32.}
\]
In particular, when \(j_*=0\) this distinguishes \(2^p=1\) from
\(2^p=-1\bmod q\).

## From counts to small norm forms

For \(n\mid16\), \(\zeta_n=e^{2\pi i/n}\), let
\[
 C_s(n,a,b)=\#\{x\in\mathbf F_q\setminus\{0,1\}:
                  a i(x)+b i(1-x)\equiv s\bmod n\},\qquad
 J_n(a,b)=\sum_s C_s(n,a,b)\zeta_n^s.
\]
Both exponents zero give \(q-2\). A single zero or \(a+b=0\bmod n\)
with a nonzero gives \(-1\), using \(i(-1)=0\bmod n\).
In the remaining cases every complex conjugate of J has magnitude
\(\sqrt q\) by the ordinary Jacobi sum identity for two nontrivial
characters with nontrivial product. This follows by expressing J as
the ratio of their two Gauss sums to the Gauss sum of their product.

For \(h=n/2\), use the coefficient basis \(1,T,\ldots,T^{h-1}\)
modulo \(T^h+1\). A vector f representing J satisfies
\[
 f(z^{16j/n})=0\bmod q
 \quad\text{at all}\quad
 j\in S=\{1\le j<n:\ j\text{ odd},\ [aj]_n+[bj]_n<n\}.
\]
Indeed the reduced sum is the sum of
\(x^{[aj]_n(q-1)/n}(1-x)^{[bj]_n(q-1)/n}\) over the field. All
degrees in the expansion are positive and strictly below \(q-1\).
Exactly one of j and \(-j\) belongs to S. Thus the integer lattice
of such vectors has determinant \(q^{h/2}\), by independence of
the \(h/2\) distinct evaluation constraints. The replay builds a
basis from q times the first \(h/2\) monomials and the shifts of
the monic polynomial with the indicated roots.

The h vectors \(T^k J\), \(0\le k<h\), are orthogonal with squared
length q. Apply the complex evaluation map at all odd roots of
unity and use orthogonality together with the common squared
magnitude q. Their determinant in absolute value is \(q^{h/2}\),
so they form a full lattice basis. Consequently every vector of
squared length q is a signed shift of J. The replay uses integer
basis reduction and accepts a row only when its squared length is
exactly q. A finite fallback enumerates coefficients of candidate
rows, bounding coordinate i by \(\sqrt{q(BB^{\mathsf T})^{-1}_{ii}}\)
for a reduced row basis B, by Cauchy–Schwarz.

### Four masks suffice

If S is invariant under adding h, lift the vector for the smaller
order via \(T\mapsto T^2\). For any odd u, replacing \(T\) by
\(T^u\) in a vector for \(uS\) gives a vector for S. Both operations
preserve the squared length. Enumerating the possible nontrivial
exponents modulo 4, 8 and 16 and identifying masks by these two
rules leaves exactly four representatives.

| n | Canonical mask S | Dimension |
|---:|---|---:|
| 4 | 1 | 2 |
| 8 | 1, 3 | 4 |
| 16 | 1, 3, 5, 7 | 8 |
| 16 | 1, 3, 5, 9 | 8 |

### Fixing each phase

Start with \(C_0(1,0,0)=q-2\). Suppose \(c_j=C_j(h,a,b)\) is
known. For a vector of coefficients \(v_j\) at order n the required
counts satisfy
\[
 C_j=(c_j+v_j)/2,\qquad C_{j+h}=(c_j-v_j)/2\quad(0\le j<h).
\]
Among the h shifts there is exactly one whose parity equals the
coarse vector. An ambiguous shift would make its binary parity
pattern periodic with an even repetition count, impossible since
\(\sum c_j=q-2\) is odd. The remaining sign is fixed by
\(\sum s C_s=0\bmod n\). To see this, the products of x and of
\(1-x\) over the allowed range both equal \(-1\). Switching the
sign interchanges the two bins in every pair and changes the first
moment by h modulo n, again using the odd total.

Finally Fourier inversion gives
\[
 256N_j=\sum_{a,b=0}^{15}\zeta_{16}^{-bj}J_{16}(a,b).
\]
The result is rational, so the constant coordinate suffices. The
replay checks integrality, nonnegativity, the unique odd bin and
the total \(2p-1\).

## Checks against the two earlier representations

The recovered \(J_{16}(4,8)\) and \(J_{16}(2,8)\) supply
\(q=x^2+y^2=c^2+2z_0^2\), with x and c odd. In the second case the
two nonconstant coefficients of \(\zeta_{16}^2,\zeta_{16}^6\) agree
by the substitution \(t\mapsto1/t\), which replaces the character
exponent 2 by 6. Their sum of roots is \(\sqrt{-2}\).

The following simpler filters agreed with independent modular powers
in every one of the 186 controls. The sign computation above is
independent of these observed congruences.

| Condition | Equivalent label in the replay |
|---|---|
| \(8\mid y\) | \(4\mid\ell\) |
| \(16\mid y\) | \(8\mid\ell\) |
| \(16\mid y,\ 4\mid z_0,\ y/16\equiv z_0/4\bmod2\) | \(16\mid\ell\) |

These residues can coincide across opposite final signs. Normalize
\(x,c\equiv1\bmod4\) and \(y,z_0>0\). At \(p=1049\) the entries
\((x,y,c,z_0)=(145,112,129,92)\) give \(2^p=1\bmod q\). At \(p=19001\)
they are \((-367,688,-639,316)\) and \(2^p=-1\bmod q\). The tuples
agree modulo \(256,64,128,32\) respectively.

Of 172 eligible small pairs, 79 passed the quartic filter, 36 the
octic, 14 the sixteenth and six the final sign. Direct scans verified
every bin on all 49 pairs below \(p=2000\). The prize-size controls
comprised the first 12 eligible pairs starting at 335,544,235 and two
additional known positives at 335,551,121 and 335,554,151. At the
first positive \(q=10737635873\) and the recovered coordinates were
\(56303,86992,90879,35204\) before normalizing the real signs. These
controls check the arithmetic and overlap the trial-divisor sweep.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_sign_32forms.py
~~~
