# Short powers of products of Mersenne shifts

At \(p=11\), a quotient of two shifts gives a failed [phase test](principal_phase_table.md) using only a fourth power. At every prize-size prime exponent the same strategy is automatic for **all** two-shift ratios through power 436. The bound allows arbitrary shift positions selected separately for each p. It covers exact reduction to a signed power of two. Reductions to other efficiently evaluable values and tests on additive combinations remain open. [Reproducible checks](principal_phase_products.py)

## A positive control

Let p be an odd prime, \(M=2^p-1,\ r=(M-1)/p\). Take a unit B with
\[
                  B^s=\pm2^t\bmod M,\qquad p\nmid s .
\]
Write \(h=t/s\bmod p,\ C=B2^{-h}\). Then \(C^{2s}=1\bmod M\), so the global character has \(E(C)=0\) and \(E(B)=hr\bmod p\). For a prime M the comparison \(B^r=2^{E(B)}\) reduces to \(C^{r\bmod 2s}=1\). The reduced exponent uses only \(M\bmod 2ps\). When \(2s\mid r\) this check always passes.

For \(p=11,\ M=2047,\ r=186\), take
\[
 B=\frac{2^5-1}{2^2-1}=1375\bmod M,\qquad B^4=4\bmod M .
\]
Here \(h=6\). The local phases 1 and 4 at 23 and 89 predict \(2^5=32\). But \(B^{186}=4^{46}B^2=1481\bmod M\). The normalized \(C=1013\) has \(C^2=622\) with \(\gcd(C^2-1,M)=23\).

More generally suppose \(\gcd(2s,M)=1\) and the reduced check fails. At each prime power dividing M the order of C equals its order modulo the prime, since the kernel of reduction has order a power of that prime. Some prime power \(\ell^e\) divides a local order and fails to divide r. It cannot divide every local order, since then each prime divisor of M would be 1 modulo \(\ell^e\), giving \(\ell^e\mid M-1\) and hence \(\ell^e\mid r\) as \(\ell\ne p\). With the factors of \(2s\) available, one can extract a proper divisor by taking
\[
 \gcd\!\left(M,C^{(2s)/\ell^{v_\ell(2s)-e+1}}-1\right).
\]

## Exact cyclotomic identities

Let \(\zeta\) be a primitive complex p-th root. A product \(\prod_{d=1}^{p-1}(1-\zeta^d)^{a_d}\), with arbitrary integer exponents, is a root of unity precisely when \(a_d+a_{p-d}=0\) for every d. Sufficiency follows from \((1-\zeta^{-d})/(1-\zeta^d)=-\zeta^{-d}\).

For necessity, take logarithms of the absolute values in all embeddings. On \(\mathbf F_p^\times/\{\pm1\}\) the resulting matrix, after inverting the column indices, is convolution by \(\log|1-\zeta^d|\). Its trivial Fourier coefficient is \((\log p)/2\). For \(\zeta=\exp(2\pi i/p)\) and nontrivial even characters the coefficients are \(-\tau(\chi)L(1,\bar\chi)/2\), using the convention of summing against \(\chi\). This follows by expanding \(\log|1-\rho\zeta^d|\) for \(\rho<1\), evaluating the Gauss sums and taking \(\rho\uparrow1\). They are nonzero by Dirichlet's nonvanishing theorem. Thus the matrix is invertible and every paired exponent vanishes.

These identities specialize at 2 modulo M even on composites, since \(\Phi_p(2)=M\) and all the denominators are units. Specialization can introduce more equalities, for instance \(2^6-1=(2^3-1)(2^2-1)^2\). The next bound treats accidental modular relations directly.

## A uniform bound for signed products

Let \(B=P/Q\) where P and Q are each products of at most m shifts \(2^d-1\) with \(1\le d<p\), counting repetitions. Either product can be empty. An overall sign can be removed since r is even. For \(m,s\ge1\) put
\[
 D_m=\lfloor\sqrt2\,m^m\rfloor,\qquad H=sm.
\]
Then
\[
 \boxed{\ p>(2m+2)H D_m s^{2m},\quad B^s=\pm2^t\bmod M
             \ \Longrightarrow\ B=\pm2^h\bmod M\text{ for some h}.\ }
\]
In this range \(B^r=2^{E(B)}\) on every input. Applying the inequality at the lower bound \(p\ge332192807\) gives the following limits.

| Maximum factors on each side | \(D_m\) | Last guaranteed s | Threshold at s | Threshold at s+1 |
|---:|---:|---:|---:|---:|
| 1 | 1 | 436 | 331,527,424 | 333,813,812 |
| 2 | 5 | 22 | 309,217,920 | 386,180,580 |
| 3 | 38 | 6 | 255,301,632 | 751,071,216 |
| 4 | 362 | 3 | 285,009,840 | 3,795,845,120 |

### Lifting a sparse congruence

Use the [carry grouping argument](proth_chunks.md), here with an independent variable for the rotation t. Write \(0\le t<p\), give each shift occurrence its own variable, and expand \(P^s-\varepsilon 2^t Q^s\) with \(\varepsilon=\pm1\). The case of two empty products is immediate. Fold each binary exponent modulo p by subtracting a fixed integer multiple of p. Each folded exponent is now a linear form in the shift positions, t and p. The folded sum is \(zM\) for an integer z.

The positive and negative coefficient masses are each at most \(2^H\), since each nonempty product with l factors has mass \(2^{sl-1}\) of each sign. An empty product adds one to a single sign. Therefore \(|z|\le 2^{p-1}2^H/M\), giving \(|z|\le2^{H-1}\) since \(H<p\). Append the terms \(-z2^p+z\). Each sign now has mass strictly below \(2^{H+1}\).

Sort the terms by exponent. Each gap exceeding H splits an exact zero sum into two exact zero sums. Indeed the absolute lower sum is strictly smaller than the least power of two on the upper side and is divisible by it. Form a matrix of differences between consecutive linear forms in each resulting group. Its rows on the original positions have absolute values at most H. Any integer displacement in its kernel moves all terms of each group together, preserving the zero sum as an identity in Laurent polynomials when multiplying each term by \(Z\) to its displacement.

### Bounding the minors

Delete the p column and let u be the remaining rank. Choose u independent columns including the t column whenever it is nonzero. Every u-row minor on these columns has magnitude at most \(D_m s^{2m}\).

To see this, divide all shift columns by s. Before differencing, rows come from two boxes. At \(t\)-coefficient zero the numerator coordinates lie in \([0,1]^m\) and the denominator coordinates are zero. At \(t\)-coefficient one their roles reverse. Appended terms project to the origin. If the t column is zero, each difference stays within one box, so the row lengths are at most \(\sqrt m\) and \(u\le2m\).

Otherwise add half the t column to each selected numerator column and subtract half from each selected denominator column. Scale the t column by \(\sqrt{m/2}\). A difference between boxes now has squared length at most \(2m/4+m/2=m\). Within-box differences obey the same bound. Undoing just the t scaling, Hadamard's bound on the normalized minor is \(\sqrt{2/m}\,m^{u/2}\le\sqrt2\,m^m\). The maximum over independently allowed row differences occurs at box vertices by multilinearity. The normalized determinant there is integral before shearing and t scaling, giving the floor in \(D_m\). Finally restore at most \(2m\) factors of s. The empty minor is one.

If the p column were independent of these columns, select an invertible submatrix on all \(u+1\) columns and solve with the actual row values on the right. All other columns are in the span of the u chosen columns, so the solution's p coordinate equals p. Expansion of the replaced determinant in Cramer's rule gives
\[
                    p\le (u+1) H D_m s^{2m},
\]
a contradiction. Thus the p column is dependent. Choose an invertible u-row minor with absolute determinant \(\Delta\), using 1 for \(u=0\). Cramer's rule now supplies an integer kernel displacement w with \(w_p=\Delta\), and \(1\le\Delta<p\).

### Specialization through a real field

In P and Q replace each \(2^d\) by \(2^d Z^{w_d}\), using its own displacement, obtaining \(P_*,Q_*\). At \(\alpha=2^{-p/\Delta}\), all folds agree with the original expressions because \(2^p\alpha^\Delta=1\). The appended terms vanish together. The Laurent identity therefore gives
\[
               P_*(\alpha)^s=\varepsilon\,2^t\alpha^{w_t}Q_*(\alpha)^s .
\]
Since \(\gcd(p,\Delta)=1\), the field of \(\alpha\) is \(\mathbb Q(2^{1/\Delta})\), of degree \(\Delta\) by Eisenstein. Hence \(2^p Z^\Delta-1\) is primitive and irreducible. Any integral Laurent polynomial vanishing at \(\alpha\) has value at 1 divisible by M, by clearing negative powers and applying Gauss's lemma. Thus \(P_*(\alpha),Q_*(\alpha)\) are nonzero.

The absolute value of their real quotient is \(2^{(t\Delta-pw_t)/(s\Delta)}\). For a reduced rational \(a/b\) the field of \(2^{a/b}\) has degree b by Bézout and Eisenstein. Here that degree divides \(\Delta\), so \(g=(t\Delta-pw_t)/s\) is integral. Choose integers A and J with \(A\Delta-pJ=1\). The quotient equals \(\pm2^{Ag}\alpha^{Jg}\). Clear any powers of two in the denominator and apply the same specialization at 1, giving \(B=\pm2^{Ag}\bmod M\) because two and Q are units.

## Replay

For every prime p from 5 through 127, the [script](principal_phase_products.py) took all distinct pairs of representatives \(1\le d\le(p-1)/2\) and \(2\le s\le32\) prime to p. It compared canonical signed rotations of their s-th powers, checking each match by direct modular powering. Of 511,303 pair and exponent combinations, 21,086 were inside the uniform bound. The 33 matches gave eight failed comparisons, all at \(p=11\). The corner check enumerated 20 full-size determinants at \(m=1\) and 42,504 at \(m=2\), with maximum absolute values 1 and 4. The run took 0.39 user CPU seconds and 29.5 MB peak resident memory.

Run from this directory with assertions enabled using `rtk proxy nice -n 19 python3 -B principal_phase_products.py`.
