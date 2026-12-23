# Combining the CM data for the 16 missing Lucas–Lehmer roots

Suppose the cofactor \(C\) is prime. Even granting simultaneous reductions of every listed CM field for that input, the quadratic Gauss sum and \(\sqrt2\), a ratio giving the required root must have a numerator or denominator with at least one conjugate of magnitude **greater than \(2^{2,626,317}\)**. This bound applies to integral numerator and denominator in the field below.

Given a root, one large product suffices to read both possible endpoint words. Before that product, the sum of the two lifts determines the opposite word up to a single carry if the published word is correct. In all 16 cases the two signs cannot both give the published low word. Either sign could still match individually. All 16 primality questions remain open.

[Replay](cm_radical.py) · [CM norm inputs](cm_coverage.md) · [LL identities](../../ll_radicals.py) · [Earlier root bounds](../../sparse-root/README.md)

## The field for one cofactor

Write \(M=2^p-1=fC\). Take \(D=-3,-1,3\) for \(C\bmod24=7,17,23\), respectively. We need an element squaring to \(D\bmod C\). Use all the fields \(\mathbf Q(\sqrt{-d})\) with witnesses for **this exponent** in the [coverage table](cm_coverage.md). Their integral elements \(\alpha=(a+b\sqrt{-d})/2\) satisfy \(N(\alpha)=f\). Define
\[
 K_0=\mathbf Q\left(\sqrt2,\sqrt{(-1)^{(p-1)/2}p},
                         \{\sqrt{-d}\}_{d\ {\rm listed}}\right).
\]
The first two generators can reduce to \(2^{(p+1)/2}\) and the [quadratic Gauss sum](../../sparse-root/README.md). The latter squares to \((-1)^{(p-1)/2}p\) because \(2\) has order \(p\bmod C\). For \(d=23\) or \(31\) also adjoin the Hilbert class field of \(\mathbf Q(\sqrt{-d})\), allowing its CM \(j\)-invariants. Call the resulting field \(K\). Each record uses at most one such extension.

The rational square classes with square roots in \(K_0\) are exactly the products of the independent radicands. Indeed, sign changes give the full elementary abelian Galois group of a multiquadratic field. Every index-two subgroup is the kernel of a product of sign characters, corresponding to the square root of a product of radicands. Remove \(-2\) when both \(-1\) and \(2\) are present. The replay tests every nonempty subset of the remaining radicands for a square and finds none. Thus \(r\) remaining generators give degree exactly \(2^r\).

For \(D=\pm3\), every listed radicand has valuation zero at 3. For \(D=-1\), the generators besides \(2\) are signed distinct odd primes, so any product giving the square class of \(-1\) would have to omit them all. The replay also tests every subset directly against \(D\). Each additional Hilbert class extension has relative degree three by the [class-number calculation](cm_coverage.py). Its intersection with \(K_0\) has degree dividing both three and a power of two over the CM field, hence equals that CM field. Adjoining it multiplies the degree by three and preserves nonsquareness of \(D\).

## Which reductions and sizes are covered?

Fix a reduction \(\rho:\mathcal O_K\to\overline{\mathbf F}_C\) at a single prime ideal \(\mathfrak p\) above \(C\). The calculation grants the images of all generators together. The choices must respect the algebraic relations, including the choice of sign for a redundant radical. For independent radicals any choice of roots defines a homomorphism on the order they generate, since the squarefree basis monomials are linearly independent over \(\mathbf Q\). It extends to a reduction of \(\mathcal O_K\) by lying over and extension of the residue-field embedding. Any additional class invariants must come from a compatible reduction. This grants access to simultaneous values even if identifying their relative embeddings is computationally expensive.

Let \(P,Q\in\mathcal O_K\), \(\rho(Q)\ne0\), and suppose \(\rho(P)/\rho(Q)\) squares to \(D\). The algebraic integer \(Z=P^2-DQ^2\) is nonzero by nonsquareness in \(K\), and \(Z\in\mathfrak p\). At least one listed \(-d\) has Jacobi symbol \(-1\) modulo \(C\). Under the prime hypothesis this forces the residue field to have degree at least two over \(\mathbf F_C\). Therefore \(C^2\mid N_{K/\mathbf Q}(Z)\).

Put \(m=[K:\mathbf Q]\) and \(L=p-1-\operatorname{bitlength}(f)\), so \(C>2^L\). If both \(P,Q\) have magnitude at most \(2^H\) under every complex embedding, then
\[
 C^2 \le |N(Z)|\le ((1+|D|)2^{2H})^m\le 2^{m(2H+2)}.
\]
This is impossible for \(H=\lfloor L/m\rfloor-1\). The replay recomputes \(m\) and this exclusion threshold on all 16 inputs. The maximum degree is 128, and the minimum threshold is 2,626,317 at \(p=336168817\). This is an absolute size bound on a pair after clearing denominators. Large lifts, other extension fields and methods working directly on modular representatives require separate analysis.

One consequence concerns integer polynomials in \(p,f,a,b,\alpha,\bar\alpha\) and the displayed quadratic generators. Each variable has magnitude below \(2^{160}\) in every embedding, using \(|\alpha|=\sqrt f\). Allow at most \(2^{64}\) monomials in each polynomial and integer coefficients of magnitude below \(2^{64}\). At total degree \(k\), the bound on each polynomial is \(2^{128+160k}\). Hence a ratio giving the root requires at least one polynomial of degree **16,414 or higher** in this model. Repeated squaring can produce high degree quickly.

## One product for the two signed words

Take the [short recurrence](../../ll_radicals.py) \(U_{n+2}=4U_{n+1}-U_n\), \(n=\lfloor f/4\rfloor\). For the three classes above use initial pairs \((0,1),(1,5),(1,3)\). Let \(T\) be \(U_n\) multiplied by 2 in the first class or by \(2^{(p+1)/2}\) in the other two. Take any integer lifts of \(T\) and of a supplied root \(R\bmod C\). The two predictions modulo \(C\) are \(\pm TR\). Write \(z\) for the true LL endpoint modulo \(f\). Its short calculation reduces the index \(2^{p-2}\) modulo a checked common trace period of the factors of \(f\).

Compute the single product \(S=TR\bmod M\), \(0\le S<M\). For \(\epsilon=\pm1\) the exact canonical endpoint is
\[
 h_\epsilon=[(z-\epsilon(T\bmod f)(R\bmod f))C^{-1}]_f,\qquad
 A_\epsilon=[\epsilon S+h_\epsilon C]_M .
\]
Here \([\,]_n\) denotes the least nonnegative residue. Each expression has the required residues modulo \(C\) and \(f\). The inverse uses \(C\bmod f=((2^p\bmod f^2)-1)/f\).

Every offset with \(0\le h<f\) satisfies \(hC=\lfloor h2^p/f\rfloor\) since \(2^p\equiv1\bmod f\). A slice of \(b\) bits starting at position \(j\), \(0\le j<p\), is
\[
      \left\lfloor\frac{h\,2^{p-j}\bmod(f2^b)}{f}\right\rfloor .
\]
Compute the low offset word this way. To find the wrap, compare \(S\) against \((f-h_+)C\) for addition, or \(h_-C\) for subtraction. Addition wraps at equality and subtraction wraps strictly above its threshold. When \(h_+=0\) addition cannot wrap. The replay reads progressively longer top slices until the comparison resolves, permitting a full read in the worst case. It assumes access to canonical product bits.

## A check before obtaining the root

Both lifts sum to \(2z\bmod f\) and zero modulo \(C\). Thus
\[
 h=[2zC^{-1}]_f,\qquad A_+ + A_- \in \{hC,hC+M\}.
\]
If \(w\) is the unrotated low word of either lift, the other low word is \(hC-w\) or \(hC-w-1\bmod 2^{64}\) for these large inputs. At \(p=332221009\), using the zero-shift record **7CA1EB33D7A1F6AC**, the possibilities are **BB517BA6093D2DEA** and **BB517BA6093D2DE9**. This assumes the published values represent accurate canonical LL words. The pair describes the alternative prediction under the prime hypothesis.

The replay checks 83 small prime complements by direct LL iteration, using three lifts per root. Both signed words agree with an independent CRT calculation for all 249 products. It also checks 5,976 offset slices and the opposite-word prediction. Only small controls supply a radical and run the large-product step.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cm_radical.py
~~~
