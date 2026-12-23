# Sparse Lucas checkpoints from the fixed seed four

If \(M=2^{332268407}-1\) is prime, producing the seed-four trace every 110,000 steps from one supplied trace needs **332,200,000 products** in the compatible rational arithmetic model below. This is sharp. Each block can use either orientation of any earlier trace as an input for free. The proof extends the [multiplicative checkpoint argument](principal_checkpoints.md) to rational operations that commute with a Lucas update, including operations returning only traces.

A second test allows incompatible formulas at a single sparse position. A dictionary of \(2^{64}\) formulas with 3,019 products each succeeds with probability below \(2^{-472}\) on the specified random odd powers of that actual checkpoint. A formula tailored to one prescribed power remains open. [Replay](principal_trace_sparse.py) · [Earlier consecutive-position argument](principal_trace_jump.md)

## Fixed sparse positions

Assume \(M=2^p-1\) prime, \(p\ge5\). Write \(T(z)=z+z^{-1}\), \(C_n(T(z))=T(z^n)\), \(\alpha=2+\sqrt3\), and \(t_j=T(\alpha^{2^j})\). Then \(t_0=4,\ t_{j+1}=t_j^2-2\). In the quadratic extension, \(\alpha\) has order \(2^p\) by the [Lucas seed argument](principal_trace_signs.md).

Supply m arbitrary initial traces, counting the starting trace. **Each requested checkpoint must itself be a supplied trace or the trace output of a compatible block.** These traces constitute the entire shared state. For every such trace x, a block may take either root of \(Z^2-xZ+1\) and its inverse as inputs for free. Recording or reporting a root, a scalar constant or a linear combination as a trace requires a supplied trace slot or a compatible block output, even at the final readout.

A block takes available orientations \(z_1,\ldots,z_n\) and returns one trace \(H(z_1,\ldots,z_n)\). Within the block allow arbitrary constants in \(\overline{\mathbf F}_M\), free linear operations, and t paid products or divisions. Count a squaring as one product. Allow arbitrary choices of blocks, constants and orientations at every step. For each chosen block, including a zero-cost block, hold its coefficients fixed and treat the inputs as independent indeterminates even when their numerical values are known. Require the formal rational identity
\[
 H(z_1^D,\ldots,z_n^D)=C_D(H(z_1,\ldots,z_n)),\qquad D=2^\ell,\quad \ell\ge1 .
\]
Any one such power of two suffices, including \(D=2^{p-1}\). Since the characteristic M is odd, D is always nonzero in the field. This excludes Frobenius powers \(D=M^e\) for \(e\ge1\). With \(B=2^t\), equality on a product of independent finite input sets of size greater than \(4DB\) each where both sides are defined implies this identity. The degree calculation below proves this by clearing denominators and interpolating one variable at a time. The assumption is substantive. A specially chosen block that works only on a single tuple can evade it.

### What compatible rational operations can do

Every nonconstant H as above has the form
\[
 H=T(cZ),\qquad Z=\prod_i z_i^{a_i},\quad c^{D-1}=1,\qquad \sum_i|a_i|\le B .
\]
In particular if the formula reads only the traces, it is invariant under independent replacements \(z_i\mapsto z_i^{-1}\). Inverting one active variable must exchange the two monomials. This forces all other exponents to vanish and \(c=c^{-1}\), hence \(c=1\). Such a block is exactly a Chebyshev map on one input.

To prove the claim, write all registers over a common Laurent polynomial denominator. At the start all exponent vectors have absolute coordinate sum at most one. For a product, square the denominator and multiply old numerators by the old denominator. For a division by \(A/Q\), replace the denominator Q by \(QA\) and multiply unaffected numerators by A. Either step at most doubles the support radius, so \(H=P/Q\) has numerator and denominator supported in radius B. The cleared compatibility identity has radius at most \(2DB\), proving the finite-grid statement.

Substitute \(z_i=u^{w_i}\), with \(w_i=(8B+1)^{i-1}\). The exponent map is injective on the box of coordinate magnitudes through \(3B\), by the leading nonzero digit of a difference. The resulting rational h is nonconstant. Any nonzero finite poles on the right side of \(h(u^D)=C_D(h(u))\) would occur at the poles of h, while on the left there would be D times as many distinct poles. Thus h is Laurent. Reverse all weights if necessary so h has a positive top exponent k. Its leading coefficient c satisfies \(c=c^D\).

The Laurent polynomial \(h_0=T(cu^k)\) satisfies the same identity. If \(h-h_0\) has top exponent \(g<k\), then \(C_D(h)-C_D(h_0)\) has top exponent \((D-1)k+g>Dg\), since D is nonzero in the field. This contradicts the left side. Hence \(h=h_0\). The exponent k is the difference of the largest specialized exponents of P and Q, giving an exponent vector a of radius at most \(2B\). The identity \(P=Q\,T(cZ)\) lifts by injectivity on the box through \(3B\). Taking the width of both sides in the direction \((\operatorname{sign}a_i)_i\) gives \(2\sum_i|a_i|\le2B\), since widths of Laurent polynomials add under multiplication.

### Counting products

All values and roots in a finite computation lie in a common finite extension. Project its multiplicative group to its two-primary part and quotient by signs. Apply this projection to the orientations of each trace. The factor c in a nonconstant block disappears. A constant compatible block \(H=T(c)\) satisfies \(C_D(T(c))=T(c)\), forcing \(c^{D-1}=1\) or \(c^{D+1}=1\). Both orientations \(c,c^{-1}\) have odd order and give the zero row. A target \(t_j\) has orientations \(\alpha^{\pm2^j}\) of order \(2^{p-j}\ge4\) for \(j\le p-2\).

For example, modulo 31, \(t_0=4,\ t_1=14,\ t_2=8\). The scalar 8 has order five and inverse 4. At \(D=16\), the constant \(T(8)=12\) is compatible since \(C_{16}(12)=12\). Reporting its root 8 directly would supply the second checkpoint at spacing two for free. The constant 8 fails compatibility since \(C_{16}(8)=2\). More generally the maps \(H(z)=\pm z\) fail the formal identity because \(C_D(\pm z)\) contains the nonzero lower term \(-Dz^{D-2}\). Even when \(c=\pm t_j\) has odd order, every compatible block fed only odd-order orientations again produces a trace with odd-order orientations.

In the projected group each nonconstant block appends an integer combination of earlier exponent rows with sum of absolute coefficients at most \(2^t\). Choosing inverse orientations simply negates rows. Every minor of any order is therefore bounded in magnitude by \(2^A\) after A total paid operations, by multilinearity starting from coordinate vectors.

For r checkpoints at \(0,L,\ldots,(r-1)L\le p-2\), the projected orders are \(2^{p-1-jL}\) for \(0\le j<r\). Read the output rows backwards. Every row that fails to increase rank gives a finite index divisible by \(2^L\) in the successive integer row lattices, because the images have this order ratio. There are at least \(r-m\) such rows. At a rank increase the new row is an independent summand. Consequently the lattice of the rank-increasing rows has index divisible by \(2^{(r-m)L}\) in the full lattice. Some maximal minor of those rows is nonzero and divisible by that index. This is the [checkpoint lattice proof](principal_checkpoints.md) with the new row bound. Thus \(A\ge(r-m)L\) for \(1\le m\le r\). Supplying the first m traces and using ordinary doubling for the rest meets the bound.

| p | L | r | One supplied trace | 32 supplied | 3,020 supplied |
|---:|---:|---:|---:|---:|---:|
| 332,268,407 | 110,000 | 3,021 | 332,200,000 | 328,790,000 | 110,000 |
| 337,223,773 | 110,000 | 3,066 | 337,150,000 | 333,740,000 | 5,060,000 |

The primality of either large M remains open. The bound measures the necessary work on a successful input under the indicated operations. A test producing only an endpoint or using incompatible intermediate blocks needs its own analysis.

## A challenge at one sparse start

Fix \(z=\alpha^{2^j},\ D=2^L,\ U\ge2\), with \(\operatorname{ord}(z)\ge4UD\). Choose v uniformly from \(0,\ldots,U-1\). Give the formula \(x_v=z^{2v+1}\) and ask for \(T(x_v^D)\). These are odd powers of the fixed orientation, hence preserve its order. Take a rational function f of degree \(d<D\) over any extension field. It can depend on p, j and L. If it succeeds at n inputs, then
\[
                   \binom n2\le4d(U-1).
\]
Constant f can hit only once because the target traces are distinct. For a positive gap \(h<U\), put \(b=z^{2h},\ c=b^D\). The order of b exceeds \(2D\), so \(c\ne c^{-1}\). If v and \(v+h\) both work then \(X=x_v\) satisfies
\[
 (f(bX)-c^{-1}f(X))(c f(X)-f(bX))=(c-c^{-1})^2 .
\]
This follows by substituting \(f(X)=T(y),\ f(bX)=T(cy)\) with \(y=X^D\). After clearing denominators the degree is at most \(4d\).

For nonconstant f the equation cannot be an identity. Otherwise \(g(X)=(f(bX)-c^{-1}f(X))/(c-c^{-1})\) would satisfy \(f=T(g)\) and \(f(bX)=T(cg(X))\). Thus \(\deg g=d/2\) and either \(g(bX)=cg(X)\) or \(g(bX)=1/(cg(X))\). The second makes g invariant under multiplication by \(b^2\), impossible since its order exceeds the degree and a generic fiber is finite. In the first case any zero or pole away from zero and infinity gives an orbit larger than the degree. Then \(g=aX^k\) with \(|k|\le d\), requiring \(b^k=b^D\), also impossible. Summing the root bounds over gaps proves the claim.

Take \(L=110000,\ U=2^{4096},\ p-j\ge L+4098\). Allow an arbitrary selector to use any of \(2^{64}\) fixed rational formulas after seeing the challenge, including v. Each formula has at most 3,019 products or divisions on the one oriented input and its inverse. Count all distinct output functions of \(X=x_v\) in this budget, including \(f(X^{-1})\) if separately selectable. The Laurent bound gives ordinary rational degree at most \(2^{3020}\). Covering a fraction \(2^{-472}\) would require a formula with at least \(2^{4096-472-64}\) hits, contradicting the pair bound. This challenges a family of odd powers at one start, so it requires no adjacent successful starting positions. A successful formula only at \(v=0\) could still solve the fixed jump.

## Reduced checks

Of 78,120 nonconstant rational maps through degree three over the field of five and 16,800 through degree two over the field of seven, only \(X+1/X\) passed doubling compatibility in each field. Among 19,680 nonconstant bivariate Laurent polynomials supported on \(\{-1,0,1\}^2\) over the field of three, exactly the four inverse monomial pairs passed.

The replay independently checked the challenges using quadratic arithmetic and scalar trace updates. For each input triple it interpolated the unique fractional linear map over the quadratic extension by cross ratios. This exhausts all degree-one maps with at least three hits. The 22,312 triple fits include repetitions.

| p | Start j | Lag L | U | Triple fits | Most hits | Most pairs at one gap |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 0 | 2 | 8 | 56 | 4 | 2 |
| 13 | 2 | 4 | 32 | 4,960 | 4 | 2 |
| 17 | 6 | 3 | 48 | 17,296 | 4 | 2 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u principal_trace_sparse.py
~~~
