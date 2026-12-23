# Combining three adjacent ternary cells

At modulus 729, comparing any two siblings by XOR saves **3.6%** of the linear recurrence order of one physical cell. No binary combination distinguishing those siblings saves more. Sampling every 243rd depth holds the grid orientation fixed and can reduce this further to order 3,241. The [original transfer](grid_record_ternary.md) already allows a frozen query when the target depth is known. The gain for scanning many depths does not remove the cost of reaching a narrow residue at the prize exponent.

The exact bounds below concern binary linear recurrences in depth \(m\ge1\), where \(e=2m+3\). A physical cell fixes \(N\bmod 3^h\) as depth changes. A mask XORs a fixed subset of the cells. A mask distinguishes siblings if it includes one or two of the three children of at least one parent. The second column is the **minimum** order over all such masks, attained by every pair of siblings. The fourth column bounds every such mask from below on **any** progression of depths with step \(3^a\), including all phases and \(a\ge0\).

| Height | Minimum physical | One physical cell | Progression lower bound | Sibling pair at fixed orientation, min–max |
|---:|---:|---:|---:|---:|
| 2 | 4 | 4 | 1 | 1–2 |
| 3 | 42 | 46 | 3 | 3–7 |
| 4 | 1,332 | 1,378 | 36 | 37–74 |
| 5 | 37,962 | 39,340 | 351 | 351–703 |
| 6 | 1,050,084 | 1,089,424 | 3,240 | 3,241–6,482 |

The [calculation](grid_record_ternary_combo.py) verifies the hypotheses separately at each height. The table does not extrapolate to the first full-size query at height 104,795,163.

## Why different masks have the same new contribution

Write \(q=3^h,\ b=q/3,\ v=b/3\). Index physical cells \(N=4^j\bmod q\) by \(j\bmod b\). The order of 4 is \(b\) by \(v_3(4^k-1)=1+v_3(k)\). Siblings have indices \(j,j+v,j+2v\). A normalized row \(U_m(Y)\) has the bit for \(N=4^{m+j}\) as its coefficient of \(Y^j\), so the physical row is \(Y^mU_m(Y)\bmod(Y^b-1)\). The script includes the stationary normalized seed correction at \(j=1\).

Let \(P\) annihilate the normalized row sequence. The calculation checks the complete source relation \(e_s^TP(A)=0\) from the orbit transfer and \(P(1)=0\) for the correction. It checks \(P(0)\ne0\) as well. The important extra condition is that distinct roots of \(P\) stay distinct under \(\lambda\mapsto\lambda^b\).

To test it, start with the product of the distinct irreducible factors of \(P\). For each cubing, a polynomial
\[
 a(X^3)+Xb_1(X^3)+X^2c(X^3)
\]
transforms to
\[
 a(T)^3+T b_1(T)^3+T^2 c(T)^3+T a(T)b_1(T)c(T).
\]
This follows by taking the product over the three cube roots of \(T\) in characteristic two. The new roots are the cubes of the old roots with multiplicities. A squarefree result after \(h-1\) iterations proves the condition. The script also tests enough iterations to cover every larger power of three. Indeed two roots of degrees \(d_1,d_2\) lie in the field of degree \(d=\operatorname{lcm}(d_1,d_2)\). Their ratio has order dividing \(2^d-1\), whose 3-adic valuation is at most \(1+\max_i v_3(d_i)\).

For a mask \(W\), the parity sequence over a splitting field is
\[
 \sum_{\zeta^b=1} W(\zeta^{-1})\,\zeta^m U_m(\zeta).
\]
The Fourier inversion factor \(1/b\) equals one. For distinct \(\zeta\) the possible recurrence roots \(\zeta\lambda\) are disjoint by the checked condition. Thus orders add, including the multiplicities of repeated roots. Extension of the coefficient field preserves the minimal order since the ranks of binary linear systems are unchanged.

At every order \(3^k>1\), all primitive roots form one Frobenius orbit, since 2 has order \(2\cdot3^{k-1}\bmod 3^k\). The primitive order-\(b\) roots are precisely the roots of \(1+Y^v+Y^{2v}\). This polynomial divides \(W\) of degree below \(b\) exactly when its three length-\(v\) blocks agree. Thus every distinguishing mask includes **all** primitive frequencies. A sibling pair has zero weight at every lower order. A singleton has nonzero weight at every order, and lower-order projections coincide with the corresponding coarser grid. The order-one component vanishes since the full row has even parity at positive depths.

To measure the contribution of one primitive root, let \(D(T)=T^{\deg P}P(1/T)\). Multiply the first \(\deg P\) coefficients of \(\sum_{m\ge1}U_m(\zeta)T^{m-1}\) by \(D\), truncating modulo \(T^{\deg P}\) to obtain its numerator \(H\). The contribution is \(\deg D-\deg\gcd(D,H)\). The full primitive orbit contributes \(2v\) times this order.

## Fixed orientation and subsequences

For step \(3^a\) divisible by \(b\), the physical orientation freezes. The normalized scalar query then samples a fixed linear combination of the columns. The verified injectivity of powering preserves distinct roots. Their multiplicities are preserved too because raising a nonzero Jordan block to an odd power has nonzero first derivative at its eigenvalue. Equivalently, on the finite cyclic recurrence space, the shift is invertible and has order prime to three on its unipotent part. For a smaller step, taking a further subsequence reaches a fixed orientation, and taking a subsequence cannot increase the linear recurrence order.

Each triple of mask coefficients splits uniquely into a constant triple and an even-weight triple. For each adjacent pair within a triple take its normalized rational numerator as above. Two such pairs per triple form a basis of the \(2v\)-dimensional even-weight space. For each irreducible \(f\) of multiplicity \(s\) in \(D\) absent from the coarser denominator, reduce all these numerators modulo \(f^s\). If their binary rank is \(2v\), every nonzero combination retains at least one factor of \(f\) in the reduced denominator. The constant triples use only coarser sequences and cannot cancel that factor. Summing \(\deg f\) for the full-rank tests gives the fourth column. Separate numerator gcds give the observed range for all sibling pairs.

As cross-checks the program reconstructs small rows directly from divisor counts at every height and independently fits scalar binary recurrences for physical pairs and singletons through height four. The complete run took 5.65 CPU seconds on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_combo.py
~~~
