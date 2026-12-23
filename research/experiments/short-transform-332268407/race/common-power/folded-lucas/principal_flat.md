# An exact primality certificate from an integer sequence

A prime in the current progression can be certified by a sequence with two properties. Its signed cyclic correlations vanish at every nonzero shift, and its nonzero entries occupy both even and odd positions. I checked the criterion on 119 small inputs and verified an explicit nine-entry certificate for 257. Producing the sequence at prize scale is still open. [Arithmetic replay](principal_flat.py)

At the target size the proof requires at least **110,730,947 nonzero entries** in the direct representation. Even a product of arbitrarily many short integer polynomials, with the degree and coefficient limits below, cannot give this certificate. A separate [square-class test](principal_square_screen.md) rules out a different simplification using cancellations.

## Criterion

Let \(D=2^t\ge4\) and \(1<N<D^3/2\) with \(N\equiv1\bmod D^2\). Put \(\zeta=\exp(\pi i/D)\). Work in \(K=\mathbb Q(\zeta)\) with integers \(\mathbb Z[X]/(X^D+1)\). Write
\[
 A=\sum_{j=0}^{D-1}a_j\zeta^j,\qquad a_j\in\mathbb Z .
\]
Then N is prime if and only if some A satisfies
\[
                A\bar A=N
 \quad\text{and}\quad
 \exists i,j\quad a_{2i}a_{2j+1}\ne0 .
\]
The first equality uses ordinary integer convolution with \(\zeta^D=-1\) and conjugation \(\zeta\mapsto\zeta^{-1}\). Its constant term is \(\sum a_j^2\). Sufficiency also holds for \(A\bar A=N^k\) with any positive integer k.

For the prize progression \(N=1+h2^M,\ M=332{,}192{,}807,\ 0<h<2^{30}\), use \(t=110{,}730{,}946\). Indeed \(2t\le M\) and \(3t-1=M+30\).

### Why a composite fails

For a composite N, no prime divisor q can be \(\epsilon=\pm1\bmod D\). Otherwise both factors in the corresponding split have the same residue, so \(N=(aD+\epsilon)(bD+\epsilon)\) with \(a,b>0\). Reduction modulo \(D^2\) gives \(D\mid a+b\). For a fixed sum the minimum product occurs at one endpoint, and even the smaller sign gives \(N\ge(D-1)((D-1)D-1)=D^3-2D^2+1>D^3/2\).

For every q dividing a composite input the automorphism \(\tau(\zeta)=-\zeta\) fixes each prime ideal over q. In fact \(v_2(q^2-1)\le t\), as q avoids both signs modulo D. Further squarings increase this valuation one at a time until a power equals \(1+D\bmod 2D\). The corresponding power of the Frobenius at q is \(\tau\).

Thus \((A)\) is fixed by \(\tau\) whenever \(A\bar A=N^k\), since its prime ideals all lie over the divisors of N. The quotient \(V=\tau(A)/A\) is an algebraic integer and every conjugate has absolute value one. Averaging squared absolute values over the odd powers of \(\zeta\) gives the sum of squares of the integer coefficients of V. It equals one, hence \(V=\pm\zeta^j\). Now \(V\tau(V)=1\) requires \((2+D)j=0\bmod 2D\), so \(D\mid j\). Therefore \(\tau(A)=\pm A\), forcing a single parity. The same last argument applies whenever \((A)\) is fixed and A has constant absolute value at every embedding.

### Why every prime admits a certificate

For a prime p in the range, take a generator g modulo p and a character with \(\chi(g)=\zeta\), extended by zero. Use the Jacobi sum
\[
 A=\sum_{x\bmod p}\chi(x)\chi(1-x).
\]
Every odd conjugate replaces \(\chi\) by another character of order \(2D\). The Gauss sum identity \(J(\chi,\chi)=G(\chi)^2/G(\chi^2)\) gives squared magnitude p, since both characters are nontrivial.

Set \(m=(p-1)/(2D)\) and \(\rho=g^m\bmod p\). Reducing A at \(\zeta=\rho\) gives zero since \(\sum_x x^m(1-x)^m\) uses positive powers below \(p-1\). At \(-\rho\), replace m by \(b=m(D+1)\). Exactly one power in the expansion is a positive multiple of \(p-1\), giving
\(-(-1)^{p-1-b}\binom{b}{p-1-b}\ne0\bmod p\).
A single-parity polynomial would vanish at both points.

This construction assumes a prime and uses a table indexed by residues modulo p. The verifier only needs the proposed integer coefficients.

### Small checks

For \(D=16,N=257\) the following vector has nine nonzero entries.
\[
 (-1,-8,8,0,0,-2,-6,-8,0,0,-2,-2,4,0,0,0).
\]
Both direct correlations and a polynomial remainder give 257 and fifteen zero coefficients. The Jacobi construction gives 13 nonzero entries. In contrast, \(1+8\zeta^4\) for \(D=8\) gives constant 65, a composite correctly rejected by the parity condition.

The replay takes every \(N=1+hD^2\) for \(D=8,16,32,64,128\) and \(1\le h<D/2\). Trial division and FLINT agreed on 21 primes and 98 composites. The 21 Jacobi witnesses passed both checks and perturbing a coefficient broke every certificate. All 250 distinct prime-factor incidences on the composite inputs passed the Frobenius check in the exclusion proof. Generating the witnesses used 1.47 CPU seconds and checking them by polynomial remainder used 1.58 milliseconds. This comparison uses known primes as inputs to the producer.

## Limits on representing the sequence

### Sparse lists

Let s be the number of nonzero coefficients with indices \(b_1,\ldots,b_s\). For every coincidence \(b_i-b_j=b_k-b_l\bmod D\), take the row \(e_i-e_j-e_k+e_l\). The rows have rank \(s-1\) over the rationals. Otherwise there is a nonconstant real vector of weights in the kernel. For any given difference residue all ordered pairs have the same weight difference. Sum the terms in \(A\bar A\) with maximal weight difference. All their collected coefficients must vanish since this difference is positive and the residue cannot be zero. Yet their sum is the product of the largest-weight part of A and the conjugate of its smallest-weight part, both nonzero in the field.

Choose \(s-1\) independent rows and delete one column. The determinant is a nonzero multiple of D by the adjugate identity applied to the indices translated by the deleted index. At least one translated index is odd by the parity condition. Each row is the sum of two oriented incidence rows. By multilinearity and total unimodularity of graph incidence matrices, the absolute determinant is at most \(2^{s-1}\). Therefore \(s\ge t+1\). Storing only the positions in a literal t-bit list at prize size would already use about 1.53 decimal petabytes. This estimate leaves room for algorithms operating on compressed representations.

### Short recurrences

Even a rational representation \(A=P(\zeta)/Q(\zeta)\) with P and Q supported in respective intervals of width less than \(D/2\) cannot work for \(A\bar A=N\). The Laurent polynomial \(P(X)P(X^{-1})-NQ(X)Q(X^{-1})\) would vanish identically by its width and the minimal polynomial. After cancelling common factors, evaluation at one would make N a rational square. This also applies after a common odd dilation and separate monomial shifts.

### Products of small polynomials

At the stated prize parameters a witness with \(A\bar A=N\) cannot be a product of any number of the following integral factors.

* Arbitrary units and algebraic integers in \(\mathbb Q(\zeta^2)\).
* \(F(\zeta^a)\) for any odd a, integer polynomial of degree at most 1,000,000 and sum of absolute coefficients at most 65,536.

By the criterion we can assume N is prime. Each irreducible integer factor G of such an F gives absolute norm \(N^e\) with \(0\le e\le D/2\), by taking norms in \(A\bar A=N\). Content is a unit and X contributes a unit. Any reciprocal irreducible has conjugation-invariant ideal, so must also be a unit since \((N)\) is squarefree and \((A)(\bar A)=(N)\).

For a nonreciprocal irreducible G other than X write \(w=\deg G\), \(H\) for its Mahler measure. Then \(H\le\|F\|_1\le2^{16}\) by multiplicativity. The product of G and its reciprocal is squarefree, of degree \(n=2w\), and has measure \(H^2\). In particular G has no root on the unit circle.

For any root \(\alpha\) set \(r=\min(|\alpha|,|\alpha|^{-1})\). In the Vandermonde determinant of the product, divide each row for z by \(\max(1,|z|)^{n-1}\). The pair \(re^{i\theta},r^{-1}e^{i\theta}\) has normalized rows differing in entry j by a number of magnitude \(|r^j-r^{n-1-j}|\le n(1-r)\). Subtract those rows and apply Hadamard's inequality. Restoring the scaling gives
\[
 1\le\sqrt{|\operatorname{disc}(GG^*)|}
       \le H^{4w-2} n^{w+1}(1-r).
\]
Thus \(1-r>2^{-85{,}000{,}000}\). Write \(\lambda=H\), the positive product of the leading coefficient and expanding roots up to sign. Using the resultant formula for \(X^D+1\) gives
\[
 |N^e/\lambda^D-1|\le
 \exp\left(w\exp(-2^{25{,}730{,}946})\right)-1 .
\]
Every conjugate of \(\lambda\) uses a root subset. Its degree d is at most \(2^w\), and the height is at most \(\log H\). For the latter, the product of the leading coefficient and any subset is integral by the nonarchimedean Gauss norm, and every complex conjugate has modulus at most H.

If the difference is nonzero, the real two-logarithm bound gives its natural logarithm greater than \(-2^{8{,}000{,}153}\), contradicting the displayed estimate. In Proposition 3.12 take N and \(\lambda\) with exponents e and \(-D\). Use \(12(16\mathrm e d)^8(\log^*d)^2<2^{4+48+8w+40}\), infinite-place factor \(2/\log 2<2^2\), height bounds \(2^{28},2^4\), and \(\log D<2^{27}\). [Bérczes et al., pp. 9–11](https://arxiv.org/pdf/2310.09704#page=11)

Equality \(\lambda^D=N^e\) makes every conjugate attain the maximum product magnitude. The unique maximizing subset contains exactly the expanding roots, so \(\lambda\) is rational. Then \(D\mid e\), forcing \(e=0\). All small polynomial factors are therefore units. The remaining ideal is fixed by \(\tau\), contradicting mixed support.

### Polynomial identities of arbitrary degree

Suppose a proposed construction is \(A(T)\in\mathcal O_K[T]\) with
\(A(T)\overline{A(T)}=C(T)\in\mathbb Z[T]\) identically. Assume two integer evaluations b and c give positive coprime values with \(\log_2(C(b)C(c))<D/12\). Then both specializations have support of a single parity. This includes symbolic constructions with \(C(0)=1\) and \(C(b)=N^k\) for \(1\le k\le2^{t-33}\). The condition on the second evaluation matters. The proof allows unrestricted polynomial degree.

For each monic irreducible factor F of A over K let J be the fractional ideal generated by the coefficients of F. At \(x=b,c\) write \(I_x=(F(x))J^{-1}\), an integral ideal. Polynomial content ideals multiply by the Gauss lemma at each finite place. The orbit of F under Galois has size d and the product of the distinct orbit factors divides C over K. Thus \(\operatorname{Norm}(I_x)^d\le C(x)^D\), since the content of C is integral and the quotient contributes an integral evaluation ideal.

If \(\tau\) fixes F, the ratio \(F(b)/F(c)\) is fixed. Otherwise \(d\ge D/2\) because every subgroup of order at least four of \((\mathbb Z/2D)^\times\) contains \(1+D\). Write \(\gamma=F(b)/F(c)\) and \(u=\gamma/\bar\gamma\). Its denominator ideal divides \(I_c\overline{I_b}\), of norm at most \(V=(C(b)C(c))^2\). All complex conjugates of u have magnitude one.

Let \(\sigma_5(\zeta)=\zeta^5\), put \(v=u^5-\sigma_5(u)\), and write J' for the denominator ideal of u. The ideal \((v)(J')^5\sigma_5(J')\) is integral and divisible by 5. Indeed locally write u as a ratio with coprime numerator and denominator in the semilocal ring at 5. Such a ratio exists by choosing a simultaneous generator for J' there. Clearing the two denominators gives divisibility by 5 by the ordinary Frobenius congruence. If v is nonzero, taking norms gives \(5^D\le2^D V^6\), impossible under the size bound. Thus \(u^5=\sigma_5(u)\), so iteration makes u a root of unity.

It follows that the ideal of
\((A(b)/\overline{A(b)})/(A(c)/\overline{A(c)})\) is fixed by \(\tau\). The factors at b and c have disjoint prime ideal supports. Each ratio ideal is therefore fixed separately. Since \((A(x)/\overline{A(x)})=(A(x))^2/(C(x))\), the ideals \((A(x))\) are fixed as well, and the parity conclusion follows. This uses the [cyclotomic Frobenius argument](principal_norm.md).

## Reproduction

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B principal_flat.py
~~~
