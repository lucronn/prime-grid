# Testing a quotient of cyclotomic norms as a prime certificate

At the 100-million-digit exponent \(M=332{,}192{,}807\) a small list of local tests rules out every product and quotient of dyadic **binomial** norms as a certificate of the form below, even allowing multiplication by an arbitrary rational square. The experiment covers all \(1\le h<2^{30}\). It tests representability by a formula. The primality of candidates outside the explicitly factored cases remains open. [Exact replay](principal_square_screen.py)

## Why the square class suffices

Use \(N=1+h2^M\), \(t=110{,}730{,}946\), \(D=2^t\). Let
\[
 R(F)=\prod_{\xi^D=-1} F(\xi).
\]
Suppose \(N=y^2\prod_i R(F_i)^{e_i}\) with rational nonzero y, integer exponents of either sign and nonzero norms of rational polynomials. The same reasoning applies if individual D values are larger powers of two.

An odd prime q occurring to odd order in N must occur to odd order in a norm. Its residue degree in the cyclotomic field is \(\operatorname{ord}_{2D}(q)\), a power of two dividing each norm valuation there. Hence \(q=1\bmod 2D\). The number N is nonsquare because any positive square root greater than one would be \(\pm1\bmod 2^{M-1}\) and therefore too large. Thus such q exists. Since \(N<D^3/2\) and \(N=1\bmod D^2\), the [two-factor argument](principal_flat.md) makes q equal to N.

### A positive test at smaller size

At \(D=64\), take \(F(X)=\sum_{j\in S}X^j\) for
\(S=\{0,4,13,17,21,24,30,33,42\}\).
The exact resultant is \(1{,}121{,}154{,}893{,}057=257^5\). The odd power proves that some prime divisor of 257 is \(1\bmod128\). Any such divisor must equal 257 because the cofactor would also be \(1\bmod128\) and \(257<129^2\). The rational element \(F(\zeta)^{13}/257\) even has norm exactly 257. An integral element of norm 257 here would violate \(5^{64}\le 2^{64}257^6\) by the [integral norm bound](principal_norm.md). The example came from a lattice search using roots modulo 257. It illustrates verification with a supplied witness. [Resultant and size check](principal_flat.py)

## Testing arbitrary products of binomials

For a binomial evaluated at \(\zeta\), an even exponent difference puts it in the half-degree field up to a root of unity, giving a square norm. An odd difference acts by a Galois automorphism and gives \(a^D+b^D\). Clearing denominators contributes only rational squares.

Use auxiliary primes \(q=k2^u+1\) with k odd, \(u\le t\). Nonzero D-th powers modulo q form the odd-order subgroup \(\mu_k\) and are squares. Require \(1+z\) to be a square for **every** \(z\in\mu_k\). Then the value of every nonzero binomial norm with q-primitive integer coefficients is a nonzero square modulo q. Indeed a sum of two nonzero powers is the product of a square and such a \(1+z\), and \(-1\) has even order. The same conclusion holds for the q-unit part after removing common content, for all products and quotients, and for arbitrary square corrections.

If a certificate existed, N would be prime and exceed each auxiliary q. Therefore \((N/q)=1\) is necessary. The replay verifies each q by a Proth witness and checks all k subgroup elements. The full list consists of the following pairs of parameters.

| k | u |
|---:|---|
| 1 | 4, 8, 16 |
| 3 | 5, 6, 8, 12, 18, 30, 36, 41, 66, 189, 201, 209, 276, 353, 408, 438, 534 |
| 5 | 13, 39, 85 |
| 7 | 20, 50, 52 |
| 9 | 1411 |
| 15 | 44, 78, 522 |
| 21 | 16 |

In increasing q order, bit masks of the permitted residues of \(h=(x^2-1)2^{-M}\bmod q\) cover the first eleven primes. The code processes 2,097,152 h values per block. Later stages use direct Jacobi symbols. An independent single-threaded C++/GMP calculation reproduced all 31 counts and both remaining labels.

| Completed tests | Multipliers left |
|---:|---:|
| 0 | 1,073,741,823 |
| 4 | 61,944,152 |
| 8 | 3,868,798 |
| 11 | 483,189 |
| 15 | 30,119 |
| 20 | 956 |
| 25 | 30 |
| 30 | 4 |
| 31 | 2 |

The final multipliers are **92,516,557 and 256,191,367**. Both are 4 modulo 9, and \(2^M=5\bmod9\). Consequently both N are 3 modulo 9, giving \(v_3(N)=1\). Every primitive sum of two even powers is nonzero modulo 3, and common content contributes an even valuation. The last two cases fail the square-class identity as well.

### Two-prime shortcut for a single quotient

For \((a^D+b^D)/(c^D+d^D)=N\) without a square correction, use q = 65,537 and 786,433. The sets of all possible ratios of nonzero sums of two D-th powers have 3 and 18 members respectively. Common q-powers must cancel as N is a unit at q. The Chinese remainder theorem leaves 54 residue classes for h, with least positive representative **1,840,671,670**. This already exceeds the whole range.

### Extensions and limits

The same local argument works when every polynomial splits into linear factors modulo every test prime after removing content, permitting degree drops. Higher-degree nonsplit factors can break the argument. For example, for \(F=X^2+X+3\) at 65,537, set \(s_0=-1,\ u_0=3\), and iterate \(s'=s^2-2u,\ u'=u^2\). The norm modulo that prime is \(1+s_t+u_t\). At t = 17 its value 50,976 lies outside the order-32 subgroup generated by the binomial norms at that prime. This example addresses the stronger subgroup restriction on exact quotients.

## A second obstruction allowing rational cancellation

For the **exact** identity \(N=\prod R(F_i)^{\pm1}\) at the common D above, a separate bound allows any integral polynomials with exactly one odd coefficient apiece. Total degree \(w\le13{,}841{,}336\) and \(\sum_i\log_2\|F_i\|_1\le2^{64}\) are impossible. Here \(w\ge1\), since constants alone give D-th powers. This argument addresses the exact ratio, leaving arbitrary extra square factors outside it.

For each polynomial the 2-adic Gauss norm is one. Each nonzero root has nonzero valuation, since the single odd term would dominate at a unit. Its absolute valuation is at least \(1/w\) by balancing two terms of minimum valuation. Let \(\lambda_i\) be the leading coefficient times the product of roots of negative valuation. This is a 2-adic unit in \(\mathbb Q_2\) by the Gauss norm and local Galois invariance. Put \(\lambda=\prod\lambda_i^{\pm1}\). In the resultant, factor out \(\alpha^D\) from each \(1+\alpha^D\) of expanding 2-adic roots. All remaining factors differ from one by terms of valuation at least \(D/w\), hence
\[
                  v_2(\lambda^D/N-1)\ge D/w .
\]
The degree d of \(\lambda\) over the rationals is at most \(2^w\) by counting root subsets. Each \(\lambda_i\) is integral by the Gauss norm at every finite place. Its conjugates have size at most the Mahler measure of \(F_i\), so \(h(\lambda)\le\sum_i\log\|F_i\|_1\). The embedding into \(\mathbb Q_2\) gives local degree one. Equality \(\lambda^D=N\) is impossible because an odd valuation of N would force a ramification index divisible by \(D>d\).

The two-logarithm bound with exponents D and \(-1\) gives
\[
 v_2(\lambda^D/N-1)<
 12(16\mathrm e d)^8(\log^* d)^2
 \frac{2}{(\log 2)^2}
 \max(h(\lambda),V(d))\max(\log N,V(d))\log D
 <2^{8w+222}.
\]
Indeed \(V(d)\le1\), and beyond \(d^8\) the binary upper exponents are \(4+48+48+3+64+28+27=222\). This is strictly below \(2^{t-24}<D/w\), a contradiction. The [replay](principal_flat.py) checks the exponents. [Bérczes et al., Proposition 3.12](https://arxiv.org/pdf/2310.09704#page=11)

## Reproduction

The Python test took about 1.4 CPU seconds for all multipliers. These tests reject the binomial proof method, giving no estimate of primality rates in this interval.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_square_screen.py
~~~
