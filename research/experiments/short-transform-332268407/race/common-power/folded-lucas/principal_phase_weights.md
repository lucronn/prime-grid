# Which combinations of bins cancel most of the calculation?

At \(p=337223773\) a calculation taking 142 ms of CPU time determined a moment of all 337,223,772 [predicted powers](principal_phase_table.md). An independent direct sum gave the same value. The moment limits cancellation when using these predictions to weight a binomial sum. For these weights at least **337,223,770** frequencies survive modulo \(M=2^p-1\). Simple weights can reduce the sum to a single term, but that term is an original modular power.

[Python replay](principal_phase_weights.py) · [Independent C++ sum](principal_phase_harmonic.cpp) · [Individual bin recurrences](principal_phase_rank.md) · [Other strides](principal_phase_stride.md)

## What we are trying to compute

Take an odd prime \(p\ge5\), \(r=(M-1)/p\) and
\[
 c_j(n)=\sum_{k\equiv j\bmod p}(-1)^k\binom nk,\qquad
 S(n)=\sum_{j=0}^{p-1}w_jc_j(n).
\]
All sums with binomials run from 0 through n. For \(W(X)=\sum w_jX^j\) and \(n>0\), Fourier inversion gives
\[
 pS(n)=\sum_{d=1}^{p-1} W(2^{-d})(1-2^d)^n \pmod M.
\]
At \(n=r\) a prime M requires \((1-2^d)^r=2^{E_d}\bmod M\) with the known phase \(E_d\). We tested whether a single weight vector can keep the right side cheap to calculate independently by making almost every coefficient vanish.

For prime M the number of surviving frequencies is precisely the minimal monic linear recurrence order for the sequence. This holds also for each binary subsequence \(S(2^a n+b)\) with \(n\ge1,\ b\ge0\). The bases remain distinct because two different values of \(1-2^d\) cannot be negatives modulo M and \(M\equiv7\bmod8\). The Vandermonde matrix on distinct nonzero bases is invertible. The recurrence results below concern these sequences. They allow algorithms targeting just one index, compressed state, and nonlinear operations.

## Bounded integer weights, including composite inputs

Let \(L\) be the order of any monic recurrence for the full sequence modulo M. Constant weight vectors give the identically zero sequence for \(n>0\), so suppose the integer coefficients are not all equal. With \(\zeta\) a primitive complex p-th root set
\[
 R=\prod_{d=1}^{p-1}W(\zeta^d),\qquad
 V=p\sum_j w_j^2-\left(\sum_j w_j\right)^2 .
\]
The integer R is nonzero by irreducibility of \(\Phi_p\). For \(L\le p-1\),
\[
 M^{p-1-L}\mid R,\qquad
 |R|^2\le\left(\frac V{p-1}\right)^{p-1}.
\]
For the first assertion let F be the monic recurrence polynomial. The differences between any two distinct p-th roots \(2^d\) are units, by the order of 2 at every prime factor q of M. Vandermonde inversion therefore gives \(W(2^{-d})F(1-2^d)=0\bmod M\) for each nonzero d. For \(q^v\parallel M\), at most L indices can be roots of F modulo q. At all others \(W(2^{-d})=0\bmod q^v\). In the quotient by \(\Phi_p\) over \(\mathbf Z/q^v\), evaluation at these \(p-1\) roots is invertible. Thus the integer matrix for multiplication by W on \(\mathbf Z[X]/(\Phi_p)\) has at least \(p-1-L\) zero diagonal entries in a diagonalization modulo \(q^v\). Lift the change of basis to the q-adic integers. These rows are divisible by \(q^v\), so its determinant R is divisible by \(q^{v(p-1-L)}\). Multiply over q. The second assertion is the arithmetic-geometric mean inequality applied to \(|W(\zeta^d)|^2\) and Parseval.

This divisibility can be tight. The product of k distinct factors \(2-X^i\) for \(1\le i<p\) has resultant \(M^k\). Each factor removes exactly one different frequency and is a unit on all the others. For arbitrary weights with \(|w_j|\le 2^b\), \(M>2^{p-1}\) gives
\[
 p-1-L \le b+\tfrac12\log_2(p^2/(p-1)).
\]
At the two target exponents the additive term is less than 14.5. Thus even a different signed 64-bit weight at every bin removes at most 78 terms.

A common power of two is invertible and rotates every weight simultaneously. Suppose \(w_j=\sum_{i=1}^t 2^{u_i}v_{ij}\bmod M\) where the shifts are common, \(t\le100000\), and \(|v_{ij}|\le2^{64}\). The longest cyclic gap between shifts has length \(G\ge\lceil p/t\rceil\). Rotate to put all shifts between 0 and \(p-G\). The new integer coefficients are bounded by \(2^{p-G+64+17}\). Unless the sequence is identically zero, \(L\ge G-96\). This gives 3,277 at \(p=337223773\) and 3,227 at \(p=332268407\), above the respective orders 3,065 and 3,020 needed for a factor 110,000 reduction in order. The argument includes arbitrarily chosen signs. It does not equate reduction in order with speedup.

## One power of two per bin

For \(w_j=2^{f(j)}\) with an arbitrary function \(f:\mathbf F_p\to\mathbf F_p\), a coefficient \(W(2^{-d})\) vanishes modulo M exactly when \(j\mapsto f(j)-dj\) is a permutation. There are p positive bits to sum. Any repeated position allows a cyclic binary carry, leaving fewer than p terms. Further carries end in a nonempty proper subset of the p bits, with sum strictly between zero and M. Without repetitions the sum is M.

If \(f(j)=u+vj\), the only surviving frequency is v, giving exactly \(S(n)=2^u(1-2^v)^n\bmod M\) for \(n>0\), including zero for \(v=0\). At the target index \(v=1,p-1\) are automatic. Other choices select an original power to verify.

For a nonlinear f, at most \((p-3)/2\) slopes can give a permutation. Here is the power-sum argument for the direction bound. Represent f by its unique polynomial of degree \(2\le D\le p-1\). Write \(p-1=bD+a,\ 0\le a<D\). Then \(k=a+b\le(p-1)/2\), since \(a\le b(D-2)\). For \(D=2\) use parity, for \(b=1\) use \(p-1<2D\) and parity, and otherwise \(2(D-2)\ge D-1\). The polynomial
\[
 P(z)=\sum_{j\in\mathbf F_p}\big(f(j)-zj\big)^k
\]
has degree at most \(k-1\), since \(\sum j^k=0\). Its coefficient at \(z^a\) is nonzero since \(X^a f(X)^b\) has degree \(p-1\) and the sum of its evaluations is minus its leading coefficient. Every permutation slope must be a zero of P. Thus at least \((p+1)/2\) of the nonzero frequencies survive modulo M. This is a count of nonzero coefficients over the ring. For composite M a nonzero coefficient can be a zero divisor.

## Nearly full support for the predicted phases

Choose \(f(j)=aE_j+u+vj\) for \(a\ne0\) in \(\mathbf F_p\), with an arbitrary \(E_0\). Any permutation slope forces \(E_0=-\sum_{j=1}^{p-1} E_j\) by the first moment. For the third moment, omit the constant u and absorb v into z. The polynomial
\[
 \sum_{j=0}^{p-1}(aE_j+zj)^3
\]
has vanishing cubic coefficient and quadratic coefficient \(3aT_2\), where \(T_2=\sum_{j=1}^{p-1}j^2 E_j\). The [moment formula](principal_phase_moments.md) gives \(T_2=-2B_{p-3}\bmod p\) for the Bernoulli number \(B_{p-3}\). Therefore if \(T_2\ne0\), at most two frequencies can disappear for any such weighting, including any choice of the extra term.

We computed \(T_2\) without constructing a power table. Write \(H(t)=\sum_{i=1}^{t}i^{-3}\bmod p\). Faulhaber and the multiplication formula for the Bernoulli polynomial of even index \(n=p-3\) give
\[
 H(\lfloor p/2\rfloor)=\frac{B_n(1/2)-B_n}{n}=-2B_n,\qquad
 H(\lfloor p/3\rfloor)=\frac{B_n(1/3)-B_n}{n}=-4B_n\bmod p.
\]
Indeed \(B_n(1/2)=(2^{1-n}-1)B_n\) and \(B_n(1/3)=B_n(2/3)=(3^{1-n}-1)B_n/2\). To sum through t, form \(A(X)=\prod_{i=1}^{\lfloor\sqrt t\rfloor}(X+i)\) by a product tree. At the starting offsets of whole blocks, evaluate A and its first three derivatives by multipoint evaluation. The contribution per block is
\[
 \tfrac12(\log A)'''=\frac{A^2 A'''-3AA'A''+2(A')^3}{2A^3}.
\]
All divisions are by units. Sum the tail directly. With fast polynomial arithmetic this uses \(\widetilde O(\sqrt p)\) field operations. An independent native implementation instead sums every term through \(\lfloor p/2\rfloor\) using one batch inverse per 4,096 terms.

| p | \(T_2\) | Third cutoff sum | Block method for \(T_2\) | Direct native | Nonzero frequencies at least |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 337,223,773 | 274,005,262 | 210,786,751 | 142 ms | 987 ms | 337,223,770 |
| 332,268,407 | 239,697,160 | 147,125,913 | 144 ms | 980 ms | 332,268,404 |

These are single-thread CPU measurements for the moment. The actual prime-only comparison still needs independent evaluation.

## Checks

* On 180 integer weight vectors, 300 Hankel ranks from direct Pascal updates agreed with the local supports. All resultant and norm bounds held, with 60 exact product examples.
* Exhaustion after normalizing \(f(0)=f(1)=0\) gave 125 graphs at \(p=5\) and 16,807 at \(p=7\). Among nonlinear graphs the maximum number of vanishing frequencies, including frequency zero, was 1 and 2 respectively, attaining both bounds.
* On all 53 prime exponents from 5 to 257 the harmonic computations matched the phase tables. Among 6,333 slopes, 57 passed the cubic equation and zero gave a permutation. For the linear weights through exponent 43, direct polynomial powering recovered the original modular power on all 264 shifts, with 98 matches and 166 rejections against the predicted values.

Run the replay with assertions enabled, Python 3.12 and python-flint 0.9.0. The Python run took 1.30 user CPU seconds and peaked at 39.6 MB of resident memory. The C++ control used clang++ with -O3 and -std=c++17, took 1.98 seconds and peaked at 1.51 MB.
