# Power moments of the global Mersenne phase

The rank test fails in both directions. The composite \(2^{11}-1=23\cdot89\) attains the maximum permitted rank. The prime \(2^{31}-1\) falls one short. Every multiplicative Fourier coefficient of the [phase table](principal_phase_table.md) has an expression involving only arithmetic at the exponent p. [Independent replay](principal_phase_moments.py)

## All moments

Take an odd prime p, \(M=2^p-1\), and write \(q_i=(i^{p-1}-1)/p\bmod p\) for \(1\le i<p\). The global phase \(E_d\) for \(2^d-1\) adds, with multiplicity, the base-two logarithms of \((2^d-1)^{(\ell-1)/p}\bmod\ell\) over prime factors \(\ell\mid M\). Each logarithm is in the subgroup of order p. Write \(w_i=2^{1-i}\) and use least positive representatives for nonzero subscripts. Start with the shared formula
\[
 E_d=\sum_{i=1}^{p-1} w_i(q_i-q_{i/d})\quad\text{in }\mathbb F_p.
\]

Use Bernoulli numbers \(B_a\) with \(B_1=-1/2\). The ordered Bell numbers satisfy \(F_0=1,\ F_k=\sum_{r=0}^{k-1}\binom kr F_r\). Put \(T_k=\sum_{d=1}^{p-1}d^k E_d\). Then
\[
  T_0=-\sum_i w_i q_i,\qquad
  \boxed{T_k=2 F_k\,B_a/a,\quad a=p-1-k,\quad 1\le k\le p-2.}
\]
Indeed \(\sum_i w_i=0\), giving the constant moment. For the other moments substitute \(j=i/d\) to obtain
\[
 T_k=-\left(\sum_i w_i i^k\right)\left(\sum_j q_j j^a\right).
\]
For the first factor apply \((X\,d/dX)^k\) to \((1-X^p)/(1-X)\) at \(X=1/2\). Derivatives of \(X^p\) vanish in characteristic p and \(2(1-2^{-p})=1\). The result is \(2F_k\) since the derivatives at zero of \(1/(1-e^t/2)\) are \(2F_k\) by the recurrence. This last identity can be taken over the rationals through degree k and reduced modulo p.

For the second factor choose \(1\le b<p\) with \(b^a\ne1\bmod p\). Put \(S=\sum_i i^a,\ V=\sum_i q_i i^a,\ U=\sum_i i^{a-1}\lfloor bi/p\rfloor\). Permute by \(i\mapsto bi-p\lfloor bi/p\rfloor\). Expanding the a-th powers modulo \(p^2\) gives \((b^a-1)S=pa b^{a-1}U\bmod p^2\). The Fermat quotient at that representative is \(q_b+q_i+\lfloor bi/p\rfloor/(bi)\) modulo p. Since \(S=0\bmod p\), the same permutation gives \((1-b^a)V=b^{a-1}U\bmod p\). Thus \(V=-S/(pa)=-B_a/a\bmod p\) by Faulhaber's formula. Only Bernoulli numbers through \(p-2\) occur, with denominators coprime to p.

## Rank and checks

The vectors \((t^{-k})_{t\in\mathbb F_p^\times}\) diagonalize the matrix \((E_{s/t})_{s,t}\) with eigenvalues \(T_k\). They form a basis, so \(E_d=-\sum_{k=0}^{p-2}T_k d^{-k}\). Every odd k below \(p-2\) gives zero by Bernoulli parity. This bounds rank by \((p+1)/2\). Additional zeros can come from either factor.

| p | M | Rank | Upper bound | Vanishing positive even indices |
|---:|---|---:|---:|---|
| 11 | Composite | 6 | 6 | None |
| 31 | Prime | 15 | 16 | 26 |
| 37 | Composite | 16 | 19 | 4, 20, 28 |

At \(p=31\), \(F_{26}=0\bmod31\) while \(B_4\ne0\bmod31\). At \(p=37\), \(B_{32}=0\bmod37\) while \(F_4\ne0\bmod37\). At \(p=11\), the two local phases for 3 are 5 and 6. They cancel even though \(3^{(M-1)/11}\ne1\bmod M\). A mismatch with direct powering can reject a composite. The moment identities themselves hold on both prime and composite parents.

The replay computed the local symbols independently for every odd prime exponent through 47 and for 61, 89, 107 and 127. Trial division checked the supplied factors and Lucas–Lehmer checked the prime parents. All 468 prime-parent entries and 224 composite-parent entries agreed with the full sum, its paired version using \(q_{p-i}=q_i+1/i\), and inversion of the moments. Direct elimination verified the three matrix ranks. Run with assertions enabled using `rtk proxy nice -n 19 python3 -B principal_phase_moments.py`.
