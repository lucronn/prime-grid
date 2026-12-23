# How many low bits of a signed Wendt section vary?

The [shared determinant](principal_wendt.md) admits direct formulas for the first bits of each section across exponents. For the section proved sufficient for the full search there, the first \(2^{166096356}+166096449\) bits give the integer 1. Removing this prefix still leaves another **332,192,714 predictable bits**. A two-prime example shows that identical low bits can accompany opposite divisibility decisions.

[Exact checks](principal_window_bits.py) · [Exponent-window batch](principal_window.md)

## Valuations of every coefficient

Write \(D=2^t,\ B=2^b,\ 2\le b\le t,\ d=B/4,\ \ell=t-b+1,\ L=2^\ell\). Let \(u_i=2+\zeta_i+\zeta_i^{-1}\) over the d inverse pairs of primitive B-th roots. The section is
\[
 R_{B,t}=\prod_i(1+\epsilon u_i^{D/2}),
 \qquad \epsilon=-1\text{ for }b=t,\quad +1\text{ otherwise}.
\]
For every elementary symmetric coefficient,
\[
 v_2(e_j(u_i^{D/2}))=jL+b-2-v_2(j),\quad 1\le j\le d.
\]
Consequently \(v_2(R_{B,t}-1)=E=L+b-2\). In the full determinant \(v_2(W_D-1)=t+1\) since the squared section at \(B=D\) alone contributes at that valuation.

For the proof let \(u=2+\zeta+\zeta^{-1}\), a root of \(C_d(X-2)\) with \(C_1(X)=X,\ C_{2r}=C_r^2-2\). This polynomial is Eisenstein at 2 by induction, and \(\beta=u^d/2\) is an integral unit. The normalized trace \(\tau=\operatorname{Tr}/d\) is integral on \(\mathbb Z_2[u]\). Indeed \(\tau(u^j)=\binom{2j}{j}\) for \(0\le j<d\) by summing powers of \(\zeta\). Only the constant term survives. Thus \(\tau\) of a unit is odd. Put \(E_j=e_j(\beta_i^L)\). Newton's identities give
\[
 jE_j=d\sum_{r=1}^j(-1)^{r-1} E_{j-r}\tau(\beta^{rL}).
\]
By induction all earlier \(E_s,\ 0<s<j\), are even, so only the last term in the sum is odd. Hence \(v_2(E_j)=b-2-v_2(j)\). Scaling by \(2^{jL}\) proves the formula and shows that the first term uniquely has the lowest valuation in \(R-1\).

## What survives after normalization

For \(b\ge3\),
\[
 v_2\left(\frac{R_{B,t}-1}{2^E}-\epsilon\right)
     =\min(L-1,2\ell+2).
\]
To prove the trace part of this identity, first observe
\[
 C_d(X-2)\equiv X^d+2+4X^{d/2}\pmod8\quad(d\ge2).
\]
The base case is \(X^2-4X+2\), and squaring then subtracting two preserves the formula at twice the degree. It follows that \(\beta=-1+2w\) where \(w\equiv u^{d/2}\bmod2\). The 2-adic logarithm gives \(Q=\log(\beta^2)/4\in\mathbb Z_2[u]\) since \(\beta^2=1+4(w^2-w)\). Modulo 2 one has \(Q\equiv u^{d/2}\), using \(u^d=2\beta\). The norm of \(\beta^2\) is 1, so \(\tau(Q)=0\). Also \(Q^2\equiv u^d\bmod4\), giving \(\tau(Q^2)\equiv2\bmod4\). Every positive power of Q has even normalized trace.

Expand \(\tau(\beta^L)=\tau(\exp(2^{\ell+1}Q))\). The linear term vanishes. The quadratic term has valuation \(2\ell+2\) and terms of degree \(r\ge3\) have valuation at least \(r\ell+2\), since \(v_2(r!)\le r-1\). Thus \(v_2(\tau(\beta^L)-1)=2\ell+2\). In the normalized section the next elementary coefficient has valuation \(L-1\), and all later ones have higher valuation. The two displayed candidate minima have different parity.

For a fixed B, increasing t by one increases E by L. In any finite product of sections at successive t with signed integer exponents, if the first nonzero exponent has absolute value below L, the valuation of the product minus one is E at that first section plus the valuation of its exponent. This follows by lifting powers of an odd unit congruent to 1 modulo 4. The later sections are still 1 at that precision.

## Independent checks

The replay checked 501 elementary coefficients for \(3\le t\le9\), verified the trace formula for every \(b\ge3\) in that range, and compared the sections obtained by root squaring with the direct resultants at the precision tested.

For \(p=1+18\cdot 2^t\), both examples below have Proth witness 5. In each row the two sections agree modulo \(2^{137438953475}\). Direct small-root enumeration over each prime field independently confirmed which section vanishes.

| t | p | \(R_{16,t}\bmod p\) | \(R_{32,t}\bmod p\) |
|---:|---:|---:|---:|
| 41 | 39,582,418,599,937 | 14,509,307,503,682 | 0 |
| 42 | 79,164,837,199,873 | 20,286,997,172,801 | 0 |

At \(t=332192806,\ b=166096451\) the two valuation formulas give the prefix lengths at the top. They explain why taking low binary windows of these common integers gives little information about their odd prime divisors.
