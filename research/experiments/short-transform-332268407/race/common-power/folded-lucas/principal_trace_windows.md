# How much can early Lucas–Lehmer bits predict?

For a hidden random legal Lucas–Lehmer seed, a predictor can inspect **24 KiB** from a block of twelve consecutive states near the beginning of the test. Replacing all the replies by fair bits changes its acceptance probability by less than \(2^{-370}\). This holds for every prime exponent \(332192807\le p<2^{29}\), including \(332268407\) and \(337223773\), whether \(M=2^p-1\) is prime or composite. No assumption on the unknown prime factors of M is required.

The argument rules out an early screen based on these observations alone. The usual fixed seed 4, direct arithmetic on M and observations spanning widely separated stages are outside the model. [Replay](principal_trace_windows.py) · [Fixed-seed experiment](principal_trace_fold.md) · [Earlier shifted signs](principal_trace_signs.md) · [Related monomial bound](proth_cm58prefix.md)

## Observation model

Choose uniform \(X_0\bmod M\) subject to
\[
 (X_0+2\mid M)=-1,\qquad (X_0-2\mid M)=1,\qquad
 X_{j+1}=F(X_j)=X_j^2-2\bmod M.
\]
Parentheses denote Jacobi symbols. At a prime M, a root z of \(z+z^{-1}=X_0\) belongs to the norm-one group of size \(2^p\), since the discriminant is a nonsquare. As \(z^M=z^{-1}\),
\[
 (X_0+2)^{(M-1)/2}=(z+1)^{M-1}z^{-(M-1)/2}
                       = z^{-(M+1)/2}=-1.
\]
Thus z has order \(2^p\), and \(X_{p-2}=0\). Conversely, this zero forces order \(2^p\) over the quadratic extension at every prime divisor q. The order divides \(q-1\) or \(q+1\), forcing \(q=M\).

On each observation path take up to twelve affine combinations of states with indices in one interval of twelve consecutive indices, all at most \(\lfloor p/100000\rfloor\). Read one contiguous circular bit window of each result modulo M, using its p-bit least nonnegative representative. The total number of bits is at most 196,608. Choices may depend on p, public randomness and earlier answers. The **joint** linear part of the chosen forms must map the state vector onto the full output module modulo M on every path. Reading distinct states, their successive differences along with the first state, or any triangular transform with unit diagonal satisfies this condition. Repeating a form needs a separate argument.

For the two benchmark exponents the upper depths are 3,322 and 3,372. A 110,000-fold reduction in the original step counts would allow about 3,020 and 3,065 steps. The theorem permits a block anywhere within that budget. It concerns the extra signal in the observations after fixing all public inputs. With independent fresh seeds, even across \(2^{24}\) probes, the probability of any decision changes by less than \(2^{-346}\) by replacing the replies one seed at a time.

## Local signs remove the starting depth

Every \(q^a\parallel M\) satisfies \(\operatorname{ord}_q2=p\), so \(q=1\bmod 2p\) and \(q>2^{29}\). Initially condition only on \(X_0\pm2\) being units. The local components are independent. Write their Legendre signs as
\[
 \chi_q(X_0+2)=\epsilon,\qquad
 \chi_q(X_0-2)=\epsilon\delta.
\]
The number of allowed residues modulo q for this pair is
\[
 \frac{q-2-\epsilon-\epsilon\delta\chi_q(-1)-\delta}{4}.
\]
Expand the two sign indicators off \(\pm2\) and use \(\sum_x\chi_q(x^2-4)=-1\). This last sum follows by counting the \(q-1\) solutions of \((x-y)(x+y)=4\). Each pair has conditional probability above \(1/5\). Since \(M=7\bmod8\), some q occurs to odd multiplicity. Fixing all other local signs, exactly one pair there meets the global requirements. Conditioning on both Jacobi signs therefore multiplies an exceptional probability by at most five.

Call the local choice favorable if \(\delta=-\chi_q(-1)\). It has probability at least 0.49. On either favorable sign cell, F maps bijectively onto the cell with signs \((1,\delta)\) at **every** precision \(q^a\). Indeed \(F(x)+2=x^2\), \(F(x)-2=(x-2)(x+2)\) and x cannot be zero modulo q in this cell. Conversely each target y in the new cell has two roots of \(x^2=y+2\) modulo \(q^a\). Their signs at \(x+2\) are opposite since \(\chi_q(-1)\delta=-1\). Exactly one root is admissible. The new cell maps bijectively to itself.

Condition now on all local sign pairs. On a favorable component, the first state of the chosen block is uniform on a specified sign cell, even after thousands of steps. Its successive eleven iterates have degrees at most \(2^{11}\). For other components keep the original seed as the variable.

## Local Fourier cancellation, including repeated factors

Fix a path, and take a nonzero Fourier frequency vector on its measured forms. In the resulting state coefficients modulo \(q^a\), cancel their largest common power of q, leaving conductor \(q^e\). When \(e=0\) use the bound one. Otherwise the nonconstant part of the phase is
\[
 P(x)=\sum_j c_j F^j(x)
\]
where superscript means iteration, at most twelve distinct indices occur, and some coefficient is a unit. The input is uniform on the specified sign cell modulo \(q^e\). The iterates have distinct leading degrees. Use \(D=2^{11}\) on favorable components and \(D=2^{\lfloor p/100000\rfloor}\) otherwise. Call a place large if \(q\ge2^B\), \(B=\lceil p/48000\rceil\).

For \(e=1\) at a favorable or large place, the normalized exponential sum is bounded by
\[
 \frac{4D\sqrt q+4}{q-5}\le5D/\sqrt q\le q^{-1/192}.
\]
To see this choose units A and C of the required signs and lift to \(u^2=A(x+2),\ v^2=C(x-2)\). This is a smooth conic after eliminating x. Each admissible x has four lifts. Up to four points with \(uv=0\) must be removed. On the projective conic the phase has two geometric poles of order twice its degree, less than q. The additive Weil bound on the complement of the poles gives \(4\deg(P)\sqrt q\) since the genus is zero. The lower bound on the cell count supplies the denominator. For the large-place inequality use \((1/2-1/192)p/48000-p/100000>3\).

For \(e\ge2\), let \(f=\lfloor e/2\rfloor\). Average over shifts by \(q^{e-f}u\) for u modulo \(q^f\). The shifts preserve the sign cell. Only the linear Taylor term survives modulo \(q^e\), so a nonzero average requires \(P'(x)=0\bmod q^f\).

At a residue \(\alpha\ne\pm2\) every root of \(P'\) has multiplicity at most **23**. Substitute \(x=z+z^{-1}\) over the algebraic closure. Then
\[
 (z-z^{-1})P'(z+z^{-1})
    =\sum_j 2^j c_j(z^{2^j}-z^{-2^j}).
\]
The substitution is unramified there. All surviving signed exponents are distinct modulo q because 2 has odd order p and the indices differ by less than p. The first m derivatives of orders zero through \(m-1\) of m Laurent monomials at any nonzero z form a nonsingular matrix. Factoring out the powers of z leaves a Vandermonde determinant in the exponents. Thus the multiplicity is at most \(m-1\le23\).

Put \(r=\lceil f/23\rceil\). Above a root of multiplicity d at most d classes modulo \(q^r\) can contain solutions. Otherwise take \(d+1\) solutions in distinct classes. The divided difference of order d of \(P'\) vanishes modulo q, since the interpolation denominators have valuation at most \(d(r-1)<f\). But as an integral polynomial in its nodes the divided difference reduces to the nonzero order-d Taylor coefficient at the common residue. This contradiction also allows repeated roots.

The cell contains at least \(q^r/5\) classes. On favorable or large components the sum of multiplicities is at most D, so the absolute mean is at most \(5D q^{-r}\le q^{-r/2}\). Elsewhere use \(23q\) as the sum bound over allowed residues. For \(e\ge48\) we have \(r\ge2\), giving \(115q^{1-r}\le q^{-r/3}\). In both cases \(e\le46r+1\), so the local mean is at most \(q^{-e/192}\). For small unfavorable components with \(e\le47\) use one.

## How much of M survives?

Form an effective modulus T by keeping every favorable or large prime power and replacing each remaining \(q^a\) by \(q^{\max(a-47,0)}\). For each small q, let \(w_q=\min(a,47)\log_2 q/(47B)\le1\), and write \(I_q\) for the unfavorable indicator. Before conditioning on the two global signs, the \(I_q\) are independent and each has mean at most 0.51. By convexity on the unit interval,
\[
 \mathbf E\,2^{4\sum_q w_q I_q}
 \le (1+15\cdot0.51)^{\sum_q w_q}
 < 2^{25p/(8\cdot47B)} .
\]
Here the convex function is \(w\mapsto\log_2(1-\rho+\rho\,2^{4w})\) for each unfavorable probability \(\rho\). Since \(\log_2 M>p-1\), Markov's inequality gives
\[
 \Pr(\log_2T < (p-1)/8)
 \le 2^{-(3p-28)/(8\cdot47B)}<2^{-378}.
\]
The global conditioning increases this to at most \(5\cdot2^{-378}\). This step needs neither a large prime factor nor a squarefree modulus.

## From Fourier coefficients to prediction

For any frequency tuple, joint surjectivity ensures the state coefficients and the frequency vector have the same common divisor with M. Indeed the matrix admits a right inverse modulo M. For any nonzero coordinate h of the tuple the Chinese remainder theorem and the local bounds therefore give
\[
 |\text{mean phase}|\le (T/\gcd(h,T))^{-1/192}.
\]
A circular word is an interval after rotating by a power of two modulo M. On \(\mathbf Z/M\), the normalized Fourier coefficients of an interval have absolute value at most \(1/(2|k|)\) at nonzero centered k by geometric summation. Their absolute sum including zero is below \(2^{30}\). On nonzero multiples of any divisor g of M it is below \(2^{30}/g\). Rotation preserves each such set. A width-w word has constant coefficient within \(1/M\) of \(2^{-w}\), because only the all-ones representative is missing.

For a prescribed leaf sum over the choice of one nonzero frequency coordinate. With \(\eta=1/192\), use \(\gcd(h,T)^\eta\le\sum_{g\mid T,\,g\mid h}g^\eta\) there. The divisor sum \(\sum_{g\mid T}g^{-1+\eta}<2\), since its log is at most \(2^{29}/(29(2^{28}-1))<1/2\). For a leaf specifying b bits the difference from \(2^{-b}\) is bounded by
\[
 12/M+24\cdot 2^{360} T^{-1/192}.
\]
For sufficiently large T as above, the second term loses at least 216,271 bits in the exponent before the factors \(24\cdot2^{360}\). Even summing over \(2^{196608}\) possible leaves costs less than \(2^{-19000}\) in probability. Add the exceptional sign mass once to get the stated \(2^{-370}\) bound.

## Numerical checks

The replay exhausts the legal seeds on five small moduli. The first measured bit chooses the position of the second, and the second determines the last linear form. Each row shows the total variation of that four-bit distribution from 16 equiprobable words. The last column counts seeds with the required terminal zero.

| p | Legal seeds | Start 0 | Start \(\lfloor p/2\rfloor\) | Start \(p-5\) | Terminal zeros |
|---|---:|---:|---:|---:|---:|
| 11 | 456 | 0.10526 | 0.30044 | 0.30044 | 0 |
| 13 | 2,048 | 0.03906 | 0.28125 | 0.56250 | 2,048 |
| 17 | 32,768 | 0.01306 | 0.21094 | 0.62500 | 32,768 |
| 19 | 131,072 | 0.00618 | 0.10156 | 0.56250 | 131,072 |
| 23 | 2,007,888 | 0.00103 | 0.00534 | 0.00534 | 0 |

These small exponents are outside the theorem's range. They check the implementation, show the late signal and illustrate its dependence on position. At six prime powers all 68,992 favorable inputs gave the predicted bijections. In the opposite cells there were 37,643 repeated images. Of 2,720 full shift fibers, 2,204 cancelled exactly and 516 were stationary. At q = 167 the replay constructs a linear combination of depths 3,361 through 3,372 attaining derivative multiplicity 23 at zero. The test uses truncated polynomial arithmetic through degree 24. The replay took 0.31 CPU seconds in one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u principal_trace_windows.py
~~~
