# What happens to the prime factors when we lift a grid mark?

All **1,612** marks at \(K=16\) lift to marks at \(K=332193776\). Each larger entry then has **100,000,292 digits**. Both entries of every lifted mark are composite, and all the original prime factors occurring to odd exponent stay the same. This can be checked with modular arithmetic on a few dozen bits.

The calculation also removes these inherited marks from the [paired grid parity rule](grid_parallel_sqjointgold.md). At this K, **2,095,540** disjoint groups each still contain an odd number of marks. Their prime factors satisfy a stronger class-number condition. The lower bound obtained here for the larger prime factor occurring to odd exponent is only **81,740,494** in value. The parity calculation gives no address for it. [Replay](grid_parallel_sqjointgoldlift.py)

## Descent to the first occurrence

Use \(K=j+1\), \(N=2^{K+2}\), \(n=8t+3,\ m=N-n\). A mark is

\[
 n=ph^2,\qquad m=qs^2,\qquad p\equiv3,\ q\equiv5\pmod 8,
 \qquad v_p(h),v_q(s)\ \text{even},
\]

with p,q prime and h,s positive odd integers. Call p and q the prime cores. In the ring of integers of discriminant \(-pq\), the ideal of
\(\alpha=(ph+s\sqrt{-pq})/2\) is \(P A^K\), where P lies over p and A is one of the two primes over 2. Indeed, the norm is \(p2^K\), and s odd precludes divisibility by 2. The class of P has order two. Its square is principal, and a generator of P would require \(x^2+pq y^2=4p\), impossible since \(q\ge5\).

Thus A has class order \(2d\) with \(d\mid K\) and \(K/d\) odd. Conversely \(P A^d\) is principal. A generator has the form \((ph_0+s_0\sqrt{-pq})/2\) by reduction of its norm equation modulo p. Its two numerator coordinates have the same parity. If both were even, writing the generator as \(a+b\sqrt{-pq}\), its even norm would force \(a,b\) to have the same parity. It would then be divisible by 2. Hence both numerator coordinates are odd. Signs and conjugation give a unique positive pair, since the only units are \(\pm1\). The same argument gives a unique positive pair at each odd multiple of d, prior to checking the valuations. Call the mark **full order** when \(d=K\).

## Lifting and parity

For a lift from d to rd with odd r, take \(\alpha^r/p^{(r-1)/2}\). Its ideal is \(P A^{rd}\). For \(Q=2^d\) use the trace polynomials

\[
 V_0=2,\quad V_1=X,\quad V_i=XV_{i-1}-Q V_{i-2},
 \qquad V_r(X,Q)=X F_r(X^2,Q).
\]

The complex number \(z=\alpha/\sqrt p\) has norm Q and trace \(\sqrt p\,h\). Using z and \(-iz\) gives the new multipliers
\[
 h'=|h F_r(n,Q)|,\qquad s'=|s F_r(m,Q)|.
\]
For \(e=(r-1)/2\), induction gives \(F_r(0,Q)=(-1)^e r Q^e\) and \(F_r(Y,Q)\equiv Y^e\bmod 2\). Therefore when \(\gcd(r,pq)=1\) both core valuations are unchanged in either direction. This condition matters. The original \(3+5\) lifts to \(27+5\) for \(r=3\) and \(3+125\) for \(r=5\), both losing the mark.

Each lift acts on t by \(t'=(n F_r(n,Q)^2-3)/8\). This preserves the exact power of two dividing differences of t. Indeed, at two odd arguments the difference quotient of \(n F_r(n,Q)^2\) is odd, since \(F_r\) is odd there and the difference of its squares supplies an extra factor of two. Consequently each output bit i equals the input bit i plus a Boolean function of lower bits. Lucas's binomial rule now shows, modulo two, that \(\binom{t'}{b}\) is \(\binom{t}{b}\) plus a linear combination of \(\binom{t}{c}\) with \(c<b\). In the product over the set bits of b, replacing any bit by its lower-bit correction decreases the highest changed bit. Thus lifting an entire collection preserves the first nonzero degree in its sum of \((1+u)^t\) over the binary field.

Write \(K=2^a L\) with L odd, and suppose every prime factor of L is 1 or 7 modulo eight. This ensures the coprimality condition for every lift. A mark with first occurrence d belongs to the lift from \(K/r\) precisely when \(r\mid K/d\), for odd \(r\mid K\). Summing over the squarefree divisors r of L cancels every inherited mark modulo two and retains every full-order mark. By the original parity rule the lift from \(K/r\) has first nonzero degree \(K/r-1\). Exactly one summand has the lowest degree. Hence

\[
 \sum_{t\ \mathrm{full\ order}}(1+u)^t
       \equiv u^b\pmod {u^{b+1}},\qquad
 b=K/\operatorname{rad}(L)-1,
\]

with \(\operatorname{rad}(1)=1\). In particular each group by the bitwise AND of t and b has odd parity, using the same submask inversion as the original rule.

## Removing individual inherited positions

When \(L\) is prime the only inherited marks come from \(d=2^a\). If d is small, we can remove their contribution even in the original groups indexed by \(t\mathbin{\&}(K-1)\). The new left entry satisfies
\[
 n'=V_r(n-2Q,Q^2)+2Q^r ,
\]
by taking the trace of \(z^{2r}\). We computed this modulo \(2^{B+3}\) with \(B=\operatorname{bitlength}(K-1)\). An independent check powered \(\beta=(n+\sqrt{-nm})/2\) directly using \(\beta^2=n\beta-nQ\) and recovered \(n'=\operatorname{Tr}(\beta^r)^2/n^r\) modulo the same power of two. For every inherited mark in the table, \(n'\ne p\) and \(N-n'\ne q\) already modulo that power. Hence each inherited entry has a nontrivial square multiplier. All inherited positions occupied distinct original groups in each test.

| K | Larger entry digits | Original groups | Inherited marks | Groups still odd | Lower bound \(M>\) |
|---:|---:|---:|---:|---:|---:|
| 332,193,776 | 100,000,292 | 2,097,152 | 1,612 | 2,095,540 | 81,740,493 |
| 335,542,271 | 101,008,289 | 33,554,432 | 1 | 33,554,431 | 82,531,637 |
| 402,636,799 | 121,205,755 | 67,108,864 | 1 | 67,108,863 | 98,324,771 |
| 536,870,879 | 161,614,239 | 134,217,728 | 1 | 134,217,727 | 129,638,827 |

For \(K=335542271\), the single inherited pair has cores 3 and 5 and group index 65,234,194. That group's remaining parity is even, which allows zero or more full-order marks.

## How large must one prime core be?

Write \(M=\max(p,q)\). For a full-order mark \(2K\mid h(-pq)\). The class number formula gives \(h(-pq)=\sqrt{pq}\,L(1,\chi_{-pq})/\pi\). The [elementary character sum bound](grid_parallel_sqjointsize.md#A-larger-lower-bound-for-p) applies with conductor \(pq\), taking the entire harmonic sum up to the cutoff since this conductor is odd. With \(U=\sqrt{pq}(1+\log(pq))\), a cutoff at \(\lceil U\rceil\) bounds the initial sum by \(1+\log(2U)\) and the tail by 2. Therefore
\[
 1\le \frac{M(3+\log(2M(1+2\log M)))}{2\pi K}.
\]
The last column uses interval arithmetic on this increasing function. Taking \(K=2^{332192840}\) instead makes the right side less than 0.024 at \(M=10^{100000000}\). Every mark then has a prime core above the prize threshold, but even the **exponent** of the grid size has over 100 million digits. This supplies neither a practical position nor a primality certificate.

## Limitation of local checks

Prescribing arbitrarily many low bits of t and testing the equation \(p h^2+q s^2=2^{K+2}\) modulo any finite list of integers still allows small cores as a local solution. Take \((p,q)=(3,5)\) for odd K and \((3,13)\) for even K. Both \(n/p\) and \(m/q\) are one modulo eight as 2-adic units and hence admit square roots to all binary precisions. At p set \(h=1\) and solve for the unit s, and at q set \(s=1\) and solve for the unit h. At 3 the required residue is one for either choice. At 5, \(2^{K+2}/3\) is a square for odd K, and at 13 the same holds for even K. At any other odd prime \(\ell\), the two sets of residues \(ph^2\) and \(2^{K+2}-qs^2\) each have \((\ell+1)/2\) elements and therefore intersect. The gradient cannot vanish at a solution because \(\ell\nmid 2^{K+2}\). All these solutions lift, and the Chinese remainder theorem combines them. Global descent imposes an extra restriction beyond these local checks.

The replay factors every tested entry for \(K=1,2,4,7,8,14,16,17\). It checks the original and full-order leading moments, verifies the inherited positions, counts reduced forms through \(K=8\), and tests the bit permutations to 10 bits for five lifts. At \(K=49\) it tests only the inherited images from \(K=7\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_sqjointgoldlift.py
~~~
