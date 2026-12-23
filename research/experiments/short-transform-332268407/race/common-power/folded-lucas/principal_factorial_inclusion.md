# A limit on factorial cancellation in the shared prime count

A central binomial coefficient lets us use squared denominators for every prime label in the [shared factorial formula](principal_factorial_batch.md). It also leaves unwanted fractions on composites. **No finite sum of balanced factorial ratios at integer multiples of the shared index can repair this uniformly**, even with arbitrary rational coefficients and fixed integer shifts.

Here uniformity means an identity on the arithmetic progression preserving the current sieve and base decisions. The proof does not cover an algorithm specific to the one input, a procedure computing only the rounded bits, or arbitrary algorithms for prime counting. [Checks](principal_factorial_inclusion.py)

## A cancellation that works at every prime label

Keep \(S=BW,\ n_h=1+Bh,\ R_h=W/h\). For \(p=n_h\) prime with \(p>2W\), put
\[
 C=\binom{2S}{S}.
\]
The p-valuations of \(S!\) and \((2S)!\) are \(R_h-1\) and \(2R_h-1\). Removing those powers of p leaves both units equal to \(-1\bmod p\), by Wilson's theorem. Thus \(C/p\equiv-1\bmod p\) and \(C/p^2+1/p\) is integral. This suggests \(C\sum_h c_h/n_h^2\).

For \(W=2,\ B=56,\ h=1\) the input is \(57=3\cdot19\). At \(q=19\), the valuation of C is \(\lfloor224/19\rfloor-2\lfloor112/19\rfloor=1\), since \(q^2>224\). The term \(C/57^2\) retains a factor of 19 in its denominator. The other label, 113, cannot cancel it.

## Scope of the uniform identity

Write \(B_0\) for the actual multiplier, \(T=2^{20}\) and
\[
 L=2^{330681884}\prod_{3\le r\le2T,\ r\ {\rm prime}}r.
\]
Take \(B=B_0+Lz\) for positive integers z. This fixes every residue used in the sieve and base checks. Let H be any nonempty set of survivors and use nonzero fixed integer weights \(c_h\). The test is whether
\[
 Y(B)+\sum_{h\in H:\, n_h\ {\rm prime}} c_h/n_h \ \in\mathbb Z
 \tag{1}
\]
for all sufficiently large z. Allow any fixed finite sum
\[
 Y(B)=\sum_a F_a(B)\prod_{k\ge1}((kS)!)^{a_k}
\]
with finitely supported integer vectors a and rational functions \(F_a\) over the rationals. Shifted factorials \((kS+e)!\) for fixed integer e reduce to this form by moving finitely many linear factors into \(F_a\). Combine equal profiles and remove zero coefficients. Write
\[
 D_a=\sum_k k a_k,\qquad A_a=\sum_k a_k.
\]
A balanced profile has \(D_a=0\). The central binomial is one example.

For fixed \(h\in H\), set \(r_a=\operatorname{ord}_{B=-1/h}F_a(B)\) and \(F_a=n_h^{r_a}f_a\), with \(f_a(-1/h)\) finite and nonzero. Since \(n_h(B_0)\) is coprime to \(hL\), Dirichlet's theorem supplies infinitely many prime values p of \(n_h\) in this progression. At all sufficiently large such p the a-term has valuation
\[
 r_a + D_a R_h - A_a.
 \tag{2}
\]
No other label shares p, as a shared prime would divide the difference of the two multipliers h. Thus (1) requires the sum Y to have valuation exactly \(-1\).

## Composite labels distinguish the slopes

For every integer \(t\ge1\) put \(j=1+Lt\). Then j is odd and coprime to \(hL\), since the prime factors of h divide L. The class \(q\equiv n_h(B_0) j^{-1}\bmod hL\) contains infinitely many primes. Each sufficiently large q gives \(B=(jq-1)/h\) in the same progression and a composite \(n_h=jq\). No other label shares q, so (1) forces Y to be integral at q.

Put \(u=kR_h\). For fixed j and large q, \(kS=ujq-u<q^2\). Directly counting multiples gives
\[
 v_q((kS)!)=uj-1,\qquad
 \frac{(kS)!}{q^{uj-1}}
 \equiv -\frac{(uj-1)!}{(u-1)!}\pmod q .
\]
The unit formula follows from \(uj-1\) complete blocks and \((q-u)!\equiv(-1)^u/(u-1)!\pmod q\). The oddness of j fixes the sign. The a-term now has valuation
\[
 v_a(j)=r_a+jD_aR_h-A_a
\]
and its leading unit equals the following rational number modulo q,
\[
 (-1)^{A_a}j^{r_a} f_a(-1/h)\ H_a(t),\qquad
 H_a(t)=\prod_k\left(\frac{(u j-1)!}{(u-1)!}\right)^{a_k}.
\]

For all sufficiently large t, the profiles attaining the smallest \(v_a(j)\) form one fixed set, by comparing slopes and then intercepts. If that minimum is negative, integrality at q forces the sum of their leading units to vanish modulo infinitely many q for each such t. The rational sum must then be exactly zero for all sufficiently large t.

### Why the leading units cannot cancel

The sequences \(H_a(t)\) for distinct profiles are linearly independent over rational functions of t, with equalities understood on all sufficiently large integer t. Write \(G_a(t)=H_a(t+1)/H_a(t)\). These are rational functions, each assembled from factors
\[
 uj+i=u(1+Lt)+i,\qquad 0\le i<uL .
\]
All roots and poles lie in the single interval \((-1-1/L,-1/L]\). For distinct profiles take the largest u whose multiplicities differ. The root at \(-1/L-1/(uL)\) comes from \(i=1\) and occurs in their quotient with nonzero multiplicity, since smaller u cannot supply it. No other point of the interval differs from this root by a nonzero integer.

For any nonzero rational g the orders of \(g(t)/g(t+1)\) sum to zero along every integer-translation orbit. Therefore \(G_a/G_b\) cannot have this form for distinct profiles. A shortest eventual linear relation among the H's would contradict that fact. Normalize its first coefficient to one, shift by one, divide by the first shift ratio and subtract the original relation. Minimality forces each remaining coefficient to vanish identically, making each ratio of shift ratios precisely \(g(t)/g(t+1)\). A one-term relation is impossible since all H's are nonzero.

## Consequences at the actual cutoff

The minimum composite valuation must be nonnegative for all large t. Consequently every \(D_a\) is nonnegative and each balanced term satisfies \(r_a-A_a\ge0\). By (2), all balanced terms are integral at each surviving prime position for sufficiently large p. Thus any selector satisfying (1) needs a positive-slope term.

Label \(h=1\) survives the actual sieve. If \(1\in H\), at least one positive-slope term must have \(r_a+D_aW-A_a\le-1\). Writing \(F_a=P_a/Q_a\) in lowest terms gives
\[
 \deg Q_a+\sum_k |a_k|\ge W+1=70936013046169336050681696001 .
\]
This applies to the normalized form after shifting factorials and combining profiles.

For a **single** profile, (2) equals \(-1\) for every h, so \(r_a=A_a-1-D_aW/h\). For each complementary pair \(h,W/h\) below and above \(\sqrt W\), the sum of the two absolute orders is at least \(W/h-h\). Distinct labels correspond to distinct rational roots. The replay checks 98 disjoint pairs with \(h\le128\) that both survive the actual sieve through \(2^{21}\). For a single profile covering these pairs,
\[
 \deg P_a+\deg Q_a\ge317307169527861116707928827428>2^{98}.
\]
This measures degree and multiplicity. Exponentiation can represent very high degrees succinctly, so these inequalities alone give no general lower bound on runtime.

### A single product at arbitrary affine arguments

For one product \(\prod_i(d_iB+e_i)!^{a_i}\), \(d_i>0\), the same slope obstruction holds without requiring \(W\mid d_i\). Take \(j=1+hLt\) above. At a large prime label the i-th factorial has valuation \(\lfloor d_i/h+(e_i-d_i/h)/p\rfloor\). At the large composite divisor q the corresponding floor uses \(jd_i/h+(e_i-d_i/h)/q\). The difference is exactly \((j-1)d_i/h\) since the small shifts have the same sign and \(h\mid j-1\). The rational prefactor has the same valuation in both cases. To rise from \(-1\) to a nonnegative value requires \(\sum_i a_i d_i>0\).

## Checks

The replay compared 26 prime and composite pairs across five profiles each using exact factorials, including arbitrary shifted arguments. All 52 balanced cases retained the composite pole. The central binomial corrected every prime and retained an unwanted denominator at each paired composite. A six-by-six table of balanced leading units had full rank over the rationals. Two ways of computing the actual B residues agreed at every trial prime. The complete replay used 0.84 user CPU seconds and peaked near 82 MB on a low-priority process.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_factorial_inclusion.py
~~~
