# When can archived powers determine another power?

The December 16 snapshot contains 3,532 distinct Mersenne exponents across its PRP, cofactor PRP and Lucas–Lehmer reports. Grant full scalar powers modulo all 3,532 parents at every requested step, including parents with only Lucas–Lehmer reports. A single rule that reads this simultaneous state and returns the corresponding power of 3 for every step fails for any prime in the saved Proth pool. The proof also works when the rule uses the previous 46,478,464 states. It gives a restriction on uniform transfer. Computing at a single supplied exponent or using extra information tied to the step remains open.

## A period criterion

Let \(M_i=2^{p_i}-1\) with \(p_i\) odd, let \(\gcd(N,3)=1\), and set \(D=\operatorname{lcm}_i\operatorname{ord}_{M_i}(3)\). A function
\[
 F\big((3^e\bmod M_i)_i\big)=3^e\bmod N \qquad (e\ge0)
\]
exists exactly when \(\operatorname{ord}_N(3)\mid D\). The input tuple agrees at two exponents precisely when their difference is divisible by \(D\). Taking exponents 0 and \(D\) proves necessity. Divisibility makes the output well defined on each input, proving sufficiency. This criterion concerns existence of a function and gives no time bound for evaluating it.

## A divisor bound

For any \(p\ge5\) coprime to 6 and \(1<q\mid 2^p-1\),
\[
 7v_2(q-1)<2p.
\]
For a proper divisor \(q>1\), the same holds for \(q+1\). Indeed if \(q\equiv-1\bmod 2^s\), its complementary divisor is \(1\bmod 2^s\), for \(s\le p\). This argument needs the complementary divisor to exceed 1. The example \(p=11,\ q=89\) has \(7v_2(q-1)=2p-1\).

Write \(s=v_2(q-1)\), \(B=2^s\), \(q=Bu+1\) and \((2^p-1)/q=Bv-1\), with \(u,v\) positive. The product is at least \(B^2-1\), so \(p\ge2s\). Expanding it gives
\[
 2^{p-s}=Buv+v-u.
\]
Thus \(u\equiv v\bmod B\). Equality would imply \(2^{p-2s}=u^2\), impossible for odd \(p\). Put \(x=\min(u,v)\) and \(k=|u-v|/B\). Then
\[
 2^{p-2s}=x^2+Bkx\pm k,
\]
where the plus sign occurs when \(v>u\). The right side is at least \(B\) since \(x^2+k(Bx-1)\ge B\). Thus \(p\ge3s\).

Suppose \(7s\ge2p\) and put \(a=2^{p-3s}\), so \(a^2\le B\). The equation becomes
\[
 B(a-kx)=x^2\pm k.
\]
Both signs give \(kx\le a\). For the minus sign, \(kx\ge a+1\) would give \(Ba\ge1+(B-1)(a+1)>Ba\), since \(B>a\).

If \(a^2<B\), then \(a^2\le B/2\), so \(x^2+k\le a^2+a<B\) for \(s>1\). If \(a^2=B\) and \(x<a\), the same strict inequality follows from \((a-1)^2+a<B\). If \(a^2=B\) and \(x=a\), we must have \(k=1\), which contradicts \(B(a-kx)=x^2\pm k\). In every remaining case divisibility forces \(x^2\pm k=0\). Consequently \(k=x^2\) and \(a=x^3\), forcing \(3\mid p\). This proves the bound. The case \(s=1\) already satisfies it for \(p\ge5\).

## Applying the bound to actual squaring steps

On every odd prime power \(q^b\mid M_i\), a unit has order dividing \(q^{b-1}(q-1)\). Taking least common multiples over the prime powers and then the parents gives
\[
 v_2(D)\le S=\max_i\left\lfloor(2p_i-1)/7\right\rfloor=285{,}714{,}287.
\]
The calculation uses the largest \(p_i=1{,}000{,}000{,}007\). It also bounds the order valuation of every scalar unit of every parent, independently of reported test outcomes.

At step \(t\), consider a finite tuple of residues of the form \(a_i^{h_i2^t}\bmod M_i\) with arbitrary fixed integer bases and positive integer multipliers. On each prime power, unit coordinates have odd order by \(t=S\). Nonunit coordinates are zero by then, since \(b\le p_i<2^S\). Each odd-order coordinate cycles under squaring because 2 is invertible modulo its order. Thus the entire tuple has a common positive period \(P\) starting by \(S\). Every fixed window with lag at most \(t-S\) also agrees at \(t\) and \(t+P\).

Lucas–Lehmer trajectories can be added conditional on compositeness of their parents. Their state is the trace of \(\left(\begin{smallmatrix}4&-1\\1&0\end{smallmatrix}\right)^{2^t}\). Modulo a prime divisor \(q\), this determinant-one matrix has eigenvalues in \(\mathbf F_q^\times\) or a norm-one subgroup of \(\mathbf F_{q^2}^\times\). Their orders divide \(q-1\) or \(q+1\). A repeated eigenvalue contributes at most an extra odd factor \(q\) from a Jordan block. Lifting to \(q^b\) also adds only powers of \(q\), by the successive reduction kernels. Compositeness makes \(q\) proper, so the same bound \(S\) applies. All 1,072 archived LL rows have a visible nonzero hexadecimal digit, including 811 partially masked rows. Inferring compositeness here assumes the reported Lucas–Lehmer residues are accurate.

## Target sign in the simultaneous Proth test

The [saved pool](../../../common-power/pool.json) contains 8,697,880 survivors of the progression
\[
 N=1+2^m A(6j+1),\qquad A=5^{24},\quad m=332{,}192{,}752,\quad 0\le j<2^{27}.
\]
Write \(k=A(6j+1)\), and let \(H\) be any odd common multiple of the retained \(k\), as in the [pool construction](../../../common-power/pool.py). The residue class \(N\equiv5\bmod 12\) gives \((3/N)=-1\) for prime \(N\). Euler's criterion then gives \(v_2(\operatorname{ord}_N(3))=m>S\). Hence the period criterion already rules out uniform transfer for all exponents.

Even if restricted to the sequence of exponents \(H2^t\), the target is \(-1\) at \(t=m-1\), since \(H/k\) is odd, and \(+1\) at every later step. The source state and its entire window back to \(S\) agree at \(m-1\) and \(m-1+P\). A single function of this window cannot give the target sign at both steps. The maximum lag in this argument is \(m-1-S=46{,}478{,}464\). The argument applies to each prime member conditionally and makes no assertion that the pool contains one.

## Offline replay

[check.py](check.py) verifies the hashes of the three exports and the survivor bitmap, recounts the set bits and checks the parameter inequalities. It checks the minus bound on 54 divisors and the plus bound on 40 proper divisors for exponents through 43 coprime to 6. Direct enumeration of powers over joint periods agrees with the transfer criterion in 195 small cases. For small parents 31 and 2,047 it also checks scalar powers, a nonunit power and a Lucas trace with a common period of 60. Five of 18 small Proth candidates are prime and exhibit the predicted sign change at identical source windows. Run with Python 3 and no arguments to compare with [checks.json](checks.json).
