# How few coefficients suffice to reject composites?

A short circuit for a nonzero multiple of all primes up to \(Y\) would let a gcd flag every input with a factor in that range. For a chain of repeated squarings with \(M\) distinct integer roots, **only the last \(k-j\) steps matter whenever \(M\ge Y+2^j\)**. For a completely split chain with a nonzero final constant, that constant alone suffices through \(Y=2^{k-1}\).

There is also a size obstruction even if the chain is arbitrarily long and only partially split. To obtain more than \(2^{48}\) distinct integer roots, one coefficient must occupy **over 3.23 petabytes** if written out. A modular circuit could avoid writing it out. The [circuit budget](proth_eta_chain_budget.md) tests that option. An actual construction of the required chain remains open.

[Integer checks](proth_eta_chain.py) · [Staged screening](proth_eta_stages.md) · [Handling extraneous factors](proth_eta_random_start.md)

## Setup and the size obstruction

Write \(f_i(x)=x^2-c_i\) for arbitrary integers \(c_i\), \(F_0(x)=x\), \(F_i=f_i\circ F_{i-1}\), \(1\le i\le k\). Let \(M\) count the **distinct** integer roots of \(F_k\). Every such root has the same parity since \(F_k(x)\equiv x-\sum c_i\bmod 2\).

Choose **any** \(D=2^j<M\). For \(D+1\) distinct integer roots \(r_0<\cdots<r_D\), write \(U=\max_i |F_j(r_i)|\). Lagrange interpolation of the monic degree-\(D\) polynomial gives
\[
 1=\sum_i\frac{F_j(r_i)}{\prod_{h\ne i}(r_i-r_h)}
 \le \frac{U}{2^D}\sum_i\frac1{i!(D-i)!}=\frac{U}{D!}.
\]
Each spacing is at least twice the index difference. Thus \(U\ge D!\). If all later \(|c_i|<U(U-1)\), the orbit at the maximizing root increases strictly in absolute value from \(U\) onward, contradicting the final zero. Therefore
\[
                  \max_{j<i\le k}|c_i|\ \ge\ D!(D!-1).
\]
For \(D=2^b,\ b\ge 3\), this exceeds \(2^{(2b-4)2^b}\) by the integral lower bound on \(\log(D!)\). At \(b=48\) this is over 25,895,697,857,380,352 bits. No assumption on the number of missing or repeated roots enters this argument.

## A short suffix when many branches are missing

Define \(Q_i=f_k\circ\cdots\circ f_{i+1}\) for \(0\le i<k\). Let \(E_i\) be its **lowest nonzero coefficient**, including the constant term if nonzero. For every nonzero integer root \(x\) of \(Q_i\), the pair \(\pm x\) gives \(x^2\mid E_i\). More generally the product of all distinct nonzero integer roots divides \(E_i\), by monic division after removing any power of the variable.

Let \(A_i\) be the set of \(F_i(r)\) over integer roots \(r\). For a prime \(p\) put \(d_i=|A_i|-|A_i\bmod p|\). Then
\[
                       d_i\le 2d_{i+1}+1 .
\]
Indeed group the parents \(y\in A_{i+1}\) by residue. A group of \(h\) parents has at most \(2h\) children, mapping to at most two distinct residues. Two residues cost at most \(2h-2\) in the difference. With only one child residue, the same bound holds if every parent has only one child and \(h\ge2\). More generally for odd \(p\), a single **nonzero** child residue precludes any pair of distinct opposite children, so the cost is at most \(h-1\). Only the zero residue can cost \(2h-1\), in just one group. Different groups have disjoint child residues. For \(p=2\) all images have the same parity at each level and the inequality follows from \(|A_i|\le2|A_{i+1}|\).

If \(M\ge p+2^j\), then \(d_0\ge2^j\) and hence \(d_j>0\). Follow two distinct congruent values from \(A_j\) until their first merger as integers. Immediately before it, at some \(i\ge j\), they are opposite nonzero integers. For odd \(p\) both are divisible by \(p\), so \(p^2\mid E_i\). At 2 all values from level 1 onward agree modulo 4, so any such merger after level 0 has even children. If \(j=0\), the required \(M\ge3\) assures at least one later merger. This proves
\[
        \prod_{p\le M-2^j}p^2\ \mid\ \prod_{i=j}^{k-1} E_i
        \qquad\text{(left product over primes)}.
\]
For example, \(k=b+5\) and \(M\ge2^{b+1}\) need just five tails to cover \(2^b\), even if only a sixteenth of the maximum number of distinct roots is present.

For a tail, start with constant \(z=0\) and first positive-degree coefficient \(a=1\). At each step replace \(a\) by \(2za\) if \(z\ne0\), or \(a^2\) if \(z=0\), then set \(z\leftarrow z^2-c\). Return \(z\) if nonzero and \(a\) otherwise. The branch decisions concern exact integer zeros. Given those decisions as part of the construction, the arithmetic works modulo any candidate. For simple roots throughout, all the tail constants are nonzero and it suffices to track \(z\). Indeed a zero tail constant would make the preimages of zero under the prefix repeated roots over the complex numbers. With \(t=k-j\), direct evaluation uses \(t(t+1)/2\) square-and-subtract steps plus any lead tracking and combining. Generating the coefficients has its own cost.

## Factorial divisibility even with repeated roots

For \(M\ge1\) the nonzero integer \(E=\prod_{i=0}^{k-1}E_i\) satisfies
\[
       ((M-1)!)^2\mid E,\qquad
       (M!)^2\mid E\quad\text{if \(M\) is even and \(M\ge6\)} .
\]
For an odd prime \(p<M\), select \(u=\lceil M/p\rceil\) roots in a single residue class. Follow their sets of distinct images until only one remains. At least \(L=\lceil\log_2 u\rceil\) steps contain a merger. If the images agree modulo \(p^d\), they continue to do so at any subsequent step. At a merger there is an opposite pair, so all images are multiples of \(p^d\) and their squares agree modulo \(p^{2d}\). Start with \(d=1\).

At the first merger the \(u\) images are still distinct. All are divisible by \(p\), and the nonzero integer roots of the corresponding tail occur in pairs. Thus the first contribution to \(v_p(E)\) is at least \(2\lceil(u-1)/2\rceil\). Each subsequent merger number \(h\) contributes at least \(2^h\) from its opposite pair. Consequently
\[
 v_p(E)\ge2\lceil(u-1)/2\rceil+2^{L+1}-4\ge3u-4
 \ge2v_p((M-1)!).
\]
For the middle inequality use \(2^L\ge u\) for even \(u\) and \(2^L\ge u+1\) for odd \(u>1\). The last follows from \(v_p((M-1)!)=u-1+v_p((u-1)!)\) and Legendre's formula.

For even \(M\), an odd \(p\mid M\) has even \(u=M/p\). If a class contains \(u+1\) roots, apply the same argument with \(u+1\), using \(2^L\ge u+2\), to get at least \(3u\ge2v_p(M!)\). Otherwise every class contains exactly \(u\) roots. Choose a nonzero class, whose first merger must occur after level zero. The zero class supplies \(u\) extra factors of \(p\) in \(E_0\), since by symmetry an even root count excludes the root 0. This pays \(2v_p(M)=2+2v_p(u)\le u\).

At 2 begin with all \(M\) roots of the same parity. At a merger with common precision \(2^d\), the opposite pair forces divisibility by \(2^{d-1}\) throughout the set. All sums and differences of two images are divisible by \(2^d\), so precision doubles in the exponent. With \(r=\lceil\log_2 M\rceil\) the first \(r\) mergers give at least
\[
        \sum_{h=1}^r(2^h-2)=2(2^r-1-r)=2v_2((2^r-1)!).
\]
This covers \(M!\) squared except possibly at \(M=2^r\). There, if all roots are even, the first contribution can be increased from zero to \(M\) by the root product, paying \(2r\). If all are odd their squares agree modulo 8, so the remaining mergers give at least \(3\cdot2^r-2r-4\), enough for \(2v_2(M!)\) when \(r\ge3\). For \(M=4\) the chain \((5,16)\) gives \(E=-144\), and \(x^2-1\) shows the other small exception.

## Stronger coefficients for a nearly split chain

Here let \(\Delta\) count the **noninteger roots with multiplicity** among all \(2^k\) complex roots. For odd \(p\), put \(s=\lceil\log_2(p+\Delta)\rceil\). Then
\[
          v_p(c_j)\ge 2^{j-s}\qquad (s<j\le k),
\]
where a zero coefficient satisfies every divisibility. In particular \(c_k\) alone covers all odd primes through \(2^{k-1}-\Delta\) when nonzero.

To see this, let \(b_i=|A_i\bmod p|\) and let \(e_i\) count parents in \(A_{i+1}\) with just one nonzero child and no opposite child in \(A_i\). Each missing sibling accounts for a disjoint subtree of \(2^i\) missing leaves with multiplicities. Thus \(\sum_i 2^i e_i\le\Delta\). For every parent residue represented by an opposite pair, two child residues occur, with a loss of one possible at zero. Any other lost branch costs at least one missing sibling. Therefore
\[
 b_i\ge2b_{i+1}-1-e_i,\qquad
 p\ge b_0\ge 1+2^s(b_s-1)-\Delta .
\]
When \(s<k\) this forces \(b_s=1\). At each \(i\ge s\) below \(k\), \(2^i>\Delta\) implies \(e_i=0\), so a common residue must be zero by symmetry. Starting at \(i=s\), if all images are divisible by \(p^d\) then the next ones agree modulo \(p^{2d}\), and symmetry at the next layer forces that common residue to be zero. The last layer is \(\{0\}\). Now \(c_{i+1}=x^2-f_{i+1}(x)\) gives the bound.

For full splitting \(\Delta=0\). At 2, starting with common parity, all \(A_i\) agree modulo \(2^{2^i}\) by the same sum-and-difference argument, since zero or an opposite pair occurs at every layer. Thus \(2^{2^i-1}\) divides each image below the final layer and \(v_2(c_j)\ge2^j-2\). For odd \(p\le 2^{j-1}\), \(2^s\le2(p-1)\) and \(v_p((2^{j-1})!)<2^{j-1}/(p-1)\). Combining gives
\[
                         (2^{j-1})!\mid c_j .
\]
The comparison point is Shawn Walker's Corollary 2.1 for prime divisibility of fully split chains and Lemma 3.1 for the higher valuations at \(p\equiv3\bmod4\). The argument here covers both odd residue classes and a quantified deficit. Priority for these extensions has not been established. [Coefficient growth in square chains, pp. 3–7](https://arxiv.org/pdf/1902.11164)

## Offline controls

The replay compares forward root tests with inverse trees on 23,405 chains of lengths 1 through 5. Including additional planted cases, it checks 2,803 chains with roots, 1,780 with repetitions, 2,763 with missing leaves and 40 with full splitting. It checks 531 tail coefficients by independent polynomial expansion. The full chain \((65,1696,1440^2)\) has roots \(\pm3,\pm7,\pm9,\pm11\). Adding a new branch provides partially split tests with at least ten distinct integer roots. These controls check the identities at small sizes.

~~~sh
rtk proxy nice -n 19 python3 -B proth_eta_chain.py
~~~
