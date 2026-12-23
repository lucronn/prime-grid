# Which high path totals can change the answer?

Use the [prefix notation](proof.md), \(B=2^{332192808}=2^m\),
\(A=m/4+7\), \(u\) odd in \(0<u<2^{28}\). Write
\(F_A(q)=\Delta(q)\sum_{a=1}^A\Delta(q)^{4^a}\) and
\(F_A(n)=[q^n]F_A(q)\), with zero at nonpositive indices.
The high shifts removed before splitting the paths contribute
\([u\text{ is a square}]\) once, outside the calculations below.
All sums of bits are over \(\mathbf F_2\).

## Indexing a total by changes in its binary digits

For the total \(r\) of all the Catalan choices, set
\(g=r\mathbin{\rm XOR}\lfloor r/2\rfloor\) and \(v=\lfloor g/2^{m-2}\rfloor\).
The Gray code \(r\mapsto g\) is a bijection because one recovers each
bit by summing the bits of \(g\) from that position upwards. In particular
the highest nonzero bit stays at the same index.

Let \(S=\{i\ge1:g_{i-1}=1\}\), with digit zero the low bit. The
[merged series](../tower-rank/merged.md) satisfy
\[
 t^{-r}H_r(t^2)=\prod_{i\in S} t^{2^i-1}Y_i(t)^2.
\]
Indeed \(1+h_j=Y_j/Y_{j+1}\) and \(h_j=t^{2^{j+1}-1}Y_jY_{j+1}\).
A run of ones from digit \(\ell\) to digit \(j\) in \(r\) contributes
\(h_j\prod_{d=\ell}^{j-1}(1+h_d)=
 t^{2^{j+1}-1}Y_\ell Y_{j+1}\) in \(H_r(t)\).
Squaring and shifting by minus the value of the run gives the two
endpoints in the formula. An endpoint at zero has factor 1.
Summing freely over all Gray digits below position \(k\) gives
\(\prod_{i=1}^k(1+t^{2^i-1}Y_i^2)=Y_k\) by the tower recurrence.

## All weights in the highest relevant block

For any \(0\le s\le27\), put \(T=2^s\) and write \(u=bT+\ell\), \(0\le\ell<T\).
If \(b>0\), define \(D_s(u)\) as the contribution of **every** total
with \(v\ge bT\) to the original coefficient at \(u\). If \(b=0\) set
\(D_s=0\) by convention so the correction always excludes \(v=0\).
With \(p=\operatorname{popcount}(b)\), one has for \(b>0\)
\[
 \boxed{D_s(u)=\bigoplus_{j\subseteq 2p+1}
                 F_A(B\ell+2p+1-2j)}. \tag{1}
\]
Here subset means every set bit of \(j\) occurs in the other integer.
In particular, the result depends on the high digits of \(u\) only
through their number of ones.

To see this, first take \(\lfloor v/T\rfloor=b\) and set \(k=m-2+s\).
Summing over all the lower Gray digits and squaring for \(V_\infty\)
gives \(t^{BbT-2p}V_k\prod_{j:b_j=1} V_{k+j+1}^2\). After multiplication
by the low shifts and substitution \(t=\Delta(q)\), the contribution is
the coefficient of \(q^{Bu}\) in
\[
 \Delta(q)^{BbT}\,F_A(q)\, X_{k,1}^{-1}
                    \prod_{j:b_j=1} X_{k+j+1,1}^{-2}.
\]
The next block has order \(B(b+1)T+4-2\operatorname{popcount}(b+1)>Bu\).
This order increases strictly with the block index, so all higher
blocks vanish here. Since \(X_{k,1}=q/(1+q)^2+O(q^{BT-1})\), its inverse
is \(q^{-1}+q\) up to relative order \(BT-2\). The other inverse
factors have greater relative precision. By Frobenius the delta power
is \(q^{BbT}\) up to relative order at least \(8BT\). After removing
\(q^{BbT}\), the first possible absolute error is at degree
\(BT-2+5-(2p+1)=BT-2p+2>B\ell\). Expanding
\((q^{-1}+q)^{2p+1}\) by Lucas' theorem now gives (1).

Different \(s\) give nested groups when \(b>0\). Differences of
successive groups isolate bands of totals. Each high group is disjoint
from the \(r<2^{24}\) prefix. Taking the whole group for every \(u\)
selects a different threshold at each coefficient.

## Two extremes of the formula

For \(s=0\), \(v=u\) is the last possible group. The output depends
only on \(p=\operatorname{popcount}(u)\). Equation (1) uses only the
norms through \(2p+1\le57\) and equals
\([z^{2p+1}]F(Q(z))\) in the [Lucas coordinate](../lucas-coordinate/proof.md).
The nonzero weights are
\(2,3,5,8,10,12,14,15,17,19,21,22,24,25,26,27\).
For example \(u=134218303\) has eight set bits and \(1+Bu\) survives
all 6,542 primes through 65,536. Here \(D_0=1\) and every contributing
total satisfies \(r\ge2^{332192833}\). Other terms can cancel this bit.

For \(s=27\) and \(u=2^{27}+\ell\) the entire upper half of the
\(v\) range gives
\[
 D_{27}(u)=F(B\ell+1)+[\ell\text{ is a square}]+F(B\ell-3).
\]
These are the only offsets equal to 1 modulo 4. The first offset
uses the high-shift correction of the prefix proof. The second is
5 modulo 8, so every representation has \(v_2(y)=1\).
A prime \(q\not\equiv5\bmod 8\) dividing \(B\ell-3\) exactly once
forces its parity to zero. Indeed a hit would require \((B\ell-3)/q\)
to be an odd square by the [divisor criterion](../tower.md).

## What a correction from these groups can recover

The [record](blocks.json) uses the independently checked
[zero mask](../raw-mask/result.json). An independent [divisor transform](prime_zeta.cpp)
propagated the saved kernel one prime at a time and matched the SHA-256
hash of all 134,217,728 corrected prefix bits. Complementing the kernel
on all odd arguments adds the odd-square term since it adds the parity
of the divisor count.

* The prefix alone gives a one on 58,304,882 of the 116,616,004 proven
  zeros. Adding \(D_0\) gives 58,318,719 ones there.
* Trial witnesses through 65,536 force both untruncated offsets in
  \(D_{27}\) to zero at 44,534,642 positions. Among those positions
  38,701,666 targets are themselves proven zeros. Adding \(D_{27}\)
  to the prefix still gives 19,351,114 ones on that intersection.
* Pair \(u_1=2^{26}+\ell\) with \(u_2=2^{27}+\ell\) for odd
  \(0<\ell<2^{26}\). Every \(D_s\) with \(s\le26\) agrees on the two
  inputs by (1), since the low digits and the high popcounts agree.
  Both targets are proven zeros for 25,239,235 pairs. In 12,519,554
  of those pairs the prefix bits differ. For **8,227,739 disjoint pairs**
  the two offset parities in the upper-half formula are also proven
  zero and \(\ell\) is nonsquare. Thus \(D_{27}=0\) at both targets too.
  Any single function of the 28 group bits used as an XOR correction
  to the prefix leaves at least one error in each of those pairs.

The first example has \(\ell=5\). In order, \(5B+1,5B-3,Bu_1+1,Bu_2+1\)
have residues \(6,1376,15,14\) modulo \(3^2,43^2,5^2,7^2\) respectively.
Each listed prime divides exactly once and has the wrong class modulo 8.
The two prefix bits are 0 and 1.

The bound concerns reconstructing the entire vector with this restricted
correction. The sieve already supplies the answers at the paired zeros.
These controls leave the predictive value on unsolved positions open.
In particular they give no runtime for extracting the first hits.

## Replay

The [edge checks](edges.py) compare 2,972 terms with integer ballot
recursions and test 62 last groups. The [block checks](blocks.py) compare
789 groups, including three shift cutoffs, with the merged coefficient
arrays after triangular substitution. They then reproduce the full
mask counts and check the stored hashes.

~~~sh
nice -n 19 python3 -B edges.py
nice -n 19 python3 -B blocks.py
~~~
