# One zero comparison for most screening stages

For 498 of the [502 stages](proth_eta_gates.md), one weighted prefix of a binomial expansion per batch suffices. The first four stages use 6, 3, 2 and 2 prefixes. Any prime input survives, and the probability that **any** of the 5,262,516 labels is retained past the stage containing its first factor is below \(4.354\cdot10^{-18}\). This probability is over the choice of weights for the fixed inputs. It includes repeated prime factors.

The result removes a full gcd from the classification step for individual inputs. The difficult operation is computing a modular prefix at an index as large as \(2^{67108864}\). A prefix contains exponentially many terms. A faster evaluation is needed for the time budget. [Replay](proth_eta_truncated.py) · [Earlier binomial criterion](proth_eta_binomial.md)

## Local reduction

Suppose the current inputs have passed trial division through \(2^a\), the new cutoff is \(Y=2^b\) with \(a<b<2a\), and \(P\) is their product. A batch of one uses \(P=n\). The [31-bit survivors](proth_eta_band31.md) are pairwise coprime. For an integer weight \(r\), compute
\[
 C(P,r,Y)=\sum_{i=1}^Y\binom Pi r^i
         =[x^Y]\frac{(1+rx)^P-1}{1-x}\pmod P .
\]
Keep \(n\) only if the residue is zero modulo \(n\) at every weight used. A prime factor \(p>Y\) of multiplicity \(e\) in \(P\) makes every term vanish modulo \(p^e\) by \(i\binom Pi=P\binom{P-1}{i-1}\). Every input with all prime factors above \(Y\) passes.

For \(p^e\parallel n\) with \(2^a<p\le Y\), the same multiplicity holds in the product. Put \(u=P/p^e,\ d=\lfloor Y/p\rfloor<p\). Only \(i=jp\) can contribute and each such term contains \(p^{e-1}\). After dividing by this power we get
\[
 \frac{C(P,r,Y)}{p^{e-1}}\equiv
 u\sum_{j=1}^d \frac1j\binom{P/p-1}{j-1}r^j\pmod p .
\]
Indeed \(P-1=(P/p-1)p+(p-1)\), so Lucas' theorem drops the low digit \(p-1\) in both arguments of \(\binom{P-1}{jp-1}\). Also \(r^p=r\bmod p\). The coefficient of \(r\) is \(u\ne0\bmod p\) even at repeated factors. Hence at most \(d\) field elements can cause a miss. For example, at \(P=49,Y=42\), the earlier weight \(-1\) misses the factor 7. The seven residues in order of weight \(0,\ldots,6\) are \(0,28,0,35,0,28,0\).

## Reusing the batch and the randomness

Draw \(s=\min(a,b-a+80)\) independent fair bits for a uniform weight in \([0,2^s)\). The possible weights are distinct modulo \(p\), so one probe misses with probability at most
\[
                    d/2^s < 2^{-\min(2a-b,80)} .
\]
Use \(\lceil 80/\min(2a-b,80)\rceil\) independent probes at this stage. With \(a=31\) initially, the first four endpoint pairs are \((31,48),(48,69),(69,94),(94,124)\). The gaps \(2a-b\) there are 14, 27, 44 and 64. Every subsequent gap is at least 90.

For each label with a factor in the search range, fix its smallest prime factor and its first crossing stage. Before that stage its residues are necessarily zero. One may keep the initial product \(P\) throughout, including labels already rejected. The proof for a factor of a current input uses only its own multiplicity and its size. Alternatively, when computing new products, bound the probability of a **first** mistake on the deterministic path of ideal survivors, with predetermined grouping. The same uniform samples may be reused across stages and batches. A union bound costs just \(5{,}262{,}516/2^{80}\) since each label has one first crossing.

The six independent random words need lengths 1,301,348, 94, 48, 31, 31 and 31 bits. Mask each to the stage length as required. The packed total takes 162,698 bytes. A path through every cutoff needs **511 prefix evaluations** if using a single batch.

To reuse the same first polynomial across stages, give the first word one additional bit and use it unmasked everywhere. The per-probe bound then becomes \(d/p+d/2^{1301349}\le2^{-(2a-b)}+2^{-81}\) by counting complete residue cycles. The other probes still give the required total guarantee. With \(P\) fixed the earlier prefixes vanish on each surviving input, so only the interval of added coefficients matters at the next cutoff.

## A logarithm and an ordinary binomial

There is a second representation. Let \(L_Y(r)=\sum_{i=1}^Y r^i/i\). If **all** primes of \(P\) exceed \(2^a\), then
\[
                -C(P^2,-r,Y)\equiv P^2 L_Y(r)\pmod {P^2}.
\]
For \(p^e\parallel P\) every \(P^2/i\) is divisible by \(p^{2e-1}\) in the local ring, since \(i<p^2\). Expand the binomial using \((-1)^{i-1}\binom{P^2}{i}=(P^2/i)\prod_{j<i}(1-P^2/j)\). Products of two such fractions vanish modulo \(p^{2e}\), giving the formula. For a frozen product the same argument works locally at the active label's primes.

This amounts to testing whether the reduced denominator of \(L_Y(r)\) shares a prime with the input. Such a denominator can only contain primes through \(Y\). At \(r=1\) the sum on the left collapses by the alternating binomial identity to
\[
                   1-(-1)^Y\binom{P^2-1}{Y}.
\]
A miss for this fixed weight can occur precisely when the harmonic number \(H_d\) vanishes modulo the tested prime \(p\), since \(pH_Y=H_d\bmod p\). The [shorter stages](proth_eta_harmonic.md) control this exception.

## Another single-coefficient test

For \(1\le x\le Y/2\) and \(1\le v\le 2^s\), use the integer \(\binom{vP+x}{2x}\) modulo \(P\), again testing for zero. Every rough label passes. At a prime \(2^a<p\le Y\), write \(x=lp+t\) with \(0\le t<p\). In the numerator interval \((vP-x,vP+x]\) there are \(2l\) multiples of \(p\) when \(t=0\) and \(2l+1\) otherwise. The denominator \((2x)!\) contains \(2l+[2t>p]\). Thus detection requires \(t=0\) or \(2t>p\).

For such an \(x\), when \(e\ge2\), only \(vP\) can be a multiple of \(p^2\) in the interval, so the binomial valuation is exactly \(e-1\). For \(e=1\) another multiple of \(p^2\) can spoil detection. Each nonzero offset divisible by \(p\) excludes at most one \(v\) because \(vP/p\bmod p\) takes distinct residues. There are at most \(\lfloor 2x/p\rfloor\) such offsets. The failure probability on a qualifying \(x\) is therefore at most \(2^{-14}\) on this schedule.

Use \(x=Y/2\) for \(p>Y/2\), where the only numerator multiple is \(vP\). For \(p\le Y/2\) at least a third of uniform integers \(x\in[1,Y/2]\) qualify. Each full period has \((p+1)/2\) successes, and the next period begins with only \((p-1)/2\) failures. With fresh independent \(x,v\), 137 draws suffice for error below \(2^{-80}\) per label. This alternative uses many more probes and still needs large-index modular binomials.

## Checks and remaining cost

Direct evaluation agreed with 1,341 local reductions including 894 at repeated powers. Both a changing product and a frozen one gave the correct survivors on three small stages. The squared-modulus identity passed 288 comparisons and the centered binomial passed 5,016 checks.

For all **178,659** previously verified records \((t,p)\) in the [31-bit archive](proth_eta_band31.md), use \(P=n_t,\ Y=2^{32},\ r=104729\). The calculation with the **known** prime \(p\) predicted a nonzero residue in every case. Two formulas using \(P\bmod p^2\) agreed. The SHA-256 of little-endian 32-bit \((p,C\bmod p)\) pairs is 99cfc7c71d03a95c58f32a9bee8222926c5497ad1347925d1a492c4648da37eb. This control uses the archived factors as inputs. The open computation has to produce the modular prefix from the candidate alone.

At the first real cutoff even a single direct prefix has \(2^{48}=281{,}474{,}976{,}710{,}656\) terms. Dividing the coefficient recurrence by the next index modulo the candidate becomes undefined exactly where that index shares a factor. The sum therefore needs a different evaluation algorithm.

~~~sh
rtk proxy nice -n 19 python3 -B proth_eta_truncated.py
~~~
