# A 64-bit fractional quantity for every stage

One exact bit of a scaled binomial residue tells whether **any** member of a group has a factor in the next interval. Approximating a related fractional part to absolute error \(2^{-64}\) also works. It lets a search split each affected group using one additional query per internal node. The entire [34-bit selection](proth_eta_band34.md) needs at most **117,232,174 such queries** to reach the square root, regardless of how many candidates are prime or where the factors occur.

The [replay](proth_eta_fraction_bit.py) recovered all 463,838 exclusions from the previous interval in 2,508,953 simulated fractional queries, using recorded factors to supply the answers. Computing the fractional part efficiently from a group of candidates alone is open. The 64 bits measure the required output precision.

## A positive sum with no cancellation

For a group of at most \(s\) eligible labels put \(B=332192835s\), so its product has fewer than \(B+1\) bits. Assume all labels lack prime factors up to \(2^a\). Take \(Y=2^{a+d}\), \(1\le d\le26,\ 2^d\le a\). Define
\[
 J=2^d-1,\quad L=\operatorname{lcm}(1,\ldots,J),\qquad
 D=d+1,\quad U=4^J.
\]
For \(d=1\) use \(L=D=U=1\). We have \(H_j\le D\) for \(1\le j\le J\) by grouping the harmonic series into dyadic intervals. The [elementary lcm bound](proth_eta_harmonic.md) gives \(L\le U\). Require \(a2^a\ge4BDU\) and use the same multiplier for the group and its subsets
\[
 S=L\left\lfloor\frac{a2^a}{4BDL}\right\rfloor,\qquad
 \frac{a2^a}{8BD}\le S\le\frac{a2^a}{4BD}.
\]
For \(P\) the product of a nonempty subset let \(C=\binom{P^2-1}{Y}\). The fractional part is
\[
 x(P)=\left\{-\frac{S(C-1)}{P^2}\right\}
     = S\!\!\sum_{\substack{p\mid P,\ p\ {\rm prime}\\2^a<p\le Y}}
       \frac{H_{\lfloor Y/p\rfloor}}{p}.
\]
To see this, use the [harmonic projection](proth_eta_reconstruct.md). The residue of \(H_j\) modulo \(p\) becomes the ordinary integer \(SH_j\) modulo \(p\) after scaling because \(L\) clears its denominator. The right side is nonnegative. At most \(B/a\) distinct primes occur, so the sum including the multiplier is at most \(S(B/a)D/2^a\le1/4\). Thus the equality holds over the reals. A repeated prime contributes exactly once. The empty subset gets value zero.

The indicator of any new factor is the parity of \(\lfloor 2S(C-1)/P^2\rfloor\). Equivalently it is the **lowest bit** of the least nonnegative residue of \(2S(C-1)\bmod P^2\). Indeed if \(x>0\), the fractional part of \(2S(C-1)/P^2\) is \(1-2x\). The floor is then odd, and \(P^2\) is odd. For \(x=0\) the floor is even.

## A decision with bounded error

If the sum is positive, even its smallest possible term gives
\[
 x\ge S/2^{a+d}\ge\frac{a}{8BD2^d}\ge\frac{1}{8BD}
 >53\cdot 2^{-64}
\]
using \(s\le4798678\) and \(D\le27\). Return \(x\) to absolute error at most one unit of \(2^{-64}\). A circular approximation can first be unwrapped around the interval \([0,1/4]\). Since labels are pairwise coprime, the sum is exactly additive on disjoint subsets. For a detected group, split the label list at its midpoint. Query the left value, and subtract it from the parent value for the right. Use signed integer arithmetic for the subtraction. A balanced tree has depth at most 23. The maximum accumulated error in a derived value is 24 units, so the threshold of **26 units** always separates zero from a detected factor.

For the measured 31-to-34-bit interval the replay uses one-bit depth increments and \(S=1\). The aligned groups cover 256, 512 and 1,024 raw positions respectively. At entry each contains at most 39, 67 and 109 eligible positions, respectively, so the upper bound \(x\le1/4\) holds. Every positive sum is at least \(2^{-34}\) here. The emulator sums \(\lfloor 2^{96}/p\rfloor\) over the requested recorded hits then discards 32 low bits. This incurs less than 1.001 units of error at 64 bits, much smaller than the available margin. The splitting function sees only the eligible offsets and answers to its requests.

| New depth | Initial groups | Total queries | Labels eliminated |
|---:|---:|---:|---:|
| 32 | 262,144 | 908,549 | 164,476 |
| 33 | 131,072 | 824,818 | 154,385 |
| 34 | 65,536 | 775,586 | 144,977 |

The survivor mask has the same SHA-256 as the direct sieve. Separately, 123 small decisions from direct binomials include 78 hits and 12 hits with multiple distinct factors. The small checks use the actual sum bound \(x\le1/4\) and test both parity formulas.

## Query count and cost

Start at depth 34. Until depth 47 use \(d=1\) and at most \(\lfloor a2^a/(4\cdot332192835)\rfloor\) labels per group. This costs at most 21,260 initial queries in those 13 stages, even at the full population. At 47 the whole population fits. Thereafter increase \(d\) when the next increment satisfies \(a2^a\ge4BDU\) for the entire eligible set. The replay jumps over runs with identical increments. There are 6,841,333 stages including the first 13 and the last step shortened to depth 166,096,418.

At each stage a split occurs only when some label in that node will be eliminated. Assign each split to one such label. It can be charged at most 23 times and is then gone forever. Thus the total is at most
\[
 21260+(6841333-13)+23\cdot4798678=117232174.
\]
This bound includes the case where empty groups and the absence of further factors are detected at the top of each tree. With the [setup and proof reserves](proth_eta_one.md) the screening budget averages **0.2305 seconds per query** in the worst case. This price needs to cover constructing and changing the groups too.

The difficulty lies before rounding. For \(P=1\bmod 2^m\), \(m=332192807\), the identity
\[
 2^{a+d} C=(P^2-1)\binom{P^2-2}{2^{a+d}-1}
\]
forces at least \(m+1-a-d\ge166096390\) trailing zero bits in the **unreduced** binomial. Even its low 31,537,160 bits are always zero. Extracting these directly cannot give the [nonconstant low block after modular reduction](proth_eta_decode.md). A method targeting the fractional part itself still needs to bypass the exponential number of terms in the ordinary binomial formula.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_fraction_bit.py
~~~
