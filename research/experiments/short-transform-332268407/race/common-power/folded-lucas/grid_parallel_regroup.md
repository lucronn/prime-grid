# Can the grid regroup candidates for every square?

On four eight-candidate grids, allowing the cheapest partition to change at every step reduced the total charged bits by **0.984%** over the best fixed partitions. This comparison gives regrouping, finding optimal fractions and converting between groups for free. All four ways of evaluating the prime test agreed with independent primality checks on all 32 candidates.

For the 201,647 positions from the [screened product grid](grid_parallel_quotient.md), the proof below covers arbitrary partitions and variable-width fractions. In the divided-exponent calculation, the ratio of separate full-width storage to shared storage must stay **below 104,387**. This is a loose mathematical ceiling on compression. The practical comparison measures the smaller incremental benefit of changing groups.

[Replay and exact constant checks](grid_parallel_regroup.py) · [Cyclic transform alternative](grid_parallel_switch.md) · [Earlier fixed-group calculation](grid_parallel_quotient.md#how-rapidly-a-shared-fraction-grows)

## What the test computes

Put \(W=2^m,\ h=(1+6x)(402653185+6y),\ n_h=1+Wh\), where \(0\le x,y<1024\). At prize size \(m=332192810\). Each h is odd, below \(2^{42}\), and 1 modulo 3. The numbers are distinct, all 17 modulo 24. For the reduced grids m is even and greater than 42.

Use \(D=1\) on every label or \(D=h\) individually. The ordinary update starts at \(3^D\) and squares at each step. In the other update write
\[
 r_j=D2^j\bmod 3,\qquad Z_j=3^{\lfloor D2^j/3\rfloor}\bmod n_h,\qquad
 Z_{j+1}=3^{b_j}Z_j^2,\quad b_j=\lfloor2r_j/3\rfloor.
\]
The remainders alternate 1 and 2, so the same b works across all labels. At each step \(3^{r_j}Z_j^3=3^{D2^j}\bmod n_h\), including for composites. Restore the ordinary power at \(j=m-1\) and raise it to \(h/D\). A residue of \(-1\) proves primality by Proth's theorem. Every prime must pass since \((3/n_h)=-1\). The divided update also works with the common odd multiples J and H in the earlier experiment, with the terminal exponent already a suitable odd multiple of the Euler exponent.

## Optimization experiment

At each m take the first eight mutually coprime labels passing trial division through 30,000 along a fixed walk in a 32 by 32 grid. For every nonempty subset compute its simultaneous residue v modulo the product N using the Chinese remainder theorem. A group can use any signed fraction \(p/q\) with \(q>0,\ \gcd(q,N)=1,\ p=vq\bmod N\). Charge only the bit length of \(\max(|p|,q)\). This undercounts actual storage of two integers.

Euclidean reduction of \((N,0),(v,1)\) stops at consecutive lattice vectors \((r,u),(s,v')\) with \(r>|u|,\ s\le |v'|\) and opposite denominator signs or \(u=0\). Integer combinations with both coefficients of the same sign and the first nonzero have numerator magnitude at least r. With opposite signs and the second nonzero the denominator magnitude is at least \(|v'|\). Thus the smallest nonzero maximum coordinate is \(\min(r,|v'|)\). When the corresponding denominator is a nonunit, search boxes of increasing bit length along the short vector. The determinant N bounds the coefficient of the other vector and the two coordinate intervals give the exact allowed slice. The replay compares the bit minimum with exhaustive denominator checks on all 12,720 nonzero residues for moduli 2 through 160.

For each subset S minimize \(c(A)+f(S\setminus A)\) over all parts A containing the first member of S. This covers all 4,140 partitions of eight labels. Reconstruct the selected fractions modulo each n and actually update the residues. Check every state against modular exponentiation from scratch. For the fixed comparison, first sum each subset's charge across time and run the same minimization once. Ties favor the smaller first mask.

Start the cost comparison when the ordinary integer \(3^{\lfloor2^j/3\rfloor}\) first exceeds the full product. This excludes the short shared prefix for both variants and uses identical measured steps for both choices of D. Each row reports charged bits as **best fixed / freely regrouped** across the indicated steps.

| m | Steps per run | Primes / 8 | Ordinary, D = 1 | Divided, D = 1 | Ordinary, D = h | Divided, D = h |
|---:|---:|---:|---:|---:|---:|---:|
| 48 | 37 | 3 | 12,073 / 11,882 | 12,066 / 11,890 | 11,956 / 11,772 | 12,051 / 11,884 |
| 64 | 53 | 1 | 20,566 / 20,307 | 20,599 / 20,332 | 20,519 / 20,245 | 20,584 / 20,291 |
| 96 | 85 | 0 | 44,401 / 43,945 | 44,436 / 43,964 | 44,437 / 43,996 | 44,393 / 43,957 |
| 128 | 116 | 1 | 75,147 / 74,538 | 75,159 / 74,572 | 75,097 / 74,492 | 75,119 / 74,550 |

Total charge fell from 608,603 to 602,617 bits. The chosen partition changed at every adjacent measured step. A separate enumeration of the 4,140 partitions at all 582 measured D = 1 steps reproduced 304,447 fixed and 301,430 adaptive bits. An independent lattice calculation spot-checked 576 minimum-width boxes. The D = h totals were 304,156 and 301,187. All timing and storage in this experiment concern reduced inputs.

## Bound for arbitrary partitions and bit lengths

Consider **any 63 consecutive states with indices at least one**. Each group carries a reduced rational representative \(X=P/Q\) satisfying all its labels modulo their respective \(n_h\), with invertible denominator. Let x denote its charged bit length divided by m. Count a group at each state it occurs. Group membership may change at every step. Let C be the sum of these normalized charges. The result for the divided recurrence on K labels is
\[
 C>130\qquad\text{or}\qquad K\le 13.5C^2+14C.
\]
For the ordinary recurrence the same inequality counts the labels whose residues avoid \(1,-1\) during this window. The divided version needs no such condition.

### Each label has an inexact transition between large representatives

Assume \(C\le130\). Call \(x<0.165\) small. A transition is exact when the ordinary rational values themselves obey the recurrence. Otherwise the nonzero cross product is divisible by the lcm of the labels it serves. Two consecutive small values necessarily make an exact step, since the cross product would have fewer than m bits.

There cannot be 27 consecutive small values. For the ordinary chain on the indicated labels, 26 exact squares starting with a nonzero rational other than \(\pm1\) give at least \(2^{26}\) bits. For the divided chain put \(w_j=3^{r_j}X_j^3\) over the rationals. It squares exactly along exact steps. After 26 steps its log height is below \(3(0.165m)+4\), forcing the initial w to have maximum absolute component at most five. The only possible values of \(3^r(P/Q)^3\) of that size for \(r=1,2\) and nonzero X are \(\pm3,\pm1/3\). Indeed the common cancellation divides 9, so \(|P|^3,Q^3\le45\). Each possibility has Jacobi symbol \(-1\) at \(n_h\). But w represents a square for \(j\ge1\), a contradiction.

Consequently the first and last large visits span at least ten steps. If the rational relation between each consecutive pair of large visits were exact across its whole gap, the last would have log height at least \(2^{10}(0.165m-3)>130m\). Here multiplication by 3 changes log height by at most \(\log_2 3\) per step. Assign each label to one pair of consecutive large visits for which the endpoint relation is inexact, ignoring any small visits in between.

### Short gaps and exact endings

Write X and Y for the assigned endpoints with charges x and y, g steps apart. For any \(k\le2100\) labels the log of their lcm exceeds \(0.999km\) in base two. Indeed pairwise gcds divide the nonzero h differences below \(2^{42}\), so the log exceeds \(km-42\binom{k}{2}\). A direct calculation on a gap of at most four has cross-product log height at most \((2^g x+y)m+32\). This excludes even a subset of 2,100 labels on an inexact edge. The same lcm estimate therefore applies to the whole intersection there.

For a gap of at least two the first transition to a small value must be inexact, since an exact step increases the height of a large rational. Hence \(x\ge0.417\). If the last step is inexact too, then \(y\ge0.669\). Each of the following bounds for the number assigned to the pair is at most \(27xy\), with \(\epsilon=10^{-6}\) absorbing rounding.

* For \(g=1\) use \((2x+y+\epsilon)/0.999\).
* For \(2\le g\le4\) with last step inexact use \((16x+y+\epsilon)/0.999\).
* For any \(g\ge2\) ending exactly, the first small rational is determined up to sign by Y, since the intervening small steps are exact. Its normalized height is at most \(y/2^{g-1}+3/m\). Apply the inexact first-step bound for each sign to get \((4x+y+\epsilon)/0.999\).

### Interpolating across long gaps

Suppose \(g\ge5\) with inexact last step. The first small rational has normalized height below 0.0207 from at least three exact steps to the last small one. Thus \(x\ge0.489\). At the other end, the rational obtained by squaring the last small value and applying its multiplier has normalized height below 0.33001.

Here is a way to control even very long gaps. At each large group assemble **all** outgoing labels assigned to this case, over all possible gap lengths. Their first small rationals \(a_i/b_i\) agree modulo \(n_i=1+Wh_i\) with \(A=3^{b_j}X^2\). Likewise at each incoming group the last small values after their final operation agree modulo \(n_i\) with \(A=Y\). In each role we construct a rational function taking those small target values as exact rational numbers, while taking A at \(-1/W\).

Use the table below. The symbol l is a bit bound for coefficients. Round l down and the target bit bound t up. The source multiplier is 1 for ordinary squaring.

| Role | Degree bound d | Sample k | l / m | t / m |
|---|---:|---:|---:|---:|
| Source, \(x\le0.95\) | 1 | 3 | 0.064 | 0.0207 |
| Source, \(x>0.95\) | \(\lceil2.25x\rceil\) | \(\lfloor1.9(d+1)\rfloor\) | 0.400 | 0.0207 |
| Target, \(y\le1.32\) | 2 | 4 | 0.661 | 0.33001 |
| Target, \(y>1.32\) | \(\lceil3.06y\rceil\) | \(\lfloor(4d+4)/3\rfloor\) | 0.661 | 0.33001 |

If there are fewer than k labels, charge all as exceptions. Otherwise choose any k. For integer polynomials U,V of degree at most d require
\[
 b_i U(h_i)-a_i V(h_i)=0\qquad(1\le i\le k).
\]
There are \(v=2d+2\) coefficients. Let \(B=42d+\operatorname{bitlength}(v)\). The replay checks \((v-k)l>k(t+B)\). Coefficient vectors in \([0,2^l)^v\) have at most \(2^{k(l+t+B)}\) images since each linear form ranges over an interval of length at most the input range times its absolute coefficient sum. Two images coincide. Subtracting gives a nonzero pair U,V with absolute coefficients below \(2^l\).

Write \(A=P/Q\). The integer \(W^d(PV(-1/W)-QU(-1/W))\) is divisible by all k moduli and has log magnitude, if nonzero, below \(dm+l+2+\log_2\max(|P|,Q)\). The replay checks that this is below \(0.999km\) using \(2xm+2\) for the source height and \(ym\) for the target. Hence it vanishes. Neither polynomial can vanish at \(-1/W\) unless identically zero, since a nonzero polynomial with that root has leading coefficient divisible by W. It follows that \(U/V\) takes precisely A there.

For every other label at this vertex, \(b_i U(h_i)-a_i V(h_i)\) is now zero modulo \(n_i\). Its magnitude is below \(2^{l+t+B}<W\), giving exact equality as integers. At most d labels have \(V(h_i)=0\). This whole argument loses at most \(k-1\le8x\) exceptions at each source and \(k-1\le6y\) at each target, totaling at most \(14C\) across the window.

### Counting the remaining labels

Let F and G be the source and target functions of degrees at most d and e. For a particular pair of endpoints, all remaining labels solve
\[
 c F(h)^{2^{g-1}}=G(h)
\]
with the same positive c from the intervening multipliers. This cannot be an identity, since substituting \(-1/W\) would give an exact endpoint relation.

There are at most \(4d+3e-2\) such real solutions with finite nonzero F,G. On the real projective line split the region where G is finite and positive at the zeros and poles of F. G contributes at most e positive components, since a boundary adjacent to two positive arcs has multiplicity at least two. A positive constant contributes one component, allowed by \(e\ge2\). The zeros and poles of F add at most \(2d\) cuts. Between consecutive solutions inside each arc, Rolle's theorem forces a zero of the logarithmic differential of \(F^{2^{g-1}}/G\). It has at most \(2d+2e\) simple poles, hence at most \(2d+2e-2\) zeros unless identically zero. Equivalently the numerator after clearing the four polynomial factors has degree at most \(2d+2e-2\), counting infinity projectively. A constant ratio gives no solutions because the identity was excluded.

Checking the lower endpoints of all 115,340 possible degree-interval pairs gives \(4d+3e-2\le27xy\). Summing over time-ordered pairs of distinct vertices charges at most \(27C^2/2\). Adding the exceptions proves the inequality.

## What the bound buys

For \(K=201647\) the inequality requires \(C>121.698843\) in every 63-state window. There are 5,272,901 complete disjoint windows from index one to \(m-1\), leaving 46 states uncharged. Even allowing \(m+42\) bits per ordinary residue, the ratio is below 104,387. Counting one fresh write per charged group per state gives over 26.64 PB per batch, about 0.96 day at the theoretical rate of 320 GB/s. The traffic bound alone leaves room in a one-year budget.

The comparison counts a single larger component even when the fraction needs two. It applies to carrying all 201,647 labels through all indicated states. Skipping states, discarding labels, reusing stored values across time, and computing a different statistic require separate analysis. The 110,000× discovery target involves both candidate odds and complete test times. This calculation provides no measured improvement in either.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_regroup.py
~~~
