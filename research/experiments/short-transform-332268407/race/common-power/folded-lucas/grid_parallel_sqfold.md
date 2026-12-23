# Exact parity in 268,435,456 groups of square complements

A recurrence reduces a sphere of exponent 536,870,879 to exponent 33. Two integer walks computed the small input independently in 0.18 seconds combined. After correcting one known composite, **3,455,848 disjoint groups** have odd parity. Each contains a number \(p s^2\) with a distinct prime \(p>2^{51}\). The parity calculation supplies the groups. The location within each group and the square multiplier s remain unknown.

On a different exponent I linked the groups to 1,301,759 candidates that each admit a single Lucas primality test. The apparent advantage in trial division disappeared after accounting for seven shared prime divisibility conditions. In 36 small grids, the highlighted survivors produced **835 primes versus 853.69 expected** under the within-grid comparison. Restricting the search to highlighted positions would have discarded 1,147 verified primes in these controls.

[Python checks](grid_parallel_sqfold.py) · [Two walks](grid_parallel_sqfold.cpp) · [Original exchange](grid_parallel_sqfamily.md) · [Companion prime screen](grid_parallel_sqtheta.md)

## The actual pixel experiment

Put \(a=109051904,\ Y=3^a,\ T_0=2\cdot3^{25}=1694577218886\). Take even j from −1,301,758 to 1,301,758 and
\[
 n_j=T_0Y^2-(Yj+1)^2.
\]
These distinct numbers have 104,061,970 to 104,061,975 digits. At this exponent the parity formula below highlights j exactly when \(T_0-(j+1)^2\) is marked at the small exponent, with multiples of three in the coordinate excluded. A source prime pixel guarantees an odd sum across the entire corresponding target group. For each admissible absolute source coordinate there can be two choices of j and a vast number of further positions outside the strip.

| Source group | All j | Clear of seven common primes | Through 65,536 | Through 4,000,000 |
|---|---:|---:|---:|---:|
| Odd | 112,618 | 99,794 | 26,813 | 19,428 |
| Even | 1,189,141 | 642,290 | 177,426 | 129,625 |

For \(q=5,53,193,1249,4993,12289,13729\), we have \(Y=1\bmod q\) and \(T_0\) is square modulo q. Thus the target and source share exactly the same forbidden positions there. These are all such primes through 65,536. The original survival rates of 23.81% and 14.92% change to 26.87% and 27.62% after first removing those seven divisors. At four million the same coincidence applies at three more primes, 786,433, 797,161 and 1,614,913. The SHA-256 of the 149,053 survivors' bit mask in ascending j order, low bit first, is e45aed56e3d5df389f41c260e155b2d1e0393a2a52bba1653246530d4426361e.

The [installed Prime Grid](<../../../../../../Explore Prime Grid.html>) and FLINT agreed on 14 prime pixels at the edge of this source sphere. Eight corresponding choices of j survived through 65,536. At \(j=1301626\), pixel 344,371,757, the divisor 77,347 eliminated the target. The following seven passed an independent gcd with the primorial through four million.

The [subsequent gap and progression sieves](grid_parallel_sqchain.md) found factors for four of these seven. Pixels 31,966,877, 110,070,797 and 510,975,917 remain unresolved. The [ternary recurrence](grid_parallel_sqphase.md) gives the aggregate parity through modulus 729.

| Pixel | Upper-half (x, y) | j |
|---:|---:|---:|
| 16,345,877 | (21240, 15884) | −1,301,754 |
| 31,966,877 | (30099, 15407) | −1,301,748 |
| 94,450,157 | (721, 13501) | 1,301,722 |
| 110,070,797 | (9940, 13024) | −1,301,718 |
| 297,512,861 | (27883, 7303) | 1,301,644 |
| 453,706,661 | (1605, 2537) | −1,301,586 |
| 510,975,917 | (9065, 789) | 1,301,562 |

## The recurrence

For \(e=2m+1\), set \(T=2\cdot3^e=6\cdot9^m\). Take \(0<t<\sqrt T\) coprime to six and \(n=T-t^2\). A mark is the parity of positive representations \(x^2+y^2=n\) with x odd. Here \(n=5\bmod24\). Gaussian factorization gives a mark precisely when \(n=p s^2\) for p prime and \(v_p(s)\) even. Equivalently the positive divisor count divided by two is odd. [Proof and exceptions](grid_parallel_sqfamily.md)

Count ordered triples \((t,x,y)\) up to independent signs, with t and x odd, y even, all units modulo three. For the integer walk, choose all coordinates 1 modulo three. Start at \((1,1,-2)\). Flip any one coordinate, then apply
\[
                   A w=3w-2\left(\sum w_i\right)(1,1,1).
\]
Since \(A^2=9I\), the norm scales by nine. Each child is again 1 in every coordinate modulo three. For a normalized point at positive depth, write \(w_i=1+3r_i\). The norm modulo nine gives \(\sum r_i=1\bmod3\). Hence \(Aw=0\bmod9\) and \(Aw/9\) is the unique parent up to signs. Its coordinates cannot all be divisible by three because \(A(Aw/9)=w\), so all are units by the norm. Its signs identify the branch, since equal signs modulo three would give a child divisible by three. This proves completeness.

For binary arithmetic divide by \(3^m\) and choose signs so that \(t,x=1\bmod4,\ y=2\bmod8\), reusing the coordinate letters for the normalized values. Define S on points as the sum over the four relative sign patterns of applying \(A/3\) and renormalizing signs. Work over the binary field so repeated points cancel in pairs. At depth zero the fourth choice loops. At other depths it returns to the parent, counted three times when summing over the full level. Consequently the distribution at depth m is \(P_m(S)\) applied to the root, where
\[
 P_0=1,\qquad P_1=1+X,\qquad P_{m+1}=X P_m+P_{m-1}.
\]

## Why every application adds three degrees

Define
\[
 C=(t-1)/4,\qquad D=((t+x)/2-1)/8,\qquad B=(y/2-1)/4.
\]
These are 2-adic integers. In particular, writing \(x=1+4C_x\), the norm six gives \(C+C_x+2(C^2+C_x^2)=0\bmod4\), first forcing equal parity and then \(C+C_x=0\bmod4\). The exact constraint is
\[
 D+8D^2-4CD+C^2+B+2B^2=0.
\]
It uniquely determines D from C and B modulo any power of two by iteration.

Encode a point by \((1+z)^C(1+u)^D(1+v)^B\), assigning weights \(1,3,3\) to \(z,u,v\). The exponents are interpreted by binomial expansion, or reduction modulo successively larger powers of two. For the signs \(i,j\) of t and x relative to y, the four substitutions are

\[
\begin{array}{c|ccc}
 &C'&D'&B'\\ \hline
 i=j &C+2(D'-D)&(-D-2iB-(1+i)/2)/3 &(B-4iD-(1+i)/2)/3\\
 i=-j &(-C+8D-i-4iB)/3&D&(-B+2iC-4iD-1)/3 .
\end{array}
\]

Each affine rule gives a scalar series from its constant terms and three variable substitutions from its linear columns. For a column \((c,d,b)\), substitute \((1+z)^c(1+u)^d(1+v)^b-1\). For all four rules the triple agrees with \((z,u,v+z^4)\) through one degree above each variable's weight. Within each pair of signs the two triples agree through three degrees above each weight. This follows by expanding the displayed columns, using that an exponent divisible by \(2^k\) first contributes at degree at least \(2^k\) in its variable. The scalar sums in the two rows, through weight three, are respectively \(z^2+u+v\) and \(z^2+z^3\). Thus on every nonzero input series the lowest homogeneous term is multiplied by
\[
                            z^3+u+v .
\]
Indeed, for output through three extra degrees, use the same substitution within each pair. Since the paired scalars begin at degree two, the common triple through one extra degree suffices across pairs. Adding cancels the weight-two term. The conclusion applies to all finite distributions by linearity.

Projecting \(S^k P_b(S)\) at \(u=v=0\) therefore gives first term \(z^{3k}\) for all b since \(P_b(0)=1\). Modulo \(z^W\) for a power of two W, the coefficients in the basis \((1+z)^r\), \(0\le r<W\), are exactly the mark parities at \(C=r\bmod W\).

## Depth reduction and exact precision

Extend \(P_{-m-1}=P_m\). Substituting \(X=w+w^{-1}\) gives \(P_m(X)=\sum_{r=-m}^m w^r\) for nonnegative m. For every power of two h this proves
\[
                 P_{m+2h}+P_m=X^hP_{m+h}.
\]
For distinct odd exponents e and f let \(4h\) be the larger of the two powers of two exactly dividing \(e-f\) and \(e+f\). Choose the sign of f giving that larger power. The depth difference is an odd multiple of \(2h\). Telescoping the identity gives an odd number of terms of first degree \(3h\) in the projected difference. Hence the tables agree at width \(W=2h\) and first disagree at binomial moment \(3h\), within width \(4h\).

All 78 pairs of odd exponents from 1 through 25 reproduced the exact first difference. Factoring the labels independently through exponent 17 verified the mark rule. A second calculation used the four permutations of \((C,B)\bmod512\) from the affine formulas. It agreed with every directly enumerated table through exponent 25.

At \(e=536870879=2^{29}-33\) this gives \(W=2^{28}\) from 33. The source radius 105,442,501 is below \(2W\), so different positive source coordinates cannot collide up to sign modulo \(4W\). Its 3,455,847 marks give that many odd groups. At \(e=218103833=13\cdot2^{24}+25\), \(W=2^{23}\) and the 56,309 marks from exponent 25 again occupy different groups. Moreover \(3^{109051904}=1\bmod4W\), which gives the simple \(j+1\) rule in the pixel experiment.

Both target exponents are prime. By the [class-order argument](grid_parallel_sqfamily.md) each underlying p can occur at most once, and the only possible small-order exception is five. Remove its known mark from the parity by computing the real coordinate of \((1+\sqrt{-5})(-2+\sqrt{-5})^{(e-1)/2}\) modulo \(4W\). The two affected groups had even parity before this correction. The resulting odd counts are 3,455,848 and 56,310 respectively. For the larger e, \(H(1+\log H)<2e\) at \(H=\sqrt{4\cdot2^{51}/3}\), so the class-number bound forces every remaining underlying prime above \(2^{51}\). Since \(T>10^{200000000}\), at most one positive t gives \(T-t^2<10^{100000000}\) near the endpoint. This bounds the size of the represented numbers. A large unknown square factor can still leave p below the prize threshold.

For the [earlier 100,001,109-digit candidate](grid_parallel_sqfamily.md), \(e=209592651=331\bmod1024\). The width-512 table reduces to depth 165. Removing the three known marks for 5, 29 and 53 left **250 odd groups**. The fixed candidate's group 390 is even. Its width-four group was odd. Either parity remains compatible with an individual prime in such a large group.

## Second integer walk

The positive count for each n also equals the count of \(2r^2+3s^2=n\). For any prime dividing n, six is a square, so splitting for discriminants −4 and −24 agrees. The reduced classes for −24 are \([1,0,6]\) and \([2,0,3]\). Since \(n=2\bmod3\) all ideals of norm n are nonprincipal. Multiplying by the ideal of norm two makes them principal, giving elements \(2r+s\sqrt{-6}\) up to sign. Conjugation identifies each pair for a positive reading. The two counts thus agree by the same ideal product. [Related form comparison](grid_sphere_formprobe.md)

For \(t^2+2r^2+3s^2=6\cdot9^m\) take \(r=t\bmod3\), put \(z=(t+2r)/3,\ w=(r-t)/3\), and \(u=(z+s)/2,\ v=(z-s)/2\). Then \(u^2+v^2+w^2=9^m\), w is even, and choose the sign of s so u is odd. In reverse,
\[
             t=u+v-2w,\qquad r=u+v+w,\qquad s=u-v.
\]
For \(m\ge1\) the primitive unit triples on this sphere start at \((1,-2,-2)\) at depth one and follow the same parent proof. Of the four relative signs only the three single flips give t a unit modulo three. This gives the second traversal. Both traversals agreed on every bit, including the 52,721,251 positive odd coordinates for exponent 33.

## Individual proof and prediction control

For all tested strips use \(T_0=2\cdot3^f,\ Y=3^a>4T_0,\ |j|<\sqrt{T_0}\) with j even. The primes \(\ell=1\bmod3\) through 139 covered all 1,301,759 large candidates by selecting the first where n is a nonzero noncube. For a primary Eisenstein prime \(\pi\) of norm \(\ell\), take \(V_0=2,\ V_1=\pi/\bar\pi+\bar\pi/\pi,\ V_{k+1}=V_1V_k-V_{k-1}\) modulo n. The trace is rational with denominator \(\ell\). Then
\[
                    n\text{ prime}\iff V_{(n+1)/3}=-1\bmod n.
\]
For prime \(n=2\bmod3\), Frobenius exchanges the two conjugates. In the quadratic field modulo n, \((\pi/\bar\pi)^{(n+1)/3}=\pi^{-(n^2-1)/3}\). Cubic reciprocity gives the inverse cubic symbol of n at \(\pi\), nontrivial by the choice of \(\ell\). This is the inert counterpart of the [split witness](grid_record_ternary_witness.md).

Conversely a pass forces each prime divisor to be \(1\) or \(-1\bmod Y\) by the order of a root of \(X^2-V_1X+1\). A proper split would give \(n=(AY+s)(BY-s)\) for \(A,B\ge1,\ s=\pm1\). Both A and B are below \(2T_0\) since each factor is at least \(Y-1\). Comparing coefficients, \(|s(B-A)+2j|<Y\), hence \(s(B-A)=-2j,\ AB=T_0-j^2\). This gives \((A+B)^2=4T_0\), impossible. Ordinary generation of the witness still involves a power at the full input length.

The small prediction control screened through 719 and matched the selection count within each of 36 strips separately. FLINT rejected composites and the exact Lucas test proved every retained prime. Among 43,093 survivors there were 1,982 primes. The odd groups selected 19,188 positions including 835 primes. Sampling the same number of survivors uniformly within each strip gives expected count 853.69 and reference standard deviation 20.71, a deviation of −0.90. The 26 strips with unique small source coordinates contained only seven primes, of which three were selected. The other ten strips used folded small coordinates. These samples give no measured enrichment after screening.

Each group also contains many positions outside the tested strip. For example, at exponent 218,103,833 take just \(t<\sqrt T/2\) in one allowed residue modulo \(4W\), omitting every third term. This already supplies over \(2^{172843170}\) distinct labels in each group. The parity reduction leaves the problem of isolating a small subset of these positions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqfold.py
~~~
