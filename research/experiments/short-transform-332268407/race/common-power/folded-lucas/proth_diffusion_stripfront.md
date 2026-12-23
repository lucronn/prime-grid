# Removing both ends of the weight range

For \(m=332192807\), let \(L=166096401,\ R=2^L,\ M=2R^2=2^{m-4}\).
Use \(J_a(h)\) for the parity of positive odd/even two-square
representations at \(a^2+h2^m\). With the 383 previously saved
prime witnesses, a choice of 202 raw terms gives
\[
 \boxed{ J_1(29)=
 \bigoplus_{\substack{\text{legal digit paths}\\
          35R/16\le x<M/8,\quad 64A-60x<64M+13}}
          f_{\mu}(x,A).}                                      \tag{1}
\]
Here \(x,A\) are the binary and radix-four costs after removing
two digits, and \(f_\mu\) is the [raw response](proth_diffusion_shiftfree.md)
with the mask below. The cost bound in (1) uses the order of
the original series before digit reduction. One may also retain
the looser \(A<89M/4\) of the raw recurrence.

A separate four-term identity cancels the entire sum at
\(x\ge M/8\) using only fourteen shifted labels. In this family
the upper cutoff is sharp for the saved witnesses. Even combining
all smaller dyadic cutoffs down to \(R\) cannot produce the
target using those arithmetic rules. The entire middle sum in
(1) and the candidate's screening bit remain open.

[Replay](proth_diffusion_stripfront.py) ·
[Independent coefficient checks](proth_diffusion_stripfrontcheck.md) ·
[Limit on combining cutoffs](proth_diffusion_stripfrontlimit.md)

## A direct calculation of an entire interval

Let \(J_a^{<N}(h)\) retain paths with \(0\le x<N=M/B\), for
\(B=2^d\). Let \(P(I)\) count positive odd/even representations
of the integer \(I\) modulo two, zero for \(I\le0\).
For \(a=1,3,\ldots,15\) use
\[
 \mathcal D_a=\{b>0:b\equiv\pm a\bmod32\},\qquad
 H_a(t)=\sum_{b\in\mathcal D_a}\frac{t^{(b-a)/2}}{1+t^b},
 \qquad
 G_{a,b}(t)=\frac{t^{(b-a)/2}}{(1+t^b)H_a(t)} .
\]
The following formula covers \(B=1,2,4,8\) and \(1\le h\le64\)
at the prize exponent,
\[
 J_a^{<N}(h)=
 \bigoplus_{b\in\mathcal D_a}\ \bigoplus_{0\le8k\le hB}
       [t^k]G_{a,b}(t)\ P\!\left(b^2+16N(hB-8k)\right).        \tag{2}
\]
In particular \(\sum_b G_{a,b}=1\). To get the complementary
interval, XOR one into the constant coefficient for \(b=a\).
The same procedure works on the smaller models provided all
signed heights with positive arguments are kept.

For the derivation, use the [finite theta prefix](proth_diffusion_sumhigh.md)
at \(Q=q^{64},z=q^{4a}\). Its end terms indexed by
\(b=|32i+a|\) have initial shift \(4N(b-a)-64i^2-4ai\).
The factor \(64i^2+4ai=(b^2-a^2)/16\) changes the odd square
offset, and the geometric denominator shifts by \(8Nb\).
Stripping the leading monomial of the Lambert factor leaves
\(H_a(q^{8N})\). This gives (2), with the index \(k\) absorbing
the initial \((b-a)/2\). For these four choices of \(B\), an
argument with negative height cannot contribute. Indeed for
\(b\le 16B+15\) we have \(b^2<16N\), and the upper bound
\(b^2+16N(hB-4b+4a)\) decreases up to \(b=32N\). The omitted
theta terms start above the request. The
[separate derivation](proth_diffusion_stripfrontcheck.md) keeps
the signed boundary explicitly. At height zero use \(P(b^2)\)
by direct square counting.

An equivalent expression for checking the cost bound in (1)
comes from the [theta product](proth_diffusion_highdigits.md).
Writing \(T=\Delta(q)\), \(S=\sum_{j\ge0}T^{4^j}\), the contribution
of a path before either low digit is reduced has the form
\[
 S\frac{A_{3,a}A_{4,a}}{A_{5,a}^2}\,
       T^{64A-4x} A_{5,a}^{-8x}.
\]
Its order is at least \(64A-60x-13\). The equality case at
\(64A-60x=64M+13\) is impossible modulo four. Every change of
coordinates here preserves the chosen remaining path.

## Four terms and fourteen certificates

Choose \(a=1,15\), \(h=28,29\) in all combinations. The three
auxiliary full parities vanish by the existing arithmetic list.
At \(B=8\), the complementary interval of these four terms has
zero constant and exactly the following arguments \(a^2+2^m h\).

| \(a\) | \(h\) |
|---:|---|
| 1 | 11, 12, 13, 14 |
| 15 | 12, 28 |
| 17 | 13, 28 |
| 31 | 12, 14 |
| 33 | 11, 13 |
| 47 | 13 |
| 49 | 12 |

All fourteen have zero parity by the same witnesses. Hence the
sum of the **four restricted rows** is exactly \(J_1(29)\).
The [twelve-term mask](proth_diffusion_strips.md) makes a different
tradeoff. Its projected cost table is sparse, but the complementary
interval at this cutoff has 116 positive-height labels and four
zero-height labels of combined parity one. Eleven positive-height
labels lack certificates in the direct replay before further
normalization.

## Solving for both boundaries together

Use the same packing as the [512 raw variables](proth_diffusion_shiftfree.md),
bit \(64\lfloor a/2\rfloor+h-1\). The mask in (1) is

~~~text
0x3019f84cf4f12002d016da16d5ee3d233c2e1de52bb58c0010260f2781b95d02014025400511a6084399b863949efb0920da24d0438931007000cb194775e0
~~~

At \(B=8\), every positive-height label in (2) can be written
\(b^2+c2^m\) with \(c\le64\). Divide the pair \((b,c)\) by
\((g,g^2)\) for the largest possible \(g\). Since \(g\le8\),
the [square rule](proth_diffusion_squares.md) preserves parity.
The integers here are nonsquares because any square root would
be \(\pm b\bmod 2^{m-1}\) and strictly between \(b\) and
\(2^{m-1}-b\), and likewise after reduction. The only odd
valuation that could yield odd parity would be at a prime one
modulo eight, which cannot divide \(g\).

Combine equal labels by XOR, apply the saved witnesses and impose
zero on each remaining unknown except the target. This gives
rank 276. The final mask has 484 positive-height labels and 458
after square reduction. Only \((1,29)\) remains uncertified, with
coefficient one. Among 26 surviving zero-height labels, fourteen
give one. The total constant is therefore zero. This step directly
certifies the combination **restricted to \(x<M/8\)**.

For the lower boundary put \(F=R/32,\ G=F^2/2=M/4096\) and split
the remaining path at place \(F\) as in the
[grouped upper costs](proth_diffusion_mixed.md),
\[
 x=uF+y,\qquad A=vF^2+b,\qquad i=\lfloor b/G\rfloor.
\]
Since the largest lower place is \(F/2\), \(b\le yF/2\), whence
\(u+i\le x/F\). At \(x<70F\), the low profile at scale \(G\)
is independent of \(v\), with \(0\le D\le81\).
The common shift \(64(2v+i)\) enters before twelve backward
steps. Six zero steps on the profile give 23 independent rows,
followed by six steps with shift \(2v+i\). For each pair
\(u+i<70\) sum over all odd costs \([z^v]D_u(z)\) before imposing
zero on those rows. All \(2v+i>4096\) have order above the height
cap. Here \(i=0\) uses the whole interval \(0\le b<G\).
This reasoning includes all higher digits since the legality of
a fixed lower string depends on them only through \(u\).

The combined rank is 508 and the target is free. Adding the
formal layer \(u+i=70\) raises the rank to 511 and forces the
target to zero. The replay solves just below that layer. The
completely empty path has twelve selected square heights and
cancels. This proves the lower cutoff \(70F=35R/16\).
The earlier formula with the larger lower bound \(199R/64\)
has different coefficients and a different upper range.

## Verification and cost

Direct Laurent products followed by the separate signed-carry
recursion checked all \(2,485\cdot18\cdot82=3,667,860\) low
profile bits, including \(i=0\). An independent derivation of
the shifted arithmetic pairs agreed with the counts above.
Literal series comparisons on the four and twelve terms passed
all 168 distinct combinations of row, scale and cutoff, with
24 shared comparisons repeated. Discarding the negative indices
in the twelve-term scaled models would change sixteen answers.

The latest single-thread low-priority replay of the construction,
the cutoff limit and the independent checks used respectively
1.2114, 3.2960 and 0.5310 internal CPU seconds. The three ran
in one process in 5.75 seconds elapsed with 54,951,936 bytes
peak resident size. These times measure the certificates and
controls. The time for summing (1) at the actual exponent is unknown.
