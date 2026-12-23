# Eight random units for 255 strips in Prime Grid

Use **255 rows of 32,767 positions**, the width of the visualizer.
Each row has a single residue modulo every prime through 33,554,432.
All of those residues avoid zero. Eight random units generate the
entire collection of row residues.

The proposed top batch has **8,355,585 positions**, down from
44,695,552 in the [recursive construction](grid_circle_recursive.md).
The lower bound for obtaining a verified 100,000,001-digit prime
is **51.2467% given exact aggregate answers**. The two answers use
8 and 22 bits. Calculating them efficiently remains open. The factor
5.35 compares the number of terms in the two batch designs.

A separate arithmetic control used an already known large prime
for q. On this fixed grid of the same dimensions, a block calculation
and a direct traversal agreed on **16 exclusions** by the next
64 primes. One label was also checked as a full 332,192,811-bit
integer. The other 8,355,569 labels still lack primality decisions.

[Python and Arb replay](grid_circle_wheel.py) ·
[Direct C++ traversal](grid_circle_wheel_check.cpp) ·
[First recursive trial](grid_circle_recursive.json)

The [fixed-point calculation](grid_circle_roots.md) uses four-wise
independent rows and an existence test on 5,275,487 positions. The
[prediction bounds](grid_circle_precision.md) concern partial access
to the common starting coordinate in the 255-row construction below.

## Sampling and sharing

Set
\[
 N=332192810,\quad X=2^N,\quad Y=2^{25},\quad T=\prod_{7\le p\le Y}p,
 \quad C=32767,\quad L=255C .
\]
Products over p use primes. Generate one certified prime q from
level 1 of the [recursive proof](grid_circle_recursive.md).
It lies in \([2^{110730937},2^{110730938})\).
At this top level take \(m=120\) and \(c=17\). The single-scale
discrepancy argument there applies with an overhead of zero and
32 twists. Except with probability below \(2^{-60}\),
\[
 E_{120}(q)\le 2^{-164}.
\]
All probability estimates below condition on such a q until the
final allowance for that exception.

Put \(S=120qT,\ W=\prod_{p\le L}p\), and
\(M=1+W\lfloor(\lfloor X/S\rfloor-1)/W\rfloor\).
As in the [index wheel](grid_circle_certified.md#placing-the-grid),
\(\log_2 W<2L+\lceil\log_2 L\rceil\), with the analogous bound for T.
It follows that \(0\le X-SM<S(W+1)<2^{-512}X\).
The elementary bound gives \(M>2^{154352975}\). Directly computing
the primorial gives 48,402,915 bits for T, improving this to
\(M>2^{173058949}\).

Draw eight independent uniform units \(U_j\bmod T\) for
\(0\le j<8\). One way to do this is rejection of nonunits from
uniform residues by gcd. For \(1\le g\le255\) take
\[
 u_g=\prod_{j:\operatorname{bit}_j(g)=1} U_j \pmod T .
\]
Each residue is uniform. For distinct g and h the two residues are
independent. After interchanging g and h if necessary, choose a bit
in g outside h, then any bit in h. Fix all other units. Given the
two products one can recover the unit at the second bit from h
and the unit at the first bit from g. This proves a bijection on
pairs of units and works even for a noncyclic unit group.

Let \(n_0(u)\) be the first integer at least X equal to 17 modulo
120, 1 modulo q and u modulo T. Draw A and B independently uniform
modulo M, independently of the eight units. Position \(i=(g-1)C+j\)
in row g, \(0\le j<C\), receives
\[
 n_i=n_0(u_g)+S((A+iB)\bmod M).
\]
Every label is in \([X,2X)\), satisfies \(q\mid n_i-1\), and has
\(n_i<q^3\). Different indices have independent cyclic coordinates
since every positive difference below L is a unit modulo M. Labels
in different rows are therefore independent. Labels in the same
row are independent conditional on the common row residue. The
conditional prime probability can vary with that residue.

## Counting primes and extra marks

The marginal sample space for one label, averaged over its row
residue, consists of all integers in \([X,X+SM)\) that satisfy the
two fixed congruences modulo 120 and q and are units modulo T.
Each has probability \(1/(M\varphi(T))\). The unit restriction
discards no prime in the interval. For \(h\le R=2^{60}\) coprime
to S the same holds for the possible prime cofactor of \(ph^2\),
since \(X/R^2>Y\). Count primes in the interval with endpoints
\((X-1)/h^2\) excluded and \((X+SM-1)/h^2\) included, in the fixed
class multiplied by \(h^{-2}\bmod 120q\).

Write \(w=(N-121)\log 2,\ v=(N+1)\log 2\) and
\[
 P_\pm=e^\gamma\log Y\left(1\pm\frac{0.2}{\log^2 Y}\right).
\]
The factor \(120T/(32\varphi(T))=\prod_{p\le Y}p/(p-1)\) lies
between these bounds. The lower estimate uses \(1/(1+x)\ge1-x\).
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

Apply the [two endpoint estimates](grid_circle_certified.md#marginal-probabilities)
with the modulus-120 constant \(1/840\). The relative error bound is
\(\delta=3.01\cdot32/(840w)+2^{-42}\). With
\[
 a=P_-(1-\delta)/v,\qquad b=P_+(1+\delta)(1+2^{-480})/w
\]
the marginal prime probability lies in \([a,b]\), and the cofactor
probability for a given h is at most \(b/h^2\).

Every extra circle mark is \(ph^2\) with \(h>Y\).
For \(h>R\), drop the unit condition in the numerator. There are
\(MT\) positions in the progression modulo \(120q\) and at most
\(MT/h^2+1\) of them can be divisible by \(h^2\). The tail therefore
contributes at most
\[
 \frac{T}{\varphi(T)}
 \left(\frac1R+\frac{\sqrt{2X}}{MT}\right)<2^{-55}.
\]
Use \(T/\varphi(T)<9\) and \(MT>X/(240q)\). Summing the other h
by an integral gives a marginal composite-mark upper bound
\(f=b/Y+2^{-55}\). Numerically \(Lf<3.37\cdot10^{-8}\).

For **any fixed** u, the interval of length SM contains M consecutive
members of one reduced progression modulo S. The Brun–Titchmarsh
inequality bounds its conditional prime probability by
\[
 \frac{2S}{\varphi(S)\log M}\le
 d=\frac{2P_+(1+2^{-480})}{173058949\log2}.
\]
The weaker bit bound for M can be used in the denominator instead.
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

## Thirty bits and a final order proof

Use the [cyclic isolation rule](grid_circle_cyclic.md#why-the-two-reads-suffice)
with eight-bit groups. First XOR the group numbers of all marks.
For a nonzero answer s choose a uniform mask with scalar product
one against s, keeping groups with scalar product one against that
mask. When s is zero choose a uniform nonzero mask and keep the
groups with scalar product zero. There are 128 or 127 kept groups.

Rank these groups from zero. The second answer is the bitwise XOR
of \(1+rC+j\) over selected marks, with r the rank. These addresses
fit in 22 bits since \(128C=4194176<2^{22}\). A sole selected mark
decodes exactly. Reject zero and out-of-range words. Multiple marks
can yield a wrong address. Check the proposed n by the
[single-prime order certificate](grid_circle_recursive.md#generate-a-prime-step).

The isolation bound \((4-H-2c_i)/4\) still holds for H marks and
\(c_i\) other marks in the same group. For three distinct group
numbers with XOR zero, isolating a specified one has probability
\(64/255>1/4\). All other cases have the same bounds as before.
For a pair of different rows the probability of a prime and a mark
is at most \(b(b+f)\). Within a row, first condition on u and bound
the prime probability by d, then average the mark probability. This
gives \(d(b+f)\). Such a pair has penalty three in the isolation
bound. Including the bad-q and witness allowances yields
\[
 (1-2^{-60})(1-2^{-110730937})\frac L4
 \left[3a-\left((L-C)b+3(C-1)d\right)(b+f)\right]
 >0.51246730.
\]
With the elementary bound for M alone the result exceeds 0.51074862.

The replay checks all seven equivalence classes of multisets of
one through three nonzero group numbers under invertible binary
linear transformations. It checks the unit-pair argument, both
endpoint addresses in every group and 512 mixed examples.

## Can we keep only a few square residues?

The [coordinate filter limit](grid_circle_classes.md) extends to the
random strips. For a given \(x^2\bmod q\), there are at most four
pairs \(x,y\bmod q\) with \(x^2+y^2=1\bmod q\), since q is prime.
In the positive square of side \(\sqrt{2X}\) these residues give fewer
than \(4(\sqrt{2X}/q+1)^2<16X/q^2\) pairs. Divide this by
\(M\varphi(T)>X/(2\cdot120\cdot9q)\) to bound the probability of
such a pair at one position by \(2^{16}/q\). A union bound over
\(L<2^{23}\) positions and \(2^{30}\) possible tables of r classes,
all fixed before choosing the units and cyclic coordinates, gives
probability below \(r\,2^{69}/q\). Even using the two answers to
choose among those tables, a 50% chance of retaining a prime requires
\(r>2^{110730867}\). This rules out enumerating a small fixed set
of promising square residues. Cancellation after combining different
coordinate pairs of the same norm remains open.

## Fixed full-size arithmetic control

Here take the known prime \(q=2^{136279841}-1\). This choice makes
the arithmetic reproducible, while the proof of the probability
bound requires q drawn by the recursive sampler. The eight fixed
units equal 1 modulo \(T_0=T/257\) and \(3^{2^j}\bmod257\), giving
255 distinct residues \(3^g\bmod257\).
[GIMPS announcement](https://www.mersenne.org/primes/?press=M136279841)

Write \(F=qT_0,\ D=120\cdot257\), so \(S=FD\).
Set \(K=1+\lfloor(X-2)/F\rfloor\). The origin of row g is
\(1+F(K+s_g)\) with \(0\le s_g<D\) uniquely determined by 17
modulo 120 and \(3^g\) modulo 257. To form K use
\[
 \left\lfloor\frac{X-2}{q}\right\rfloor
 =2^{N-136279841}+2^{N-2\cdot136279841}.
\]
Since F is odd and greater than one, \(X\) is not divisible by F.
For the floor of \(X/S\) used in forming M, \(S\) is a multiple
of 120 and \(X\bmod S\) is a nonzero multiple of eight, hence
\(\lfloor X/S\rfloor=\lfloor(K-1)/D\rfloor\).
The resulting period has 147,510,048 bits.

Use the two [96-bit prefixes](grid_circle_cyclic.md#fixed-full-size-control)
a and b and set \(A=\lceil Ma/2^{96}\rceil,\ B=\lceil Mb/2^{96}\rceil\).
The wrap count is \(\lfloor(a+ib)/2^{96}\rfloor\) because rounding
adds less than \(L/M<2^{-96}\) to the quotient. Thus each row uses
a common affine expression with just one constant shift and one
wrap term. Reducing M modulo \(2^{96}\) times the product of the
64 screen primes preserves the two ceilings modulo those primes.

For each row and each of the next 64 primes above Y the replay
evaluated the [floor-sum formula](grid_circle_cyclic.md#a-complete-expansion-with-cheap-individual-terms).
The nonempty row counts were all one. The existing field tag
identified the unique column. A separate C++ traversal stepped
through 534,757,440 position and modulus pairs using a 96-bit carry.
It used the same reduced coefficients. The two calculations agreed
on all 16 pairs. The fixed run took 2.09 CPU seconds for setup and
0.158 for the blocks. Direct traversal took 0.701 seconds elapsed
after compilation. These times cover the 64-prime screen.

A separate full-integer reconstruction of position **1,377,452**
used direct division of X by S and solved the origin congruences
in the opposite order. The label has 332,192,811 bits. Its last
24 digits are **921370012746517739112457**. It is 17 modulo 120,
110 modulo 257, and zero modulo **33,554,519**. This check peaked
at about 1.10 GiB and is available separately as literal_hit().

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_wheel.py
~~~
