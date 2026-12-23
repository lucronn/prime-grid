# Encoding the prime pixels in one dyadic interval

The 32,768 slots of one window use a pure power-of-two step.
**264** of them are prime addresses from the small grid. Each other
slot has a specified inert prime to exponent exactly one. This makes
an ordinary \(x^2+7y^2\) representation impossible there. The
full-size encoding passed independent residue checks at all **564,162**
odd wheel primes.

A reader can stop after its second pair anywhere in the window.
With 40,000 independent starts, returning the address on a single
pair selects a prime with probability above **53.204%** under
Dirichlet GRH. At most one proposal goes to the unconditional proof
and a successful proof needs independent confirmation.

The table-free reader below still has \(2^{110730978}\) possible
starting residues. At the actual digit length I constructed a pair
matching **221,461,963** low bits and failing the full check. Every
start has more than \(2^{55365388}\) distinct partial matches even
after the direction screen. Explicitly listing them is infeasible.
The [direct estimate](grid_inspector.md) is still 165,480 T4 GPU-years.

[Encoding, selector and bounds](grid_sphere_window.py) ·
[Independent checks and timings](grid_sphere_windowcheck.py) ·
[Earlier affine word filter](grid_sphere_presence.md)

## Full-size encoding

Write
\[
 \begin{gathered}
 k=110730978,\quad U=2^k,\quad s=k+3,\quad m=332192824,\quad
 D=2^m,\quad w=32768,\\
 Y=2^{23},\quad W=\prod_{5\le p\le Y}p,\quad
 X=2^{332192840},\quad R=\sqrt X .
 \end{gathered}
\]
Keep exactly the offsets \(0\le i<w\) with \(r=w+i\) prime and
\(r=w\bmod21\). They run from 21 to 32,655. In increasing order
assign each of the 32,504 other slots a different prime \(q_i>2^{20}\)
with \((q_i/7)=-1\), taking the first available ones. The last is
1,972,813. Put \(Q=\prod q_i,\ C=3WQ,\ G=2^s C\).
Choose \(0\le c<C\) so that \(N_0=1+2^s(c+Cv)\) obeys
the following conditions for every integer v.

| Modulus | Residue of \(N_0\) |
|---|---|
| 21 | 8 |
| prime \(5\le p\le w,\ p\ne7\) | \(wD\) |
| assigned \(q_i^2\) | \(q_i-iD\) |
| remaining prime \(w<p\le Y\) | \(D\) |

These coprime moduli multiply to C. Chinese remaindering fixes
the start modulo C, then the inverse of \(2^s\) gives c.
The independent remainder tree checks the compiled code against
each wheel prime, including both powers at each assigned prime.

Set \(L=2^{209364470-\operatorname{bitlength}(Q)}=2^{208698150}\).
Draw v uniformly from the integers in \([L,2L)\). The bit lengths
of Q and C are 666,320 and 12,763,685. Direct inequalities give
\[
 10^{100000000}<2^{332192814}<GL\le N_0<2GL<D,\qquad
 N_i=N_0+iD<X<2^{3s-1}.
\]
A retained label is 17 modulo 24 and one modulo seven. At the small
wheel primes other than 2, 3 and 7 it is \(rD\bmod p\).
At an assigned prime for another slot the nonzero offset difference
has magnitude below that prime. At each remaining large wheel prime
the multiplier \(1+i\) is nonzero. Thus all retained labels avoid
the entire wheel.

At a removed slot, \(q_i\parallel N_i\). Since \((-7/q_i)=-1\),
a representation would require both coordinates divisible by
\(q_i\), a contradiction. A single search for positive pairs on
\[
 x^2+112j^2=N_0\bmod 2^m,\qquad
 N_0\le x^2+112j^2<N_0+w2^m
\]
therefore answers the whole window. The address is the high part
of the difference. Stop the draw on two pairs even if their
addresses coincide. On exactly one pair, apply the
[base-three half-power and discriminant proof](proth_diffusion_pascalwheel.md#certificate-for-this-family)
and stop the search. On zero or multiple pairs move to another draw.

## Probability with a fixed step

Use \(T=8109103,\ n=264,\ f=\prod_{p\le Y}(1-1/p)^{-1}\).
Let \(I_i\) denote primality at a retained address and \(S_i\)
the condition that all prime factors are split, i.e. \((p/7)=1\).
The [one-equation count](grid_sphere_presence.md#the-question) gives
one pair at each prime. A represented nonsquare with one pair that
is composite must have some inert factor. Every represented label
with an inert factor has the form \(u^2 d\), where \(u>Y\) collects
the inert part and d is supported only on split primes.

The [fixed-step progression argument](proth_diffusion_pascalrow.md#prime-probability-with-a-fixed-step)
applies with initial modulus G. Its totient multiplier is f even
with the extra prime powers. Under Dirichlet GRH, write \(P_i\)
for the logarithmic-integral main term divided by L, using endpoints
one step before the first label and at the last label. The same
endpoints work for every subprogression. They are between
\(2^{332192814}\) and X. Thus
\[
 0.99999988<TP_i<1,\qquad
 |\mathbb E I_i-P_i|\le 2^{82}\sqrt X/L .
\]
For distinct retained i and j take a squarefree d on primes
above Y with \(d\le 2^{42000000}\). Imposing \(d\mid N_j\) gives
a reduced class for \(N_i\bmod Gd\) since all primes in \(D(i-j)\)
are at most Y. The main term for this joint event is
\(P_i/\varphi(d)\), with the same error bound. Indeed
\(\log_2(Gd)<165494666+1\), within the range of the cited GRH
estimate.

Use Selberg weights at level \(2^z,\ z=21000000\) against all
primes above Y for \(I_j\), or just the inert ones for \(S_j\).
Apply the common \(P_i\) before summing the signed terms.
The local density is \(1/(p-1)\), so the sieve denominator uses
\(1/(p-2)\) at a sieved prime. It dominates the denominator with
\(1/(p-1)\) in the [unweighted sieve](grid_sphere_overlap.md#mean-number-of-occupied-positions).
The weights have magnitude at most one by the same divisor
expansion. Summing the errors costs at most
\(2^{2z+82}\sqrt X/L\), below \(2^{-500000}\).

Write \(H(z)\) for the harmonic bound on split-supported integers
through \(2^z\) from the [renewal calculation](grid_sphere_presence.md#occupancy-of-one-equation).
The constants at this smaller level satisfy
\[
 T f/(z\log2)<15.819,\qquad
 T f H(z)/(z\log2)<12781.43 .
\]
Consequently \(T^2\mathbb E I_i I_j<16\) and
\(T^2\mathbb E I_i S_j<12800\). Subtract unordered prime pairs
and ordered prime/other-supported pairs. A lower bound for a prime
alone among supported labels in one draw is
\[
 r=\frac nT\left(0.9999998-\frac{(n-1)(12800+8)}T\right)
   >0.0000190323 .
\]
Across 40,000 independent starts the gross probability exceeds
0.53294086.

For an inert square multiplier \(Y<u\le2^{80}\), the cofactor
traverses at most \(L/u^2+1\) consecutive terms in a reduced class
modulo G. At the unweighted sieve level \(2^{104000000}\), the
supported main term is below \(5800/T\). Sum \(1/u^2\) above Y
by \(1/Y\). For larger u sum \(L/u^2+1\) up to R. Across all draws
the probability of any represented label with an inert factor is
at most
\[
 40000\cdot264\cdot5800/(TY)+2^{-50}<0.000900387 .
\]
The last power covers the large-u tail, rounding and at most
\(2^{80}\) sieve errors per position. This also covers every
composite singleton. Outside these events and the direction losses
below, the first proposal is prime and an isolated prime guarantees
a proposal. Subtraction gives **0.53204047**. Allowing 1,000 setup
seconds and two 2,256,001-second proof runs in 365 days leaves
**675.575 seconds per window** for drawing and answering at the cap.

## A table-free search

Choose the sign \(x=1+4z\) and put \(y=4j>0\). The low condition is
\[
 F(z,j)=z+2z^2+14j^2=U e\bmod U^2,\qquad e=(c+Cv)\bmod U .
\]
Here \(2k+3\le m\). Use one seed b modulo U and set
\[
 j_0=b/(1+28b^2),\qquad z_0=-14b j_0\pmod U .
\]
This parametrizes the entire low conic. The difference quotient of
the j map is odd, as is that of \(z+2z^2\). Write \(z=z_0+UZ\),
\(j=j_0+UJ\). After expansion
\[
 Z=C_b+d_b J\bmod U,\qquad
 C_b=(e-F(z_0,j_0)/U)/(1+4z_0),\qquad
 d_b=-28j_0/(1+4z_0).
\]
Only the offset depends on the draw. Put
\(A=R/(2U)=2^{55365441}\) and \(B=R/(4U)=A/2\).
The box \(|x|\le R,\ 0<y\le R\) bounds the spans of Z and J
by A and B respectively.

Use the [continued-fraction line calculation](proth_diffusion_pascalstrips.md#a-single-sweep)
with the last convergent \(r/q\) of \(d_b/U\) having \(q\le2B\).
Write \(w'=qd_b-rU\), so \(2B|w'|<U\).
The variation of \(qZ-w'J\) is at most \(2AB+U/2<U\).
At most one integer l can give
\[
 qZ-w'J=qC_b+lU,\qquad rJ=l\bmod q .
\]
Intersect this one progression of direction \((w',q)\) with the
box. The exact reduced control enumerates it. The faster reader
discards the seed in advance if \(q\le B,\ |w'|\le A\).
Every remaining seed has at most one possible point. Test the
original norm and range directly there.

### Cost of dropping a direction

A dropped seed admits an integer vector \((w',q)\) in the indicated
box with \(qd_b=w'\bmod U\). Conversely, any such vector is an
integer multiple of the convergent direction. Indeed its determinant
against that direction is divisible by U and has magnitude below U.
The coprimality of r and q forces divisibility of the second coordinate
by q. This permits a direct small check of the discard rule.

The map \(j_0\mapsto j_0/(1+4z_0)\) permutes residues modulo U.
Subtracting two conic equations shows that the z difference is
divisible by any power of two dividing the j difference. Thus their
images have the same difference valuation as the j values.
For each q put \(d=\gcd(q,U)\). The w coordinate must be divisible
by \(4d\), and each such w admits at most \(4d\) seeds. Summing
\(2A+4d\) over q through B gives fewer than \(3AB\) discarded seeds,
since \(\sum_{q\le B}\gcd(q,U)=B(1+\tfrac12\log_2 B)\).

At one retained address there are at most
\(4\rho C\) norm pairs modulo C, where
\(\rho=\prod_{p\le Y}(1-(p/7)/p)<0.843\), by the
[rectangle count](grid_sphere_presence.md#the-rectangle-estimate).
At the squared primes every solution lifts in exactly p ways since
the norm is a unit. The affine changes of x and y in Z and J
are invertible modulo C. Each seed therefore admits at most
\(4\rho C(A/C+1)(B/C+1)<4AB/C\) points with this odd residue.
Each such point fixes at most one v at the address. Since
\(X/(GL)<2^{26}\), the loss over the whole schedule is below
\[
 40000\cdot264\frac{12 A^2B^2}{CL}
 <40000\cdot264\cdot15\cdot2^{26}\frac{A^2}{U}
 <2^{-42}.
\]
The bound applies at the stated sizes. The small replay deliberately
tests sizes at which many points are lost.

## Partial matches at the actual exponent

Set \(a=k/2=55365489\). In cells with \(j_0=2^a h\bmod U\)
one can use \(z_0=0\). The phase on GMP seed 20261227 has distance
at least \(U/4\) to zero modulo U. For
\(j=2^a h+UJ,\ |h|\le2^{42}\), the low condition reduces to
\[
 Z+14h^2+28\cdot2^a hJ=e\bmod U .
\]
Here \(|Z|\le B,\ 0\le J\le B\). The cross term costs at most
\(28U/128\) in absolute value and the other terms less than
\(U/128\). This rules out **8,796,093,022,209** seeds in one
comparison for this draw.

A different part of the same family shows the remaining obstruction.
For every e choose any
\[
 -B\le Z<B,\qquad Z=e-14\cdot 2^{92}\bmod2^{96}.
\]
There is exactly one positive odd \(h<2^{k-95}\) giving
\(14\cdot 2^{92}h^2=e-Z\bmod U\). After removing \(2^{93}\)
and dividing by seven, the right side is one modulo eight. Its
odd roots modulo \(2^{k-93}\) are one pair of signs modulo
\(2^{k-94}\). Set \(j=2^{a+46}h,\ z=UZ\). These points fit the
box. The slope has valuation \(a+48\), so the only possible short
w is zero and q would have to be divisible by \(2^{a-48}>B\).
All these cells survive. Distinct Z give distinct cells by the
one-point bound. This alone gives \(2^{55365345}\) partial matches.

For a concrete full-size example the program chooses the least
nonnegative Z in the class \(e-14\cdot2^{92}\) modulo
\(7\cdot2^{a-52}\). Then
\(\delta=(e-Z)/(14\cdot2^{92})-1\) is integral and divisible by
\(2^{a-145}\). The expression \(1+\delta/2-\delta^2/8\) squares
to \(1+\delta\bmod2^{k-93}\) since the cubic error already vanishes.
Choosing the small sign and checking the actual norm gave
166,096,418-bit x and 166,096,417-bit j. The norm difference had
valuation 221,461,963. The full stride requires 332,192,824.

### A stronger count by averaging the curvature

Take \(0\le Z<B,\ j=2^a H\) with H odd below \(2^{k-49}\).
As before \(Z+14H^2=e\bmod U\) suffices for a low match.
The slope now has valuation \(a+2\), still forcing any short w
to be zero and q to exceed B. Put
\[
 g=k/3,\quad P=2^{g-1},\quad M=P^2,\quad L_0=B/2^{g+2},\quad
 H=h+2^g v,\quad Z=Z_0+2^{g+2}l .
\]
Take h odd modulo \(2^g\) and \(Z_0\) the least residue of
\(e-14h^2\bmod 2^{g+2}\). Let
\(A_0=(7h)^{-1}\bmod M,\ W_0=(e-Z_0-14h^2)/2^{g+2}\).
With \(0\le l<L_0\) the sole solution class is
\[
 v=A_0(W_0-l)-7P A_0^3(W_0-l)^2\bmod M .
\]
Substitution verifies it because \(P^2=M\), and the difference
quotient of \(7hv+7Pv^2\) is odd. Require \(0\le v<M/2^{47}\).

For each frequency \(1\le m'\le 2^{110}\), write S for the
exponential sum of \(\exp(2\pi i m'v/M)\) over l. The curvature
numerator \(c'=-7A_0^3\) is uniform on odd classes modulo P as h
varies. Cubing is a permutation on this group of power-of-two order.
Expanding \(|S|^2\) by the difference d and summing geometric series
gives
\[
 |S|^2\le L_0+2\sum_{d=1}^{L_0-1}
       (2\|2m'c'd/P\|)^{-1}.
\]
The bars inside denote distance to the nearest integer. Since
\(0<2m'd<P\), the reduced denominator is at least two. Averaging
over odd numerators costs at most \(2(1+\log P)\) by the harmonic
sum. Hence the mean of \(|S|^2\) is below \(2^{27}L_0\).

Minorize the interval for \(v/M\) by the periodic triangle of height
one centered at \(2^{-48}\) with radius \(2^{-48}\).
Its mean is \(2^{-48}\). The Fourier coefficients have absolute
sum one by the squared sinc formula and a tail past \(2^{110}\)
below \(2^{-64}\) by summing \(2^{48}/(\pi^2 m'^2)\).
Cauchy bounds the mean absolute contribution of the nonzero low
frequencies by \(\sqrt{2^{27}L_0}\). The average number of matches
per h exceeds \(L_0/2^{49}\). Thus there are more than
\(2^{g-1} L_0/2^{49}=2^{55365388}\) retained partial matches for
**every** e. This limits completing an explicit list of low matches.
The proof uses a thin class of j. Stopping on pair two or omitting
that class changes the cost calculation.

In fact one can omit all \(2^a\mid j\) at negligible probability
cost. Such j force \(x^2=1\bmod 8U\), hence \(x=1\bmod4U\) on
the chosen sign. The boxes contain at most \(A+1\) choices for x
and \(R/(4\cdot 2^a)\) for j. Each pair fixes at most one v per
retained address. Even ignoring the odd wheel, the total charge
over the schedule is below
\(40000\cdot264(A+1)R/(4\cdot2^a L)<2^{-42000000}\).
This shortcut would still leave \(U-2^a\) starting residues.
The measured reader keeps these cells to test the full low lift.

## Checks and timings

* The full run generated c in 4.112 process CPU seconds, verified
  the residue tree, drew an address, and checked the actual pair
  in 9.441 CPU seconds total with peak resident size 689,717,248
  bytes. Exploration and the earlier encoding replay were additional.
  Both scripts used a single low-priority CPU thread and zero GPU time.
* An independent gcd check covered 512 reduced slots. On 38 more
  draws covering 1,216 slots, the exact lift matched all 375 positive
  pairs from integer square enumeration. Direct testing of every
  short direction predicted exactly the 350 retained pairs. Of 38,912
  cells, 2,800 were dropped. Candidate checks fell from 1,710 to 1,584.
* In 32 four-slot windows with three forced exclusions each, all
  matches landed in the live slot. Coding slots one and three with
  5 and 13 produced zero primes and two rejected proposals. Swapping
  those primes produced two primes, 41,509,715,969 and 268,282,298,369.
  Both were proposed and confirmed by the base-three test and FLINT.
* The two quadratic inversions agreed on 11,680 matches over 15
  phases at reduced margins. At 24 bits the check also enumerated
  every possible odd H directly.
* A stress test kept the full 32,768-slot width with 56-bit labels,
  a power-of-two stride of \(2^{41}\), and the 264-position mask
  applied externally. The squared-prime code would exceed the toy
  labels. The full sweep visited 524,288 cells, dropped 41,112 and
  checked 30,247 points, giving 9,130 matches including 126 in the
  mask. It lost one of 24 eligible primes. The exact control kept
  all 24. Three-run median CPU times were 970.691 ms for the sweep,
  0.715 ms for the 264 direct tests, and 0.076 ms to the first direct
  prime. The combined reduced run used 6.070 CPU seconds with a
  peak of 79,921,152 bytes.

SHA-256 digests of the minimal unsigned little-endian encodings
for the full-size replay follow.

~~~text
c       19373087ba303dc9b143a5a0f2dbe0096f675fecc21496af6362feec3597a831
c+Cv    9707d67eae8d45afcd500e1645def76d0e315a9b25bc7f870277a5b57efbc4a8
x       eaad8e597442bea942c653547aeef145955e94e0417514c71de239d058c3a608
j       66520587d1bbf55c81edba47ba007d7ceb0bc9a7bf5339c932c380047d1f919b
~~~
