# A single positive equation with a 64-bit filter

Under Dirichlet GRH, **49,000 exact yes/no answers** suffice for a
probability above **52.816%** of choosing a prime on 1,360 fresh
[aligned lines](grid_sphere_aligned.md#one-progression). At most one
candidate goes to the unconditional base-three proof. A successful
proof needs independent confirmation.

The unresolved cost is answering the questions. The reduced reader
matched all 5,184 reference answers. On a short line the selection
and proof took 2.672 ms, while direct testing found its first prime
in 0.007 ms. At prize size this reader builds over \(2^{166096404}\)
entries before its first answer. The [direct estimate](grid_inspector.md)
remains 165,480 T4 GPU-years for a 50% chance.

[Bound calculation and selector](grid_sphere_presence.py) ·
[Reduced solver and independent controls](grid_sphere_presencecheck.py)

## The question

Use the first 6,144 labels \(N_i=B+S(u+iD)\) on each line, in
16 disjoint blocks of size 384. Write \(k_i=(N_i-1)/56\).
Given intervals of positions and unsigned 64-bit words, does any
position in the first interval admit
\[
 \frac{r(7r+1)}2+2j^2=k_i,\qquad r\in\mathbb Z,\quad j>0,
 \qquad (a j+b)\bmod 2^{64}\text{ in the second interval}?
\]
Here a is odd. The whole word range is allowed. The answer consists
of one bit. The calculation uses ordinary representations, including
ones with a common coordinate divisor.

Indeed \(N_i=1\bmod56,\ N_i=17\bmod24\). In the
[class number one field](grid_sphere_overlap.md#the-eight-tests)
of discriminant \(-7\), a generator of any odd norm n has integral
coordinates in \(x+y\sqrt{-7}\). Two odd numerators in the
half-integral basis would give zero modulo eight for \(4n\).
For \(n=N_i\), reduction modulo eight forces x odd and \(4\mid y\).
Both coordinates are nonzero since \(7\nmid n\) and n is nonsquare.
Choose the unique signs giving \(x=1\bmod14,\ y>0\). Substitution
of \(x=1+14r,\ y=4j\) gives the question.

Write \(\chi(p)=(p/7)\). A prime above \(Y=2^{23}\) is split when
\(\chi(p)=1\), inert otherwise. A norm has even valuations at
inert primes. For such a label, unique ideal factorization and
the two units give exactly
\[
 R_i=\tfrac12\prod_{p\ \mathrm{split}}(1+v_p(N_i))
\]
pairs after sign normalization. Conjugation acts without fixed points
on generators modulo units here. A prime has one pair. A composite
with one pair has the form \(p w^2,\ w>1\), already covered by the
[small extra probability](grid_sphere_aligned.md#finite-probability-calculation).
Write \(O_i=[R_i>0]\), taking \(R_i=0\) for a failed inert condition.

## How often a block can hide a prime

Keep \(T=8109103,\ G=3F,\ L=AJ/2=2^{209364480},\ X=2^{332192840}\)
from the aligned construction. The two estimates established below are
\[
 T\mathbb E O_i<5725,\qquad
 \Pr(R_i>1\text{ and every }j\text{ agrees modulo }2^{64})
       <500000000/2^{65}.
\]
Both estimates are unconditional. The second averages over the random
stride as well as the starting point.

Let \(I_i\) indicate primality. With p, q and \(\xi=2^{-133463.5}\)
as in the [aligned estimates](grid_sphere_aligned.md#finite-probability-calculation),
Dirichlet GRH gives \(p-2\xi\le\mathbb E I_i\le q+2\xi\),
\(Tp>0.99999988,\ Tq<0.99999997\). For distinct positions i and l,
\[
 \mathbb E[I_i O_l]\le q\,\mathbb E O_l+(1+2l)\xi.
\]
Fix \(v=u+lD\) and e. The second indicator is fixed and the first
position runs through consecutive D values with absolute step
\(S|i-l|\). Reverse their order when needed. All primes in the gap
already divide S. For fixed v the intervals start at the least label
minus B independently of e. The common-interval mean absolute error
over e still applies after weighting by an indicator. There are at
most \(J/2+lJ\) choices of v. The same proof works with \(I_l\).

Let \(n=6144,\ m=384\). Charge all unordered prime pairs on the line,
then every ordered prime and other occupied position in its block.
By the first two inclusion-exclusion terms, the probability of a prime
alone in its block somewhere on one line is at least
\[
 r=\frac nT\left(0.9999998-\frac{n-1}{2T}
                         -(m-1)\frac{5725}T\right).
\]
The slack absorbs the \(\xi\) terms. On 1,360 independent lines
\(1-(1-r)^{1360}>0.52839814\).

## Selection and accounting

Ask first for presence anywhere in each block. On a hit, choose
independent uniform odd a and uniform b modulo \(2^{64}\), fresh per
block. Split the word interval in half. Ask about a fair random child
first. An empty answer forces presence in the other child. Otherwise
ask about the other child too and discard the block if both are
occupied. Continue down the sole occupied child for up to 26 levels.
On surviving all 26, bisect the positions with the full word range
to choose an occupied label in at most nine calls. Stop at the first
proposal or on exhausting the budget.

Conditional on all input lines, fix any two different low words in
each block having two or more. If their difference has valuation t,
the affine difference is uniform among words of valuation t and the
first image is independently uniform. The probability of sharing the
first k high bits is \(2^{-k}\) for \(k<64-t\) and zero thereafter.
Indeed a bucket then has \(2^{63-k-t}\) possible partners out of
\(2^{63-t}\). Thus separation depth is dominated by a geometric
variable of parameter one half.

For this pair the separating level costs two calls. Each prior level
costs one or two with independent fair probabilities from child order.
Extra points can force an earlier two-call rejection, covered by the
remaining pair cost. For \(x=1.04\) the expected x raised to the
untruncated pair cost is at most
\[
 M(x)=2x^2/(4-x-x^2).
\]
This follows by summing the geometric series. Expose independent
random tapes even for blocks never reached.

The number of occupied blocks has mean at most
\(1360n\cdot5725/T<5899.196\). Apply Hoeffding to **lines**, each
contributing between zero and 16. The probability of more than
7,300 occupied blocks is below 0.000012723. On the complementary
event the charges are as follows.

* Reserve 21,760 first questions and \(52+9\) calls for the first
  block with a single low word. Such a block always terminates.
  The probability the comparison pairs use over 27,179 further
  calls is at most \(M(x)^{7300}/x^{27179}<5\cdot10^{-16}\).
* The probability of surviving 26 levels despite two different
  words is at most \(7300/2^{26}\) by the union bound.
* Across 8,355,840 positions the low-word coincidence charge below
  is under 0.000113243. After excluding this event, any block with
  just one word has one pair per occupied label, even if different
  labels share that word. The probability of any composite singleton
  is at most \(1360n\cdot1.076\cdot10^{-8}/T\).

Outside the charged events an isolated prime guarantees a proposal,
and any earlier proposal is also prime. Subtraction leaves a lower
bound of **0.52816338**. With the existing 365-day budget, 1,000
setup seconds and two 2,256,001-second proof runs, the total allowance
for drawing lines and solving questions averages **551.49 seconds**
per call at the cap. This is a required performance target.

## Occupancy of one equation

First consider labels supported only on split primes. At fixed i and D
the label traverses L consecutive terms in a reduced class modulo G.
Use the [finite Selberg bound](grid_sphere_overlap.md#mean-number-of-occupied-positions)
with just this split condition. For \(z=104680000\) in **bits** put
\[
 R(t)=\sum_{\substack{d\le2^t\\d\ \mathrm{supported}}}1/d,\quad
 J_0(t)=\int_0^t R(v)\,dv,\quad
 f=\prod_{p\le Y}(1-1/p)^{-1}.
\]
Include 1. The sieve at level \(2^z\) bounds the supported probability
by \(fR(z)/(z\log 2)+2^{2z}/L\). The denominator estimate follows
by decomposing each integer through the level into small primes, a
supported part and an inert part. Their reciprocal sums are bounded
by f, \(R(z)\) and the Selberg normalizing sum, respectively.

For \(E=1026\) one has uniformly on \(t\ge0\)
\[
 \left|\sum_{\substack{p>Y,\ \chi(p)=1\\p^j\le2^t,\ j\ge1}}
     \frac{\log_2 p}{p^j}-\frac t2\right|\le E .
\]
Here is an elementary estimate for the error. For
\(a=1*\chi,\ c=L(1,\chi)=\pi/\sqrt7\), the latter value by the
imaginary quadratic class number formula, write \(A(x)=\sum_{n\le x}a(n)\).
The character prefix sums lie in \([0,2]\). The hyperbola split at
\(h=\lfloor\sqrt x\rfloor\) gives \(|A(x)-cx|\le5\sqrt x\).
Floor errors cost h, the tail of c costs \(2x/(h+1)\) and the other
h short character sums cost at most \(2h\). Partial summation gives
\(\left|\sum_{n\le x}a(n)\log n-cx\log x\right|\le16x\).
Use the convolution
\[
 a(n)\log n=(a*[(1+\chi)\Lambda])(n).
\]
Replacing \(A(x/d)\) by \(cx/d\) in its sum costs at most
\(10\sqrt x\sum_{d\le x}\Lambda(d)/\sqrt d\le80x\).
Indeed \(\psi(x)\le4x\) follows by summing the central binomial
bound on dyadic intervals up to the next power of two.
Thus the sum of \((1+\chi(d))\Lambda(d)/d\) differs from \(\log x\)
by at most 96. The powers of seven cost less than one. Even powers
of inert primes cost at most \(2\sum_{n\ge2}\log n/(n(n-1))<10\)
by integral comparison. Divide by \(2\log 2\) and remove split
primes through Y at cost at most \(23(1+\log Y)\).

Expand the logarithm of each supported d over its prime powers and
sum with weight \(1/d\). The left sum is \(tR(t)-J_0(t)\), while
the prime-power estimate after interchanging sums gives
\(J_0(t)/2\) with error at most \(ER(t)\). Hence
\[
 (t-E)R(t)\le 1.5 J_0(t)\le(t+E)R(t).
\]
For \(t\ge z\), integration gives
\(J_0(t)\ge J_0(z)((t+E)/(z+E))^{3/2}\).
Set \(u>0,\ \delta=u/\log2\). The Euler product
\[
 P(u)=\prod_{p>Y,\ \chi(p)=1}(1-p^{-1-\delta})^{-1}
      =u^2\int_0^\infty e^{-ut}J_0(t)\,dt
\]
satisfies \(\limsup_{u\downarrow0}uP(u)^2\le(\log2)c\rho/f\),
where \(\rho=\prod_{p\le Y}(1-\chi(p)/p)\).
Indeed \(P^2\) is bounded above by the product of zeta and the
character L-function with small Euler factors removed. The extra
inert factors exceed one. Using the lower bound on \(J_0\) in the
integral from z to infinity, multiplying by \(\sqrt u\) and passing
to the limit gives
\[
 R(z)\le\frac{2(z+E)^{3/2}}{(z-E)\sqrt\pi}
       \sqrt{(\log2)c\rho/f}<1803.800 .
\]
The program bounds \(\rho<0.842166614\) by direct ball multiplication
below 65,536, then \(\log(1-x)\le-x\) and integer rounding upwards
with error at most \(2^{-48}\) per prime. It uses the existing
[directed f bounds](grid_sphere_plain.py).

Finally write an ordinary norm as \(w^2 d\), collecting all inert
primes in w. For \(w\le2^{80}\) the supported cofactor d runs through
at most \(L/w^2+1\) consecutive terms in a reduced class modulo G.
As in the [ordinary representation estimate](grid_sphere_witness.md#dropping-primitivity),
the main term increases by a factor at most \(1+1/Y\) using
\(\sum_{w>Y}w^{-2}\le1/Y\). The larger w cost at most
\(2^{-80}+\sqrt X/L\). The summed sieve and rounding errors in
T positions are below \(2^{-1000}\). This yields
\(T\mathbb E O_i<5724.201\).

## When one word conceals several pairs

Put \(H=2^{65},\ Z=2^{200000000}\). With more than one pair, the
norm has at least two split prime occurrences, with repetition allowed.
Choose a generator \(\alpha=a+b\sqrt{-7}\) of one of them and a
generator \(\beta=c+d\sqrt{-7}\) of the remaining norm. In the latter
choose a consistent orientation at every split prime. Both generators
have both coordinates nonzero, since a split prime occurs in each
without its conjugate and seven is absent. The products with \(\beta\)
and its conjugate have distinct positive j values
\(|ad+bc|/4,\ |ad-bc|/4\). Agreement modulo \(2^{64}\) forces
\(H\mid ad\) or \(H\mid bc\). As the product norm is one modulo
four, either a and c are odd, or b and d are odd. Consequently
some divisor \(m=x^2+7y^2\) of the label has positive coordinates
and one coordinate divisible by H.

For \(m\le Z\) the probability of divisibility at fixed D is at most
\((1+Z/L)/m\) for each eligible m. Sum over both possible coordinates
and bound the unrestricted coordinate sum by an integral. For example
\(\sum_{y>0}(x^2+7y^2)^{-1}\le\pi/(2\sqrt7 x)\).
The resulting probability is at most
\[
 (1+Z/L)\frac{\pi(1+\tfrac12\log Z)}{\sqrt7 H}
 <82305020/H .
\]

For \(m>Z\), put \(t=N_i/m,\ X_i=SJ(1+2i)\). Then \(N_i<X_i<X\).
The maximum probability of any single label value is at most
\(3.01G/X_i\). For \(i=0\) this follows from \(X_0=2GL\).
For \(i>0\) a value fixes e and \(u+iD\), allowing at most
\(J/(2i)+1\) choices of D. Thus its mass is at most
\((1/(2i)+1/J)/L\), and \(X_i/(GL)=2+4i\).

The residue of t modulo eight is one or seven and fixes which
coordinate can be divisible by H. For fixed eligible t put
\(R=\sqrt{X_i/t}>\sqrt Z\). The rectangle estimate below gives
at most \(16R^2/(\sqrt7 GH)\) pairs in the required norm class.
Sum the atom bound over \(t<X/Z\) in the two classes, using the
integral bound on the harmonic sum. The charge is at most
\[
 \frac{16\cdot3.01}{\sqrt7 H}\left(2+\frac{\log(X/Z)}4\right)
 <416975847/H .
\]
Together the two charges are less than \(500000000/H\).

### The rectangle estimate

Write \(G=CQ,\ C=3W,\ Q=2^s,\ s=110730970\).
For a unit norm class modulo C, each odd prime other than seven
contributes \(p-\chi(p)\) pairs by the finite-field norm count.
At seven there are at most 14 pairs. Since \(\chi(2)=1\), the
number of wheel classes is at most \(4\rho C\). Fix one and take
the positive rectangle \(x\le R,\ y\le R/\sqrt7\). In the coordinate
divisible by H the progression has step CH, in the other step C.
Let I and K be their lengths, in that order. Both exceed
\(2^{87000000}\) since \(C<2^{12097365}\).

For the remaining unit norm requirement \(x^2+7y^2=c_0\bmod Q\)
the complete additive Fourier sum at frequencies k and l is bounded
in absolute value by
\[
 32\sqrt Q\gcd(k,l,Q).
\]
To see this, reduce first modulo \(B_0=\sqrt Q\). At each odd-norm
base point the lifts satisfy one linear equation modulo \(B_0/2\),
hence number at most \(2B_0\). Translating lift indices by
\((7y,-x)\) forces \(7yk-xl=0\bmod B_0\) for nonzero contribution.
If \(g=\gcd(k,l,Q)<B_0\), divide by g. One coordinate is then a
fixed multiple of the other modulo \(B_0/g\), and the free coordinate
is odd for a solution. Its square is fixed modulo \(B_0/g\), giving
at most four classes. The dependent coordinate has at most \(4g\)
values modulo \(B_0\), each allowing at most four odd square roots
for the free coordinate. For \(g\ge B_0\), fixing which coordinate
is odd and counting its roots gives the bound directly.

Normalize each interval Fourier coefficient by Q and order the axes
with the H restriction first. Frequencies with \(Q/H\mid k,\ l=0\)
contribute at most \(4IK/Q\) together. Indeed summing those phases
selects the zero class modulo H and each such coordinate has at most
four odd partners. For the remaining frequencies put \(D_0=1+\log Q\).
Among multiples of \(2^v\), the sum of absolute normalized interval
coefficients excluding constant phases is bounded by
\(HD_0/2^v\) on the first axis and \(D_0/2^v\) on the other. This
is the geometric progression bound \(1/(2Q\|\theta\|)\) summed
over nonintegral phases, using that C is odd. The constant phases
have total absolute mass at most \(HI/Q\) and \(K/Q\).
Majorize the gcd by the sum of its dyadic divisors. The remaining
error is at most
\[
 32H\sqrt Q\left(2D_0^2+sD_0(I+K)/Q\right)<0.01IK/Q ,
\]
using \(3s/2+1000<2\cdot87000000\). Finally
\(IK\le1.001R^2/(\sqrt7 C^2H)\) even with rounding. Multiplication
by \(4\rho C\) gives the stated constant 16.

## Reduced replays

The solver stores \(r(7r+1)/2\) in increasing order by residue
modulo \(SD/56\). For each allowed j it binary searches the required
bucket, returning immediately on a hit. At full scale even the first
label exceeds \(2^{332192814}\). Taking one signed x in each class
\(1\bmod14\) over its square-root interval already costs more than
\(2^{166096404}\) table entries. This rules out that implementation.

On 21 reduced lines, independent positive y enumeration checked
5,184 answers, including point queries, random affine intervals and
the actual adaptive path. The 1,600 labels had the following counts.

| Pairs | 0 | 1 | 2 | 3 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Labels | 877 | 369 | 306 | 4 | 38 | 1 | 5 |

FLINT and the base-three test agreed at every label. All 328 primes
had exactly one pair. There were 41 composite singletons. Seventeen
lines proposed a number and 14 proposals were prime. Other checks
covered all differences and odd multipliers through seven bits,
15 finite harmonic identities, 168 odd dyadic norm classes and 5,444
four-bit coincidences. The forced 64-bit collision led to a proposal,
as accounted for in the probability bound.

Five-run median process CPU times on \(630785+1204224i\) follow.
Selection includes table construction and the proof on any proposal.
The eight-mask comparison computes all primitive masks on the same
labels. The reduced wheel fixes only some of the eight necessary signs.

| Positions | Calls | Proposed index | Selection | Eight masks | All proofs | First direct proof through success |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 73 | 54 | 2.672 ms | 1.915 ms | 0.040 ms | 0.007 ms |
| 6,144 | 48 | none | 2.231 ms | 42.006 ms | 10.079 ms | 0.007 ms |

At block size four the proposal was the prime 65,658,881. The first
direct prime was 11,468,801 at index nine. At block size 384 all
16 blocks split immediately despite 966 primes on the line. The
small examples test the logic and expose the cost of crowded blocks.
The probability estimate uses the prize-size distribution.

The combined bound and control replay took 1.312 process CPU seconds
plus native comparison compilation, with peak resident size 93,519,872
bytes. This excludes exploration and repeated runs. GPU and Colab use
was zero.
