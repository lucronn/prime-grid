# Two centers, a shared dilation and one tagged coefficient

## Protocol · 2026-12-19

Can the [averaged pure plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md) use **one**
complete twisted cube, with neither dyadic descent nor a
sum of different dilation factors? Draw one multiplier and
two fresh centers of the same law. Take \(n=2^{22}\)
positions at each center. Pay for a single word in the
existing 56-bit field. Use the [norm-one code](dyadic.md)
and the [linked count argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md)
with a new dependence constraint. Conditional on the shared
multiplier the centers are independent, but the pair upper
is known only **after averaging** over that multiplier.
Test whether the price remains above half without using the
averaged bound as a pointwise estimate.

Check the four prior wheel sizes, \(2^{20}\), \(2^{19}\)
and the grid from \(2^{19}\) through \(2^{20}\) at stride
32,768. Apply the same directed probability rounding and
the extra local gap factors on each smaller wheel. Require
the combined auxiliary and reader loss to fit .002002,
or explicitly increase the debit. Test a linear supporting
bound against every count law on a small probability grid,
including correlated conditional laws. Compare the field
word against direct coefficients, recovered singletons,
pairs and empty cases on small arithmetic rows. Include
large address endpoints in the field tests, shared centers,
a missing row tag, and an incorrectly untwisted cube.
Reject the one-word claim on any ambiguity at support
size at most two. Keep the time to evaluate the actual
coefficient separate from all local algebra timings.

## Shared random variables and rate bounds

Use \(K=166490646,\ X=2^{2K},\ d=111490646,\ D=2^d\).
The wheel consists of primes 5 through \(B\), with product
\(M\) and exact length \(m\). Put \(Q=3M/\varphi(M)\),
\(e=\lfloor(109960000-m)/2\rfloor,\ F=2^e,\ V=6DF^2\)
and \(L=VM\). Keep \(H=3\sqrt{X/D}/16,\ A_{\rm ref}=6DH^2\),
\(G,Y,w_*,t,w=w_*+2Mt\) and the center-class law of
the [averaged proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md). All positions
in a row are indexed by \(-n/2\le i<n/2,\ n=2^{22}\),
and \(d_i=(4i+1)^2\).

Draw the multiplier variables \(w_*,t\) once. First
consider independent draws of every center variable
in the two rows. Then strengthen to the following
**shared residue** version. Draw the wheel and dyadic
lift of \(A_*\) just once, and an independent uniform
\(\kappa\bmod8\). Finally draw \(u_0,u_1\) independently
and uniformly below \(G/8\) and put
\[
 k_j=\kappa+8u_j,\qquad
 A_j=A_*+L k_j,\qquad N_{ji}=A_j-Vw^2d_i .
\]
Each row has precisely its earlier marginal law.
Conditional on the shared data, the two count variables
are independent and identically distributed. The draws
are with replacement. A repeated center or equal prime
values across rows are counted with their actual visits.

The [single-row pair upper](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md) applies
after averaging over the shared data. Write \(a,b\)
for the directed lower and upper from the [wheel
routine](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.py), expressed as probabilities.
The upper includes the square root of the extra local
factor bound and the large-input error. At a fixed
multiplier, when all center variables are fresh, the prime
mean is in \([na,nb]\) by the \(F^2G\)-term progression.
For the shared residue version we prove the same statement
outside an event of probability below \(2^{-17000}\).

Fix \(t\), which is independent of \(w_*\) and the center
class. Use the actual \(w=w_*+2Mt\) in
\(C_i=A_*-Vd_iw^2\). For fixed \(t\), the local mass
calculation in (2) of the averaged proof still applies:
the wheel sees \(w_*\), the dyadic lift is uniform,
and \(C_i\) has mass at most \(2^{40}/(F^2M)\) modulo
\(L\). Adding \(L\kappa\) thus gives maximum mass
\(2^{40}/(8F^2M)\) modulo \(8L\). For the common
reference endpoint use
\[
 C_i^0(t)=A_{\rm ref}-Vd_i(w_0+2Mt)^2,\qquad w_0=H/(2nF).
\]
The actual initial term differs by less than
\(2^{51}LR\), where \(R=\sqrt{X/D}/F\), since the
two roots differ by at most \(2M\) and both are below
\(R\). Compare the \(G/8\) progression of step
\(8L\) to the fixed interval of length \(LG\) from
this reference point. The endpoints stay in
\([X/2^{35},X]\), and moving them costs at most
\(2^{84}R\) in log weight in a given residue.

By the [simultaneous character bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md)
the root mean square of the difference between the
average log-prime weight per visit over \(u_j\)
and \(Q\), at each position, is at most
\[
 \frac8G\left(2^{125}\sqrt{X/(8F^2M)}+2^{84}R\right)
                                      <2^{-19000}.
\]
Here \(8L/\varphi(8L)=Q\),
\(F^2 M G^2/X>2^{39910}\) and \(G/R\) exceeds
\(2^{49000000}\) at the listed cutoffs. For the last
comparison use \(\log_2 G\ge111530602\) and
\(\log_2R\le61814005\). Markov for absolute error
at \(2^{-1500}\) and a union over \(2^{22}\) positions
give the claimed exceptional debit. On the complement,
divide by the log endpoints between \(\log(X/2^{27})\)
and \(\log X\). The error fits the original \(2^{-1000}\)
lower margin and the upper inflation \(1+2^{-150}\).

The same parameter estimates hold at the two new
cutoffs \(B=2^{19},2^{20}\). Indeed the one-row
argument requires \(B^2>2^{23}\) for the two external
gap factors, \(m\le12349271\) and \(e\le55000000\)
for the Weyl split, and the displayed formula for
\(e\) for the mean square. The full conditional
supply before sharing the center class is over
\(2^{208999970}\) distinct prime candidates per
fixed multiplier and wheel class by the averaged
proof. After sharing, every nonexceptional conditional
class has more than \(2^{111530570}\) distinct primes
for each fixed position over \(u_j\), by the marginal
lower and \(G/8\ge2^{111530599}\). For the proof-distance
cut, even the expected fraction failing it at a fixed
position is below \(2^{-1400000}\). Markov and a union
over positions put every such fraction below
\(2^{-100}\) except with probability below
\(2^{-1399800}\). The same supply lower therefore
survives. The operational debit uses the unconditional
union over the actual slots.

## A supporting line for the two-row event

Write \(W\) for the prime count in one row given all
shared data, \(\lambda=\mathbb E W,\ \beta=\mathbb E
\binom W2,\ p_r=\Pr(W=r)\). Only
\(\mathbb E_{\rm shared}\beta\le x=\binom n2 b^2\)
is available. The probability of one or two visits
over both rows, conditional on the shared data, is
\[
           h=2p_0(p_1+p_2)+p_1^2 .
\]
The following tangent estimate was independently checked
by two prime-researchers. Suppose
\(0\le x\le(1-1/\sqrt2)\lambda,\ x<1/2\). Then
\[
 h\ge 2\lambda-\lambda^2-2x^2+(4x-2)\beta .                  \tag{1}
\]
To prove it, put \(t_1=\mathbb E(W-1)_+\),
\(q_1=\mathbb E(W-2)_+\), \(s=t_1+q_1\). Then
\(\beta\ge s\) by checking each integer \(W\).
We have \(p_0=1-\lambda+s-q_1,\ p_1=\lambda-2s+3q_1\)
and \(p_1+p_2\ge\lambda-s\). The right side of (1)
decreases in \(\beta\), so substitute \(s\). For
\(s\ge\lambda\) it is at most
\(4x\lambda-2x^2-\lambda^2\le0\). Otherwise the
difference of the lower expression for \(h\) and the
right side at \(s\) is
\[
             2(s-x)^2+(4\lambda-10s)q_1+9q_1^2 .
\]
This is nonnegative for \(5s\le2\lambda\). For larger
\(s\), minimize the quadratic in \(q_1\) and use
\(3\sqrt2(s-x)\ge5s-2\lambda\), weakest at \(s=\lambda\).
This proves (1). In the regime used here the law
\(p_0=1-\lambda+x,\ p_1=\lambda-2x,\ p_2=x\)
attains equality when \(\beta=x\). Thus the tangent
price can be sharp under just these moment constraints.

The replay verifies \(x<.28na,\ nb<1\). On good draws
replace \(2\lambda-\lambda^2\) by \(2na-(na)^2\).
On bad draws the proposed lower is at most one.
Subtract their probability, and since \(4x-2<0\)
use the **unconditional** upper on \(\mathbb E\beta\).
The resulting bound before other losses is
\[
             2na-(na)^2-2x+2x^2-2^{-17000}.                \tag{2}
\]
The arithmetic never substitutes the pair upper
separately at each multiplier.

## The tagged word and the common section

Use the field of order \(2^{56}\) and the checked
norm-one element \(z=2911941266092489\) from the
[earlier decoder](dyadic.md), of order
\(2^{28}+1=17\cdot15790321\). Put \(\alpha=z^{17}\),
\(\mathcal X(q)=q\prod_{k\ge1}(1+q^{24k})\) and
\(A_+=\max(A_0,A_1)\) for the two sampled centers.
The required field answer is
\[
 [q^{A_+}]\ (q^{A_+-A_0}+zq^{A_+-A_1})
             \mathcal X(q)^7\mathcal X(\alpha q^{2DF^2w^2})^3 .
                                                               \tag{3}
\]
By Jacobi the cube gives the positive odd roots once
each. Its tag for the \(j,i\) visit is \(z^{j+51d_i}\).
The two rows are distinguished modulo 17. In a row
\(|4i+1|\) traverses the positive odds below \(2^{23}\)
once. The prime 15,790,321 cannot divide a nonzero
difference of two such roots or their sum, since the
sum is even and less than twice that prime. Thus all
\(2^{23}\) tags are different.

For two distinct tags with sum \(v\), the product is
\(v/v^{2^{28}}\) by conjugation. It determines their
unordered pair. The sum cannot itself have norm one,
since that would require a ratio of order three.
A zero sum, a singleton and a pair are therefore
unambiguous through two marks. Decode once and prove
one of the recovered candidates. The lower bound spends
every outcome above two true visits, including aliases,
and subtracts the entire probability of ordinary false
marks and proof-distance failures. An incorrect proposal
uses the allocated proof attempt. It cannot establish
discovery without its deterministic proof.

A streaming dictionary suffices. For the positive odd
root \(r=1,3,\ldots,2n-1\), the first-row tag starts
at \(z^{51}\). Its initial ratio and the multiplier of
successive ratios are both \(z^{408}\). The second-row
tag is \(z\) times the first. Test direct equality for
a singleton and \(a(v+a)=v/v^{2^{28}}\) for a pair.
Retain both matching addresses for a pair, or reject.
This uses at most \(5n+100\) field multiplications
and one inversion with constant working storage beyond
the input and output. No logarithm of a tag is needed.

For this particular norm-one geometric square code,
56 is the smallest even field degree possible. With
degree \(2l\), \(l\le22\) gives too few unit-circle
elements. For \(l=23,\ldots,27\), take respectively
\(a=3,257,33,265,513\), and \(b=(2^l+1)/a\).
The odd roots \(2b+a,2b-a\) both lie in the first row,
and their squares differ by \(8(2^l+1)\). This
collides for every twist in that circle.

The shared class gives a further exact simplification.
Set \(P=8V,\ r=(A_0-V)\bmod P,\)
\(H_j=(A_j-Vw^2-r)/P,\ H_+=\max H_j\).
These are integers since the two centers agree modulo
\(8L\) and \(w\) is odd. Define
\[
 U_r(s)=\sum_{\ell\ge0}([q^{r+P\ell}]\mathcal X^7)s^\ell,
       \qquad \Phi(s)=\sum_{k\ge0}s^{k(k+1)/2}.
\]
Then (3) is exactly
\[
 \alpha^3 [s^{H_+}]
   (s^{H_+-H_0}+z s^{H_+-H_1})U_r(s)
                             \Phi(\alpha^{24}s^{w^2}).       \tag{4}
\]
The shift between the two endpoints is \(M(u_1-u_0)\).
Since \((M,w)=1\), any overlap of their triangular
addresses requires \(w^2\mid u_1-u_0\), an event of
probability at most \(1/w^2+8/G\). Thus translation
alone almost never cancels addresses. The unresolved
operation is the contraction of a *single* progression
of ordinary bits with the two shifted triangular masks.

## Prices and checks

The [exact price and miniature replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist.py)
uses the following budgets. Ordinary false marks cost
at most \(1.3\cdot10^{-7}\,2^{23}/B\) plus the earlier
negligible tails. Allocate .000003 for auxiliary losses
at \(B=2^{19}\), .000002 at the larger tabulated cutoffs
and .002 for the complete field reader. The auxiliary
amount includes the exceptional estimate for the
shared class, sampling cap, distance cut and execution
losses. Prior discoveries, if present, must fit the same
budget or be charged additionally at \(2^{23}w_{\rm old}/(F^2G)\)
by the uniform marginal progression. The following
figures include no prior exclusions and round down.

| \(B\) | \(e\) | \(na\) | Pair upper \(x\), rounded up | Conditional floor |
| ---: | ---: | ---: | ---: | ---: |
| 524,288 | 54,602,256 | .42631384 | .09087210 | .5036524687 |
| 1,048,576 | 54,224,537 | .44872065 | .10067532 | .5130094903 |
| 1,376,256 | 53,988,330 | .45751770 | .10466139 | .5162961876 |
| 2,097,152 | 53,468,319 | .47115212 | .11099228 | .5209719461 |
| 4,194,304 | 51,955,948 | .49358082 | .12181110 | .5275913238 |
| 8,388,608 | 48,931,318 | .51600919 | .13313276 | .5329340506 |

The first point on the smaller specified grid already
passes. At the two extreme wheel sizes the factors are
\(2^{220695159}w^2\) and \(2^{209353283}w^2\) for
the dilation in (3). The corresponding odd multipliers
have 56,143,042 and 61,813,980 bits. The shared draws
use \(2e+\log_2Y+3+2(\log_2G-3)\) independent bits
plus the two CRT residue lists. This is 387,653,044
bits at the smallest wheel and 370,640,230 bits
at the largest, before those lists. Both need a
sieve through \(B\), CRT, class lifts, full-width
arithmetic and input preparation. No long list of
sampled integers is an input to (3). The one answer
is seven bytes.

The [proof pair](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
costs 86.06894–109.21294 modeled T4-days including
independent replay. With 75 reserve days and two hours
for setup and decoding in a 365-day year, the full
coefficient, validation and retries must fit within
15,612,801–17,612,443 T4 seconds. If setup exceeds
its allowance the excess must also be charged. No
production throughput for (3) or (4) is available.
A numerical floor in this table consequently gives no
new elapsed-time estimate. The earlier direct estimate
still uses a deeper sieve and a different proof path.

The code enumerated 59 laws of denominator eight and
counts through five with mean in \((0,1]\), including
25 pairs of equal-mean conditional laws with different
pair rates. All tangent checks passed. Direct trial
division and the field construction checked the order
factors. All 172 supports through size two on 18
sampled endpoint and interior tags passed an independent
short decoder. All 37 such supports on eight tags
passed the streaming implementation. The five smaller
even-degree collision formulas held.

At the miniature heights the direct cube convolution and
signed eta replay agreed on 75 two-center answers including
15 identical-center draws. Removing the row factor changed
45 words, dropping the twist changed 55. With \(D=16,F=2\),
wheel prime five and shared low bits, all 75 additional
section comparisons passed. Dropping the second shift
changed 54. The two independent paper audits reached
the same supporting-line inequality. These tests
concern exact finite identities. The probability proof
uses Dirichlet GRH.

Run the linked program under \(\texttt{python3 -B}\)
at low priority with numerical threads one. Initial,
common-section and streaming versions used .52, .57
and .56 CPU seconds, .56, .60 and .59 wall seconds
on Apple M4 and Python 3.14.6. Peak 76,185,600 bytes.
No production powers, training, GPU or cloud.

## Next test

On the single section (4) test an operator evaluating the
two translated coefficient requests together. Keep the
\(w^2\) stride and the Frobenius twist exactly. A dense
section has exponentially many possible indices. Is there
a scalar functional of the ordinary coefficients that
can be transported directly under the triangle recursion
without enumerating the \(2^{22}\) different residuals?
A genuine improvement needs to price formation of its
first nontrivial value and to survive independent replay.
