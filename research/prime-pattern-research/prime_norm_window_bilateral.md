# A common three-factor coefficient for selection and recovery

## Protocol · 2026-12-20

Continue the [signed triangular search](prime_norm_window_triangular.md).
Use the prime-researcher identity
\(H=E(q^3)^3\Psi_{1,6}\) and test a different spacing
that puts every position in the same three-section.
Here \(\Psi_{u,V}\) is the product of \(1+q^i\) over
positive \(i=0,\pm u\bmod V\). Use one offline,
low-priority M4 thread, exact arithmetic and toy labels.
No predictive holdouts, GPU, Colab or target tests.

* Independently test all three sections through at least
  16,384 original coefficients. Test the agent's maximal
  binary carry cancellation at the original deleted
  classes and control the overlapping-tower exception.
  Use the new spacing \(Q=3W2^{r-1428}\), with \(W\)
  the original wheel through 1,024. Take base indices
  \(x=3(c+Wy)\) below \(3W2^{g-1417-2}\) to share
  the zero section. Require every group and the signed
  rank tag to be expressible by the same two unary
  factors and a third bilateral theta, using no
  reciprocal. Compare directly with both square counts.
* For one proof try \(n=65535,\ k=Q(4j+1)\) on
  \(-32767\le j\le32767\). For eight try \(n=65528\),
  \(k=Q(2j+1)\) on \(-32764\le j\le32763\). Each
  signed clip must be exact at both ends with no extra
  coefficients or endpoint correction. Try eight
  adaptive group parities over 256 independent blocks
  and one 16- or 13-bit field tag with weights
  \(\gamma^j\) or \(\gamma^{j+1}\). Test every rank
  in the physical codebooks and all 65,536 patterns
  on a smaller selection tree. Test the finite theta
  products through toy clips with all signed weights.
  Include incorrect sign, cutoff and residue controls.
* Independently check the true, mixed and false charges,
  with combined pair target 32.06 times squared mean.
  Check a net .50 floor including misleading tags,
  every attempted proof and the independent replay.
  Compare the all-right groups after removing one block
  and the blind answer limit one bit shorter.
  Price sizes, random bits, arithmetic, and the total
  acquisition allowance without assuming vector answers
  cost the same as parity bits.
* Challenge automatic cancellation on the physical
  address. Test the Eisenstein reflection including
  simultaneous sign and fixed points. For each order
  of multiplying the three factors, give the first
  multiplication the full remaining real clip and
  a joint congruence modulo \(2^b 3^s W\) of size
  at most \(2^{r-144}\). Require at least \(2^{r-1450}\)
  surviving nonzero indices, or seek the shorter
  order. Check local roots, all three projected
  supports and coincident-query cancellations on toy
  panels. Distinguish this test of expanded intermediate
  lists from an algorithm using the three factors jointly.

### Sharpening before the first parent replay

An independent check pointed out that a triangular
index must be lifted modulo 16 to fix its triangular
number modulo eight. Use the common period \(48W\),
and count all admissible residue classes. Aim for at
least \(2^{r-186}\) terms in either mask-first order.
Use the finite-field conic count at every wheel prime.
The wheel in the actual spacing contains an extra
factor three. Test whether every affected odd tower
belongs to the same case, including the two-adic sign
of a carry and its last digit.

### Stronger local test after the first run

The initial products and both schedules passed. Allow
the first multiplication to choose **any** positive
modulus through \(2^{r-144}\) after seeing the input,
provided a remaining slot with nonzero mask weight is
prime. Its norm is a unit at every prime dividing the
modulus. Test missing-coordinate lifts with nonsingular
roots at odd primes and at prime powers. Bound the number
of independent prime losses by separating factors below
\(2^{16}\). Include a nonunit counterexample and the
original \(24W\) period failure. Test grouped replies
as actual shared coefficients with repeated anchors.

## Result

Every requested answer now uses the same two unary
series times one signed theta series, with a short
polynomial of shifts when grouping blocks. There is
no reciprocal series. The schedule needs **eight group
parities and one recovery word**. The 16-bit word
selects one candidate and gives net floor .500543965115.
The 13-bit alternative allows eight proof attempts
and gives .500516202520. Both require Dirichlet GRH
and timely exact answers. The one-attempt plan leaves
18,997,023 seconds for acquisition and unpriced work,
versus 2,276,072 seconds on the shorter transcript.

At the actual coefficient, the usual Eisenstein
reflection sends every term outside the mask. Every
order of explicitly forming the first two-factor
product still exceeds a year, even with a congruence
chosen after seeing the full input. A simultaneous
evaluation remains open.

## Joint cancellation

Use \(T_i=i(i+1)/2,\ E=\prod_{i>0}(1+q^i)\) over
the binary field. Set \(E_j=E(q^j)\). Start with the
[ordinary mark](prime_norm_window_fibres.md)
\(H=E_6^3/E\). Its coefficient at \(h\) is
\(r_2(24h+17)/8\bmod2\). The [previous mask](prime_norm_window_triangular.md)
removed the indices \(0,\pm u\bmod V\) from the
Euler denominator, up to an origin shift.
Two calculations explain what can be saved.

### Carrying all binomial factors

The binary product with distinct indices for \(H\)
has precisely the odd indices, those that are six
modulo 12, and the multiples of 24. Indeed its three
products are \(E/E_2,\ E_6/E_{12},\ E_{24}\).
For each odd \(s\), the base-two digits of the exponent
of \(1+q^s\) determine which indices \(s2^i\) occur,
using \((1+q^s)^{2^i}=1+q^{s2^i}\). Negative exponents
are read to any required finite precision. The exponent
is 1 for \(3\nmid s\) and \(-5\) for \(3\mid s\).
The distinct-factor representation is unique up to
any given degree by the lowest differing index.

For the binary mask below write \(P=2^{c+1}W'\),
\(V=P^2,\ u=2^c U,\ U=W'(P+2k_0+1)\),
where \(W'=3W\) is odd, \(c\ge3\), and \(W'\mid k_0\).
The increment for a given \(s\) is
\[
 2^c[\,s=\pm U\bmod 2^{c+2}(W')^2\,]
 -2^{2c+2}[\,(W')^2\mid s\,].
\]
The side classes have exactly valuation \(c\). The
zero class contributes every power from \(2c+2\)
onward, summing to the negative term. They cannot
overlap since \(U=W'\bmod (W')^2\) and \(W'>1\).
All changed indices now have \(3\mid s\). In a side
class the base exponent becomes \(2^c-5\), deleting
all its digits at \(c\) and higher. In the zero class
one digit at \(2c+2\) disappears. Thus every odd factor
survives. This is exact cancellation for unweighted
products. The field-weighted mask uses a different rule
given below.

### Removing the denominator

The product on odd indices prime to three is
\(EE_6/(E_2 E_3)=E_3/E\). Thus
\[
 H=E_3^3\Psi_{1,6}
   =\sum_{i\ge0,\ v\in\mathbb Z} q^{3T_i+3v^2-2v}.
\]
The last equality uses Jacobi's triangular and bilateral
identities. To select a residue modulo three, only \(v\)
is constrained. Substitution gives
\[
 \Lambda_{3,0}H=E^3\Psi_{7,18},\qquad
 \Lambda_{3,1}H=E^3\Psi_{5,18},\qquad
 \Lambda_{3,2}H=qE^3\Psi_{1,18},
\]
where \(\Lambda_{3,b}H[t]=H[3t+b]\). For the first
section write
\[
 F(q)=A(q)C(q),\qquad A=\sum_{i\ge0}q^{T_i},\quad
 C=\sum_{v\in\mathbb Z}q^{9v^2-2v}.
\]
At \(72h+17\) this counts
\(9(2i+1)^2+8(9v-1)^2=72h+17\) modulo two.
The extra three in the new spacing makes this one
section sufficient for every block, endpoint and rank.

## One shared series and a signed code

Keep \(r=166096404,\ X=2^{2r},\ D=2^{r-175}\),
\(g=r+172,\ W=\prod_{5\le p\le1024}p,\ \ell=1417\)
and \(B=W/\varphi(W)=4.1332488628999\). Write
\(\theta=W/2^\ell>.957,\ a=r-1428,\ Q=3W2^a\).
Draw \(u_0=c_0+Wy\) uniformly below
\(U_0=W2^{g-\ell-2}\) subject to the base passing
the wheel. Thus \(c_0\) is uniform among passing
residues and \(y\) uniform below \(2^{g-\ell-2}\).
Use independent draws in 256 blocks. Put
\[
 N_0=X+D(3+18u_0)+1,\qquad
 N_*=N_0+12m(m+1),\qquad N(j)=N_*-24T_k .
\]
The base is 17 modulo 72 since \(X=1,\ D=5\bmod9\).
Every \(k,m\) is divisible by three. The two designs are

| Bits in word | \(n\) | \(k\) | Inclusive \(j\) range | \(m\) |
| ---: | ---: | --- | --- | --- |
| 16 | 65,535 | \(Q(4j+1)\) | \(-32767,\ldots,32767\) | \(Q(2n-1)\) |
| 13 | 65,528 | \(Q(2j+1)\) | \(-32764,\ldots,32763\) | \(Q(n-1)\) |

The smallest outside \(k(k+1)\) occurs at \(-Q(2n+1)\)
or \(-Q(n+1)\), respectively. The outside term costs
\(48nQ(2Q-1)\) or \(24nQ(2Q-1)\) more than the inner
maximum, both above \(42nQ^2>2X>N_0\). All included
labels are at least \(N_0>X\). With \(h=19,17\)
respectively, \(N_*<2^h X\) since \(Q<3\cdot2^{r-11}\).
All labels have at least 100 million digits. Position
bands remain disjoint modulo \(D\). Indeed, with
\(k=Q(bj+1)\) for \(b=4,2\), a nonzero difference has
valuation \(a+2+\nu_2(b)+\nu_2(j-j')<r-175\).
All positions retain the original wheel. No prior
exclusions are assumed.

### What is queried

Write \(P=bQ\), with \(k_0=Q\) at \(b=4\) and
\(k_0=-Q\) at \(b=2\). Put \(t=j\) or \(t=j+1\)
respectively, so \(k=k_0+Pt\). Set \(V=P^2/3\),
\(u=P(P+2k_0+1)/6\), and \(h_*=(N_*-17)/72\).
For any nonzero field element \(z\) use
\[
 \begin{aligned}
 L_z(q)&=\sum_{t\in\mathbb Z} z^t q^{T_{k_0+Pt}/3}\\
 &=q^{T_{k_0}/3}\prod_{i\ge0}
 (1+q^{(i+1)V})(1+zq^{iV+u})(1+z^{-1}q^{(i+1)V-u}).
 \end{aligned}
\]
Here \(T_{k_0+Pt}/3-T_{k_0}/3=Vt(t-1)/2+ut\) and
\(0<u<V\). No outside term enters. The coefficient
\([q^{h_*}]F L_z\) is the sum of the powers on all
marked ranks. For a set of blocks \(I\), put
\(h_{\max}=\max_{\lambda\in I} h_{*,\lambda}\).
A group parity is one coefficient
\[
 [q^{h_{\max}}]\, A C L_1
           \sum_{\lambda\in I}q^{h_{\max}-h_{*,\lambda}} .
\]
Equal starts add with multiplicity in characteristic
two. No support is counted past the actual target of
its own shifted block.

Halve the blocks eight times, keeping the left half if
its group parity is odd, the right otherwise. For the
selected block use one \(L_\gamma\) reply. The generator
is the residue of \(x\) modulo the polynomials with
coefficient masks 0x1100B and 0x201B in the two versions.
The [replay](prime_norm_window_bilateral.py) enumerates
every nonzero code once in the respective cycles of
65,535 and 8,191. This also certifies that the quotient
rings are fields. A singleton therefore returns one
candidate or eight, since the second clip contains
exactly eight complete cycles. Use a direct rank
table and increasing signed rank within a bucket.
Zero is never a singleton output. Stop on the first
deterministic pass and reproduce it independently.
The proof below charges misleading outputs, including
zero and multi-hit aliases. A vector reply involves
field arithmetic throughout. Nine requested coefficients
alone give no throughput measurement.

## Probabilities and budget

The estimates use the [signed pair calculation](prime_norm_window_triangular.md)
with the following changes. Define
\(\rho_h=(1-2^{-80})3/((2r+h)\log2)\).
The band uses a reduced class modulo \(18D\) with
\(\varphi(18D)=6D\). A fixed position has length
\(18DU_0\) in the unscaled integer. The
[Dirichlet GRH endpoint bound](quadratic_line_radius_strip_grh.md)
divided by \(U_0\) is below \(2^{-128}\). All primes
pass the wheel. Since \(U_0\rho_h>2^{g-29}\), each
position has over \(2^{166096547}\) prime choices.
The block mean lower bound is \(z_0=nB\rho_h\).

A false mark still requires \(p f^2\), \(f>1\)
coprime to \(6W\). In the earlier bound replace the
endpoint error by \(2^{-128}/f\) for \(f\le2^{60}\)
and charge \(2^{-60}+2^{-159}\) beyond that.
The false mean is less than \(\alpha z_0\) with
\(\alpha=.00013\). For ordered pairs the gap is
\(-12Qb(j-j')(Q(b(j+j')+2)+1)\).
Use \(g-\ell-2\) free bits, the earlier two reduced
classes in the prime tail, and \(r+10\) bits to bound
the second off-wheel factor. It is affine with invertible
slope at every prime above 1,024. The two combined
prime and mixed pair factors are below 32.058217.
This includes the \(f>2^{100}\) remainder using
\(2^{-100}+2^{-159}\) before conditioning on the wheel.
Use \(K=32.06\) for both.

For the [odd-block rule](prime_norm_window_gaussian_lifts.md)
put \(G_0=z_0-Kz_0^2,\ B_0=\alpha z_0\).
Let \(\delta\) be the probability of at least three
primes, an odd prime count and zero false marks.
The singleton indicator dominates \(C_1-C_1(C_1-1)-C_1 F_1\)
for prime and false counts \(C_1,F_1\), with slack
at least three on this event. Thus odd-success probability
is at least \(G_0+3\delta\), odd-failure probability
at most \(B_0+\delta\), and \(\delta\le Kz_0^2/6\).
All are probabilities before conditioning on oddness.
Given the parity vector, the chosen odd block has the
usual conditional odd-block law. The probability of
selecting any odd block at odd probability \(q\) is
\[
 H(q)=1-\prod_{m\in(128,64,32,16,8,4,2,1,1)}
               \frac{1+(1-2q)^m}{2}.
\]
These are the disjoint groups along the all-right path.
A first odd left group forces an odd descendant.
The credit for good and bad probabilities \(t,f\) is
\(t H(t+f)/(t+f)\), increasing in \(t\) and decreasing
in \(f\) by concavity of \(H\). At
\(q_{\max}=G_0+B_0+4Kz_0^2/6\), \(H'>88.13\).
The derivative of the substituted credit with respect
to \(\delta\) is at least \(4H'-H/q>0\) since \(H/q\le256\).
The conservative score thus uses \(\delta=0\).
Subtract .002002 for execution, \(2^{-260}\) for proof
digits and \(2^{-78}\) for input rejection.

With one fewer block the best deletion in this tree
is from the 128 group by convexity of the log of each
miss factor in its size. Its derivative bound loses
at most two by removing one Bernoulli summand from
the exponent of \(1-2q\) in the product. The floors are

| Tag | 255 blocks | 256 blocks | Raw positions | Attempts |
| --- | ---: | ---: | ---: | ---: |
| 16 bits | .499575231906 | .500543965115 | 16,776,960 | 1 |
| 13 bits | .499547455786 | .500516202520 | 16,775,168 | 8 |

For a blind decision tree with one fewer answer bit
and a fixed list of uniform positions per leaf, the
number of possible proposals is at most \(2^{23}\)
or \(8\cdot2^{20}\). Its gross probability is at most
\(2^{23}B(1+2^{-80})3/\log X<.451739\), by a union
bound over all leaves. This comparison permits the
stated number of proof attempts along the all-fail
path and no further candidate-dependent selection.

### Proof and timing

The known divisor of \(N(j)-1\) is \(D'=2^{r-d'}\)
with \(d'=1424,1425\). The [same deterministic Euler
criterion](prime_norm_window_affine.md) at bases 3 and
6 applies. A composite passing either must split
as \((1+D'a_1)(1+D'a_2)\), with
\(a_1a_2<2^{h+2d'}=2^{2867}\) and
\(a_1+a_2\le2^{2867}<D'\). The quotient and remainder
of \((N(j)-1)/D'\) on division by \(D'\) give a
discriminant of at most 5,734 bits.

Write the exponent as \(D(C_j+9u_0)+R_j\) with
\(R_j<D\) a multiple of \(D'/2\). The remainder has
at most \(d'-175+1\) set bits. The quotient uses at
most \(g+h+2\) bits. Its low \(g\) bits on the reference
uniform \(g\)-bit \(u_0\) are uniform. Restricting to
the sampled population costs \(4B/\theta<5B\).
Hoeffding with excess \(2^{17}\) and a union over all
positions give risk below \(2^{-260}\). After the
leading bit the caps are 83,180,630 and 83,180,629
small products, respectively. Squares are bounded
by 332,192,825 and 332,192,823.

Use 512 attempts at \(\ell\)-bit residues and
\(g-\ell-2\) bits of \(y\) per block. As before
one draw succeeds with probability \(\theta/B\).
The cap is 5,338,261,248 bytes, allowing all rejected
residues. Use 365.25 days, 75 reserve days, 4,700
seconds per block, .0010003 seconds per slot,
one CPU second per attempt, T4 handoffs, .0066899224
seconds per square and .001 seconds per linear action.
Use two actions per primary small product and three
for the independent replay. At 16 bits the primary
and replay cost 2,388,706.481087 and 2,471,887.111087
seconds. At 13 bits each primary costs 2,388,706.465707
seconds and replay 2,471,887.094707. Charge every
attempt even on early success. Remaining time for all
unpriced acquisition, decoding, transfer and setup
overruns is **18,997,023** or **2,276,072 seconds**.
Nine primaries exceed the second budget. The shorter
transcript buys a smaller output at substantial proof
cost. The 24-bit version has the larger acquisition
allowance.

## Does this remove the arithmetic cost?

### An exact reflection test

In the initial triangular coordinates put
\(x_1=2k+1\), choose the sign of \(y_1=\pm(2i+1)\)
so \(x_1+y_1=0\bmod4\), and put \(z_1=9v-1\).
Then
\[
 N_*+3=3(x_1^2+3y_1^2)+8z_1^2,\qquad
 N(j)=9y_1^2+8z_1^2 .
\]
The map
\[
 (x_1,y_1)\longmapsto
 ((x_1+3y_1)/2,(x_1-y_1)/2)
\]
preserves the binary norm, is integral on the chosen
odd pairs and squares to the identity. Simultaneous
negation preserves the convention. For a partner
inside the mask, including a fixed point, the new first
coordinate must equal \(\varepsilon x_2\) for some
other permitted \(x_2\), allowing \(x_2=x_1\).
If \(\varepsilon=-1\), the equality
\(3y_1=-2x_2-x_1\) forces \(y_1^2=1\bmod32\).
Since \(N(j)=1\bmod32\), this would give
\(z_1^2=-1\bmod4\). For the plus sign,
\(3y_1=2x_2-x_1\) and all \(x_2-x_1\) are multiples
of \(4Q\). Squaring gives
\(9y_1^2=x_1^2\bmod2^{a+3}\).
But \(\nu_2(x_1^2-1)=a+2\), whereas \(N(j)=1\bmod2^{a+3}\).
This requires \(2\nu_2(z_1)=a-1\), impossible for even
\(a\). The factor three in \(Q\) also rules out the
plus sign directly modulo three. This argument includes
both signed endpoints and holds across every submask
of one block. It precedes the assignment of code weights.

### Every first product after a local filter

Shift a reply to one top coefficient \(t\). Denote
the finite signed mask through \(t\), including the
group polynomial or code weights, by \(M\). After
combining coincident terms its exponents are
\(d_j=t-\nu_j\), where \(\nu_j=(N(j)-17)/72\).
For grouped replies the subscript includes the block.
There are at most \(2^{24}\) terms. Only repeated draws
at the same position can coincide, since different
positions are distinct modulo \(D\). Thus nonempty
group masks retain at least one complete block.
The single-block recovery mask always has all positions.

Choose any first product from \(A,C,M\). Its list
contains the nonzero coefficients through \(t\), even
after every equal exponent is combined. Grant a local
filter that keeps a first-product exponent \(u\) only
when some index **in the remaining factor's actual
support**, within its real range through \(t\), is
congruent to \(t-u\bmod L\). Allow any
\(1\le L\le2^{r-144}\) chosen on the input. The test
uses existence in the residue class. Computing the
simultaneous integer match is a different problem.

**Two unaries first.** Fix a retained \(j\) with
\((N(j),72L)=1\). Take primes \(2X<p<3X\) congruent
to \(N(j)\bmod72L\). Then \(u=(p-17)/72\) has
\([q^u]AC=1\), and \(d_j\) passes the congruence.
The whole mask spans this real interval because
the smallest label is \(N_0<2X\) and a central label
exceeds \(3X\). Under Dirichlet GRH, the
[explicit endpoint estimate](quadratic_line_radius_strip_grh.md)
gives more than \(2^{r+109}\) such indices. The main
term is at least \(X/(72L\log(3X))\) and the two
errors total less than \(2^{r+31}\). This conclusion
uses the full signed block at the root or in the tag.

**Mask first.** Use the same \(j\). Choose either
\(0\le i<2^{r-8}\) or \(0\le v<2^{r-8}\) for the
first unary. Its exponent is below \(X/4096\) and
the remaining desired index exceeds \(X/80\).
For a prime \(p\ge5\) dividing \(L\), the equation
\[
 9(2i+1)^2+8(9v-1)^2=N(j)\pmod p
\]
has \(p-\chi_p(-2)\) points by the quadratic character
sum on a nondegenerate conic of nonzero norm. With
either coordinate fixed there are at most two choices
of the other. Excluding the at most two points with
singular missing coordinate leaves at least
\((p-3)/2\ge p/5\) choices of the first coordinate.
The missing root then lifts through any requested
power of \(p\) for every lift of the chosen index.

At two, if \(C\) is missing, choose
\(T_i=\nu_j\bmod8\). There are two choices modulo 16.
The equation \((9v-1)^2=9(\nu_j-T_i)+1\) has roots
through every power since its right side is one
modulo eight. The index period \(24W\) would fail
because \(T_{i+24W}-T_i=4\bmod8\).
If \(A\) is missing, triangular numbers cover every
residue modulo a power of two, by lifting the odd
square \(8T_i+1\). At three the derivative of
\(9v^2-2v\) is a unit. For missing \(A\), choose
\(v=\nu_j\bmod3\), then lift \(i=0\bmod3\) with
unit derivative. These local choices combine by CRT.
One may take \(0\le v<L\) or \(0\le i<2L\)
for the missing factor, so its exponent is below
\(9L^2<X/80\). In particular these are real supports
of the unary series through the requested clip.

Write \(L'\) for the radical of \(L\) away from two
and three. A period \(48L'\) fixes all restrictions
on the first coordinate. At least half the proposed
range is covered by complete periods. If \(L=2^b3^sW\),
the wheel is squarefree. Keep the singular points too
at its odd primes, since no lift is needed there.
The fraction of the period retained is then at least
\(1/(8\cdot 2^{170} B)\). This gives more than
\(2^{r-185}\) choices. For arbitrary \(L\),
\(\omega(L')\le 2^{16}+\lfloor(r-144)/16\rfloor
=10446552\) by separating small factors. The fraction
is at least \(5^{-\omega(L')}/8\), giving more than
\(2^{134000001}\) choices.

For a different mask shift with gap \(\Delta\ne0\)
an equality of two first-product exponents gives a
difference of squares \(8\Delta\) or \(9\Delta\).
Both have magnitude below \(2^{2r+16}\). There are
at most twice the divisor count in ordered signed
solutions. Use \(\tau(m)\le2^{16}m^{1/4}\), since
\(e+1\le p^{e/4}\) for primes at least 17 and
\((1-2^{-1/4})^{-6}<2^{16}\) for the remaining six.
All other shifts together therefore remove fewer
than \(2^{r/2+45}\) choices. Each unary is injective
on its own indices. A private index retains the
original nonzero weight even in the extension field.

Thus either mask-first order leaves more than
\(2^{r-186}\) independent list entries at the original
wheel modulus and more than \(2^{134000000}\) at the
general modulus. A prime-bearing recovery question
always has the required unit \(N(j)\), even if \(L\)
is selected after seeing the mask. At the original
wheel every retained label is a unit. A 320 GB/s
stream transfers fewer than \(2^{67}\) bits in a year.
The bounds exclude these expanded lists, including
after congruence filtering, and leave room for a
method acting directly on the requested scalar.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_bilateral.py
~~~

The [replay](prime_norm_window_bilateral.py) compared
all 16,384 original coefficients after three-sectioning.
Dropping the shift in the last section failed 2,351.
Canonical carrying matched 196,608 bits with 1,344
overlap controls at odd multiplier one. All 131,063
physical ranks had the stated bucket sizes. Signed
triple products matched 106,594 toy coefficients
through the clips and 85 final tags. Reversing the
sign changed 63 tags. All 85 enlarged clips picked up
an exterior term. Among 62 shared shifts, 14 merged
terms and two cancelled completely. All 65,536 small
selection patterns and both proof paths on 960 labels
including 123 primes passed.

The reflection control retained 12,096 odd-valuation
cases including 1,344 fixed points, and none with
even valuation. All 340 local conic counts and 4,344
lift tests passed. The 108 filtered products retained
2,372 terms in total. Independent prime-researcher
work checked the schedule, 8,192 original coefficients,
three-section shifts, canonical carries, reflection,
physical codebooks and 28,800 twisted coefficients.
The initial independent tower control at multiplier
one exposed the overlap exception, now tested
explicitly. Two parent runs used 1.28 CPU seconds,
1.46 summed wall seconds and 69,763,072 bytes peak
RSS on one low-priority M4 thread. Timed agent controls
added approximately .32 CPU seconds plus small
scalar checks. No GPU, cloud or target labels.

The [direct estimates](prime_norm_window_affine.md)
still apply. No qualifying discovery under the
December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules).
Next try imposing simultaneous equality before building
a product. For a signed pair of mask shifts, the
difference of two represented norms is a linear
equation after fixing the coordinate differences.
Use the dense congruence and the real boundary to
bound the number of such differences that must be
inspected. Compare against an implicit weighted count
on the common ternary form, with every preparation
and recovery step priced.
