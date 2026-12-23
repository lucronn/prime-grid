# A common binary constant for the three Gaussian rows

## Protocol · 2026-12-20

Test direct distant digits on the [one-point formula](prime_norm_window_heat.md).
The previous small-radius calculation used a radix as large as
\(2^{6170}\) for the three rows. Try base **two**. Use existing
inert primes in the wheel twice so that the unwanted neighboring
norm counts vanish. Preserve the [row law](prime_norm_window_turns.md)
apart from the declared modulus and residue change, and keep
the same input distribution, deterministic proof, independent
replay, costs and zero prior exclusions. Require a net success
floor above .50 if the bits arrive on time.

* Test a single fixed real number, independent of the row
  parameters, with both a one-bit response at each slot and
  one packed response obtained by shifting and summing. Account
  for both tails and all carries. Check exact integer squares
  on small panels against direct signed counts and certified
  real intervals. Include rejected proposals, empty outputs,
  non-singleton rows, last slots, a zero above a one and a
  one above a zero. Test shifted bits, omitted guards and
  inadequate tail control. Separate tests on observed small
  gaps from the physical residue construction. Check that
  all guards can actually be chosen from the existing wheel.
* Try direct modular powering of a rational approximation,
  allowing all high digits to be discarded. Test the quotient
  identity against full small integers, including signed
  numerators, dyadic denominators, endpoint ties and carries.
  Try to exclude explicit short denominators by a collision
  between binary subset sums of powers. Target a lower bound
  of \(2^{80}\) **bits** on any denominator that works on a
  short trailing interval, even given the entire draw. First
  test a square isolation argument for the unshifted constant.
  Then force a triangular pattern of actual zero coefficients
  near the answer using extra inert primes. Test the choice
  of sign, the largest nonzero exponent, exact residue lifts,
  non-coprime denominators and insufficient precision. Identify
  the exact set of digits the proof requires. A lower bound
  for rational windows alone cannot rule out a direct bit
  formula.
* Check 12,560 separate guard primes for offsets
  \(-6032,\ldots,-1,1,\ldots,6528\) and 80 more for the
  subset sums. All must be three modulo four between
  \(2^{19}\) and \(2^{20}\). Put all their squares in a
  common period \(P\) including eight. Try offsets of the form
  \(P(2sR_0+u_s)+e_s\), \(R_0=2^{520000}\), where \(e_s\)
  fixes a zero shift at the first group and either zero or
  \(1+p\) at each prime square in the second. Use independent
  auxiliary words \(u_s\) only to prove existence of good
  offsets. Bound the positive tails over the true starts and
  these words before taking a union over the tests.
* Use exact toy instances, integer inequalities or certified
  enclosures, with independent checks. Count stopped runs.
  Single low-priority offline CPU, no prize-size labels,
  predictive holdouts, GPU or Colab. Give a speed credit only
  for a method that prices the actual access to the bits.

### Additional test after the first binary replay

The four-offset test passed after varying the lifts. Can the
zero shifts themselves be **valid draws**? At 112 new inert
primes immediately above the wheel, jointly move the start
and slope word of every row, making the entire shifted row
zero at the highest differing bit. Test an additive response
to a sum of two six-coordinate inputs via any finite abelian
group. Demand the marked output exactly, or its phase modulo
one to \(2^{-116}\). Try to prove a \(2^{112}\)-bit lower
bound for this specific summary, including the full flags or
any active bit of the address. For the phase test, allow a
rational replacement of the binary constant, adapted to the
entire local neighborhood. Check the size of that neighborhood
by counting single-slot displacements, and compare a threshold
alone to a phase. Require a separate calculation of the exact
rank, collision, orientation and a control omitting the slope.
Price direct access to the integer and the binary constant
separately. Keep the original 80-prime packet test.

### Floor-only control and fixed miniature

After the rank replay, test a proposed adversarial example
using a short rational whose doubled phases follow the required
one-sided threshold but miss the phase accuracy. Add a
power of three to the CRT conditions on the translated start.
Test the whole forced triangle and require a large phase
error somewhere. Independently of selecting examples by gaps,
use every position through 600,000 with \(M=5\bmod8\),
\(M=4\bmod9,\ M=2\bmod7,\ M=8\bmod121\). These small
guards remove the first negative alias and the first three
positive ones. Count every omitted-tail error. This is an
arithmetic check, separate from the physical guarantee.

## Result

Use the one constant
\[
        T=\left(1+2\sum_{r\ge1}2^{-r^2}\right)^2.
\]
On the modified physical draw below, with probability greater
than \(1-2^{-200}\), **each of the 8,388,605 requested marks is
the ordinary fractional binary digit at position \(M-3\) of
\(T\)**. Positions start at 1. One can also use just the low
6,033 bits of one rounded sum of shifts of the same constant.
This removes the large radix and makes the real number being
queried universal. The index of a digit still has about 332
million bits. Explicitly reaching that position by building
the prefix fails the annual cost target.

Two tests address random access by modular arithmetic.

* A rational approximation to a trailing window of the
  packed sum needs at least \(2^{80}\) denominator bits when
  the packet is nonempty and fits. This holds even after all
  digits more than \(2^{1026000}\) places to the left are
  discarded. Only specified widely separated parts of that
  interval are needed for the proof.
* On actual nearby legal draws, a common additive summary
  for an active flag or address bit needs \(2^{112}\) state
  bits. This includes accurate modular phases of sums of
  powers, with separate moduli allowed. A threshold alone
  can reproduce the forced triangular pattern with a much
  shorter rational. Thus the numerical accuracy assumption
  matters for the second test.

### Making adjacent coefficients vanish

Use \(H=332192840,\ X=2^H,\ Y=8\cdot3^{209590327}\),
\(D=3^{69863450}\), the TF25 wheel
\(W=\prod_{5\le p\le2^{25}}p\), and \(m_0=8DW\).
Of the 19,341 primes three modulo four in \((2^{19},2^{20})\),
take the first 12,640, with product \(U\). Use
\(m=m_0 U,\ P=8U^2\). Assign one prime \(p_k\) in increasing
order to each integer in
\[
       \mathcal K=[-6032,-1]\ \cup\ [1,6528].
\]
The remaining 80 primes are for the window test. Choose one
class \(0<c<m\) by CRT with
\[
 c=5\bmod8,\quad c=2\bmod7,\quad
 c=p_k-k\bmod p_k^2,\quad c=1\bmod \frac m{56\prod_{k\in\mathcal K}p_k^2}.
\]
The last congruence includes the 80 unused squares and \(D\).
These moduli are pairwise coprime. Every prescribed residue
is a unit. For every \(M=c\bmod m\), even after any shift
by a multiple of \(P\),
\[
                 r_2(M+k)=0\quad(k\in\mathcal K).
\]
Indeed \(p_k\) divides that argument exactly once. A sum of
two squares divisible by such a prime has both coordinates
divisible by the prime. Here \(r_2\) counts ordered signed
pairs, with value one at zero and zero below it.

Keep the [three-row sampling and proof](prime_norm_window_turns.md).
In detail, \(K=2^{172000000},\ B=K/2^{66}\),
\(n_1=2^{22}-1,\ n_2=n_3=2^{21}-1,\ Z=n_1 n_2\).
Independently for each row draw uniform \(0\le a<K,\ 0\le b<B\).
At width \(n\), put
\[
 \begin{aligned}
 o&=m(\lceil Y/m\rceil+K)+c,\\
 \Delta&=1+Z(\lceil Y/(nmZ)\rceil+b),\qquad S=m\Delta,\\
 M_j&=o+ma+jS,\qquad 0\le j<n.
 \end{aligned}
\]
The 245,076-bit product \(U\) is bounded even by \(2^{252800}\).
Thus \(mK<Y2^{-197200}\) using the earlier wheel bound.
Also \(0<nS-Y<mK\), so every label is in \([Y,2Y)\).
The prime support of \(m\) and the ratio \(\varphi(m)/m\)
are identical to those of \(m_0\). The same single and pair
bounds apply because \(mZ(j-i)\) for distinct indices adds
no new prime divisor, and the GRH endpoint error uses only
the upper bound \(mZ|j-i|<X\). The false-mark estimate uses
the same small prime exclusions. The seventh-root trace uses
the unchanged classes at \(D,8,7\).

### Exact binary read

Let \(d_i=22,21,21\) respectively and \(A=2^{90}\).
With \(b_i=\sum_{\ell<i}(d_\ell+1)\), use the
[one-based weights](prime_norm_window_heat.md)
\[
 w_{ij}=A^{b_i}\left(1+\sum_{k<d_i} A^{k+1}
                            \operatorname{bit}_k(j+1)\right).
\]
Below a single \(j\) can stand for both subscripts. Define
\[
 R=T\sum_j w_j 2^{M_j},\qquad C=\sum_j w_j r_2(M_j)/8.
\]
Each multiplier \(w_j<2^{6030}\). At a label \(M=5\bmod8\)
the axes and diagonals are impossible. Exactly one of the
coordinates is even. Consequently \(r_2(M)/8\) is the
number of positive \(x^2+4y^2=M\) representations. The
[Gaussian parity test](prime_norm_window_chirp.md) marks
every prime and charges all composite marks separately.

Expand \(T=\sum_{n\ge0}r_2(n)2^{-n}\) by absolute convergence.
For \(d\ge0\) divisible by \(P\) in the ranges below, write
\[
 2^{M-d}T=2^{6033}I+r_2(M-d)+
           \sum_{k>6528}2^{-k}r_2(M-d+k).
 \tag{1}
\]
Here \(I\) is an integer, and (1) also holds for signed shifts
by \(m\) inside the label range. Negative offsets through
\(-6032\) vanish, and every earlier term is an integer multiple
of \(2^{6033}\). The remaining tail is nonnegative. At \(d=0\)
the bounds below put the sum of all **weighted** tails below
\(1/4\), except on a set of probability less than \(2^{-200}\).
In particular
\[
  \lfloor 2^{M-3}T\rfloor\bmod2=r_2(M)/8\bmod2,\qquad
  \operatorname{round}(R)\bmod 2^{6033}=8C\bmod 2^{6033}.
\]
The first formula reads one bit directly. The second requires
\(C<2^{6030}\) to recover all 67 base-\(A\) digits. The
[carry first moment](prime_norm_window_heat.md) applies to
every unit class of this modified \(m\), bounding the chance
of an overflowing row below \(2^{-62}\) for the whole draw.

For direct bits take the XOR of the one-based indices of
the marked positions and their count modulo two in each row.
For the packed read these are just the low bits of the 67
digits. Use the first odd row among the first two, otherwise
the third, and fail on zero address. The success calculation
credits only singletons and charges every composite mark.
The individual bit path needs no assumption on digit carries.

### Tail estimates, including adaptively chosen shifts

For a fixed row spacing the slot is uniform on \(K\)
consecutive terms of a progression with step \(m\). If
\(0<M+u<X\) throughout and \(g=\gcd(c+u,m)\), then
\[
 \mathbb E r_2(M+u)
 \le 8\left((1+\log\sqrt X)\tau(g)+\sqrt X/K\right)
 < 2^{31}\tau(g).
 \tag{2}
\]
Indeed \(r_2(l)\le4\tau(l)\). Pair divisors through \(\sqrt l\).
A test divisor \(v\) requires \((v,m)\mid g\) and has
probability at most \((v,m)/v+1/K\) when compatible. Expand
\((v,m)\) by summing \(\varphi(e)\) over its divisors. Summing
the harmonic series for the multiples of each \(e\mid g\)
gives (2).

For \(u=k\) or \(u=k-mh\) with \(|h|<2^{5890}\) and
\(6528<k\le 2H\), the part of \(g\) away from \(7P\) divides
\(1+k\) and contributes at most \(2^{30}\) to \(\tau(g)\).
The factors at two and seven cost at most eight together.
Until \(k>2^{18}\) the remaining primes cost one because
\(0<k-k_0<p_{k_0}\) at any guard and \(0<k+1<p\) at
the extra primes. Subsequently allow \(3^{12640}<2^{20040}\)
for all of them together. Thus one may use \(2^{75}\) as
the near expectation in (2) and \(2^{75+20040}\) later.
For \(k>2H\) the elementary \(r_2\le4(X+k+1)\) gives total
weighted-by-\(2^{-k}\) tail below \(2^{5-H}\) per slot.
All the earlier arguments stay inside \((0,X)\) since
\(m2^{5890}\ll Y\).

At \(h=0\) the total expectation after the weights and
positions is bounded by
\[
 2^{6030+23}\left(2^{75-6528}
        +2^{75+20040-2^{18}}+2^{5-H}\right).
\]
Markov gives the claimed bound. For the legal-shift test
sum **without** the \(w_j\) over every slot and all signed
\(h\) in the displayed range. Except with probability below
\(2^{-400}\) this total is below \(2^{-120}\), since
\(5892+23+75+120-6528=-418\). This simultaneous estimate
allows shifts chosen from the full input.

## Can a rational replacement jump to the requested positions?

For a rational \(v/b,\ b>0\), the low \(p\) bits of
\(\operatorname{round}(2^Wv/b)\) are available without the
large numerator. Form
\[
   z=v(2^W\bmod 2^p b)\bmod 2^p b,\qquad
   \left\lfloor z/b+\tfrac12\right\rfloor\bmod2^p.
\]
Removing the integer multiple of \(2^p\) commutes with
rounding, including upward ties for negative inputs. The cost
is modular powering with \(p+\operatorname{bits}(b)\) bits.
The numerical challenge is to supply the rational. A sum of
rational terms is allowed, using their common denominator.

### Preliminary test for the old large radix

Here only set \(Q=2^a,\ a\ge6170\) and
\(T_Q=\Theta(1/Q)^2\). With \(1\le d\le2^{2500}\) and
\(0<b<2^d\), there is no rational \(v/b\) within
\(Q^{-(\lceil(d+1)/2\rceil+3)^2}\) of \(T_Q\).
Two subsets of \(1,Q,\ldots,Q^{d-1}\) have the same
sum modulo \(b\). Subtracting gives a nonzero multiple
\(B=\sum_{j=0}^i e_j Q^j\), with \(e_j=0,\pm1\), \(e_i=1\).
Choose one of the four consecutive \(k\) starting at
\(\lceil(d+1)/2\rceil\) for which
\([k^2-d+1,k^2]\) contains no twice-square. Each bad \(k\)
requires \(k-1<\sqrt2\,t<k\), impossible four times in
succession since \(3\sqrt2>4\). The interval contains just
one square. With \(n=k^2-i\ge1\), the units coefficient in
\(Q^n B T_Q\) is \(\sum e_j r_2(n+j)=4\bmod8\) by orbits
of signs and exchange. Higher powers are divisible by eight,
and the absolute tail is at most \(6d(k+2)/(Q-1)<1/4\)
using \(r_2(l)\le6\sqrt l\) for positive \(l\).
But \(Q^n Bv/b\) is divisible by eight and the approximation
error after scaling is at most \(Q/(Q-1)\). This proves the
preliminary bound. It requires the earlier digits. The
following test moves the collision to the requested end.

### Trailing window of the binary packet

Let \(L=2^{80}\) and \(W_*=2^{1026000}\). In the next result
allow an arbitrary leading integer \(J\), so only a suffix of
the packed answer is constrained. Except for the tail and
carry exceptions below, on any nonempty packet,
\[
       |R-2^{W_*}(J+v/b)|\le 1/4
       \quad\Longrightarrow\quad \log_2 b\ge L .
 \tag{3}
\]
This concerns numerical proximity to the trailing window.
It permits any integer numerator, without charging for finding it.

For each \(0\le s<L\) let \(e_s\bmod P\) be zero modulo
eight and every \(p_k^2\), and equal to
\(\operatorname{bit}_i(s)(1+p)\bmod p^2\) at extra prime \(i\).
Use least residues. With \(R_0=2^{520000}\) and independent
uniform \(0\le u_s<R_0\) set
\[
                 E_s=P(2sR_0+u_s)+e_s.
\]
Then \(E_s\) increases strictly, adjacent differences exceed
\(2H+1\), and \(E_s<W_*\) since \(P<2^{505603}\).
For \(s<t\) put \(d=E_t-E_s\). Equation (1) still applies:
\(d\) is zero at all original guard squares and modulo eight.
At the highest differing bit one has
\(M-d=-p\bmod p^2\), so even the central coefficient vanishes.

We need small tails at all these differences on one common
family. At \(k>6528\) the 80 extra primes have possible
residues \(k,k+1,k+2\bmod p\). Through \(2^{18}\) these
are all units. Charge the same coarse \(3^{12640}\) factor
later. Outside \(7P\) the common divisor divides \(1+k-d\).
For \(k\le2H\) this integer is nonzero, of magnitude less
than \(W_*\). Pair the divisors of this common divisor around
its square root. For each candidate \(v\le2^{513000}\)
dividing the part \(m'\) of \(m\) coprime to \(7P\), fixing
all words but \(u_s\) costs at most \(1/v+1/R_0\), since
\(P\) is a unit modulo \(v\). The expected divisor count is
therefore at most
\[
      2\left(\prod_{p\mid m'}(1-1/p)^{-1}+2^{513000}/R_0\right)<66.
\]
Thus the same three tail estimates hold after averaging over
the offsets. Sum over at most \(2^{160}\) differences including
zero. The expected sum of weighted tails is below \(2^{-239}\)
by \(6030+23+160+75-6528=-240\). Consequently except on a
fraction below \(2^{-230}\) of draws there exists a choice
of all the \(u_s\) with total below \(1/4\). The auxiliary
words are proof witnesses. No step of the proposed search
generates them.

For \(b<2^L\) two subsets of the \(2^{E_s}\) have identical
sum modulo \(b\). Subtract and orient so the last nonzero
coefficient is \(+1\), at index \(t\). Multiply (3)'s
approximation by
\[
            V=\sum_{s\le t}\epsilon_s 2^{E_s-E_t},
            \qquad \epsilon_s=0,\pm1,\quad |V|<2.
\]
The approximant becomes divisible by \(2^{6033}\), since
\(b\mid 2^{E_t}V\) and \(W_*-E_t>6033\).
By (1), \(VR\) is within \(1/4\) of \(8C\) modulo \(2^{6033}\).
The integer \(8C\) has distance at least eight from a multiple
of \(2^{6033}\) whenever \(0<C<2^{6030}\). This contradicts
the scaled error of at most \(1/2\). Normalizing at the
**last** nonzero index is essential to keep that error small.

In fact for any one family with the stated tail property it
suffices to approximate \(R/2^d\) modulo \(2^{6033}\) to
within \(2^{-84}\) at zero and at the positive differences
of that family, using the same shifted rational. The signed
sum then costs at most \(2^{-4}\) in place of \(1/2\).
An answer only at the central low bits imposes fewer
conditions than either result.

## Uniform reads on legal nearby draws

The shifts in (3) were deliberately chosen off the candidate
class. There is also a construction **inside the search law**.
Represent a draw by its six nonnegative start and slope words
\(x\). For fixed \(\lambda_j\in\{0,1\}\) let
\[
       F(x)=\sum_j\lambda_j r_2(M_j(x))/8\bmod2 .
\]
This includes a single slot, a row flag or any bit of a
one-based XOR address. Suppose \(F(x)=1\), and that every
coordinate is at least \(2^{5824}\) from the edges of its
allowed interval. The probability of losing any edge by this
restriction is below \(2^{-171990000}\). No prime-density
hypothesis is needed in this section.

### A family with zero on one side

Let \(L'=2^{112}\). Use the first 112 primes \(q_i=3\bmod4\)
above \(2^{25}\). The last is 33,557,879. The product of their
squares is 5,601 bits. For each prime and each row, solve
\[
 o+ma-m\delta_a=q_i\bmod q_i^2,\qquad
 S-mZ\delta_b=0\bmod q_i^2 .
\]
Both multipliers are units there. Choose nonnegative vectors
\(u_s,\ 0\le s<L'\), by CRT with coordinates congruent to
\(\operatorname{bit}_i(s)(\delta_a,\delta_b)\) at each prime
square for each row. Take each coordinate below \(2^{5824}\).
All \(x-u_t+u_s\) are legal draws. For \(s<t\) look at the
highest differing bit. The new intercept is \(q_i\bmod q_i^2\)
and the entire new spacing is zero there. Every slot on
every row therefore has zero norm count. We have
\[
    F(x-u_t+u_s)=0\ (s<t),\qquad F(x-u_t+u_t)=1 .
 \tag{4}
\]
This proves full binary rank on the corresponding square
matrix. The unused side may be arbitrary. For (1) at any
of these slots only the single displacement
\(h=(u_{t,a}-u_{s,a})+jZ(u_{t,b}-u_{s,b})\) matters.
Its absolute value is below \(2^{5890}\). The previous
simultaneous bound applies even though the vectors used \(x\).

### A bound on additive summaries

Suppose the answer for \(y+z\), in turns modulo one, is
\(\ell_y(g_z)\), where all \(g_z\) belong to one finite
abelian group \(G\) and each \(\ell_y:G\longrightarrow
\mathbb R/\mathbb Z\) is additive. Both maps can be chosen
using the neighborhood. Require error at most \(2^{-116}\)
in circle distance from \(F(y+z)/2\) on the entries \(s\le t\)
of (4), with \(y=x-u_t,\ z=u_s\). Then
\[
                       \log_2 |G|\ge 2^{112}.
\]
Indeed if two subsets of the \(g_{u_s}\) have equal sum,
subtract their indicators. Apply \(\ell_{x-u_t}\) at the
last differing index \(t\). The signed answer sums to zero,
the ideal signed sum equals \(1/2\) modulo one, and the
total error is at most \(2^{-4}\). Thus all subset sums are
distinct. An exact additive binary output is included by
embedding a bit as zero or half a turn. This lower bound
prices a state for a uniform representation on these inputs.
It makes no claim of high average error on ordinary draws.

For the actual real constant the phase
\[
         T\sum_j \lambda_j 2^{M_j(y+z)-4}\pmod1
\]
differs from \(F(y+z)/2\) by less than \(2^{-120}\) on the
simultaneous good event. A rational \(A/b\) substituted for
\(T\) admits precisely such a representation, with one
coordinate modulo \(16b\) per included slot. Use
\[
 g_z(j)=2^{m(z_a+jZz_b)}\bmod16b,\qquad
 \ell_y(g)=\sum_j \lambda_j A 2^{M_j(y)}g(j)/(16b)\pmod1 .
\]
The shifts are nonnegative. Even \(b\) is permitted. A
replacement within \(2^{-117}\) of the true phases on these
inputs thus needs \(n\log_2(16b)\ge2^{112}\) for \(n\)
included slots. Even using all 8,388,605 positions implies
\(\log_2 b>2^{89}\). More generally a sum of modular powers
with separate bases and moduli can use the product of their
states. This charges total state capacity of the specified
form, including each position that needs its own coordinate.

### Why the threshold alone remains open

For the forced part of (4), take the state \((1,s)\) modulo
\(4L'\) in each coordinate, and use the character
\((g_1,g_2)\mapsto((2L'-t)g_1+g_2)/(4L')\). The phase is
\(1/2+(s-t)/(4L')\). Its upper-half indicator gives every
required bit with only 228 state bits.

There is a corresponding short rational for the triangle of
one marked position at \(j=0\). Set \(J=3^{72}>2L'\), and
also prescribe \(u_{s,a}=s\bmod J\) in the CRT construction.
The enlarged period still fits below \(2^{5824}\).
Put \(h=69863451,\ b=3^h J\). By lifting the exponent at
three, \(2^m=1+3^h c_3\) with \(c_3\) a unit at three.
Indeed \(m\) has three-adic valuation 69,863,450 and
\(v_3(4-1)=1\). For every integer \(v\),
\(2^{mv}=1+3^h c_3 v\bmod b\), also for negative \(v\)
by inversion. Choose
\[
   b/2\le r<b/2+J,\qquad r=c_3^{-1}\bmod J,\qquad
   A2^{M_0(x)-4}=r\bmod b.
\]
The resulting phase on the forced triangle is exactly
\(r/b+(s-t)/J\) modulo one. At equality it is in the upper
half. At \(s<t\) it is in the lower half, since
\(J/b=3^{-h}<1/J\). The denominator has only 110,731,065
bits. This example uses the chosen center and forced pattern.
It gives no rule for identifying an active center, or for
the unconstrained entries. It shows why high phase accuracy
and a correct single floor bit require different arguments.

## Testing actual floor-based selection

### Protocol after the threshold counterexample

Try an unconditional probability bound for a shared rational
approximation \(v/(2^s3^e d)\), \((d,6)=1\), fixed before
the start words. Charge the information in the entire rounded
packet and the low 6,033 bits of every shifted value, with
arbitrary postprocessing. Allow the full slope words and a
start residue at stride \(A\). If
\(r=v_3(2^m-1)\), test
\(A=\operatorname{ord}_d(2^m)3^{\max(e-2r,0)}\) through
\(2^{170000000}\). At this stride every slot on the row
should move by the same angle, so try interval decomposition
by a single short rotation and the Brun–Titchmarsh inequality.
Test the simpler periodic regime separately. Target prime
probability below .00012 per proposal, with seven attempts
below .001, even with free evaluation. Include nonconstant
choices of addresses, all three rows, frozen slopes, clipped
progressions, short pieces, wraps, negative weights and
ties. Compare direct modular powers, affine phase predictions
and observed changes in the proposed slot. Test attempts
omitting the extra factor at three and the cofactor period.
Use small exact arithmetic only. No access to prior prime labels.

### Probability result for a fixed rational

For the class just specified the **unconditional** probability
of proposing a prime is below **.000117772** per choice, and
below **.0008244** for seven choices. The proof uses the
actual floor and rounding decisions. It allows arbitrary
ranking and postprocessing of these observations. The yield
bound applies directly to the discontinuous floor rule.

Here are the information assumptions. One can condition on
the training data, coins and spacings. For each row, once the
other two start words are fixed, the only dependence of the
choice on this start \(a\) is through its residue modulo a
fixed stride \(A\), the observed floor values and the rounded
packet. The rational and stride can be fixed from independent
information. The bound also works with parameters chosen
separately on each residue of a common applicable stride.
Use \(s\le Y-6033\). The allowed observations include the low
6,033 integer bits of \(2^{M_j} T'\) at **every** position and
of the rounded packet using \(T'=v/(2^s3^e d)\). They include
the proposed single bit. The numerator can have either sign.
A draw-dependent denominator or branching on other digits of
the moving start requires a separate analysis.

With \(b=3^e d,\ (d,6)=1,\ r=69863451\), one sufficient
stride is
\[
       A=\operatorname{lcm}\left(\operatorname{ord}_d(2^m),
                                3^{\max(0,e-2r)}\right).
\]
Use order one at modulus one. The product in the protocol
also works. Even more generally any \(A\) with
\(b\mid(2^{mA}-1)(2^m-1)\) works. To see sufficiency in
the displayed example, the first factor contains \(d\) and
has three-adic valuation \(r+v_3(A)\). The second contributes
another \(r\). This covers pure powers through \(e=246984960\)
with \(A\le2^{170000000}\), a 391,461,900-bit denominator.

Freeze one residue and write \(a=a_0+Ax\). Put
\(B_0=2^{mA}-1\). Modulo \(b\) we have
\[
       B_0^2=0,\qquad B_0(2^{jS}-1)=0,
\]
since \(m\mid S\). Thus for all nonnegative \(x\),
\((1+B_0)^x=1+xB_0\bmod b\). Removing the power of two
in the denominator first, all
\[
         T'2^{M_j-6033}\pmod1
\]
on this row are translations of **one common phase**
\(x\alpha\bmod1\). The remaining rows contribute fixed
quantities. For the packed value the moving coefficient of
this phase is \(\sum_{\rm row}w_j<2^{6053}\).
Consequently the vector of all observations is constant
between at most
\[
       2^{6033}(2^{23}+2^{6053})<2^{12200}
\]
breakpoints of a single circle. Rounding just shifts the
breakpoints, and isolated endpoints can be counted separately.

Let \(Q=2^{1000000}\). Among \(0,\alpha,\ldots,Q\alpha\)
two are in the same one of \(Q\) equal intervals, so a
step \(1\le v\le Q\) has \(\|v\alpha\|<1/Q\).
Split \(x\) first modulo \(v\) and then into consecutive
chunks of length at most \(Q\) along that progression.
The lifted phase moves monotonically by less than one turn
per chunk, including the case of a constant phase.
The number of chunks summed over all residues is at most
\(K/Q+AQ\le2K/Q\). Allowing separate decisions on ties,
the number of constant runs is at most \(2^{12203}K/Q\).
Thus fewer than \(2^{-7790}K\) words lie in runs of length
below \(2^{980000}\).

On each long run choosing this row the proposed index is
fixed. Its labels form \(L\) consecutive terms with step
\(D_0=mAv\). If the class is nonunit every label has a
proper divisor, since \(D_0\le mK<Y\). For a unit class use
the Brun–Titchmarsh inequality on an interval of length
\(LD_0\). It bounds the prime fraction by
\[
      \frac{2D_0}{\varphi(D_0)\log L}
               < \frac{80}{980000\log 2}.
\]
Indeed every new prime of \(Av\) exceeds \(2^{25}\) and
there are at most \(172000000/25\) such primes, giving
\[
 \frac{D_0}{\varphi(D_0)}
 \le \frac{\exp(172000000/(25(2^{25}-1)))}{.03225094861}<40.
\]
Charge this fraction times the mass on which the row is
selected. Average over frozen inputs and then sum over rows.
There is only one selected row. The short-run exceptions add
at most \(3\cdot2^{-7790}\).

This argument also allows ranking a pool of up to \(2^{67}\)
independent draws with the specified observations. For each
draw and row, freeze all others and charge the long-run cost
only on selection of that draw and row. The exceptional mass
is still below \(2^{-7700}\). The bound is per requested
choice including possible abstention. Conditioning on a rare
acceptance needs its own probability denominator. For seven
choices use the union bound, including the sequence of choices
on the all-rejections path if only pass or fail is returned.
Additional information about the rejected labels would change
the feedback model.

### Two variants

* If the whole observation has a common period
  \(A\le2^{170000000}\) on the anchor, take the residue alone.
  Each class has at least \(2^{2000000}\) words. The same
  argument gives **.000057709** per choice even with arbitrary
  information about that residue. A shared odd denominator
  below \(2^{170000000}\) always has a sufficient period by
  the order bound. For the pure power of three the period
  is \(3^{\max(e-r,0)}\). Any common period in this range
  works independently of its origin.
* For \(A\le2^{32000000}\), allow 65,536 unrelated rotations
  on each residue, with one fixed binary interval test per
  rotation and any decision function. Use \(Q=2^{2136}\)
  boxes per direction and simultaneous approximation with
  \(v\le Q^{65536}\). Now \(AQ^{65537}\le K\).
  The number of constant runs is at most \(2^{20}K/Q\)
  by the two endpoints per test, including ties. Discarding
  runs shorter than \(2^{2076}\) costs at most \(2^{-40}\)
  per row on a single draw. The upper bound is .055596
  per choice or **.38917** for seven on that draw. This
  variant fixes the tests on each residue before observing
  the answers. The earlier [nonlinear study](prime_norm_window_nonlinear.md)
  uses a different sampling law and handles adaptive queries.

## Replays

Reproduce the three controls on one low-priority offline M4
thread from the project directory.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_binary.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_binary_states.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_binary_floors.py
~~~

### Direct integers and shifts

The [digit replay](prime_norm_window_binary.py) squared the
dyadic lower endpoint from roots through
\(\lfloor\sqrt{600000+128}\rfloor+1\). The omitted theta
tail is bounded by four times its first power of two and
\(\Theta(1/2)<3\), giving a rigorous upper endpoint for
the square. The script checks that both endpoints give the
same requested integer, and separately enumerates signed pairs.

* All ten fixed miniature labels \(6421+60984j\) through
  600,000 passed, with five ones. Of 117 small trace-class
  sites, 77 passed the sufficient one-bit guard checks. All
  matched. Shifting the bit changed 41. On 240 small three-row
  paths the row counts were 123, 55, 62. There were 183
  multiple-mark panels, 54 last-slot selections, 149 small
  proofs confirmed by trial division, 48 rejects and 43 empty
  outputs. These panels were selected using known small gaps.
* Independent binary integer squaring enclosed the first
  1,048,576 fractional bits. On 6,242 labels \(37\bmod168\)
  there were 2,080 with \(M-1=3\bmod9\). Of these 2,078
  passed the tail bound, with 627 ones and 729 multiple
  representations. All 2,078 matched. The other two failed
  the bit equality. Omitting the lower guard gave 25 errors
  and shifting the bit gave 652. Both implementations counted
  19,341 eligible physical primes and verified all 12,640 local
  assignments.
* The miniature packed test found 99 usable positions and
  three arithmetic progressions for the first row. All 96
  five-position, seven-digit panels matched the integer
  answer. Omitting the three orientation bits changed 77
  answers. There were 15 errors from the negative side. The
  initial search through 4,096 failed to produce a positive
  overflow. The planted \(M=8\cdot5\cdot13\cdot17\cdot29-3\)
  gives 64 representations at the third positive offset and
  a wrong bit.
* All 7,595 modular quotient tests passed, including 110
  upward ties and 1,961 wraps under the script's predicate.
  For twelve known nonzero packets at each requested width
  the table gives denominator bit lengths of the first
  continued-fraction convergent accurate to \(1/8\) in units
  of the full integer. Every modular result matched the low
  ten bits. These convergents were built **from the known
  integer**. Their construction supplies no random-access
  algorithm.

| Trailing width in bits | Minimum | Maximum |
| ---: | ---: | ---: |
| 32 | 17 | 18 |
| 64 | 33 | 35 |
| 128 | 63 | 69 |
| 256 | 128 | 135 |
| 512 | 255 | 261 |
| 1,024 | 512 | 516 |
| 2,048 | 1,023 | 1,028 |
| 4,096 | 2,049 | 2,052 |

The binary triangular test covered 1,386 forced zeros and
737 nonzero responses with the opposite sign. Fixed initial
lifts gave no family meeting the small tail threshold. After
1,559 varying lift families, four passed. All 60 denominator
checks passed, with 44 using a negative coefficient.
Independent tests covered 1,773 large-radix denominators,
765 normalized packets, all \(d\le32768\) in square isolation,
384 directed zero shifts and 465 small denominators on 31
nonempty packets. Omitting the square lift gave 33 leaks and
the opposite sign gave 208.

### Legal draws, rational observations and prices

The [state test](prime_norm_window_binary_states.py) checked
4,480 translated sites using the 112 physical CRT primes and
the actual index stride with synthetic intercepts. On 192
small three-row draws all 8,064 forced zeros held. Freezing
the slope produced 2,030 incorrect counts. There were 571
full-rank active matrices and corresponding subset collisions
at smaller state sizes, 5,710 one-sided threshold controls
and 6,144 rational-power decompositions with signed weights.
The rational floor counterexample matched all 546 forced
floor bits, with 462 errors above a quarter turn on the
strict lower triangle. Those tests verify the prescribed
pattern, irrespective of the unconstrained side.

The [rotation replay](prime_norm_window_binary_floors.py)
matched 120,480 phases on 160 tapes, 80 nonconstant. It
tested 12,952 constant segments, 648 clipped chunks and
6,883 changes of chosen action. Omitting the extra stride at
three or the cofactor period broke 60 or 16 controls.
The first block size 31 returned exactly on every small
period and missed the drift control. Size 11 supplied it.
An independent calculation matched 10,920 phases and 2,520
weighted sums and floors on 360 panels including 8,400
dyadic removals. Omitting the cofactor period broke 129
of 150 phase controls and 128 packed floors. Dividing the
stride by three broke 102 of 144 phases and 72 floors.

Final main CPU seconds were .82, .92 and .64. The nine
timed main invocations including stopped checks and the tail
probe used 6.99 CPU seconds, 7.85 summed wall seconds and
82,935,808 bytes peak RSS. Independent completed checks
added .88 CPU seconds and 53,444,608 bytes peak RSS, with
an earlier independent naive division pilot interrupted after
about 15 wall seconds. No production labels, predictive
holdouts, accelerator or cloud use.

## Discovery and next experiment

The supply proof under Dirichlet GRH gives over \(2^{171999973}\)
prime starts per slot and spacing. The [original success
calculation](prime_norm_window_turns.md) gives gross probability
above .51574895. Subtract \(3.367\cdot10^{-8}\) for composite
marks, the execution allowance \(.002002+2^{-60}\), and at
most another \(2^{-60}\) for the numerical and carry losses.
The net exceeds **.5137469 conditional on timely acquisition**.
A direct read uses 8,388,605 individual bits in the worst case,
or 6,033 low bits of the single aggregate. A full prefix of
\(T\) still requires more than \(2^{332192809}\) bits, and
direct formation of the theta series reaches more than
\(2^{166096404}\) square terms. At a nominal 320 decimal
GB/s, streaming even \(2^{80}\) denominator bits once would
take over 14,974 years. This charges explicit representation.

The six input words occupy 128,999,976 bytes. Use 365 days,
75 reserve days, three setup hours, 120 input seconds,
.001 second per position and .0066899224 seconds per T4
square equivalent. The primary and independent replay cost
up to 652,514,127 and 664,385,680 equivalents. There are
16,226,733 whole seconds left for all remaining work, below
1.935 seconds per bit if reading the whole panel separately,
including wheel construction, CRT, addressing, recovery,
extra arithmetic and retries. At the stipulated full primary
price of 4,365,269 seconds rounded up, even dropping all
overheads and the replay allows only seven full primaries.
Cheaper rejection or a different proof price would need its
own accounting. The direct benchmarks are still
[138,830–159,129](prime_near_stream_order.md) and
[150,971–173,427](prime_near_affine_trials.md) T4-years
under the respective independent and clustering assumptions.

For the next direct test, exploit the **known zero run**
on each side of the answer in (1). Seek a nonlinear
bit computation using just the two sparse inputs to the
binary square. Test joint carries through a selected group
of separated addresses against direct squaring. A useful
algorithm must price constructing those sparse inputs
without expanding their complete square supports. The
additive-summary argument permits an operation using the
whole target jointly, and the fixed rational test leaves a
genuinely input-dependent calculation open.
