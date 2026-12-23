# Four prefix queries using only independent vertex moments

## Conditional lower bound · 2026-12-19

The [four-arm schedule](prime_project_arms.md) has a
conditional success probability above **.5021** on
the [full 23-shift grid](prime_cube_compact.md), with
the wheel through \(2^{20}\), zero prior exclusions,
ordinary marks and the stated execution allowance.
This calculation uses Dirichlet GRH and assumes exact
reads within budget. It needs prime probabilities
only for affinely independent sets of up to six
vertices. All dependence charges below are counts of
binary patterns.

The \(j\)-th arm has prefix \(0^{j-1}1\) and
\(q/2^j\) slots for \(q=2^{23}\), \(1\le j\le4\).
On the first odd reply ask the parity of one half
of the current odd set, then retain the odd half.
This spends \(j+(23-j)=23\) replies and ends at a
marked address, even with many marks. Charge one
proof and one independent replay. Four even replies
end the search. If each scalar read scans its own
slots, a successful path visits
\[
 \sum_{i=1}^j q/2^i+(q/2^j-1)=q-1
\]
slots counting repeats, and failure visits \(15q/16\).
The cost of producing their coefficients is open.

## An upper polynomial that drops dependent even sets

Choose an auxiliary union \(A\) by including each
arm independently with probability one half. This
averaging is for the proof only. For fixed marks
the average of \((-1)^N\), with \(N\) marks in
\(A\), is the indicator that all arms are even.
First take true prime marks on uniform integer shifts.

Write \(B_i=\binom Ni\). Let \(I_i\) count affinely
independent \(i\)-subsets of the marked vertices in
\(A\), over the rationals. Let \(G_i\) count such
subsets which remain independent upon adjoining
**any** other vertex of the full binary cube. Whether
a given tuple has this property is fixed before the
prime marks are observed. Pointwise,
\[
 (-1)^N\le
   1-2N+4B_2-8G_3+16I_4-32G_5+64I_6 .                   \tag{1}
\]

For \(i=3,5\) count incidences between a subset and
one additional marked vertex. For \(N\ge i\),
\[
 (i+1)I_{i+1}\ge(N-i)G_i,\qquad
 (i+1)(B_{i+1}-I_{i+1})\le(N-i)(B_i-G_i).
\]
Thus \(-G_i+2I_{i+1}\) dominates
\(-B_i+2B_{i+1}\) for \(N\le i+(i+1)/2\), and is
nonnegative for \(N\ge i+(i+1)/2\). This proves
(1) for \(N\le5\) by the ordinary binomial identity,
and for \(N\ge8\) by \(1-2N+4B_2\ge1\).

For \(N=6,7\), if every marked four-set is independent,
the right side dominates the ordinary truncation
through six. That truncation is \(1,127\), respectively.
Otherwise fix a dependent four-set. A counted
five-set in \(G_5\) must omit at least two vertices
of it. Hence \(G_5=0\) at six and \(G_5\le6\) at
seven. At seven the incidence bound gives
\(I_6\ge G_5/3\). The last two terms together
are at least \(-64\), absorbed by
\(1-2N+4B_2=71\). This completes the pointwise check.

## Counting the omitted odd sets

Let \(C_j(d)\) count minimal affine dependencies
of size \(j\) in dimension \(d\), and abbreviate
\(C_j=C_j(23)\). There are no such sets below four.
Use the intercept and \(j-2\) independent coordinate
rows of the augmented vertices. Signed maximal
minors, divided by their gcd, give a relation on the
vertices. All coefficients are nonzero and sum to
zero. Doubling each binary row and subtracting the
intercept gives the Hadamard bound
\((j-1)^{(j-1)/2}/2^{j-2}\) for their magnitudes.
The integer bounds at sizes four through six are
therefore \(1,2,3\).

For fixed ordered coefficients of unequal absolute
values, fix all bits in a coordinate row except two
whose coefficients have different magnitudes. The
four possible remaining sums are distinct. At most
\(2^{j-2}\) rows are therefore possible. If magnitudes
are all equal the primitive coefficients are units
with equally many signs, giving \(\binom j{j/2}\)
possible rows. Count the first \(j-1\) coefficients
freely in the unequal case. The sum fixes the last.
Divide by the two signs and \(j!\) vertex orders.
This yields
\[
 \begin{aligned}
 C_4(d)&\le6^d/8,\qquad C_4<10^{17},\\
 C_5&\le4^4\,8^{23}/(2\cdot5!)<6.4\cdot10^{20},\\
 C_6&\le20^{23}/72+
             6^5\,16^{23}/(2\cdot6!)<3.9\cdot10^{28}.
 \end{aligned}
\]

Write \(D_i(A)\) for the number of \(i\)-subsets of
\(A\), regardless of marks, excluded by the
independence or extension requirement in \(G_i\).
Each excluded triple belongs to a four-circuit.
Its inclusion probability is at most \(1/4\) unless
all three vertices lie in a single arm. In that case
the fourth vertex also lies there by the affine
relation, and the probability is \(1/2\). Hence
\[
 \mathbb E_A D_3(A)\le C_4+\sum_{j=1}^4 C_4(23-j)
                          <1.2\cdot10^{17}.
\]
An excluded five-set contains at least \(j-1\)
vertices of some \(j\)-circuit, \(4\le j\le6\).
Write \(a=|A|/q\), uniform on \(0,1/16,\ldots,15/16\).
Then \(E a=15/32\), \(E a^2=465/1536\). Allow
any extra vertices from \(A\) in the first two
terms below. For a specified five-subset of a
six-circuit its inclusion probability is at most
one half. Thus
\[
 \mathbb E_A D_5(A)\le
   4C_4 q^2 E[a^2]/2 +5C_5 q E[a]+3C_6
                            <4.41\cdot10^{30}.
\]
With the [wheel density](prime_cube_wheel.md)
\(p=m/(\varphi(m)\log X)<1.08\cdot10^{-7}\), the
total loss from the omitted odd terms is bounded by
\[
      8p^3 E D_3(A)+32p^5 E D_5(A)<.0033.                \tag{2}
\]
For positive even terms simply use the full number
of tuples to bound the count of independent ones.

## Numerical margin

For each fixed union use the [box estimate](prime_cube_seven.md)
on the independent tuples in (1). Its relative error
is at most \(2^{-25}\). Set \(x=qp\), so
\(.8995<x<.9\) by the [certified ratio](prime_cube_compact.md).
For the main terms replace \(\binom{|A|}r\) by
\(|A|^r/r!\). Only \(r=3,5\) can lose from this
replacement, since the even terms are positive in
the upper bound. A nonempty union has at least
\(2^{19}\) elements. The total error including
the relative moment factors is less than
\[
  2^{-19}\left(3\cdot1.8^3/3!+10\cdot1.8^5/5!\right)
                    +2^{-25}(e^{1.8}-1)<.000009 .
\]

The resulting exponential polynomial through six
at \(-2ax\) exceeds \(e^{-2ax}\) by at most
\((2ax)^7/7!\). The left Riemann sum gives
\(E a^7\le1/8\), so this costs less than
\(1.8^7/(8\cdot7!)<.00152\). The exponential
average itself is
\[
 E_A e^{-2ax}=\prod_{j=1}^4(1+e^{-x/2^{j-1}})/2
   < .7035\cdot.819\cdot.8995\cdot.947 < .491 .
\]
For example, substitute \(x=.8995\) and bound
each exponential by its Taylor polynomial of
degree eight. The product is an average over
the auxiliary union alone.

Transfer the actual sign for each union by the
[rounded-shift comparison](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Across each coordinate the sign is a product of two
signs, so all 23 replacements cost at most
\(23\sqrt2\,2^{-42}\). Average over the unions and
use the single \(2^{-35}\) allowance for transfer,
denominator distinctness, sampler and distance.
The ordinary extra-mark debit on the full grid
is below .000001. With (2) and execution, the
conditional chance of reaching a genuine mark exceeds
\[
  .509-.00152-.000009-.0033-.002002-.000001-2^{-35}
                                          >\mathbf{.5021}.
\]

## The preceding depth

For just the first three arms an upper bound on
success follows by reversing the sign estimate.
Put \(S_3=1-2N+4B_2-8B_3\). Pointwise,
\[
           S_3+16G_4-32I_5\le(-1)^N .
\]
Through four marks this follows by the binomial
identity. At five, if the entire set is independent
use the same argument, and otherwise \(G_4=I_5=0\).
At six, \(S_3=-111\) and \(5I_5\ge2G_4\), so the
last two terms give at most \(16G_4/5\le48\).
From seven onwards \(5I_5\ge3G_4\) and \(S_3\)
is decreasing and below \(-1\).

Here \(a\) is uniform on the eight multiples of
\(1/8\) below one. The excluded four-set count
satisfies
\[
 ED_4(A)\le4C_4(7q/16)+5C_5,\qquad
                     16p^4 ED_4(A)<.0033 .
\]
Bound negative terms using all tuples and estimate
only the independent ones actually present. Finite
binomial and relative errors cost less than
\(2^{-20}(1.8^2/2+6\cdot1.8^4/24)
      +2^{-25}(e^{1.8}-1)<.000005\).
The fifth-order exponential deficit is below
\(1.8^6/(7\cdot6!)<.00675\), since \(Ea^6\le1/7\).
The three-factor exponential average exceeds
\(.703\cdot.818\cdot.899>.516\) at \(x<.9\).
Thus the chance of any odd reply on those three
arms is below
\[
     1-.516+.0033+.000005+.00675+2^{-35}+.000001
                                                  <.495 ,
\]
even granting success for every extra ordinary mark.
Earlier depths are contained in this event. Hence
four is the first passing depth for the specified
prefix schedule.
