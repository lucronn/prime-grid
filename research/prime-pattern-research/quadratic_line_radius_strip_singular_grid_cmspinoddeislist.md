# A quadratic list for four signed positions

## Protocol · 2026-12-19

Test one weighted root on the signed interval
\(|i|\le\lfloor(11/8)2^{24}\sqrt2\rfloor\), with
26-bit tags \(w_i=i+2^{25}\). Use the parity of the
number of marks and the powers \(1,3,5,9\) in a binary
field. Try the polynomial \(u^{26}+u^6+u^2+u+1\) first,
checking irreducibility. If needed take the first
irreducible odd low polynomial by integer order.
Require unique decoding through three marks and a list
of at most two supports at four marks with nonzero XOR.
Derive the Newton identities and test the discriminant,
the binary linear solve, the exact relation of the two
lists and the guaranteed success credit. Test inputs
with unknown signs and no extra residue filter.

Use complete selected subcubes on multiples of three,
then planted supports on a negative interior interval
and a disjoint positive one, both endpoints, zero and
mixed signs. Check repeated cancellations, zero-XOR
ambiguity, omission of the count bit and the pointwise
prime-count lower polynomial. Use exact checks rather
than simulated frequency as evidence for a fair coin.
Reject any decoder discrepancy within the predicted
range. Do not assume independence among candidate
positions. Use only small low-priority local tests.

## One vector of 105 bits

Let
\[
 J=\left\lfloor \frac{11}{8}2^{24}\sqrt2\right\rfloor
  =\left\lfloor\sqrt{242\cdot2^{42}}\right\rfloor=32624028.
\]
For the set \(S\) of **odd** representation positions on
\([-J,J]\), take \(w_i=i+2^{25}\) with its binary digits as
coefficients in
\(E=\mathbb F_2[u]/(u^{26}+u^6+u^2+u+1)\).
All tags are distinct and nonzero. This is the signed word
with its sign bit flipped. The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeislist.py)
checks that the field generator returns to itself after 26
successive squarings, and that the polynomial has gcd one
with \(u^{2^j}-u\) at \(j=2,13\). These are the irreducibility
tests for the two prime divisors of 26. The field operations
use the existing [polynomial arithmetic](theta_decode.py)
with a local degree-26 modulus.

Request
\[
       |S|\bmod2,\qquad p_e=\sum_{i\in S}w_i^e,
                       \qquad e=1,3,5,9 .
\]
The sums and count may be accumulated over every integer
representation with repeated pairs cancelling. Frobenius
powers are binary linear, so all requested weights have
degree at most two. By the [high-bit section identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
at most \(1+26+\binom{26}{2}=352\) scalar monomials suffice.
No preliminary strike or reindexing by sieve rank is needed.

## Classifying and recovering the lists

The guarantees below concern at most four marks. For odd
count use the [existing locator](theta_decode.py) with
\(p_1,p_3,p_5\). Squaring supplies \(p_2,p_4,p_6\). For
\(m=1,3\) the matrix \((p_{j+l+1})_{0\le j,l<m}\) is the
Vandermonde matrix on the tags times their invertible
diagonal and the transpose. Thus the recurrence of order
\(m\) recovers the tags, even when three sum to zero.
Check every proposed list against the signed range and
the entire vector.

For even count put \(s=p_1\). A distinct pair has nonzero
\(s\). With zero \(s\), accept the empty list only when
all sums vanish and otherwise report failure. Four marks
with zero \(s\) receive zero credit. For all other even
cases normalize the tags by \(s\), appending two zero
roots to a pair. This gives four roots \(z_j\) with sum
one. Write
\[
 f(X)=\prod_{j=1}^4(X+z_j)=X^4+X^3+bX^2+cX+d,\qquad
 A=p_3/s^3,\quad B=p_5/s^5,\quad C=p_9/s^9 .
\]
Define
\[
        D=1+A,\qquad E_0=B+A,\qquad T=B+1+A+A^2 .
\]
For \(q_j=\sum z_i^j\) the moments \(q_1,q_2,q_4,q_8\)
are one. Newton's identities and the recurrence from
\(f\) give
\[
 \begin{aligned}
 A&=1+b+c,& B&=1+bA+c+d,\\
 c&=b+D,& d&=E_0+bD,\\
 q_7&=A^2+bB+c+dA=A^2+D+E_0A+bT,\\
 C&=1+bq_7+cA^2+dB=1+DA^2+E_0B+T(b^2+b).
 \end{aligned}
\]
The factor \(T\) distinguishes a pair from a genuine
quartet. Indeed \(T=d+cD=f(\sqrt c)\), and
\(f'(X)=X^2+c\). Hence
\[
       T^2=\prod_j f'(z_j)=\prod_{j<l}(z_j+z_l)^2 .
\]
For the padded pair \(T=0\) and the short locator applies.
For four distinct tags \(T\ne0\). Solve the binary linear
equation
\[
                   b^2+b=(C+1+DA^2+E_0B)/T .
\]
Its kernel is \(\{0,1\}\). The two possible coefficients
are \(b,b+1\), giving exactly the polynomials \(f(X)\) and
\(f(X+1)\). Thus one degree-four root split suffices.
Multiply the roots by \(s\) and get the second list by
XOR with \(s\) on every tag. Reject an inconsistent
linear solve or nonsplitting polynomial and discard any
list failing the final range and vector check. On valid
inputs the true list always survives.

The two lists are disjoint. If two original tags had
XOR \(s\), the remaining two would sum to zero, contrary
to distinctness. All other preceding equalities are
reversible for a four-tag candidate, so there is no third
list in this range. Any known selection rule shared by
all genuine marks may discard additional candidates.
The guarantee uses just the signed range.

## Ambiguity and discovery credit

The [three-bit cube](quadratic_line_radius_strip_singular_grid_cmspinoddeislow.md)
of positions \(3(a+4b+16c)\) lies in the interval and
passes either choice of the second class at three.
Every four-subset has the same vector as its complement.
Among 70 subsets, the 56 with nonzero XOR were exactly
paired by the translation above. The other 14 had zero
XOR. For example the planes
\(\{0,3,12,15\}+48j\), \(0\le j<16\), all give the same
vector. In each plane the two independent variable bits
enter the tags affinely, and the second difference of
a quadratic is constant. The random two-list rule cannot
be extended to these planes with the same guarantee.

Even restricting to multiples of three, dropping the
count bit aliases these **disjoint** sets under all four
power sums:
\[
 \begin{gathered}
       \{-31285248,-24600576,663552\},\\
       \{-22413312,2654208,8552448,10493952\}.
 \end{gathered}
\]
Their tags comprise the seven nonzero points of a binary
three-dimensional space. At positions \(25,23,\ldots,13\)
use the seven linear forms with masks \(1,2,4,3,5,6,7\)
on a three-bit input. Each nonzero input has four ones
in odd-numbered positions, placing its index at zero
modulo three. Quadratic sums vanish over the whole space,
and the zero tag contributes nothing to the four powers.

When two lists remain, choose a list by an independent
fair coin and take one position from that list. With
one nonempty list take one position directly. Assume
a proof and independent replay for the ultimate label.
Write \(Z\) for the number of genuine primes, \(F\) for
the number of other marks, and \(Q_4\) for the event that
some four marked tags have zero XOR. Conditional on exact
acquisition and fixed positions, with all eligible primes
marked, the expected prime-selection credit is at least
\[
 h(Z)-F-\tfrac12[Q_4],\qquad
 h(z)=\frac{14z-3z^2}{16}.
\]
With no false marks, the credits at counts one through
three are one, and that at four is at least half outside
\(Q_4\). The polynomial takes values \(11/16,1,15/16,1/2\)
at those four counts. It is zero at zero and negative from
five onward. One false mark pays for the full possible
loss, and only the four-prime case needs the separate
half-debit for zero XOR. This uses a pointwise independent
coin after the vector is received. No statistical model
of the competing list enters the argument.

Thus the moment input to a full schedule is
\[
 \frac{11}{16}\mathbb E Z-\frac3{16}\mathbb E Z(Z-1)
       -\mathbb E F-\tfrac12\Pr(Q_4).
\]
This is a decoder guarantee. Acquisition failures,
distance and resource limits need their own charges in
the population-specific price. The 105 bits do not give
a measured evaluation time.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeislist.py
~~~

The replay independently compared 26 field squarings,
checked the coefficient and product identities on every
nonzero-XOR cube subset and every planted quartet, and
confirmed the count-bit example and 16 plane translates.
It recovered all 20 planted supports on the two interior
ranges with repeated pairs inserted, six boundary and
mixed cases and one further zero-XOR triple. Three
interior tests retained both choices. It checked both
coin outcomes and 192 count and false-mark combinations.
The radius and modulus pilot used .06 M4 CPU seconds,
.07 wall. The full replay used .11 CPU, .12 wall.
Total **.17 M4 CPU seconds**, .19 summed wall and
23,855,104 bytes peak RSS. No candidate-size powers,
fitted ranking, accelerator or production sieve.
