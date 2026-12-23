# A two-coordinate projection and its next binary block

## Test · 2026-12-19

Give the [tilted product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
the full height and signed progression, including the high start
and all odd wheel information. Combine the two odd coordinates
before splitting the energy or either address into words. Test
whether a bounded number of binary continuation states suffice
for the resulting joint congruence. The controls are the exact
integer multiplicities at each projected pair, the number of
prefixes extending to one further block and the binary rank of
that block's acceptance matrix. A lower on this matrix concerns
algorithms retaining its individual continuation tests. The
terminal parity is a different output.

## A direct count in each signed slot

Fix odd \(h,t\) with \(N=h^2-2t^2>0\), \(N=1\bmod3\). In the
original product \(b,g\) are positive odd, \(a,f\) are signed,
\[
    2h=b^2+2a^2+3g^2+6f^2,\qquad t=ab+3fg .
\]
Use the notation of the [constructive inversion](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyangle.md):
\[
 u=(b^2+3g^2)/4,\quad v=a^2+3f^2,\quad
 r=2u-v=4u-h,\qquad z=ag-bf .
\]
Here \(u,v\) are odd. The two products satisfy
\[
    t^2+3z^2=4uv,\qquad r^2+6z^2=N .                        \tag{1}
\]
Conversely, for each positive pair \((|r|,|z|)\) in (1) choose
the sign with \(r=4-h\bmod8\). Indeed \(N=7\bmod8\) forces
both coordinates odd, and \(r^2=h^2-8=(4-h)^2\bmod16\).
This fixes exactly one sign modulo eight. Now
\(u=(h+r)/4,\ v=(h-r)/2\) are positive odd integers.

For each such pair the **integer** number of original tuples
across the two signs of \(z\), at the one supplied signed \(t\), is
\[
 \boxed{\displaystyle \sum_{d\mid c}\chi_{-3}(d)},\qquad
 c=\gcd(h,t,z)=\gcd(h,t,r).                                  \tag{2}
\]
The gcds agree since \((h,t)\) is prime to six and
\(r^2+6z^2=h^2-2t^2\). This also gives \(c=\gcd(u,v,t)\).
The multiplicity is odd exactly when \(c\) is a square.

Here is a local proof independent of a constructive pairing.
Use \(\rho^2=-3\), \(\mathcal O=\mathbb Z[(1+\rho)/2]\),
and take \(z>0\) for the moment. Set
\[
          \chi=(t+z\rho)/2,\quad B=(b+g\rho)/2,\quad A=a+f\rho .
\]
Then \(\chi=B\overline A\). Count ideal divisors of
\((\chi)\) of norm \(u\). Each is principal in the norm-Euclidean
Eisenstein ring. Of its generators there is a unique pair up to
sign with \(B=\chi\bmod2\), since the six units reduce two-to-one
onto \(\mathbb F_4^\times\). The residue of \(\chi\) is outside
\(\mathbb F_2\), forcing both numerator coordinates of \(B\)
odd. The quotient \(\overline A=1\bmod2\) has ordinary integral
coordinates in the basis \(1,\rho\). Choose the whole sign to
make \(b>0\). If \(g<0\), conjugate both factors and \(\chi\),
giving the solution at \(-z\) with \(g>0\). Conversely every
original tuple returns to one such divisor at positive \(z\).
For a direct integer check the inverse is
\[
        a=(bt+3gz)/(4u),\qquad f=(gt-bz)/(4u)
\]
with the original signed \(z\).

For a rational prime \(q\) put \(i=v_q(u),\,j=v_q(v)\).
At a split prime let \(e,e'\) be the exponents of the two ideals
in \((\chi)\), so \(e+e'=i+j\). The number of choices is
\[
       1+\min(i,j,e,e')=1+v_q(c).
\]
Indeed \(\min(e,e')=\min(v_q(t),v_q(z))\) and
\(\gcd(u,v,t,z)=c\). At an inert prime \(i+j=2e\), where
\(e=\min(v_q(t),v_q(z))\) for odd \(q\). There is one choice
exactly when \(i\) is even. This is equivalent to even
\(\min(i,j)=v_q(c)\). The prime two is absent and the ramified
prime three always has a unique choice. Multiplication proves
(2). In particular a plain unweighted count is exact at
coprime \(h,t\). The proof compares individual bins before
any cancellation between representations.

## Lifting the two shared coordinates

The sign of \(z\) can now be normalized to \(1\bmod4\)
in place of positivity, since (2) already accounts for both
signs. Fix a word length \(s\ge3\). A low pair obeys
\[
 \begin{gathered}
 0\le r_0,z_0<2^s,\quad r_0=4-h\bmod8,\quad z_0=1\bmod4,\\
 r_0^2+6z_0^2=N\bmod 2^{s+1}.
 \end{gathered}                                             \tag{3}
\]
There are exactly \(2^{s-2}\) pairs, one for each \(z_0\).
At \(s=3\) the assertion follows from the sign condition at
16. Given a pair, append either next bit of \(z_0\). The next
bit of \(r_0\) is forced to be
\((N-r_0^2-6z_0^2)/2^{s+1}\bmod2\) independently of that choice.
This follows by expanding the two squares. Thus the shared
low graph has one free bit per level even with \(t\) fixed.

Write \(r=r_0+2^s R,\ z=z_0+2^s Z\). For the next \(s-1\)
bits, put \(Q=2^{s-1}\). The exact test modulo \(2^{2s}\) is
\[
             r_0 R + 6z_0 Z =
             (N-r_0^2-6z_0^2)/2^{s+1}\pmod Q .              \tag{4}
\]
The dropped quadratic terms have coefficient \(Q\) after
division. The matrix with rows (3) and columns \((R,Z)\bmod Q\)
therefore has an affine line of \(Q\) ones in each row.

Choose \(z_i=1+4i,\ 0\le i<2^m\), with
\[
                m\le s-3,\qquad m2^{m+2}<Q .
\]
Denote the matching \(r_0\) by \(r_i\). Subtracting (3) for
distinct \(i,j\) gives
\[
 v_2(r_i-r_j)=1+v_2(z_i-z_j),\qquad
 v_2(6z_i/r_i-6z_j/r_j)=3+v_2(i-j).
\]
The two sums of like coordinates have valuation one, and
the second valuation follows by subtracting fractions whose
denominators are odd. In (4) two distinct lines therefore
meet in at most \(2^{3+v_2(i-j)}\) columns. For fixed \(i\)
there are \(2^{m-1-k}\) other indices with \(v_2(i-j)=k\).
At most \(m2^{m+2}\) points on the line belong to any other
selected line. Each selected row has a private column, giving
rank at least \(2^m\) over every field. This uses **one
supplied address** throughout. For a block the same minor is
available by fixing the slot column in a joint table retaining
the individual slots.

## Real intervals and odd information

For example, take \(s=70{,}000{,}000,\ m=s-30\), satisfying
the strict bound since \(m<2^{27}\). All slots of a physical
start give the same congruence through \(2s\) bits, since the
stride is divisible by \(2^{166442916}\). The rank lower is
\(2^{69999970}\) even under the following extra filters at a
slot with \(H=\sqrt N\ge 2^{166000000}\). This size condition
includes every qualifying prime.

* Prescribe any residues for \(r,z\) solving (1) modulo \(3M\),
  where \(M<2^{47693}\) is the odd wheel. Such residues exist.
  At three take \(r=1\). At each other wheel prime, the sets
  of values of \(r^2\) and \(N-6z^2\) each contain more than
  half the field and therefore meet. The wheel is squarefree.
* Require each coordinate to be coprime to \(G=\gcd(h,t)\),
  a sufficient condition for unit weight in (2).
* Intersect with the positive boxes
  \([H/2,3H/4]\) for \(r\) and \([H/4,H/3]\) for \(z\).
  Test whether the real ellipse in (1) meets the product
  of the convex hulls of the remaining coordinate choices.

Indeed any accepted column fixes each coordinate modulo
\(2^{2s-1}\). The odd conditions give progressions of step
less than \(2^{140047694}\) by CRT. The point
\((\sqrt{46}H/10,3H/10)\) lies on the ellipse and has margins
greater than \(H/64\) in both boxes. Each interval of length
\(H/64\) on either side in either coordinate thus contains
more than \(2^{25000000}\) progression members. Here
\(G<2^{166490646}\) and \(\gcd(G,6M)=1\) by the supplied
norm tests. It has fewer than 10,500,000 distinct prime factors,
counting at most 65,536 below 65,536 and at most
\(166490646/16\) above. In \(L\) consecutive progression
members, inclusion-exclusion gives at least
\[
          L\varphi(G)/G-2^{\omega(G)}
           \ \ge\ L2^{-\omega(G)}-2^{\omega(G)}
\]
coprime choices, positive here. Thus both hulls contain the
given coordinates, and all the private columns pass.

At a **qualifying prime slot** \(G=1\), since \(G^2\mid N\).
Here \(H\ge10^{99999999/2}>2^{166090000}\).
Take \(s=83{,}000{,}000\) and \(m=s-30\) instead. The stride
still fixes all \(2s\) binary digits of the equation and the
CRT step is below \(2^{166047694}\). Each side of the same
real interior point has length \(H/64\) greater than this step,
with no coprimality losses. Thus for a slot a successful search
must encounter the corresponding rank reaches at least
\(2^{82999970}\).

This rejects a small linear representation of the next-block
preimage test, even with the specified interval and odd
filters. The exact integer terminal condition can still
remove those columns. Summing a single output parity implicitly
can also discard information required by this matrix. The
new coordinate formula alone supplies no measured reduction
in the cost of a complete 108-call search. These are paper
calculations, with no candidate labels, training, accelerator
work or production tests.
