# Logarithmic unary splits at one terminal coefficient

## Test and scope · 2026-12-19

Use the [centered pooled strips](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
Write \(K=166490646,\ d=111490646,\ D=2^d\).
Every retained norm \(N\) is \(D-1\bmod2D\),
\(1\bmod3\), and
\(2^{2K-133}<N<2^{2K-1}\). Cancel equal pairs in
the mask over the binary field. Let \(\mathcal N\)
be the remaining set and \(N_*=\max\mathcal N\)
when it is nonempty. There are at most \(2^{24}\)
positions. Write \(M_0\) for the odd wheel, of bit
length at most 6,169,758. Reserve \(M\) for a
dyadic coordinate modulus.

Can the [normalized unary lift](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelthirdmoment.md)
be read by listing its sparse inverse, by listing
only the surviving ratio terms or by contracting
that ratio into the requested bit first? The
tests below use the actual pooled mask. A negative
answer for one representation leaves open evaluating
a different expression, especially one where the
ratio cancels before expanding it.

## A single Lambert progression at every level

For \(M=2^r,\ r\ge2\) and odd \(0<a<M/2\), set
\(x=q^{2M}\) and
\[
 U_a(M)=\sum_{j\in\mathbb Z} q^{(a+Mj)^2}
        =q^{a^2}H_{a,M}(x),\qquad
 H_{a,M}(x)=\sum_{j\in\mathbb Z}x^{Mj^2/2+aj}.
\]
Let \(b=M/2-a\). The normalized child satisfies
\[
 \boxed{\displaystyle
 J_{a,M}(x)=\frac{U_{a+M}(2M)}{U_a(M)}
 =\frac{x H'_{a,M}}{H_{a,M}}
 =\sum_{\substack{v>0\\v=\pm b\bmod M}}\frac{x^v}{1+x^v}.}    \tag{1}
\]
Indeed the exponent in \(H\) has parity \(j\).
The Jacobi triple product gives \(E(x^M)\) times
the product of \(1+x^v\) over exactly the two
indicated odd classes, with \(E(x)=\prod_{i\ge1}
(1+x^i)\). Its logarithmic derivative kills the
even factors and gives (1). Thus the coefficient
at \(k>0\) counts the divisors of \(k\) in one
paired class modulo \(M\), modulo two. Doubling
\(k\) preserves this parity, so \(J+J^2\)
keeps precisely the odd indices. At \(M=4\)
all odd divisors occur, giving
\[
                 J_{1,4}=\sum_{s>0}(x^{s^2}+x^{2s^2}).
\]
This also recovers the first [unary derivative](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md).
If \(k\) is odd and \(k=b^2\bmod M\), the
complementary divisor preserves the selected
classes, so the bit at \(k\) is one precisely for
a square with root in those classes.

There is also a useful product check, proposed
separately in the denominator cancellation study.
The two pairs of classes for \(H_{a,M}\) and
\(H_{b,M}\) combine to \(\pm a\bmod M/2\).
The remaining Euler quotient is
\(E(x^M)^2/E(x^{M/2})=E(x^{M/2})^3\).
Consequently, writing \(\Phi=E^3\),
\[
 H_{a,M}H_{b,M}=\Phi(x^{M/2})H_{|M/4-a|,M/2}.
\]
At \(M=4\) the lower series is
\(H_{0,2}=\sum_{j\in\mathbb Z}x^{j^2}=1\), with
the two equal odd classes counted twice in the
product. For \(M\ge8\) the lower subscript is
again canonical odd. This product can cancel an
inverse algebraically before asking for its support.

## Literal inverse after pooling

For a physical unary weight \(w=1\) or 3 use
\(x=q^{2Mw}\). Take the other coordinate's
energy \(e\) fixed at a small positive value,
\(e\le16M^2\), with
\[
    m_N=(N-e-wa^2)/(2Mw)\in\mathbb Z,\quad
    W(x)=\sum_{N\in\mathcal N}x^{m_*-m_N},
       \qquad m_*=m_{N_*}.
\]
For \(4\le M\le D/2\) the offsets are even,
since all norms agree modulo \(6D\). The same
mask applies to every compatible \(e,a\) at
this \(w,M\). At \(M=4\) the two physical
choices \(a=1,\ (w,e)=(1,6),(3,4)\) work.
For \(8\le M\le D/2\) one compatible example
in each case has \(a=3\). For weight one choose
\(e=6z^2\) with \(3z^2=(N_*-9)/2\bmod M\).
For weight three choose \(e=4u^2\) with
\(u^2=(N_*-27)/4\bmod 3M/2\).
The square residues at two are one modulo
eight before reduction, and the latter equation
also has roots modulo three. Choose positive
representatives at most \(M\) and \(3M/2\),
respectively.

Use \(C_{l,j}\) for the section taking coefficients
at \(ln+j\). Write \(W=W_0(x^2)\), \(H=H_{a,M}\)
and \(V_j=C_{2,j}(W/H)\). Frobenius gives
\[
                    H V_j=W_0 C_{2,j}H .                      \tag{2}
\]
We bound actual nonzero entries of \(V_j\)
through degree \(\lfloor(m_*-j)/2\rfloor\), for
either parity. The only size facts needed are
\[
  \tau(u)<2^{23000000}\quad(0<u<2^{2K+1}),\qquad
  \#\{(s,t):s^2-2t^2=h,\ |s|,|t|\le2^K\}
                  \le2^{30}\tau(|h|)\quad(h\ne0).              \tag{3}
\]
For the first bound give each prime below
\(2^{16}\) a divisor factor at most \(2^{29}\),
and use \(1+v\le2^v\) on all larger prime
exponents. The log upper
\(29\cdot65536+(2K+1)/16\) is below 23 million.
For the second, at most \(\tau(|h|)\) ideals
of norm \(|h|\) occur in \(\mathbb Z[\sqrt2]\).
Generators of given signed norm differ by
\(\pm(3+2\sqrt2)^k\). The absolute value in
one embedding is between \(2^{-K-2}\) and
\(2^{K+2}\) by the nonzero norm, giving the
stated bound.

The unshifted term on the right of (2) has
at least \(2^{K-r-71}\) distinct exponents
\(n\) in range. Take nonnegative \(k<2^{K-r-70}\)
with parity \(j\) and
\(s=a+Mk,\ s^2=4Mn+2Mj+a^2\).
Indeed \(s<2^{K-69}\) and \(e+s^2w<N_*\).
The opposite sign never occurs in the same
parent class. A further shift of size \(u>0\)
in \(W_0\) can cancel at most \(\tau(4Mu)\)
of these terms by the difference of the two
squares. By (3) fewer than \(2^{23000024}\)
are lost to all shifts together.

Each nonzero coefficient of \(V_j\) at \(i\)
can cover only those surviving \(n\) with
\(t^2=2M(n-i)+a^2\). Thus
\[
                     s^2-2t^2=4Mi+2Mj-a^2
\]
is a nonzero odd norm, of absolute value below
\(2^{2K+1}\), with both roots in the box of (3).
Every surviving \(n\) must be covered at least
once on the left of (2). Hence **each parity
section of the pooled inverse** has more than
\(2^{K-r-23000102}\) nonzero entries in range,
in particular more than \(2^{31999890}\)
throughout the stated levels. This proof does
not need a conjecture on partition parity.

At the first split one can fix two bits.
Here \(H=\Phi=E^3,\ 1/H=E(x)/E(x^4)\).
Write \(W=W_1(x^4)\). Then
\[
     E C_{4,j}(W/\Phi)=W_1 C_{4,j} E,\qquad 0\le j<4 .
\]
By Euler's pentagonal theorem the unshifted
right support corresponds to
\(s^2=96n+24j+1\). Take \(0<s\le2^{K-70}\)
in class \(1,5,7,13\bmod96\) respectively.
At least \(2^{K-77}\) such \(n\) are in range.
Each positive shift costs at most \(2^{23000000}\)
of them by the same difference argument.
One left section coefficient at \(i\) covers
only \(s^2-4t^2=96i+24j-3\) with
\(t^2=24(n-i)+1\). This difference is never
zero and gives the same divisor bound. Each of
the four sections therefore still has more
than \(2^{143490560}\) nonzero entries.

## Genuine nonzero entries of the normalized ratio

The supplied row distribution permits an isolated
initial segment of \(WJ\) with high probability.
Take all independent potential starts of the
[23- or 24-answer schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
in advance. Put \(B=2^{2K-512}\). On one signed
row the stride \(S\) is above \(2^{K-38}\),
so distinct norms differ by at least \(2S^2>B\).
For a different row, condition on its slice,
sign, local residues and exact height. The
first signed address is uniform over the entire
strip, on a progression of step \(3M_0D/2\).
At any fixed index the addresses giving a norm
within \(B\) of another prescribed norm lie
in an interval of length at most \(\sqrt B\)
by monotonicity of \(2t^2\) on that sign.
Their probability is at most
\[
        \frac{\sqrt B}{S}+\frac{3M_0D}{2S}
                 <2^{-218}+2^{-48830206}.
\]
A union over fewer than \(2^{48}\) pairs gives
exception below \(2^{-169}\). This also applies
to all subsequent masks simultaneously. Rank
rejection is charged separately in the price.

Off this event, for every nonempty query the
first \(2^{2K-r-520}\) coefficients of \(WJ\)
agree with \(J\) and lie below the target.
In this range \(J\) has at least **\(2^{1000000}\)
nonzero coefficients** for every odd
\(0<a<M/2\) through \(M=D/2\). Here are
three elementary constructions using (1).
Write \(Q=2^{1000000}\).

* For \(r\le7\), use \(n=b u^{M/2}\) with
  \(u\) odd below \(4Q\). In the binary group
  ring of odd classes modulo \(M\) up to sign,
  the vector of divisor parities is a product
  of local sums \(1+[p]+\cdots+[p]^e\).
  Increasing \(e\) by \(M/2\) adds an even
  number of complete cycles because the group
  order is \(M/4\). Thus \(n\) has the same
  vector as \(b\), whose paired class gets
  just its own divisor. This works even when
  \(u,b\) share factors. All these \(n\) are
  below \(2^{64000200}\).
* For \(8\le r\le2000010\) let \(X=2^{10000000}\).
  Use \(n=bp\) for primes \(p\le X,\ p\nmid 2b\).
  Disallow the at most \(2\tau(b)\) odd classes
  \(p=\pm b/v\bmod M\) with \(v\mid b\).
  The remaining inputs still have just the
  one selected divisor \(b\). By
  [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
  the excluded classes contain at most
  \(8\tau(b)X/(M\log(X/M))<.626 X/\log X\)
  primes. Indeed \(8\tau(b)/M\le1/2\).
  For \(M=256\) the odd \(b<128\) has at
  most four prime factors with multiplicity.
  For larger \(M\) use \(\tau(b)\le2\sqrt b\).
  The central binomial coefficient is at
  least \(2^X/(X+1)\), and each prime power
  in it is at most \(X\) by the floor formula
  for its valuation. Thus \(\pi(X)>.69X/\log X\).
  More than \(Q\) choices survive even on
  excluding the prime divisors of \(2b\).
  All \(n<2^{12000010}\).
* For \(r>2000010\) we have \(M>2^{10}Q^2\).
  If \(b<2Q\) take \(n=bu\) for odd \(u<4Q\).
  Each \(n<M-b\) has no other eligible divisor.
  If \(b\ge2Q\), take \(n=b+jM\) for
  \(0\le j<Q\). A proper eligible divisor
  would leave a cofactor \(1\) or \(-1\bmod M\),
  hence at least \(M-1\), whereas \(n<b(M-1)\).
  In both cases \(n<4MQ<2^{2K-r-520}\).

These bounds concern the actual initial
coefficients, before contracting with the
remaining factors. The short descriptions in
(1) have no obligation to list the support.

## Contracting directly into the terminal bit

Let \(b_0(N)=\tau(N)/2\bmod2\) on positive
\(N=7\bmod24\) and let it vanish at nonpositive
arguments. Write \(j=(N-7)/8\) and
\(R(x)=\Phi(x^4)\Phi(x^3)\). Then
\([x^j]R=b_0(N)\) by the [second conic](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md).
The logarithmic derivative at the first split
gives \(xR'=J_{1,4}(x^3)R\). On active slots
\(j=7\bmod8,\ 3\mid j\). The coefficient of
\(J_{1,4}(x^3)\) alone at \(j\) vanishes since
\(j/3=5\bmod8\). Likewise that of \(J_{1,4}(x)\)
vanishes. The full product instead gives
\[
 b_0(N)=\sum_{s\ge1}
       \big(b_0(N-24s^2)+b_0(N-48s^2)\big)\pmod2 .            \tag{4}
\]
All needed norms remain \(7\bmod24\).
Equation (4) holds at every such \(N\) with
odd \(j\). Equivalently it is the logarithmic
derivative of the [seventh Euler power](eta.md)
at the odd index \((N-7)/24\).

Even after pooling and cancelling identical
addresses, (4) has more than **\(2^{104575493}\)**
distinct qualifying-size addresses per retained
\(N\) with exactly the original wheel and dyadic
conditions. For the first summand take
\(1\le s\le2^{K-71}\) divisible by
\(M_0 2^{\lceil(d-2)/2\rceil}\). This gives
at least \(2^{104575495}\) choices and leaves
\(N-24s^2>2^{2K-134}\), congruent to \(N\)
modulo \(6DM_0\). A collision with any other
input of either type satisfies
\[
             s^2-t^2=(N-N')/24
       \quad\text{or}\quad s^2-2t^2=(N-N')/24 .
\]
For \(N=N'\) only the identical occurrence
is possible. For a different norm, (3) and
the ordinary difference of squares bound
the number of collisions by \(2^{23000030}\)
for each competing family even allowing **all**
positive \(t\). Fewer than \(2^{25}\) such
families suffice. The leftover addresses are
private across the whole mask. This last
lower counts formal requests with nonzero
weights, without any assertion that their
individual divisor parities are nonzero.

## Validation and cost

For a separate finite replay use odd \(a<M/2\)
at \(M=4,\ldots,128\) through degree 1,024.
Compare direct division of the two child
sections against (1), and test dropping one
residue sign. Compare the complementary product
with its half-modulus version, including \(M=4\).
Use small odd \(u\), the progression
\(b+jM<b(M-1)\), and primes avoiding the stated
classes to test the three constructions.
Check (2) on dyadically spaced masks and use
all four Euler sections at the first level.
Verify (4) against positive pairs on clipped
signed strips and test dropping the second
summand. Reject an exact identity at the
first discrepancy.

This is a paper analysis without any timed
arithmetic, inferred labels or trained model.
The bounds reject listing the inverse, the
ratio or the addresses of (4) as a way to meet
the 15,612,801–17,612,443 T4-second total for
the pooled reader. They do not give a runtime
lower for an algebraic shortcut that cancels
all three expansions. The [direct fallback](quadratic_line_radius_strip_singular_grid_shortscan.md)
remains 202,324–232,570 T4-years for 50%.
The next test should apply the half-modulus
product identity jointly with the other conic
factor before any support expansion.
