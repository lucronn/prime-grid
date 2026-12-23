# Partial Hasse projections with arithmetically empty extra addresses

## Protocol · 2026-12-19

Keep the [same 386 starts and 18 lifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Can one omit some exact low address tests before
multiplying the two reflected series? Can those
positions instead measure **arbitrary** functions
of the corresponding split-index bits without
introducing any unwanted terms? Test the carry
at the low boundary and every padded position.
Use the [Hasse reader](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelhasse.md) and
a lift of the inverse chosen from visible data.
The intended use is an implicit read of selected
parts of the true contribution list, preserving
both positive and negative addresses.

Try two constructions. First reserve two split
wheel primes inert in the Eisenstein extension
per nonempty subset of nine consecutive bits.
Then choose spaced bits \(0,g,\ldots,(h-1)g\)
and group the shifts by subset size. Use primes
with order of two dividing \(g\). Account for the
first-order change in the shift modulo the **square**
of each such prime, using the sum of the chosen
indices. Aim for at least 32 arbitrary measured
bits per scalar request, with no change to the
sampling law or the probability debit. Check
multiples of 55,440, 83,160, 110,880 and 360,360
up to the available spacing, and all divisors of
the least common multiple of 1 through 22 that
fit. Compare groups of two large primes and groups
of three. Require a finite, deterministically
constructible lift including the no-wrap check.
Price the bit sizes and operations for constructing
the changes of variable separately from the cost
of reading the resulting coefficient.

On the three prior miniature shapes compare partial
low projections to the ideal parity on all 118,960
nodes. Include the high carry, arbitrary partial
masks and the response to a missing low bit.
Independently check all small submask identities
and the physical obstructions on the original
wheel by small residue calculations. Require a
counterexample when an extra alias is allowed or
an essential carry is omitted. Check that reducing
the order and keeping the original translation is
valid or find a failure. Avoid target-scale powers,
GPU and statistical fitting.

## Refinement after the first spacing screen

The 1,399 proposed spacings and the fixed grouping
rule only reached 13 free positions. Every admissible
order is prime to three. Extend the search to all
spacings that could improve this, using an inexpensive
sieve by multiples of orders. Each weight needs
a product exceeding \(2^{18}(1+k(h-k))\) in this
construction. Use the sum of upward-rounded binary
logs for an upper and the actual products for any
proposed allocation. Try distributing the largest
and smallest unused primes together and allowing
mixed group sizes. Also compare using the same
prime for different weights when they agree modulo
it. Charge all terms including real wrap. If the
32-bit target fails, seek a larger construction by
dividing the index progression into shorter pieces.

## Exact cancellation before the high read

Use the notation of the [binary request](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelhasse.md),
\[
 L=2^{166490646},\ P=2^\nu,\ \nu=166442935,\ H=L/P,
 \quad R'=4MP,\quad q=65536,\quad b=(x_0-1)/4.
\]
At a node of depth \(j\), let \(i_0\) be its first
signed index in \([-2q,2q)\) and
\(w=L-1-(4q-2^j)P\). For any positive odd
\(C=M\bmod H\) use the dilation \(A=C^{-1}\bmod L\)
and split the total shift as \(u+v=w-Ab-i_0P\).
For an input pair with addresses \(e,f\) and
heights summing to \(y/2-1\) after the factor three,
write
\[
        u+Ae=P a+r,\qquad v-3Af=P a'+s,\qquad
                       0\le r,s<P.
\]
All quotients are floors, including at negative
exponents. The target low degree is \(P-1\).
The low degree \(k\) taken in the first series
must satisfy
\[
                    \neg s\subseteq k\subseteq r
\]
on the \(\nu\) bits, with containment of set bits.
Indeed the second degree is \(P-1-k\), and Lucas
applies separately. There are no such indices
unless \(r\lor s=P-1\). In the nonempty case the
free bits are exactly \(\delta=r\mathbin{\&}s\),
and \(r+s=P-1+\delta\) as integers. The high
coefficient, common to the whole subcube, is
\[
          [Z^{\lfloor w/P\rfloor}](1+Z)^{a+a'} .
\]
This follows by Frobenius, since the two low
degrees cannot sum to \(2P-1\). In particular an
unweighted sum over all low choices kills every
non-singleton **before** the high product.
For \(\delta=0\), \(P\mid(e-3f-b)\) and the high
exponent is
\[
        \lfloor w/P\rfloor-i_0+A(e-3f-b)/P .
\]
Computing the quotient of the sum from separate
floors needs the carry of their remainders.

Now allow an arbitrary binary weight on the bits
of \(k\) in a mask \(D_0\subseteq P-1\). Any
free bit outside the mask still cancels. For
the remaining cases the high coefficient can be
one only if
\[
            e-3f-b\equiv i MP+C\delta\bmod L,
            \qquad i=i_0+2^j t,\quad 0\le t<4q/2^j .          \tag{1}
\]
In fact the sum of the two exponents is
\(w+A(e-3f-b)-i_0P=P(a+a')+P-1+\delta\).
Apply the high Lucas criterion and multiply the
result by \(C\), using \(CP=MP\bmod L\). There
is no uncharged carry for \(\delta>0\).
For \(\delta=0\), (1) is precisely true membership
by the signed support bound, and the low index
is \(k=r\). For each nonempty submask \(\delta\)
of \(D_0\), we will arrange that (1) is arithmetically
impossible for **every integer term pair**.

Consequently the weighted read gives exactly the
sum of that weight at \(r=(u+Ae)\bmod P\) on
the genuine contributions. In particular one may
fix a pattern of \(h\) bits of \(k\), omitting all
but \(2^{-h}\) of the low index positions in that
request. Each pattern selects its own subset of
the genuine terms. Recovering the complete answer
from those subsets separately would require
charging every pattern.

There is also a single unweighted, less restrictive
order for the full answer. Replace \(w\) by
\(w'=w-D_0\) **in the order and in the shift**:
\[
             [z^{w'}](1+z)^{w'-Ab-i_0P}
                             P_y((1+z)^A)\pmod {z^L}.           \tag{2}
\]
The newly free bits of the Lucas test allow
exactly the shifts \(C\delta\) in (1). Only
\(\delta=0\) has any integer contributions.
Keeping the old shift would allow the negatives
of those offsets. A certificate for positive
shifts alone does not justify that change.

## Killing aliases by local divisibility

Use the 1,645 primes in the original wheel with
\(p=17,23\bmod24\). Each has a root \(\rho^2=2\)
modulo \(p^2\), and \(-3\) is a nonsquare modulo
\(p\). In the [two-square equation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.md)
send \(\sqrt2\) to \(\rho\):
\[
 u_1^2+3v_1^2=2(1+\rho)(x+\rho y)\pmod{p^2}.
\]
If \(p\mid x+\rho y\), both input coordinates
on the left must vanish modulo \(p\); hence
\(p^2\mid x+\rho y\). The other real sign has the
same implication. Also \(p\parallel R'\). Thus
for any alias shift making \(p\mid x_0+4C\delta+\rho y\),
only **one** value of the slot index modulo \(p\)
can survive. If \(4C\delta<L/2\), there is no wrap
from the congruence (1) into the cone: the displaced
point has magnitude at most \(2T'+L/2\), the
physical point has magnitude below \(\sqrt2 T'\),
and their difference is below \(4L\).

For nine consecutive bits \(D_0=511\), assign
each \(1\le\delta\le511\) two unused primes above
512. There are 1,621 available. Set \(C=M\bmod H\)
and at both primes require
\[
        4C\delta=-x_0-2qR'-\rho y\bmod p^2 .
\]
The combined exceptional index is \(2q\) modulo
a product above \(4q\), impossible on the padded
range. A nonnegative CRT representative has
at most \(47711+32\cdot1022\) bits, sufficient
for the no-wrap inequality. The same lift works
on every descendant.

### Twenty-one spaced bits on the same row

Take \(h=21,\ g=6806800\), and bits \(jg\) for
\(0\le j<h\). Assign a disjoint group of primes
to each weight \(1\le k\le h\), requiring
\[
 p>h,\quad 2^g=1\bmod p,\qquad
        G_k=\prod_{\text{group }k}p>4q(1+k(h-k)).
\]
For a submask of weight \(k\) write \(s\) for
the sum of its chosen indices \(j\). Then
\[
 \delta=k+p\beta_p s\bmod p^2,\quad
 \beta_p=(2^g-1)/p\bmod p,\qquad
 k(k-1)/2\le s\le k(k-1)/2+k(h-k).
\]
Compute \(\beta_p\) by modular powering. At each
prime set \(4Ck=-x_0-\rho y-\lambda R'\bmod p^2\),
where \(\lambda\) is common to the group. This fixes
\(C\bmod p\) independently of \(\lambda\). A
surviving slot then requires
\[
      i=\lambda-\mu_p s\bmod p,\qquad
      \mu_p=4 C\beta_p/(R'/p)\bmod p.
\]
Combine the slopes to \(\mu\bmod G_k\).
For each possible \(s\), the forbidden \(\lambda\)
form a cyclic interval of length \(4q\) starting at
\(\mu s-2q\). Their total length is below \(G_k\).
Sort the starts and use the first gap greater than
\(4q\), counting the wrap gap too. This determines
the lift without listing the submasks. Finally
combine all prime squares with \(C=M\bmod H\).
The group products squared occupy 1,033 bits, so
\(C<2^{48744}\). The highest selected bit is
136,136,000. Even \(4C\delta<L/2\) has over thirty
million bits of slack. All 2,097,151 nonzero
submasks are excluded as integer outputs.

The [spacing search](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelspacing.py)
screens the entire range \(1\le g\le\lfloor\nu/13\rfloor\)
that can improve 13 bits. It adds upper bit lengths
of the primes whose orders divide each \(g\),
rounding upward to pairs of bits and saturating
at 510 bits. The initial retention threshold
for 14 groups is below saturation. Of the 2,365
remaining spacings the exact product comparison
\[
        \prod_{p:\ \operatorname{ord}_p2\mid g}p
                >\prod_{k=1}^h4q(1+k(h-k))
\]
and the spacing cap allow at most 21 bits.
Each group needs at least two primes. This is
an upper for the disjoint groups with the stated
product requirement only. The mixed allocation
attains it. Shorter runs or reuse of small primes
would change those conditions. With \(p>h\),
different weights cannot use the same oriented
root at one prime because \(x_0+\rho y\) is a unit.
An individual slot rather than a full padded
progression removes the \(4q\) factor, at a price
of up to \(4q\) separate slot requests. The
[joint height and address map](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcode.md)
gives a larger compression by changing the input
exponents independently.

## Replay and pricing

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelspacing.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelalias.py
~~~

The [alias replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelalias.py) constructs
the actual 21 groups and CRT representatives at
three synthetic wheel-unit inputs, including zero
height residues. It independently recomputes the
surviving index by CRT at every possible weight and
sum. All 4,683 comparisons passed. These are local
residue checks. No full-scale input was generated.
The 4,680 small subcube tests include 774 failures
when nonempty support is confused with odd parity.

The separate low quotient and high test agreed
with ideal parity at all 118,960 nodes on the
2,960 miniature starts. Omitting the carry changed
28,150 nodes. Freeing one unprotected bit changed
18,273 nodes, and keeping the old shift instead of
changing it changed 26,569. Both signs agreed after
XOR of the corresponding alias. The small wheels
do not have the production guard primes. The
replay tests the identities with their actual
extra terms and the local exclusion separately.
The census, order inspection, extended searches
and alias replay together used 2.27 M4 CPU seconds,
2.36 summed wall and 56,590,336 bytes peak RSS.

Neither variant shortens the support of \(P_y\)
by itself. Forming the 21 groups uses 45 prime
squares and 1,561 short sum classes per start.
The dilation requires either an inverse modulo
\(2^K\) or equivalent implicit arithmetic, all
substitutions, and evaluation of a high coefficient.
Computing all 21-bit patterns by individual reads
would add a factor of \(2^{21}\) calls. No runtime
credit is assigned. The [404-request price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
continues to require an implicit evaluation.
