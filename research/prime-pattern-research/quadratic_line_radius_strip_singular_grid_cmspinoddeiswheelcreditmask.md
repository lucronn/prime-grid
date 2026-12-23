# Restrict the physical read to the credited intervals

## Protocol · 2026-12-19

The [global pair calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md)
uses the first moment from three angular pieces
and the hazard of every position for its partners.
The [signed slot sum](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow.md)
allows selection of a union of intervals in one
coefficient by a sum of geometric polynomials.
Test replacing the whole read by exactly the
three pieces, **including** tiny positive norms
satisfying the same inequalities. Retain all
previous false and small-norm debits. The new
pair price is proportional to the sum of
\(C_i(C_i-1)\) over the 4,096 slices. The
tradeoff is an additional mask construction
and fewer positions to visit, with no known
time per masked versus unmasked coefficient.

Use the same wheel and level 82,820,000 and
height fractions 175/1024 and 2809/16384. Scan
widths 176,000 through 440,000 at step 4,000
including the controls 176,000 and 262,144.
Minimize starts plus the worst case number
of binary extraction queries, breaking ties by
the probability lower. For the primary case
charge .002 reader debit and check unsigned
word width at the winner. Price both schedules
using the same reserve, proof and replay. Seek
fewer than 150 total requests. Verify that
the number of geometric series per node never
exceeds six, including at the transition
heights, and bound the total number of product
factors. For the primary comparison use signed
slot spacing with no use of a smaller cardinality
bound. Also test an arbitrary prefix split by
**rank** among the real candidates, with the
excluded class at three removed. Use that
alternative only if it saves calls and keeps
the same number of formal intervals. Include
the price of obtaining each endpoint. Recheck
the exponent, prime supply and error margins
if a width outside the previous range wins.

On the toy wheels 1, 5 and 7 with stride 16
times the wheel and widths 3, 5 and 8, compare
every selected slot to the original credit
inequalities on signed integers. Compare
the folded coefficient, a direct reflected
count, and ideal parity, including the holes
at three. Reproduce the exact prime-copy
count and every odd descent. Check dropping
the last interval, using the wrong sign and
confusing the full cone with the mask. Reject
an identity on one mismatch. Use a second
implementation for the selected price.
No search-scale operations or fitted labels.

## 113 starting reads and 18 queries on the first odd row

The selected width is \(q=236000\), with
\(r=2809/16384,\ s=18,\ R'=M2^{K-\ell-s},\ T'=qR'\).
Use the [global draw law and sieve level](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md).
The conditional success floor at 113 starts is
**.5006477800** after .002 reader loss and the
same conservative false, endpoint and proof
allowances. The masked read is a single coefficient
with up to six geometric sums. Binary descent in
the slot index takes 20 additional reads. Splitting
by rank among the active positions reduces this
to at most 18, with the same form of mask.
The result is a budget for a missing evaluator.

### Integer endpoints

Set \(X=T'^2\). In the positive magnitude
\(h=|x|\) take these three **inclusive** intervals,
dropping any empty one. The floor of a square root
of an integer is its integer square root.
\[
 \begin{array}{ll}
 1+\lfloor\sqrt{(2y^2-X)_+}\rfloor
        &\text{through }y-1,\\
 1+\max(y,\lfloor\sqrt{(18y^2-2X)_+}/3\rfloor)
        &\text{through }\lfloor(4y-1)/3\rfloor,\\
 1+\max(\lfloor4y/3\rfloor,\lfloor(3y-rT')/2\rfloor)
        &\text{through }\lfloor\sqrt{2y^2-1}\rfloor .
 \end{array}
\]
Reflect each interval to the negative side.
For a signed interval \([a,b]\) use
\(\lceil(a-x_0)/R'\rceil\le i\le\lfloor(b-x_0)/R'\rfloor\).
This gives at most six disjoint integer progressions.
The strict third lower edge drops a translate
whose preceding copy is exactly at the lower
height endpoint. This is the
[three-copy-region calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
applied before evaluation. Tiny positive norms
stay in the mask and are charged as exceptions.

Generate the endpoints once per row, with at most
three long integer square roots, the products to
form their radicands, short divisions and shifts,
and twelve signed divisions by \(R'\). The last
divisor is the 47,693-bit \(M\) times a power of
two. For a floor divide first by the power of two
with downward rounding, then by \(M\). Use negation
for ceilings. At the selected width
\(T'/T=.74382122578\ldots,\ J=R'/4=M2^{166442933}\);
the free lift has 54,952,289 bits. Endpoint
generation is an additional cost of this variant.

### Splitting by active rank

In any one interval the zeros at \(3\mid x\)
are a known class of indices modulo three.
Count the other two classes directly. If
\(j_0,j_1\) are the first two allowed indices in
the infinite continuation from the start of a
piece, zero-based active rank \(k\) in that piece
has index \(j_{k\bmod2}+3\lfloor k/2\rfloor\).
Order the six pieces and use prefix counts to
locate the midpoint of any current subarray.
Ask for its first half. Keep that half on odd
parity, the other on even, using the odd parity
of the parent. Only a prefix or suffix of an
endpoint interval may need clipping. The internal
holes contribute exactly zero to the integer
coefficient. Each queried subarray is still at
most six intervals. This procedure uses no prime
predictions or stored list of all active indices.

The 4,096 outward slice bounds at the winner
have \(\max C_i=249792<2^{18}\), sufficient for
the claimed rank depth. There is also a direct
paper check. In units of \(T'\), let \(w(z)\)
be the sum of the three positive widths at
\(z=y/T'\). Its maximum is at \(z=1/\sqrt2\)
and equals
\[
     1+\frac{5}{6\sqrt2}+\frac r2-\frac{\sqrt7}3<.794 .
\]
Up to \(\sqrt2/3\) the intervals touch and the
width is \(\sqrt2 z\). From there to \(1/\sqrt2\)
the first piece grows with slope one, the second
has slope at least \(-2/3\) and the third at least
\(\sqrt2-3/2\). Beyond \(1/\sqrt2\) all are
nonincreasing. Counting both allowed classes in
each signed interval gives at most
\((4/3)q\max w+12\) sites, below \(2^{18}\)
at this width.

For the signed linear identity take \(Q=4T\),
\(V^Q=1\), and \(Z=V^{-x_0J}\). Replace the
single binary product in the
[full-row formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow.md)
by
\[
  (1-V^{Q/2})V^{x_0 Q/8}
           \sum_{[a,b]} Z^a S_{b-a+1}(Z),\qquad
  S_n(Z)=\sum_{j=0}^{n-1} Z^j.
\]
Here \(a,b\) are now integer slot indices.
The four unary factors, both compatible charts
and the normalized center sum stay as before.
For residue-step splitting replace \(Z\) inside
\(S_n\) by the corresponding power of \(Z\).
Expansion selects each requested signed slot
exactly once. Their distance from any real
contributing address is below \(4T\), so the
same lift congruence forces equality as integers.

The three positive lengths in units of \(T'\)
are at most \(1/\sqrt2,\sqrt2/9,(3\sqrt2-4)r\),
by the same piecewise derivatives. Even at the
largest scanned width the lengths in slots have
binary floor logs at most 18, 16 and 14 whenever
nonempty. By \(S_{2n}=(1+Z^n)S_n\) precompute the
19 dyadic sums through \(2^{18}\) with 18 formal
binomial products. Use binary expansions for the
six lengths, at most \(2(19+17+15)=102\) shifted
blocks and a common difference factor. This
requires no division by \(1-Z\). The product
counts concern the mask representation alone.
An evaluator expanding six separate coefficient
problems must charge all six.

### Probability and debit

Let \(Z_p\) count the selected prime positions at
\(N\ge2^{-128}X\). Every such prime copy in the
earlier first moment is now physically selected,
and all its partners lie in the same slice cover.
Use \([Z_p\text{ odd}]\ge Z_p-Z_p(Z_p-1)\).
The [global estimates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md)
for \(A,f,\delta_s,\gamma,I\) apply without change.
The new pair upper is
\[
 B=2\left(\frac{I(65537/65536)}
                {\delta_s\gamma(82820000-40)}\right)^2
            \frac{\sum_i C_i(C_i-1)}{4096}+2^{-256}.
\]
When the three outward intervals overlap, use the
size of their union bounded by the sum of sizes.
The subtraction of one applies to the distinct
actual partner. Only the sample starts are
independent. The angular cut changes the
conditional upper on collisions without assuming
independent primality of the remaining positions.

All 136 scanned choices have \(s\le19\).
The two rectangle lengths after division by
\(3M\) exceed \(2^{K-\ell-22}\), and
\(3q<2^{21}<65537^2\). The weaker uniform
lower \(H_*>2^{221490618}\) suffices for the mean.
At the largest scanned width the tiny and
large-cofactor tails still fit inside \(2^{-80}\)
using \(T'>T/4,\ \delta>1/8\) in the same sums.
The winner has \(T'>T/2\), so the independent
progression supply under Dirichlet GRH still
exceeds \(2^{221490615}\) distinct primes.
At \(N\ge2^{-128}X\) all clear the decimal
threshold, and \(N<X\) fits both proof paths.

The summed cross count is 107,485,066,969,348.
The directed values are approximately
\(A=.0123874444258480,\ B=.0062249004092980,\)
\(f=2.870287396\cdot10^{-7}\). For \(m\) draws
use \(1-(1-A+B)^m-.002-mf\).
At 112 draws it gives .4975643081 and at 113
it gives .5006477800, with the lower rounded
down. The 176,000 control needed 121 starts
and 18 rank queries. At 262,144 it took 115
and 19. The optimum of the registered grid
is the same under either extraction rule.

### An additional accumulator bound

The [whole-row mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
already gives an upper below 260,563 and a
joint 34-bit overflow bound below .001714.
A separate prime-researcher audit gives a
tighter bound for this particular mask.

In the four raw coordinates normalize the weighted
vector by \(\sqrt{2T'}\), multiplying the last two
coordinates by \(\sqrt3\) first. Then \(z=y/T'\)
is the squared length, and \(x/T'\) is a symmetric
quadratic form with eigenvalues \(\sqrt2,-\sqrt2\)
each twice, from the two reflected binary forms.
The two squared planar radii in an orthogonal
eigenbasis have constant joint volume density.
Thus volume is uniform in \(z,h=|x|/T'\) inside
the positive cone. For \(t=N/X\) set
\(z=\sqrt{t/2}\cosh(\lambda u)\),
\(h=\sqrt t\sinh(\lambda u)\),
\(\lambda=\log(1+\sqrt2)\). The Jacobian is
\(\lambda/(2\sqrt2)\). The angular pieces have
total length two below \(t=2/9\) and one up to
\(t=1\), giving area \(11\lambda/(18\sqrt2)\)
against full area \((1-r^2)/\sqrt2\).

Use the previous cubes of normalized diameter
below \(2^{-22}\) at the chosen width. They
move both \(z\) and \(h\) by less than
\(e=2^{-20}\). Clip the lower endpoint of any
empty piece to its upper endpoint. All lower
and upper functions \(a_i,b_i\) are nondecreasing.
For \(z'\in[r-e,1+e]\) use the envelope
\[
 [a_i(\max(r,z'-e))-e,\ b_i(\min(1,z'+e))+e].
\]
Integrating raises the area of each piece by
\(2e(b_i(1)-a_i(r)+1-r+2e)<5e\). The added
ratio is below \(23e\). The old absolute
progression error is still below \(2^{-11000000}\)
after division by the number of starts. Thus
the expected masked count is below
\[
    1.105q\left(\frac{11\lambda}{18(1-r^2)}+23e\right)
            +2^{-11000000}<.614q
\]
using \(\lambda<.882,\ r<.172\). The unrounded
volume main term is below \(1.105q\) for the
full cone by the earlier wheel products.
All children have no greater count than the
root. Hence 33 unsigned bits modulo \(2^{33}-1\)
give joint overflow below .001907 over 113
roots. The primary 34-bit price has more room
for further reader losses.

### Controls and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask.py
~~~

The [directed scan and replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask.py)
include a second implementation using exact
wheel fractions, 42- and 70-place decimal
endpoints and rational powers at the crossing.
Both reproduced the count and probabilities.
On the nine small shapes all 8,610 starts and
48,587 selected positions matched. The masks
passed 17,220 geometric evaluations including
the value one. There were 10,046 distinct
primes summed per shape and 12,629 selected
prime occurrences. Both paths decoded all
3,742 odd starts using 14,307 child reads in
total. Replacing the mask by the full cone
changed 2,057 bits, losing a sign changed
3,505 and dropping the third piece changed
849. The two runs used **4.84 M4 CPU seconds**,
4.90 summed wall and 37,371,904 bytes peak RSS.

The winner uses at most 378,776 wheel digits
and 25,028,455,315 random rank bits. Deduct
75 reserve days, two hours setup and decoding,
and 86.06894–109.21294 modeled T4-days for the
deterministic proof and an independent replay.
The 15,612,801–17,612,443 remaining T4 seconds
allow 117,389–132,424 seconds per call at 133
calls or **119,182–134,446 seconds** at 131,
rounded to the nearest second. Charge the full
cost of unranking, the long dyadic root and
CRT, all endpoint work, masks, center sums,
child selection, validation and retries here.
Neither plan has a measured scalar evaluator.
