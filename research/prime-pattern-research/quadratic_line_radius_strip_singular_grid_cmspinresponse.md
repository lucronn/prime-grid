# A response bit for every nonzero fixed mask

## Protocol · 2026-12-19

Fix a suffix of the signed tree, possibly empty. Let \(r\) initial
bits vary uniformly and change a prescribed nonzero mask on those
bits. At a prescribed signed logarithm modulo four, predict that no
single response modulo eight has probability above one half plus
an exponentially small error in \(r\). Test a two-stage choice of a
response bit. The first bit can be fixed by the conditioning for
exceptional masks of period three. For those masks the next bit
should have a quadratic phase of high binary rank. Predict that the
one-half limit is sharp. Keep the empty suffix and its exceptional
final sign in the comparison. Use a scalar phase argument to transfer
the probability estimate to longer addresses.

Use every mask at \(r=4,5,6\), then 7 and 8, and every suffix of
zero, one or two signs. Compare the bit identities with the log from
direct integer spins. Check all four Fourier coefficients against
their rank bounds, including the two exact zeros in the linear case,
and every response count at address depths two and three. Check
both endpoint conventions, the necessity of the exceptional branch
and the zero-mask control. Reject an exact prediction at its first
failure. Use only small integer checks and bound exponents at the
production endpoints. The screened estimate belongs to the separate
[rough-sieve calculation](quadratic_line_radius_strip_singular_grid_cmspinrough.md).

## Two prescribed digits

Write \(b=(b_1,\ldots,b_r)\) for the free sign bits in time order,
\(Y\) for the [signed logarithm](quadratic_line_radius_strip_singular_grid_cmspinprefix.md)
of the output, and \(D\ne0\) for a fixed mask. Put
\[
 F(b)=Y(b\mathbin{\rm xor}D)-Y(b)\bmod8,\quad
 u=2^{-\lfloor r/2\rfloor/2},\quad v=2^{-\lfloor(r-1)/3\rfloor}.
\]
For \(r\ge8\), any \(y\bmod4\) and any \(k\bmod8\),
\[
 \boxed{\displaystyle
  \Pr(F=k\mid Y=y\bmod4)
         \ \le\ \frac12+\frac{u+v}{1-2u}.}                         \tag{1}
\]
This probability uses uniform words with the stated fixed suffix.
The mask and proposed response may depend on the suffix and target.

Let \(e=(1,\ldots,1)\) if the suffix is nonempty, and replace
its last entry by zero if the suffix is empty. Then
\(Y(b)-Y(0)=e\cdot b\bmod2\) by the
[single-bit rule](quadratic_line_radius_strip_singular_grid_cmfivebranch.md).
The [minor identity](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
also gives the form of the signed logarithm directly. For two bit
flips at distance \(h\) the mixed log difference has valuation \(h\)
with arbitrary other bits fixed. Thus in the multilinear expansion
modulo eight, an adjacent pair has coefficient two modulo four, a
distance-two pair has coefficient four, and all longer pairs vanish.
Every term of degree at least three vanishes too. Its endpoints
are either farther than two apart or have a mixed difference fixed
at four modulo eight, which disappears on further differencing.
This argument includes a free last sign.

The distance-two terms cancel from the quadratic part of \(F\).
Its adjacent coefficient at \(i,i+1\) is
\(4(D_i+D_{i+1})\bmod8\), since a changed bit replaces its
variable by one minus itself. Modulo four,
\[
 F(b)-F(0)=2a\cdot b,\qquad
 a_i=e_iD_i+D_{i-1}+D_{i+1}\quad\text{over }\mathbb F_2,
 \quad D_0=D_{r+1}=0 .                                             \tag{2}
\]

We select a Boolean bit \(B(b)\) whose value is forced by
\(F=k,\ Y=y\bmod4\) whenever these equations are compatible.
For each of the four characters we bound
\[
          S_j=\mathbb E_b\,(-1)^{B(b)}i^{jY(b)},\quad 0\le j<4.
\]
For a quadratic polynomial \(P\bmod4\) with even quadratic
coefficients, the polar matrix \(M\) of
\((P(x\mathbin{\rm xor}h)-P(x)-P(h)+P(0))/2\bmod2\)
has diagonal the linear coefficients modulo two and off-diagonal
the halved quadratic coefficients. The squared modulus of
\(\mathbb E i^{P}\) is an average over differences \(h\), and
averaging over \(x\) gives zero unless \(Mh=0\). Hence the modulus
is at most \(2^{-\operatorname{rank}(M)/2}\).

**Ordinary masks.** For \(a\notin\{0,e\}\), take \(B=a\cdot b\).
Both even \(S_j\) vanish by (2) and the parity rule. For odd \(j\)
the polar matrix has diagonal \(e\), with other entries confined
to immediate neighbors. Its principal submatrix on odd indices
strictly below \(r\) is an identity of size \(\lfloor r/2\rfloor\).
Thus \(|S_j|\le u\).

**Exceptional masks.** For \(a=\lambda e,\ \lambda=0,1\), use
\[
       B=\frac{F(b)-F(0)-2\lambda(Y(b)-Y(0))}{4}\bmod2 .
\]
The numerator vanishes modulo four by (2). This bit has quadratic
edge coefficients \(D_i+D_{i+1}+\lambda\bmod2\). The odd \(S_j\)
still satisfy the same bound by the identical diagonal argument.
For the even \(S_j\), the polar matrix has zero diagonal and these
edge coefficients. Through position \(r-1\), (2) forces
\(D_{i+1}=\lambda+D_i+D_{i-1}\). Thus the mask is the truncation
of the repeating triple \((D_1,D_1+\lambda,0)\). Excluding the
zero mask, the edge sequence repeats one of
\[
                  (0,1,1),\qquad(0,0,1),\qquad(0,1,0).
\]
Every full triple begins with a missing edge and the next two
edges contain at least one nonzero entry. The disjoint vertex
triples \((2,3,4),(5,6,7),\ldots\) contribute rank two each.
Consequently \(|S_j|\le v\) for \(j=0,2\).

In both cases
\[
 \begin{split}
 Z_2&=4\Pr(Y=y\bmod4)\ \ge\ 1-2u,\\
 A_2&=4\Pr(F=k,\ Y=y\bmod4)\ \le\ Z_2/2+u+v.
 \end{split}
\]
For the first inequality the parity character averages to zero
and both odd characters satisfy the same polar bound with \(B=0\).
For the second, the forced bit event has indicator
\((1\pm(-1)^B)/2\), so Fourier inversion contributes at most
\(\tfrac12\sum_j|S_j|\) above half the slice mass. Division
proves (1).

The one-half main term is sharp. If the linear map \(D\mapsto a\)
in (2) has nonzero kernel, take such a mask. If it is invertible,
take the preimage of \(e\). In either case \(F\bmod4\) is fixed
on every prescribed slice of depth at least two. There are at most
two possible responses, so some response has probability at least
one half on any nonempty subset of that slice.

## Scalar transfer to longer addresses

For \(2\le m\le r+1\), let \(Z_m=2^m\Pr(Y=y\bmod2^m)\) and
\(A_m=2^m\Pr(F=k,\ Y=y\bmod2^m)\). Use \(y\bmod4\) in the
two-digit quantities. Then
\[
       |A_m-A_2|,\ |Z_m-Z_2|\le\epsilon,\qquad
                       \epsilon=2^{(3m-r)/2}.                       \tag{3}
\]
In Fourier inversion the four characters of order dividing four
give precisely the two-digit terms. For a character of order
\(2^d,\ d\ge3\), additionally multiply the word phase by
\(\exp(2\pi i j F/8)\), \(0\le j<8\). This preserves the
[block estimate](quadratic_line_radius_strip_singular_grid_cmspinpanels.md).
Indeed \(F\) has only linear and adjacent terms. In a block
of \(d-1\) left bits, the paired flip for two different right
rows lies at distance \(d-1\ge2\) from the nearest differing
right bit. Its mixed difference in \(F\) vanishes. All paired
cancellations and the factorization into neighboring interactions
therefore hold, including for an empty suffix by the full minor
identity. Summing the norm bounds over these logarithm characters
costs at most
\[
 \sum_{d=3}^m 2^{d-1}2^{-(r-d+1)/2}<\epsilon .
\]
The eight characters isolating \(F=k\) enter with weight \(1/8\).
Taking \(j=0\) alone gives the same bound on \(Z_m\).

Combining (1) and (3) when \(2u+\epsilon<1\) gives
\[
  \Pr(F=k\mid Y=y\bmod2^m)
       \le\frac12+\frac{u+v+3\epsilon/2}{1-2u-\epsilon}.
\]
At \(K=166490646,\ r=K-s,\ 0\le s\le128\),
\(2\le m\le K/3-5000\), we have \(r-3m\ge14872\) and
\(u,v<2^{-7438}\). Thus for **every nonzero fixed mask**, the
probability of any prescribed response is below
\(\tfrac12+2^{-7434}\) before screening. The argument estimates
word fractions. It gives no parity for the survivor count.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinresponse.py
~~~

The [direct replay](quadratic_line_radius_strip_singular_grid_cmspinresponse.py)
used 784 and 2,688 signed spin evaluations on the initial and later
lengths. It checked all 763 and 2,674 nonzero mask and suffix
combinations, covering 607,600 word-mask pairs. All 13,748 Fourier
coefficients and 27,496 three-digit targets passed. The exceptional
branch occurred 63 times, with at most two responses on each
two-digit slice. Taking the last coefficient odd on the empty
suffix failed at each of the five lengths. The zero mask gave a
constant response. Cost **.15 M4 CPU seconds**, .16 wall,
peak RSS 19,365,888 bytes.
