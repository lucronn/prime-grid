# Joint parity on ternary and binary residues

## Protocol · 2026-12-19

Test whether signed \(w\bmod9\) admits an efficient
exact parity at the high dyadic depths of the
[59,61 construction](quadratic_line_radius_strip_singular_grid_tree.md).
The weighted state at \(w\) is
\((1+z)^{(w^2-1)/8}\) over the binary field.
Modulo \(z^R,\ R=2^{s-3}\) its coefficients in
\(1+z\) are the square classes modulo \(2^s\).

* Use the branch matrices on \((a,b,c)\bmod9\).
  First predict that the free-branch sum has
  nilpotent action on the reachable and observable
  part. Compute rank stabilization over the binary
  field and check the least coefficient of the
  weighted output on each unit against full
  small paths. Reject nilpotence if a nonzero
  cyclic part is observed. If it survives, bound
  the degree cost of interrupting free steps.
* If a cyclic part is present, test whether the
  remaining classes support a period with bounded
  powers of two after adding the dyadic coordinate.
  Separate propagation of the projective direction
  and of its unit scale. Require exact all-height
  identities before using them on a target. Charge
  any preperiod, period and changes under the
  trace maps. Use one low-priority thread and
  tiny control inputs.

The first rank check found a surviving 36-dimensional
space on 324 reachable signed residue triples.
After normalizing \(4^{1-k}w^2\bmod9\), the
unsigned period two proposed from \(R\le8\)
failed at \(R=16\), with observed period four.
The next test uses a paired state on nine
residues with the nontrivial cubic character,
and a dyadic memory of the preceding signs.
Predict a single unit eigenvalue \(\lambda\)
and \(\operatorname{ord}_z(\lambda-1)=8\).
Seek a lattice with complementary action divisible
by \(z^2\) per pair. Check the first two layers
and their stable spans before enlarging the
lattice. Use finite state bounds valid at all
depths. An exact annihilator must account for
the terminal and initial steps separately.

After the two-layer test succeeded on the
zero-sum subspace at three, use the last six
signs to extract the unit eigenvalue modulo
\(z^{128}\). Predict the normalized transport
from \(k\) to \(k+2m\) on the **entire** signed
nine and dyadic table. First check at widths
2, 4, 8, then fresh 16 and 32, including the
minimum even \(m\) giving a nontrivial multiplier.
Require failures of both pure translation and
the period-two control. Keep direct path checks
small and use the exact parity of projected
state vectors for the longer tests.

For the target case set \(R=2^{28},\ m=R/128\).
Choose the first three primes \(q\ne7\bmod24\)
above \((2L+4m+4096)/59\) for which \(59q-4m\)
is prime as well. Use at most 100,000 successive
integers. Require a signed odd answer on a union
of complete cells at \(n=59q\) and \(n-4m\),
removing all lifts from 59. Check all sign,
cubic and binary shifts, exclusion of the core
seven, the two size margins and proof prices.
Report separately the unknown order-\(q\) slice.
No high powers or sampled prime labels.

The first three multipliers 11403131, 11403221,
11403323 passed the arithmetic tests but missed
the early size margin by 819 bits. Keep scanning
under the original cap and use the first three
**consecutive successful multipliers** passing
the two extreme-height inequalities. The late
margin always exceeds the early one.

## Reduction to one scalar and one sign

Use the [whole tree](quadratic_line_radius_strip_singular_grid_tree.md)
at \(n=2k+1\). The sign \(\chi(w)\) is positive on
\(\pm1\bmod12\) and negative on \(\pm5\bmod12\).
It is constant across all representations of the
same \(N=2^{n+2}-w^2\). The sum below is therefore
a parity of the ordinary divisor marks of complete
labels. A mark may have a nontrivial square cofactor.

For a pair of internal signs \(e,h\), write the
input \((a,b,c)=(A,3B,C)\). Set
\[
 r=C/A,\qquad v=B/A,\qquad \alpha=(A^2-1)/3\bmod3 .
\]
These start at \((-1,-1,1)\). Applying
\((a,b,c)\mapsto(2b,3c+ea,c-ea)\) twice gives
\[
 r'=1-er,\quad v'=r'+ehv,\quad \alpha'=\alpha+r' .
\]
For \(k=2\ell+1\) the remaining sign \(\delta\)
gives \(w=3B+\delta A\), so \(\phi=(w^2-1)/3\)
equals \(\alpha-\delta v\bmod3\). For \(k=2\ell\)
the two terminal signs give \(w=3C+eA+6hB\)
and \(\phi=\alpha+v'-1\bmod3\).

Let \(\xi^2+\xi+1=0\) over the binary field.
Weight each path by \(\xi^{\phi+\ell}\). This
is a factor \(\xi^{r'+1}\) per internal pair
and a terminal \(\xi^{1-\delta v}\) or
\(\xi^{1+v'}\), respectively. Each terminal has
sum zero over \(v\) for each fixed \(r\). Each
internal branch preserves this subspace since
\(v\mapsto v'\) is a permutation at fixed \(r\).
The physical normalization \(w^2 4^{1-k}\bmod9\)
has exponent \(\phi+\ell+[k\text{ even}]\)
in base four modulo nine.

At \(k\ge R\), \(R=2^{s-3}\ge4\), the three raw
parities for each sign and dyadic class have
[sum zero](quadratic_line_radius_strip_singular_grid_fiber.md).
Their one nontrivial Fourier value determines
all three, since the kernel consists of constant
triples. At \(R=2\) use \(k>R\) for this assertion.
Thus a binary multiplier on the Fourier value
gives the same convolution on all three classes.

### Dyadic weights

Use \(X=(a/2)/c,\ V=b/c\). They start at \(1,3\)
and remain \(1\bmod4,3\bmod8\). A step with sign
\(\delta\) gives \((V/D,4/D-1)\), \(D=1-2\delta X\).
Subtract the fractions for two inputs agreeing in
the first \(j\) bits of \(((X-1)/4,(V-3)/8)\).
Their images agree in the first \(j+1\) bits.
The pair scale \(c'/c=1-2eX-2hV\) and terminal
scales \(V+2\delta X,\ 3+2eX+2hV\) all agree
modulo \(2^{j+3}\) for the original two inputs.

Take \(Y=1+z\) and index an odd unit \(u\) by
\(L(u)\) such that \(9^{L(u)}=u^2\bmod 8R\).
Indeed \(v_2(9^{2^i}-1)=i+3\). This permutes
the original square labels and turns products
into sums of indices. We use \(Y^{L(u)}\) for
each scale. The exponents for the two inputs
agree modulo \(2^{j+1}\) after squaring and taking
the coordinate. Their weights therefore agree
modulo \(z^{2^{j+1}}\) by Frobenius.

At precision \(z^R\) it suffices to keep the last
\(\max(2,\log_2 R-1)\) signs, padding older signs
by plus. Burn the first \(s\) pairs exactly so the
retained bits are real. The initial factors and the
evaluation after this prefix are a fixed linear
functional independent of the remaining length.
This uses finite matrices at each precision. Their
low layers are compatible under increasing memory.

### A two-layer certificate

Let \(M\) pull the future value back through a pair,
summing the four branches with both weights. Encode
the latest sign as the low bit, one for minus. Take
the constant history function and, for each word
\(u\) of length \(j\) whose oldest bit is one, the
indicator of this suffix times \(z^j\). The coefficient
at \(u\) is the difference of samples at \(u\) and
at \(u\) with that oldest bit cleared, divided by
\(z^j\). The same agreement bound applies to the
terminals, so they belong to this module.

A length-\(i\) indicator pulls back to length at
most \(\max(0,i-2)\). An output of length \(j>0\)
beyond that needs a difference in a scale and
therefore costs at least \(2^j+i-j\) powers of
\(z\) in the weighted basis. At or below the
pulled-back length it costs at least \(i-j\).
In particular \(M\bmod z\) acts only on constants.
Inputs of length at least two cost at least two
powers, and inputs of length at most two cannot
reach levels \(j\ge3\) at cost below five.

Directly \(M\bmod z\) is a rank-one idempotent.
The commuting projector \(P=\lim_i M^{2^i}\)
exists, since successive differences are powers
of \(M^2-M=O(z)\). It is idempotent by squaring,
and its image is a free line by lifting the reduced
generator over the complete power series ring.
Write \(MP=\lambda P\), \(\lambda(0)=1\), and
\(C=M(1-P)=zC_1+z^2C_2+\cdots\).
Modulo \(z^3\) the projector is \(M^4\).

The [matrix replay](quadratic_line_radius_strip_singular_grid_transfer.py)
uses the constant and the first two history levels.
The entries are the binomial coefficients of the
scale powers by the binary submask rule.

| Ternary space | Ranks of \(M_0,M_1,M_2\) | Ranks of \(C_0,C_1,C_2\) | Rank of \(C_1^2\) | Dimension of \(S+C_2S\), \(S=\mathrm{im}\,C_1\) |
| --- | --- | --- | ---: | ---: |
| Full | 1, 5, 14 | 0, 3, 11 | 1 | 4 |
| Zero sum | 1, 4, 10 | 0, 2, 7 | 0 | 2 |

The unrestricted claim fails. On the required space
\(C_1 S=0,\ C_2 S\subset S\). The bounds above
prove that \(C_1\) sees no input of length two or
more and its image is supported through length one.
No path from this image through length three or
more affects order two. Thus the same certificate
applies at every larger depth.

For the original lattice \(\mathcal V\), enlarge
to \(\mathcal W=\mathcal V+z^{-1}S\), allowing
power series multiples of the extra generators.
Then \(C\mathcal V\subset zS+z^2\mathcal V\) and
\(Cz^{-1}S\subset zS+z^2\mathcal V\). This gives
\[
 C\mathcal W\subset z^2\mathcal W,\qquad
 C^t\mathcal V\subset z^{2t-1}\mathcal V .
\]

### Restoring the physical sign

Insert \(1+\epsilon\), \(\epsilon^2=0\), at each
negative odd-numbered sign. The coefficient of
\(\epsilon\) counts paths with odd mask \(J=1\).
Write the pair operator \(M+\epsilon D\). The
derivative of its \(t\)-th power is
\(\sum_{i=0}^{t-1} M^i D M^{t-1-i}\). Split each
factor into its projected part and its complement,
using \(1-P\) for the complementary power at zero.

* Two complementary factors cost at least \(2t-4\).
* Two projected factors give \(t\lambda^{t-1}PDP\).
* For one of each, after dividing by \(\lambda^t\),
  the terms with complementary exponent \(i\) have
  a fixed coefficient and vanish for \(2i-1\ge R\).

Thus at \(t\ge R/2+2\) an even increment \(m\)
multiplies both outputs by \(\lambda^m\bmod z^R\).
The fixed prefix and the terminal can also carry a
sign weight. There are at least this many internal
pairs after the prefix if \(k\ge R+2s+6\). By the
[sign formula](quadratic_line_radius_strip_singular_grid_fiber.md)
\(\chi=(-1)^{\lceil k/2\rceil+J+k+1}\), physical
signs agree at \(k\) and \(k+2m\). Whenever the
multiplier is binary, the same identity holds on
all six normalized parity words. An independent
[change of scale](quadratic_line_radius_strip_singular_grid_nineform.md)
gives a sharper boundary for the shift by \(R\).

## Reconstructing the multiplier

The terminal-free vector \([r\ne0][v\ne0]\) spans
the image modulo \(z\). At width 128 six signs
suffice. Divide the evaluations of powers 129 and
128 at history zero, \(r=v=1\), after conversion
from cyclic to series coordinates. The divisor is
a unit and the complementary terms vanish. All
coefficients through degree 127 belong to the binary
field. The nonzero degrees are
\[
 0,8,12,20,24,28,36,40,44,48,60,64,72,76,84,
 96,100,108,116,120,124 .
\]
This gives exact order eight for \(\lambda-1\).
For \(R\ge16\), a shift by \(R/4\) in \(k\)
suffices in the stable range since \(m=R/8\)
is even and \(\lambda^m=1\bmod z^R\).
The finite coefficient list also suffices for
all power-of-two \(m\ge R/128\) by Frobenius.
The [adjacent-height identity](quadratic_line_radius_strip_singular_grid_auxiliary.md)
also proves that \(\lambda\) is binary at every
precision. It equals \(\mu\overline{\mu}\) because
both computations give the same two-step unsigned
multiplier on a word with nonzero constant term.

The free mod-nine matrix on 324 reachable triples
had ranks 324, 135, 54, 42, 36, 36 on successive
powers starting at zero. The cyclic part survived
projection, rejecting nilpotence. Direct CRT states
at widths 2, 4, 8, 16 and 32 agreed with all 216
joint comparisons. There were 24 cases impossible
by a single cyclic translation and 24 failures of
unsigned period two. The [independent implementation](quadratic_line_radius_strip_singular_grid_transfer_check.py)
closed 64 projective directions modulo 512 and
used one 384-bit cyclic group ring for both places.
It verified the entire multiplier on 576 coordinates.

## A target transport without a full row

At \(s=31,\ R=2^{28},\ m=R/128=2^{21}\) the
multiplier in \(Y\) has exponents \(mj\) for
\[
 j\in I=\{0,12,16,24,28,32,36,48,52,56,72,76,
           84,92,104,112,124\}.
\]
This uses \(z^m=1+Y^m\). The later coefficient at
dyadic index zero therefore reads earlier coefficients
at **negative** indices \(-mj\). The [target scan](quadratic_line_radius_strip_singular_grid_transfer_pair.py)
failed the first triple by 819 bits. The first
passing window ended at integer 457 of the scan.

| \(q\) | Early prime \(n'=59q-4m\) | Late \(n=59q\) | \(\chi\) | Possible \(q\)-source \(W\bmod36\) |
| ---: | ---: | ---: | ---: | --- |
| 11403221 | 664401431 | 672790039 | −1 | \(\pm17\) |
| 11403323 | 664407449 | 672796057 | +1 | \(\pm1\) |
| 11403479 | 664416653 | 672805261 | −1 | \(\pm17\) |

In each row take the late cell with \(w^2=1\bmod2^{31}\)
and \(w^2=4\bmod9\), and the 17 early cells with
\(w^2=9^{-mj}\bmod2^{31}\), \(w^2=1\bmod9\).
Use the stated sign throughout. The mod-nine change
is \(4^{-2m}=4^m\bmod9\). Their raw XOR is zero.

The late cell contains one marked lift from height
59. Its seed \(W=1\) gives the prime \(2^{61}-1\).
The only other admissible seed \(2^{30}+1\) has
a simple divisor 535103 outside seven modulo 24.
The independent implementation checks these and
the trace \(V_q(1,2^{59})\) at both places. Since
\(q\ne7\bmod24\), lifting preserves the marks.
The height-one core seven has square nine modulo
16 throughout, missing every selected cell.

Remove the lifts from 59. The remaining XOR is
**one**. The [order argument](quadratic_line_radius_strip_singular_grid_order.md)
gives exact order \(n'\) on the early side and
either \(q\) or \(59q\) on the late side. The
\(q\)-source must also satisfy \(W^2=1\bmod2^{31}\)
by odd powering. Its contribution is unknown.
The order sets are disjoint across the triples,
and each core occurs at most once per height.
The reduced-form bound at \(2^{43}\) is 8,573,161,
so every marked core exceeds \(2^{43}\).

Put \(L=332192807\). Each side has
\(2n_{\min}-n_{\max}+2>2L\), by 597 and
8,389,205 bits respectively. Two off-size positions
on the same side would be integers of opposite
parities within one below the larger square root
after scaling the earlier one by \(2^{(n_2-n_1)/2}\).
Thus at least one whole collection has all positions
above \(2^L\). Each cell contains a valid progression
modulo \(9\cdot2^{s-1}\) below
\(2^{\lfloor(n+2)/2\rfloor}\), giving the conservative
lower exponents below even after removing the small
trace slice. Only the unshifted cell on each side
admits \(w^2=1\bmod2^a\) for the deep proof.

| Side | \(H=n_{\max}+2\) | \(a=\lceil(H+4)/3\rceil\) | Coarse supply exponent | Proof supply exponent | Projected proof and replay, T4-days |
| --- | ---: | ---: | ---: | ---: | ---: |
| Early | 664416655 | 221472220 | 332200681 | 110728492 | 171.49–220.19 |
| Late | 672805263 | 224268423 | 336394985 | 112126593 | 173.65–222.97 |

The [price model](quadratic_line_radius_strip_singular_grid_shift.md)
holds the square time at 6.6899224 ms and each
linear operation at 0–1 ms even at these enlarged
sizes. The later side leaves 67.03–116.35 days
after a 75-day reserve. There is no full sieve on
these rows. Neither the position of a mark, its
square cofactor nor membership in the proof class
follows from the count. The [direct half-odds
projection](quadratic_line_deep.md) is unchanged.

### Reproduction and cost

Run each script with the same low-priority wrapper.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_transfer.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_transfer_pair.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_transfer_check.py
~~~

The exploratory free matrix and 65,535-word check
used .16 M4 CPU seconds, the first period probe .53,
and four layer and unit probes .02, .02, .05, .19.
The main run used .97, the failed target .13 and the
revised target .14. The free-rank and modular trace
regression used .02 CPU and .04 wall seconds.
Total 2.23 CPU, 2.45 summed wall
seconds, peak RSS 24,772,608 bytes. The independent
audit used .08 CPU, .09 wall and 16,957,440 bytes.
No target powers, GPU, cloud or training. Test whether
a second transport can cancel the full \(q\)-slice
while retaining the odd 59-seed and prime auxiliary
heights.
