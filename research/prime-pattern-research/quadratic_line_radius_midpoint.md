# Recovering high coordinates by one determinant residue

## Protocol · 2026-12-18

For the [complete radius](quadratic_line_radius.md), use the
signed convention of the earlier [one-label sections](quadratic_line_fourth.md).
Test low words modulo \(h=K\) and \(h=2^{\lceil4k/3\rceil}\).
Use the common odd modulus \((Lu)^2\) and every positive odd
slope in range. Predict one residue of a linear combination
of \(x,y\) per low seed and slope, shared across slopes at
the midpoint. Predict at most one integer in that class at
the larger split. Price the generation of every low seed
and every surviving line before reporting the answer.

* Test the full affine congruence, determinant and the rank
  of the Euclidean basis. Include a counterexample to
  dividing the short vector by its coordinate gcd. Check
  all odd low seeds and the slope permutation. Test whether
  the midpoint admits a uniformly bounded number of lines
  before imposing the exact norm.
* Compare recovered points, ordinary bits and the complete
  32-bit answer against positive ideal enumeration. Use
  \(k=3,\ldots,7\) with odd \(Lu\) equal to 1, 7 or
  \(K/4+1\), plus the thin case \(k=9,Lu=K/4+1\).
  Include all nonempty lists. Directly check positive
  points at \(k\le5\). Test failures from taking just the
  first midpoint line or dropping one square-root sign.
  Include a comparison with the signed affine box on the
  smaller labels, removing its former mod-nine filter.
* Use one small low-priority CPU replay. No target-sized
  powers, new predictive labels, GPU or cloud.

## The signed lift

Let \(K=2^k,\ X=2K^2,\ A=X-1,\ w=Lu\) with \(w\) odd,
and \(N_t=A^2-Xw^2t^2\). At the target \(k=83048208\),
all positive odd slopes in range are \(1,3,\ldots,16383\).
The [weighted answer](quadratic_line_radius_code.md) is
the sum of \(\alpha^{t^2}\) over the odd positive points
on the corresponding \(x^2+8y^2=N_t\), in characteristic
two. Give \(x\) whichever sign makes \(x=1\bmod4\), which
counts each point exactly once. Keep \(y>0\).

Let \(h\) be a power of two with \(8\le h\le K^2\).
Choose \(b\) odd in \([1,h)\). Determine \(0<a<8h\),
\(a=1\bmod4\), by
\[
             a^2+8b^2=A^2-X\bmod 16h.
\]
Writing \(a=1+4z\) gives \(z+2z^2=(A^2-X-1)/8-b^2\bmod 2h\).
This lifts uniquely from modulo two by the odd derivative.
Since \((wt)^2=1\bmod8\) and \(2h\mid X\), the same \(a,b\)
work for every slope and multiplier. Thus there are
exactly \(h/2\) low seeds. Write
\[
      x=a+8hH,\qquad y=b+hJ,\qquad
      C_t=(N_t-a^2-8b^2)/(16h).
\]
The next congruence, through modulus \(16h^2\) on the norm,
is precisely
\[
             aH+(b+h/2)J=C_t\bmod h .
\]
Indeed the quadratic terms after division by \(16h\) are
\(4hH^2+(h/2)J^2\), and \(J^2=J\bmod2\).

Put \(e=a^{-1}\bmod h,\ s=-(b+h/2)e\bmod h\).
The homogeneous lattice \(H=sJ\bmod h\) has basis
\((h,0),(s,1)\). Perform the Euclidean algorithm on its
first coordinates with the same row operations on the
second. Stop at the first row \((p,q)\) with \(p\le\sqrt h\).
Here \(s\) is odd, so \(p>0\) and \(q\ne0\). The preceding
row \((p',q')\) has \(p'>\sqrt h\), and opposite or zero
second-coordinate sign. Thus
\[
       p'|q|+p|q'|=h,\qquad |q|\le\lfloor\sqrt h\rfloor.
\]
The two rows still form a lattice basis. In particular
\((p,q)\) is primitive **in the lattice**. At \(h=64,s=33\)
the small row is \((2,2)\). Its coordinate reduction
\((1,1)\) violates the lattice congruence.

## One determinant class and the odd modulus

For a fixed slope the determinant
\[
 R=8py-qx=8pb-qa+8h(pJ-qH)
         =8pb-qa-8hq e C_t\bmod 8h^2
\]
occupies one residue class. Across slopes this residue
changes from \(R_1\) by
\[
              (qX/2)e\,w^2(t^2-1)\bmod 8h^2 .
\]
This treats the common odd square as an integer, including
all its repeated prime factors. At the midpoint \(h=K\),
the change vanishes because \(8\mid t^2-1\). The same
argument makes the midpoint class independent of \(w\).

For an integer representative \(R\) put \(F=8p^2+q^2\)
and \(D=px+qy\). Then
\[
 R^2+8D^2=F N_t,\qquad
 x=(8pD-qR)/F,\qquad y=(qD+pR)/F .
\]
Equivalently \(F A^2-R^2-8D^2\) must be a positive
multiple of \(FXw^2\) with quotient an odd square below
\(4n^2\). Loop over the \(n\) permitted square quotients.
For each, reject negative \(FN_t-R^2\) and test whether
\((FN_t-R^2)/8\) is an integer square. Recover both signs
of its root, using zero once. Check integral coordinates,
\(y>0\), and the original low words. The identity then
gives the exact norm. Every point generates its own
unique seed, determinant and signed dot product.
The odd congruence by itself would still require lifting
roots and testing the quotient. This procedure needs no
factorization of \(w\). It pays for the slope loop.

## Locating the split

Write \(B=\lfloor\sqrt h\rfloor\). Positivity of \(y\)
and \(p\), followed by Cauchy on the ellipse, gives
\[
       -BX\le -|q|X<R<\sqrt{8p^2+q^2}\,X\le 3BX .
\]
The replay enumerates the residue in the outer open
interval. At \(h=2^{\lceil4k/3\rceil}\),
\(4BX\le8h^2\), so **at most one determinant and two
completions per seed per slope** suffice, even on a skew
lattice. The determinant still has to pass the norm tests.

At target size \(6\mid k\), so both tested \(h\)'s are
perfect squares. The endpoints are divisible by \(h\).
Since \(p=sq\bmod h\) with \(s\) odd, the valuations of
\(p,q\) at two are equal and below \(\log_2h\). The formula
for \(R\) gives \(v_2(R)=v_2(q)\). Neither endpoint is in
the class. Hence the number of representatives is exactly
\(4BX/(8h^2)\) for each low seed and slope.

* At \(h=K\) there are \(\sqrt K\) representatives for
  each of \(K/2\) seeds. Even sharing the same list across
  all slopes leaves **\(2^{124572311}\) lines**.
* At \(h=K^{4/3}\) there is one representative for each
  of **\(2^{110730943}\) seeds** per slope. Generating
  the 8,192-slope answer visits \(2^{110730956}\)
  seed and slope combinations. This bound includes
  empty labels and precedes all parity cancellations.

The narrower common ellipse interval
\((-|q|X,\sqrt{8p^2+q^2}\,X)\) still has an exponential
cost at the midpoint, even with a different choice of
direction per seed. Indeed \(b/a\bmod h\) permutes the
odd residues. For each odd \(u\), the equation
\(a^2(1+8u^2)=A^2-X\bmod 16h\) fixes one \(a\bmod 8h\)
with the specified sign, and \(b=au\bmod h\) gives the
required low norm since the squares agree modulo \(2h\).
As \(a\) is odd, \(s=-b/a-h/2\bmod h\) also permutes them.

Take \(M=\sqrt K/4\). A nonzero direction with both
coordinates of magnitude at most \(M\) has \(q,p\ne0\).
For fixed \(q\), set \(g=(q,K)\). There are at most
\(2M/g\) possible nonzero multiples \(p\) of \(g\), each
admitting at most \(g\) residues \(s\). Summing over
both signs of \(q\) gives at most \(4M^2=K/4\) seeds.
For the other at least \(K/4\) seeds the narrower interval
has length at least \(2MX\), or \(\sqrt K/8\) periods.
Even allowing one endpoint loss gives at least
\(K^{3/2}/64=2^{124572306}\) integer line visits. This
counts explicit class scans before imposing the norm.

## Comparison and price

The earlier [signed sections](quadratic_line_fourth.md)
used a step determined by each label's vertical extent,
then two floor sums and bisection. A divisor estimate
bounded all box hits in aggregate by
\(O_\epsilon(N^{1/3+\epsilon})\) work per label including
prefixes. The new split uses one shared step at the
maximum height and a worst-case constant number of
integer square tests per prefix and slope after one
Euclidean reduction per prefix. It has the same
\(K^{4/3}\) prefix scale as the previous method at
full height. Shorter labels can use fewer prefixes in
the old adaptive choice. Large-integer arithmetic is
additional in both methods.

Even streaming one bit per low seed at 320 decimal GB/s
would take over \(2^{110730876}\) years on the larger
split. One bit per seed and slope costs over
\(2^{110730889}\) years per batch. The [radius price](quadratic_line_radius.md)
leaves 17,950–20,120 seconds per complete answer after
the modeled reserves, generation charge, deterministic
proof and independent replay. The 32-bit answer would
retain the conditional .50539735 floor in 1,024 batches
under the same unverified mean. Only recovery from a
given seed is cheap in number of classes. A useful
acquisition method still has to sum over the low seeds
implicitly or generate an occupied subset directly.

## Replay

Run [the program](quadratic_line_radius_midpoint.py)
with the [one-thread command](quadratic_line_supply.md).
The replay checked 4,352 affine congruences and 3,172
bases. Dividing the coordinates by a nontrivial gcd
broke the kernel condition 1,056 times. Only 258 bases
admitted a direction of sup norm at most
\(\lfloor\sqrt h/4\rfloor\).

Both splits recovered all 161 positive odd points on
217 labels in 16 complete batches. All word comparisons
matched, including nine nonzero words. Direct positive
enumeration and the former signed section agreed on
53 labels. That section used 2,020 prefixes, 7,028
floor sums and 701 box hits.

| Split | Seed and slope visits | Empty intervals | Lines | Square tests | Exact squares | Wrong bits with one sign |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Midpoint | 9,964 | 0 | 108,920 | 56,265 | 323 | 56 |
| Larger | 70,248 | 28,229 | 42,019 | 20,261 | 427 | 53 |

Keeping only the first line at the midpoint changed
52 bits. The larger split's empty intervals come from
the rounding of the split exponent on the miniature
inputs. With supplied low bases, the scans took .02028
and .03925 CPU seconds respectively. The complete M4
replay including generation and controls took .46 CPU
seconds, .48 wall seconds and 59,637,760 bytes peak RSS.
