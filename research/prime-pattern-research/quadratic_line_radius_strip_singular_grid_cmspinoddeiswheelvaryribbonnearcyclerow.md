# A fixed coordinate across the full dyadic cube

## Protocol · 2026-12-19

Use the [dyadic circle](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) with common
dyadic step \(S=2^{d+1}\) and the exact small
remainders of the sampled offsets. Given a single
positive odd coordinate of \(4x^2+3y^2\), test
whether the other coordinate and the exact tag
can be recovered for **all** cube slots with
cost polynomial in the bit lengths. Count the
low root, the search among its signed lifts, the
high congruence, recovery of the subset and the
primitive check.

Normalize the sign of the unknown odd coordinate
so it has one class modulo the largest shared
power guaranteed by the norm congruence. The
individual scaled residues are small after
division by \(S\). Use two floor sums for the
low-lift count, test that the accepted pairs
lie on one line, and solve the remaining binary
quadratic along it. Predict at most two possible
partners in either orientation, before checking
membership in the subset sums. Reject on any
wrong partner or tag.

For reduced heights use \(k=d+g\) with small
\(g\), the wheel 3, bounded primes in the offset
denominators and a binary modulus long enough
to meet the proved small-box inequalities. Use
supplied coordinates from independently generated
norm points and negative cases. Also compare all
finite low lifts directly, including the cases
where a root is singular, the low line is empty
and the number of candidates before the final
quadratic exceeds two. Check repeated and boundary
residues in the quadratic solver by brute force.
Price the unresolved number of initial coordinates
and the cost of evaluating one with this method.

## Short arithmetic refinement before the first run

Use \(T=2^t\) signed low-root lifts, low modulus
\(H\), maximum offset \(D_{\max}\) and linear
congruence \(D=-a-bj\bmod H\) for \(0\le j<T\).
Take \(R=2^{2t+5}\) and require \(R D_{\max}<H\).
Round \(a/H,b/H\) down to multiples of \(1/R\).
Every valid pair must hit residues 0 through \(T\)
at precision \(R\). Test if this short filter,
followed by exact affine clipping of one line,
permits all binary searches to avoid the large
modulus. Compare against direct low hits for
each coordinate and a separate panel of affine
examples. Charge the precision to obtain the
coefficients as well as the search cost.

## Both orientations on the full cube

Use the [dyadic construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
The complete mask enters through small offsets
\(D_e=u_e/S\), satisfying
\[
 P(4x^2+3y^2-A)/S+D_e=0\bmod M/S,\qquad
 0\le D_e\le D_*<48WP<2^{4068}.                              \tag{1}
\]
The division by \(S\) requires the common norm
congruence first. At a possible hit recover the
subset by checking the residue of \(S D_e\)
modulo each \(r_j\). It is nonzero exactly when
bit \(j\) is set. Verify the full offset by adding
the corresponding individual offsets. This last
step is needed for arbitrary proposed hits.

Suppose one positive odd coordinate is supplied.
Let the unknown signed coordinate be \(z\) of
coefficient \(c=3\) or 4, and let the known term
be \(F\). Use \(|z|<2^k\) for the first case and
\(|z|<2^{k-1}\) for the second. With
\(b=\nu_2(c)\), the first test fixes
\[
     z^2=(A-F)2^{-b}(c/2^b)^{-1}\bmod 2^{d+1-b}.
\]
Here the first division is exact and the remaining
inverse is an odd modular unit. Reject failed
divisibility or a residue other than one modulo
eight. At this precision the four roots of an
odd square are the two signs of one root and their
translates by \(J=2^{d-b}\). Choose one sign
modulo \(J\), retaining both signs of integer \(z\)
in the stated interval. This represents each
positive candidate exactly once. With \(z_0\)
the first integer in the interval in that class
the lifts are \(z=z_0+Jj,\ 0\le j<T=2^t\).

Set
\[
 a=P(F+cz_0^2-A)/S,\quad b_1=2Pcz_0J/S,\quad
 c_1=PcJ^2/S,\quad H_0=2^{\nu_2(c_1)} .
\]
Then \(b_1\) is odd and (1) becomes
\[
           a+b_1j+c_1j^2+D_e=0\bmod M/S .                   \tag{2}
\]

| Unknown | \(t\) | \(\log_2 H_0\) | \(\log_2(M/(S H_0))\) |
|---|---:|---:|---:|
| \(y\), coefficient 3 | 2,048 | \(d-1\) | 4,097 |
| \(x\), coefficient 4 | 2,049 | \(d-3\) | 4,099 |

In either case \(M/(S H_0)=2T^2\). The small
offset range and this final precision are both
important. Simply listing all \(T\) lifts would
already be infeasible.

## Short filter, exact line and at most two candidates

For now allow every integer \(0\le D\le D_*\).
Modulo \(H_0\) we seek \(D=-a-b_1j\). Set
\(R=32T^2\), so \(R D_*<H_0\), and write
\[
 R a=H_0 a'+r_a,\qquad R b_1=H_0 b'+r_b,\qquad
             0\le r_a,r_b<H_0 .
\]
Every hit satisfies
\[
   z'=(-a'-b'j)\bmod R
        =\frac{RD+r_a+r_bj}{H_0}\in[0,T].                   \tag{3}
\]
In fact the right side is a nonnegative integer
less than \(j+2\). Count hits of this short test
up to an exclusive endpoint \(s\) by
\[
  \sum_{j<s}\left(
  \left\lfloor\frac{-a'-b'j}{R}\right\rfloor
  -\left\lfloor\frac{-a'-b'j-T-1}{R}\right\rfloor\right).
\]
Reduce \(a',b'\) modulo \(R\) before the Euclidean
floor sums. Binary search for the first two hits
and take the total at \(T\). All searches then
operate on at most 4,104-bit input residues with
short extra product bits.

Any three short hits \((j,z')\) have a signed
area determinant divisible by \(R\), of magnitude
at most \(2T^2<R\). Thus all hits lie on one
line. The intersection of its integer congruence
lattice with the rectangle is one consecutive
arithmetic progression. The first two hits
determine its step. For each hit
\[
                     D=(H_0 z'-r_a-r_bj)/R
\]
is integral and congruent to the required
residue modulo \(H_0\). It lies strictly between
\(-H_0/2\) and \(H_0/2\) by the box dimensions.
Hence the **exact** remaining restriction is
\(0\le D\le D_*\). This clips an affine function
of the progression index, requiring the long
remainders only for its initial value and slope.
Empty and singleton cases are direct.

For a clipped progression \((j_0,D_0)+i(v,w)\)
of length at least two, substitute in (2) and
divide by \(H_0\) to obtain
\[
      f(i)=A_2 i^2+B_2 i+C_2=0\bmod 2T^2,
 \qquad
 \begin{cases}
 A_2=c_1v^2/H_0,\\
 B_2=((b_1+2c_1j_0)v+w)/H_0,\\
 C_2=(a+b_1j_0+c_1j_0^2+D_0)/H_0 .
 \end{cases}
\]
All three divisions are exact. If \(v\) is even,
\(w\) must be even. Were \(B_2\) even as well,
the integral midpoint between consecutive clipped
hits would satisfy the same low congruence and
box. This is impossible. Hence \(A_2\) is even
and \(B_2\) odd in this case, with at most one
root. If \(v\) is odd then \(A_2\) is odd.
Two distinct roots \(i,j\) in \([0,T)\) force
\(A_2(i+j)+B_2=0\bmod 2^{t+2}\) by subtraction.
Three roots would give two distinct indices equal
modulo \(2^{t+2}\), impossible.

When \(B_2\) is odd, lift the at most two simple
roots bitwise. Otherwise complete the square:
\[
        (A_2i+B_2/2)^2=(B_2/2)^2-A_2C_2\bmod2^{2t+1}.
\]
At zero right side require divisibility of the
left base by \(2^{t+1}\). At a nonzero square
of valuation \(2s\), divide by \(2^{2s}\)
and lift at most four odd roots modulo
\(2^{2t+1-2s}\). Each yields a class for the
base modulo \(2^{2t+1-s}>T\). An odd valuation
has no solution. Intersect with the actual index
range and verify each candidate. This proves
**at most two partners**, even before enforcing
the subset. At the end take \(|z|\), test the
original norm, recover its tag by (1) and apply
the gcd if using primitive parity.

## Almost surely a matching, before parity cancellation

A prime-researcher supplied the following stronger
conclusion about the uniform anchor alone. Fix the
entire grid. Two distinct positive representations
of one label cannot share a coordinate. For two
labels at different slots sharing the other
coordinate, choose signs of \(z_1,z_2\) as above,
and order so \(z_2-z_1=Jh,\ 1\le h<T\).
Then \(cJh(z_2+z_1)\) equals the difference of
the two fixed label offsets. This determines the
two signed coordinates once \(h\) and the label
order are fixed. Equivalently fix the label order
and choose the common sign so the difference is
positive. The shared coordinate has at most the
other orientation's \(T\) possibilities modulo
its shared square condition in range. It fixes
the anchor exactly. The two \(T\)'s multiply to
\(2^{4097}\), hence a union over both orientations
and unordered slot pairs costs fewer than
\(2^{4145}\) exceptional anchors. With \(K=2^{k+449}\)
the chance of **any repeated coordinate** is below
\(2^{3696-k}\). This is independent of GRH.

Even for every integer offset in (2), two signed
partners sharing the same row require
\[
  P(c/2^b)h\,(z_2+z_1)/2=D_1-D_2\bmod M/S .
\]
Since \(\nu_2(h)\le2048\), the remaining modulus
for the midpoint is at least \(2^{k+1}\), giving
at most one midpoint in its open interval. The
same counting argument uses at most
\(2\cdot 2^{4097}(D_*+1)^2\le 2^{12234}\)
bad anchors. The congruence fixes the anchor
modulo \(M/S\) because \(PW\) is odd and \(K<M/S\).
This wider statement applies to the graph of all
high-equality hits before checking subset membership.

## Price of obtaining the first coordinate

Each row still takes a large square, the extraction
of a root at roughly \(d\) bits, its exact square
and the scaled coefficients in (2)–(3). The long
unit root can use precision doubling. For example
at precision \(h\) with \(z^2=v\bmod 2^h\), \(z\)
odd, \(h\ge3\), the update \(z+(v-z^2)/(2z)\)
using the modular inverse of \(z\) after the
integer half gives precision \(2h-2\). The replay
uses bit lifting at small sizes. The two prefix
searches require \(O(t)\) short floor sums, each
with \(O(t)\) Euclidean divisions. Exact clipping
and one high quadratic follow. At most two full
verifications, subset recoveries and gcd checks
are required. The replay's full low scan and
literal list of subsets serve as independent
oracles only.

There are \(2^{k-2}\) possible positive odd
\(x<2^{k-1}\). Even without assuming prime density,
a supplied coordinate fixed independently of the
anchor can occur on at most \(2^{24+2049}\)
anchors, by the signed lifts and the slot count.
Thus a list of \(L_0\) coordinates chosen from
the grid and **any** \(b_0\) bits of anchor advice
has probability at most
\[
           L_0\,2^{b_0+1624-k}
\]
of meeting any point. Union over the possible
advice strings, without assuming any uniformity
inside them. Randomness independent of the anchor
can be fixed first. The bound charges a fixed
list before any further inspection of the anchor.
An index derived from all the anchor bits remains
a possible way forward.

## Controls and scope

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow.py) checked 3,808
quadratic boxes, 56 with two roots, and 480
affine boxes including 185 empty. The latter
had 12,073 short hits and 3,127 exact hits.
At \((d,k-d)=(45,4),(51,6)\) the first run
used wheel 105 to exercise long low lines. The
replay added the specified wheel three. The
two wheel controls use the same seeds. In total
1,824 coordinate probes gave 608 joins and 28
gcd rejections. The larger wheel had 96 lines
with more than two low hits and 27 extra high
hits rejected by the subset or range comparison.
Every final answer matched direct integer
enumeration. Timings and the discovery estimate
are recorded in the ledger. The row calculation
has no measured acquisition rate on physical
inputs.
