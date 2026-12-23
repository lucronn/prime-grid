# One direction scan for a full dyadic residue of labels

Take \(X=2^{332192840},\ s=110730948,\ S=2^s,\ B=2^{s/2}\).
Thus \(B^2=S,\ X=S^3/16\). Fix \(Z_0=7\bmod8\) in
\([0,4S^2)\). The following exact tally covers **all**
\[
 0<Z=Z_0+4S^2 h<X,\qquad 0\le h<S/64 .
\]
For each positive representation \(Z=4x^2+3y^2\) emit its
index \(h\) exactly once. Increment its count or toggle its
bit. The signs here are positive throughout. No assumption
on prime density or independence enters the count.

## Unique assignment to a short direction

Both \(x,y\) are odd. The lattice
\(\Lambda=\{(\alpha,\beta):x\alpha+3y\beta=0\bmod S\}\)
has determinant \(S\). Among the \((B+1)^2\) points of
\([0,B]^2\) two have the same residue. Their difference is
nonzero, and neither component can vanish since the two
coefficients are odd and \(B<S\). Orient the difference
with first component positive. Use the lexicographically
least vector of \(\Lambda\) in
\[
                      0<\alpha\le B,\qquad |\beta|\le B .
\]
It is primitive in the lattice. Any common odd factor could
be removed, so write it as \(g(a,b)\), with
\[
 g=2^j,\quad 0\le j\le s/2,\quad T=S/g,\quad M=B/g,\quad
 1\le a\le M,\quad 0<|b|\le M,\quad (a,b)=1 .
\]
The congruence modulo \(T\) forces \(a,b\) both odd. Put
\[
 A=a^2+12b^2,\quad L=ax+3by=T\ell,\quad d=4bx-ay .
\]
If \(j>0\), require \(\ell\) odd, since otherwise half the
direction is in the lattice. Conversely these conditions give
primitivity since every possible common prime divisor is two.

To check the canonical choice after reconstructing a point,
each independent rival has determinant \(kS\) with the
current vector, where \(k=\pm1,\pm2\) by the box bound.
For each \(k\) solve \(a\beta'-b\alpha'=kT\) by Bézout.
The solutions differ by \(t(a,b)\). At one solution the
linear form \(x\alpha'+3y\beta'\) is divisible by \(T\)
by the determinant equation and odd \(a\). After division
by \(T\), requiring lattice membership fixes \(t\bmod g\)
since its coefficient is \(\ell\). At \(g=1\) the condition
is automatic. Intersect the resulting progression with the
box and the lexicographic inequality by integer endpoints.
Collinear rivals are positive integer multiples of the
primitive lattice vector. This test handles ties at the
boundary without enumerating a new direction list.

## Projection and the remaining carry

For each direction the identity and its inverse are
\[
 AZ=4T^2\ell^2+3d^2,\qquad
 x=\frac{aT\ell+3bd}{A},\qquad
 y=\frac{4bT\ell-ad}{A}.
\]
First compute the two projected classes of
\[
          3d^2=AZ_0\bmod 4T^2,\qquad |d|<\sqrt{AX/3}.
\]
Indeed \(AZ_0/3=1\bmod8\) since \(A=5\bmod8\).
The four square roots reduce to two opposite classes modulo
\(2T^2\). Intersect with \(d<0\) for \(b<0\), and with
\(-a\sqrt{X/3}<d<2b\sqrt X\) for \(b>0\).
All bounds can be rounded with integer squares.

For each retained \(d\) compute the exact integer
\(c=(AZ_0-3d^2)/(4T^2)\). The two remaining tests are
\[
      \ell=\frac{ad}{4bT}\pmod A,\qquad
      \ell^2=c\pmod{g^2},\qquad
      |\ell|<\frac{\sqrt{AX}}{2T}.
\]
The first uses \((4bT,A)=1\) and makes both inverse
coordinates integral, as is seen by multiplying the first
numerator by \(4b\). The second follows from
\(\ell^2=c+A g^2 h\). Conversely the constructed integral
coordinates satisfy \(AZ=4T^2\ell^2+3d^2\), so
\(A\mid \ell^2-c\) and \((A,g)=1\) ensure that \(h\)
is integral. Check positivity, the norm range and the
canonical direction before emitting it.

At \(g=1\) there is only the class modulo \(A\).
At \(g=2\) the odd square test gives one class modulo two
if \(c=1\bmod4\), and none otherwise. For \(g\ge4\) it
gives two opposite classes modulo \(g^2/2\) if
\(c=1\bmod8\), and none otherwise. Combine with the first
condition by CRT. These are all the required lifts,
including nonzero dyadic content of the original vector.

## Explicit work for a packed answer

Count the odd pairs before testing their gcd. If \(M\)
is even there are \(M^2/2\), with \(2u\) at each odd
\(u=\max(a,|b|)\le M\), equally split between signs of
\(b\). At \(M=1\) there are two. Summing over \(j\) gives
\((2S+4)/3\) direction trials. For even \(M\) we will use
\[
       \sum M/u=M^2,\qquad \sum u/M=(M^2-1)/3 .
\]

At \(g=1\), \(|d|<\sqrt{13/3}\,S^2/4<S^2\).
There are at most two projections for positive \(b\)
and one for negative \(b\), since the classes are opposite
modulo \(2S^2\). Per projection the bound on \(\ell\)
allows at most \(1+M/(8u)\) values for \(b>0\), since
\(L>0\), and \(1+M/(4u)\) for \(b<0\). This gives at most
\(3S/4\) projections and \(S\) candidate reconstructions.

For \(g\ge2\) the projection interval has length at most
\((2+1/\sqrt3)u\sqrt X\) for positive \(b\), and at most
\(\sqrt{13/3}\,u\sqrt X\) for negative \(b\). The two
classes thus give at most \(2+2gu/(3M)\) projections.
Let \(c_g=1\) at \(g=2\) and 2 thereafter. For each
projection the step \(Ag^2/2\) and the bound
\(\sqrt A\ge u\) give at most \(c_g+M/(2u)\) values of
\(\ell\) for positive \(b\) and \(c_g+M/u\) for negative
\(b\). Summing the two signs, each even-\(M\) level costs
at most
\[
 \begin{aligned}
  &M^2(1+2g/9) &&\text{projections},\\
  &M^2\left(c_g+\tfrac32+
                  (2c_g/9+\tfrac14)g\right)
                         &&\text{reconstructions}.
 \end{aligned}
\]
For \(M=1\) there are at most \(4+4B/3\) projections and
at most two reconstructions per projection since \(A=13\).
Using \(\sum_{j\ge1}4^{-j}=1/3,\ \sum_{j\ge1}2^{-j}=1\),
and keeping the smaller \(c_2\), the complete bounds are
\[
 \#d\le 47S/36+4+4B/3,\qquad
 \#(d,\ell)\le 5S/2+8+8B/3 .
\]
This charges even the reconstructions rejected by the final
sign, label and canonical tests. Each trial uses a bounded
number of gcds, inverses, dyadic roots, divisions and large
integer operations on \(O(\log X)\) bits. The wheel predicate
and any output update must also be charged for the retained
labels. With direct access to a packed bitmap, the total is
\(O(S\,\mathrm{polylog}\,X)\) bit work and \(S/64\) output
bits for the full unfiltered parity vector.

### Anonymous intervals

On one CRT progression the step of the coordinates is
\((a,4b)T\) at \(g=1\) and \((a,4b)Tg^2/2\) otherwise.
Both are multiples of \(S\) in each component. Therefore
the entire lattice \(\Lambda\) and the canonical decision
are constant along the progression. Positivity gives linear
intervals and a norm threshold gives a quadratic sublevel
interval. Integer endpoints and two threshold counts give
the exact total for any interval of \(h\), with a single
canonical check per nonempty progression. This removes
individual output updates for anonymous counts and needs
only polynomial space in \(\log X\). The direction and
projection loops still have order \(S\) as implemented.
The [grouped root tally](quadratic_line_radius_strip_singular_root_tally.md)
also attains the cube-root exponent by a different low-word
partition. Neither argument sums across all those partitions
in sublinear time. For a sparse wheel selection, streaming
the bounded reconstructions avoids expanding a separate
set of roots at every odd prime.

## Which original labels share the scan?

Use the [two-band wheel](prime_scalar_bands.md) at its
original slope \(\sigma=m\Delta-t\), \(m=2^wW,\ w=111070072\),
and write \(\delta=\sigma/2^w\). The label of slot \(i\)
and raw anchor \(a_0\) is \(A_0+i\sigma+ma_0\), with
\(0\le i<l=2^{21}-1,\ 0\le a_0<K=2^{166096820}\).
Choose any \(Z_0\equiv A_0\pmod{2^w}\) in the batch range.
Put
\[
 R=\frac{4S^2}{2^w}=2^{110391826},\qquad
 C=\frac{Z_0-A_0}{2^w}\bmod R .
\]
At **each** slot the scan contains exactly
\[
 a_0=W^{-1}(C-i\delta)\bmod R,\qquad K/R=2^{55704994}
\]
raw anchors. The [guard product](prime_shared_inverse.md)
has 52,002,530 bits and is odd. A step of \(R\) therefore
visits every guard residue over a period. The passing
fraction differs from the complete-period fraction by at
most \(2^{52002530-55704994}\), leaving more than .803.
The original per-slot prime supply bound for all anchors
does not give such a bound on this restricted progression.

For a fixed anchor the slot period in the batch is
\(R/\gcd(R,\delta)\). All slots share it precisely when
\(4S^2\mid\sigma\). This fixes one residue of \(\Delta\)
modulo \(R\) since \(W\) is odd. In the step-seven law
there are \(2^{166096785}\) allowed slopes, of which
\(2^{55704959}\) meet this condition. Restricting to them
changes the common-slope law in the discovery model.

For a reconstructed label with \(Z\ge A_0\), extract
\(i=\lfloor(Z-A_0)/\sigma\rfloor\) since \(m(K-1)<\sigma\).
Check its range, exact divisibility of the remainder by
\(m\), the anchor range and both guard tests. This needs
one slot lookup per label, with no scan through \(l\).
A full raw slot and anchor bitmap has \(l\,2^{55704994}\)
bits. Even giving credit for every raw label in it, the
\(S/2\) odd-pair trials at \(g=1\) alone exceed
\(2^{55025932}\) per original label. This batch amortizes
the scans over a very large set while leaving the physical
cost prohibitive.
