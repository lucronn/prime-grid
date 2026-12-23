# A count across rational directions of the four-coordinate grid

For the [linear labels](grid_record_linear.md) let
\(p=136279841,\ P=2^p-1,\ s=59633129,\ t=(s-1)/2,\ k=3j+2\),
\(B=2^s k=4^t(2k)\) and \(N=1+BP^2\).
Use
\[
 F(x)=x_0^2+x_1^2+x_2^2+3x_3^2,\qquad
 Q(y)=y_1^2+y_2^2+3y_3^2.
\]
Write \(R(N)\) and \(r(B)\) for the signed integral representation counts
and \(a(B)\) for the ternary count with \(y_1,y_3\) of opposite parity.
The [primality criterion](grid_record_character.md) uses the **whole**
count \(R(N)\bmod P\).

A direction of denominator \(h\) is the line modulo \(P\) through a
primitive integral \(v\) with \(F(v)=h^2\). Count all solutions of
\(F(x)=N\) on these lines. The [axis count](grid_record_axis.md)
uses \(h=1\). Taking every power of two from \(1\) through
\(2^{106463262}\) gives **\(2^{212926525}+1\) distinct lines**.
Their total count at any record label is exactly
\[
               6\big[r(2k)+(2^{p-13}-4)a(2k)\big].               \tag{1}
\]
The counts for individual directions can distinguish labels tied on
the axes. The sum in (1) remains a very small part of the prime test.
At a prime \(R(N)=12BP^2\). Since \(a(2k)\le r(2k)\le36k\), the
fraction in (1) is then less than \(2^{-195912976}\).
[Replay](grid_record_diagonal.py)

## Diagonals and single slopes

For the general formulas take \(P>3\) prime, \(4\mid B\), \(B>0\),
\(B=1\bmod3\) and
\[
                            h(\sqrt N+1)<P^2.                    \tag{2}
\]
Use the symmetric bilinear product of \(F\) or \(Q\), as appropriate.
If \(x\) is on the line of \(v\), then \(hx=\pm v\bmod P\). The
norm of the difference with the appropriate sign is divisible by
\(P^2\), so \(\langle v,x\rangle=\pm h\bmod P^2\).
Cauchy–Schwarz and (2) force equality over the integers.
The same argument for two directions \(v,v'\) gives
\(\langle v,v'\rangle=\pm hh'\bmod P^2\). Since \(2hh'<P^2\)
under (2), they agree as lines only for \(v'=\pm v\).

For \(h=2\) the six directions are \(x_i=\pm x_3\bmod P\),
\(i=0,1,2\), with the other coordinates zero modulo \(P\).
For instance \(x_0-x_3=0\bmod P\) gives \(x_0+3x_3=2\epsilon\),
\(\epsilon=\pm1\). Write \(x_0-x_3=2Pz\). Then
\[
 x_0=(\epsilon+3Pz)/2,\qquad x_3=(\epsilon-Pz)/2.
\]
Here \(z\) is odd and the two other coordinates divided by \(P\)
complete \(3z^2\) to \(B\). At \(4\mid B\) the ternary solutions
with even \(z\) are all even. The six lines contribute
\(12(r(B)-r(B/4))\).

The equal-weight diagonals \(x_0=\pm x_1\bmod P\) with the other
two coordinates zero modulo \(P\) are empty at the record size.
The other sum or difference must square to two modulo \(P^2\).
For a Mersenne prime the least absolute lift is
\(2^{(p-1)/2}(P-2)\), by squaring and checking it is below \(P^2/2\).
It exceeds \(\sqrt{2N}\) here. The size check matters. At \(P=31\)
the replay finds the lines empty for \(B=4\) and occupied for \(B=16\).

More generally take active coordinates \(x,y\) of weights \(1,D\),
\(D=1,3\), in direction \((a,b)\) with \(a^2+Db^2=h^2\) and
\(\gcd(a,b)=1\). Then \(ax+Dby=\epsilon h\) and \(bx-ay\) is a
multiple of \(P\). Squaring the two forms with weights \(1,D\)
shows \(h^2\mid D((bx-ay)/P)^2\). Thus \(bx-ay=hPz\) since \(D\)
is squarefree. Inverting gives
\[
 x=(a\epsilon+DbPz)/h,\qquad y=(b\epsilon-aPz)/h .
\]
Here \(\gcd(a,h)=1\), since even a common factor three when \(D=3\)
would force \(3\mid b\) by reduction modulo nine. The line contributes
twice the number of ternary solutions of \(Q=B\) with the coordinate
of weight \(D\) used for \(z\) congruent to \(b/(aP)\bmod h\).

For an explicit four-coordinate example reflect in the plane
orthogonal to \(u=(1,1,3,1)\). The reflection
\(Tz=z-\langle u,z\rangle u/7\) takes \(e_0\) to
\((6,-1,-3,-1)/7\). On that line the first coordinate of \(Tx\)
is \(\pm1\), forcing \(Tx\) integral. The other coordinates are
multiples of \(P\). The line therefore contributes twice the count
at \(B\) with \(y_1+3y_2+3y_3=-1/P\bmod7\).

### Finite transfer for an odd denominator

To count \(Q(y)=4^t n,\ c\cdot y=d\bmod h\), normalize the
coordinates at level \(i\) by \(2^{-i}\bmod h\). The target on
normalized residues is \(2^{-t}d\). Keep the histogram of
opposite-parity inputs on \(Q=n\bmod h\) and a scalar for the total
selected. All-even descendants retain the same normalized residue.
For every opposite-parity input \((x,y,z)\), put
\(A=(x+3z)/2,\ C=\pm(x-z)/2\bmod h\).
The [ternary recurrence](grid_record_axis.md) adds the selected
outputs among \((A,y,C),(y,A,C)\) for each sign. Only \((y,A,C)\)
enters the next opposite-parity histogram. The fixed matrix is
powered to \(t\). The replay uses modulus \(1,000,000,007\).

| Label | Axis input \(r(2k)=a(2k)\) | Line \((3,4,0,0)\), \(p=61,s=3\) | Same line at record size modulo \(1,000,000,007\) |
|---:|---:|---:|---:|
| 579 | 192 | 384 | 344,373,573 |
| 803 | 192 | 392 | 272,316,301 |

The record line counts are each bounded by \(2r(B)<P\), so the
different residues also distinguish their exact counts modulo \(P\).
The record primality outcomes are open.

## Counting all directions of one denominator

Let \(C(h)\) denote their total, and let \(r_h(B)\) count ternary
solutions with \(\gcd(y_1,y_2,y_3,h)=1\). Define
\[
 C_0(h)=6h\,r_h(B)\,2^{[3\mid h]}
     \prod_{\substack{q\mid h\\q>3\ \mathrm{prime}}}
           \left(1-\frac{(\frac{-3B}{q})}{q}\right).
\]
Then with the quadratic character \(\chi_{12}\) modulo twelve,
\[
 \boxed{\displaystyle C(h)=
       \sum_{d\mid\gcd(h,N)}\chi_{12}(d)d\,C_0(h/d).}              \tag{3}
\]
Consequently the coprime case needs only small residues and the
ternary recurrence. Inclusion-exclusion for \(r_h(B)\) uses
\(r(B/d^2)\) for squarefree \(d\mid h\) with \(d^2\mid B\).
For example \(h=11\) contributes \(60r(B)\) at 579 and \(72r(B)\)
at 803. The correction in (3) depends on divisibility of the candidate.

### Changing the integral lattice

Set \(L=\mathbf Z^4\) with form \(F\). For a primitive \(v\) as above
write
\[
 M_v=\{x\in L:\langle v,x\rangle=0\bmod h\},\qquad
 L_v=M_v+\mathbf Z v/h .
\]
The linear form is onto modulo \(h\). The only possible obstruction
would have all three unit-weight coordinates divisible by three with
\(3\mid h\), which would force \(3\mid v_3\) modulo nine.
Both indices over \(M_v\) are \(h\). The new lattice is integral,
has determinant three and contains the unit \(v/h\).

Every integral lattice of determinant three in this rational
quadratic space is isometric to \(L\). To see this, successively
choose a shortest vector and project perpendicular to it. Write
\(d_i\) for the four successive squared lengths. Lifting and
subtracting a nearest multiple gives \(d_{i+1}\ge3d_i/4\), with
\(\prod_i d_i=3\). Thus \(d_1\le2\). If \(d_1=2\) then \(d_2\)
is a half-integer and the bounds give \(d_2=3/2\). Now
\(d_3\ge9/8\) is a multiple of \(1/3\) because the first three
lifted vectors have integral Gram determinant \(3d_3\).
This gives \(d_3\ge4/3\) and \(\prod_i d_i\ge4\), impossible.

Split off a unit. The residual determinant-three lattice is
rationally equivalent to \(Q\) by Witt cancellation. The
[ternary reduction](grid_record_axis.md) gives only two possibilities.
The alternative with a binary block of diagonal \(2,2\) and
off-diagonal one has a nonsingular zero modulo three and thus a
nonzero zero over \(\mathbf Q_3\). The form \(Q\) is anisotropic
there by descent modulo three and nine. Hence the complement is \(Q\).

For each oriented \(v\) there are therefore exactly 16 isometries
\(T:L\to L_v\) taking \(e_0\) to \(v/h\), from the signed
permutations preserving the ternary weights. Consider their inverse
lattices \(K=T^{-1}L\). The group \(K/(K\cap L)\) is cyclic of
order \(h\). The first coordinate of \(hT^{-1}x\) equals
\(\langle v,x\rangle\) and runs over all residues modulo \(h\).
Thus \(K\) has the form
\[
 K=M_u+\mathbf Z\widetilde u/h,\quad
 u=(1,u')\bmod h,\quad
 \widetilde u=u\bmod h,\quad F(\widetilde u)=0\bmod h^2,
\]
where \(M_u\) is the same orthogonality kernel as before.
Indeed the integral intersection is contained in \(M_u\) by
integrality of pairings, and the indices agree.

Conversely any such \(K\) is integral of determinant three. Each
of its 96 isometries \(T:K\to L\) gives \(v=hTe_0\) primitive of
norm \(h^2\). The order of \(e_0\) modulo \(K\) is \(h\), so its
image has exact denominator \(h\). Also \(TM_u=M_v\) by pairing
and equal indices, giving \(TL=L_v\). This reverses the construction.

For \(x\) on the line, \(T^{-1}x\in K\) has first coordinate
\(\epsilon=\pm1\) by (2). An integral first coordinate forces
membership in \(M_u\). Reduction modulo \(P\) gives
\(T^{-1}x=(\epsilon,Py)\). Conversely each \(y\) of norm \(B\)
with \(\langle u',y\rangle=-\epsilon/P\bmod h\) yields one such
point. Negating \(y\) balances the two signs. Each line has two
orientations. The factor per lattice \(K\) is therefore
\(96\cdot2/(16\cdot2)=6\) times the count at \(\epsilon=1\).

### Local counts

For each \(u\) the lifts \(\widetilde u=u+hz\) must satisfy
\(2\langle u,z\rangle=-F(u)/h\bmod h\). Lifts define the same
lattice precisely when their \(z\)'s differ by a vector in \(M_u\).
At odd primes there is one choice when \(F(u)=0\bmod h\) locally.
At \(2^e\parallel h\) there are two choices and one needs
\(F(u)=0\bmod 2^{e+1}\).

Fix a ternary \(y\) and count \(u'\) with the plane condition.
A prime \(q\mid h\) dividing every entry of \(y\) prevents a
solution. Otherwise the local counts multiply as follows.

* At two the norm forces \(u_1,u_2\) even and \(u_3\) odd.
  The primitive \(y\) has \(y_3\) and exactly one of \(y_1,y_2\)
  odd. At modulus two there is one choice of \(u'\). At modulus
  four the first two entries must be zero and two in either order
  and the plane fixes the last. Each subsequent lift has two
  choices since the norm condition one bit higher and the plane
  give independent binary equations. Including the two lattices
  gives \(2^e\). With the plane omitted, there are \(4^{e-1}\)
  choices of \(u'\) before counting the two lattices.
* At three \(u_1,u_2\) are units and exactly one of \(y_1,y_2\)
  is a unit. The plane leaves six choices modulo three, and the
  two independent gradients give \(6\cdot3^{e-1}\) at \(3^e\).
* At \(q>3\) dividing \(B\), a primitive \(y\) is isotropic
  modulo \(q\). After imposing the plane, translation along \(y\)
  varies the norm linearly with nonzero slope. There are \(q\)
  choices and independent gradients give \(q^e\) at \(q^e\).
* At \(q>3\) prime to \(B\), split \(u'\) into its component
  \(-y/(PB)\) and a vector perpendicular to \(y\).
  The binary form on the perpendicular plane has determinant
  \(3/B\) up to squares. Its target is \(-N/(P^2B)\).
  For a unit target the number is
  \((q-\chi)q^{e-1}\), where \(\chi=(\frac{-3B}{q})\), by
  the split product or the nonsplit quadratic-field norm modulo
  \(q\), followed by nonsingular lifting.

These are exactly the factors of \(C_0\). If \(q\mid N\) then
\(\chi=(\frac3q)=\chi_{12}(q)\). Put
\(m=\min(e,v_q(N))\). In the split case count products by
the valuation of their first factor. The answer is
\((m+1)(q-1)q^{e-1}\) for \(m<e\) and
\(e(q-1)q^{e-1}+q^e\) for \(m=e\).
In the nonsplit case each common power of \(q\) contributes two
to the valuation of the norm. The count is zero for odd \(m<e\),
\((q+1)q^{e-1}\) for even \(m<e\), and
\(q^{2\lfloor e/2\rfloor}\) for \(m=e\).
In both cases this equals
\[
 \sum_{i=0}^m(\chi q)^i f(e-i),\qquad
 f(0)=1,\quad f(j)=(q-\chi)q^{j-1}\quad(j>0).
\]
The Chinese remainder theorem now gives (3).

### Powers of two

At \(h=2^i,\ i\ge1\) there are \(3\cdot2\cdot4^{i-1}\) lines
by the lattice count with the plane omitted. The contribution
is \(6\cdot2^i(r(B)-r(B/4))\). Adding the three axes and summing
through \(i=e\) gives \(2\cdot4^e+1\) lines with count \(6r(4^eB)\)
by the ternary recurrence. At \(e=p-t-15\),
\(2^{2e}B=2^{2p-29}k<(3/8)2^{2p}\), ensuring (2) uniformly.
The recurrence gives (1).

## Direct checks

The replay enumerates all signed quaternary points and normalizes
their projective directions independently of the formulas.

| \(P\) | \(B\) | Largest \(h\) | Distinct directions | Points covered | Total points |
|---:|---:|---:|---:|---:|---:|
| 31 | 4 | 15 | 3,069 | 7,536 | 36,960 |
| 31 | 16 | 7 | 327 | 4,920 | 184,512 |
| 43 | 4 | 21 | 7,935 | 20,304 | 95,424 |
| 43 | 28 | 8 | 423 | 9,312 | 648,000 |

At \(P=31,B=4\), five divides \(N\). At \(h=5,10,15\) the
uncorrected counts \(432,576,2592\) become \(72,96,432\).
At \(P=43,B=4\), thirteen divides \(N\) and the count at
\(h=13\) rises from \(864\) to \(1800\).
The replay also enumerates the local plane modulo 25 and 169
with \(v_q(N)=1\) and \(v_q(N)\ge2\), and checks transfer counts
against literal ternary enumeration for all targets through four
iterations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_diagonal.py
~~~
