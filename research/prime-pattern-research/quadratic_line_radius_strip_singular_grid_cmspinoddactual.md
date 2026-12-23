# Residue theta evaluation of the supplied prime

## Protocol · 2026-12-19

Determine the [normalized neighbor operator](quadratic_line_radius_strip_singular_grid_cmspinoddskip.md)
for the supplied prime \(p=1048589\) on antipodally even
functions of each full local shell at \(q=7,17\). Seek the
exact first annihilator of its strike indicator, whether any
power kills that indicator, and the discrepancy counts at
\(2^{20}\) and 1,150,000. Keep the prime walk and the local
normalization independent of the small-shell parity controls.

Use quaternions \(i^2=-2,\ j^2=-5,\ ij=-ji\) of the form
\(A+Cj+(bi+dij)/2,\ b=d\bmod2\). Predict exactly \(p+1\)
projective elements of norm \(p\), each giving a neighbor by
conjugation on \(5wi+2zj+xij\) after precomposition by
conjugation by \(j\) to the power \(C+(b+d)/2\bmod2\).
Check the norm count by a level-20 weight-two identity.
Obtain residues by pairing compressed binary theta polynomials
modulo \(8q\), without an individual list of the large prime's
neighbors. Test the parity of that list independently modulo
two against an exact total count modulo four.

Compare the complete local operators to the existing ternary
neighbor construction at \(p=3,11,13,19\), then \(23,29,31\),
for both local primes. Check scaling and try dropping the
precomposition. Verify the supplied prime by small trial
division and test both recurrence evaluations and annihilator
minimality. Reject a formula on any discrepancy. Use one
low-priority core. No production center, prime search or sieve.

## Joint protocol · after the separate local results

For the joint operator compute row one in the lattice ordering
of [the product space](quadratic_line_radius_strip_singular_grid_cmspinoddjoint.py).
Use the two physical inputs \((1,4,1)\) and \((9,2,5)\) modulo
7 and 17 respectively. Keep the same quaternion and normalization,
but derive the necessary binary sectors at fixed norm directly and
write an independent implementation of the pair series at modulus
119. Stream parity contributions into that row. Reject on a single
discrepancy in the row for the previous seven small primes,
or in either marginal at the supplied prime. Verify the order
calculation for the strike at seventeen and compute both full
local minimal polynomials separately. Use a temporary binary and
limit its tables to the range through the supplied prime.

## A four-square model for the normalized neighbors

Let \(p\) be an odd prime other than five. Put \(k=ij\) with
\(i^2=-2,\ j^2=-5,\ ij=-ji\). Use
\[
  g=A+Cj+(bi+dk)/2,\qquad b=d\bmod2,\qquad
  N(g)=A^2+5C^2+(b^2+5d^2)/2 .
\]
There are exactly \(2(p+1)\) such integral tuples of norm \(p\).
Indeed \(b=2u+d\) gives the even Gram matrix
\(\operatorname{diag}(2,10)\oplus\left(\begin{smallmatrix}4&2\\2&6\end{smallmatrix}\right)\)
with determinant 400 and level 20. The standard even-lattice
theta transformation gives weight two, trivial character on
\(\Gamma_0(20)\). For \(t=e^{2\pi i\tau}\) put
\[
 E(\tau)=\frac{5E_2(5\tau)-E_2(\tau)}{24}
   =\frac16+\sum_{n\ge1}(\sigma(n)-5\sigma(n/5))t^n,
\]
where \(\sigma\) vanishes at nonintegers. The weight-two form
\(2E(\tau)-4E(2\tau)+8E(4\tau)\) agrees with the lattice theta
series in coefficients zero through six, namely
\(1,2,2,8,10,2,8\). The index is 36, so Sturm's bound is six.
The coefficient at \(p\) proves the count.

Identify the physical vector \((z,x,w)\) with
\(5wi+2zj+xk\), whose norm is ten times the physical norm.
Conjugation with numerator \(g v\bar g\) gives the matrix
\[
M=\begin{pmatrix}
 A^2+5C^2-(b^2+5d^2)/2 &5Cd-Ab &5(bC+Ad)\\
 10Cd+2Ab&A^2-5C^2+(-b^2+5d^2)/2 &5bd-10AC\\
 2bC-2Ad&bd+2AC&A^2-5C^2+(b^2-5d^2)/2
\end{pmatrix}.
\]
Write \(J=\operatorname{diag}(1,-1,-1)\) for conjugation by
\(j\). On antipodally even functions use the normalized matrix
\[
                  MJ^\delta/p,\qquad
       \delta=C+(b+d)/2\bmod2.                                  \tag{1}
\]
The scalar division is in the local field of residues at the
strike prime. Each pair \(\{g,-g\}\) contributes once.

To prove (1), use the [lattice and normalization](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md)
with \(e_1=(1,1,1),e_2=(2,0,0),e_3=(1,-3,1)\).
Since \(A+C+b=1\bmod2\), \(M\) preserves the common parity
of \(z,x,w\). In the difference \(x'-w'\) the \(z\)
coefficient is \(2(C(5d-b)+A(b+d))\) and the sum of the
other coefficients is \(-b^2+5d^2+4bd-12AC\), both zero
modulo four. Thus the matrix preserves the lattice. It fixes
\(e_2\bmod 2L\) since the third lattice coordinate of \(Me_2\)
is \(C(b-5d)-A(b+d)\), even, the first even and the second odd.
In the permutation action on the three root axes the stabilizer
of \(e_2\) consists of the identity and \(J\bmod 2L\). On
\(Me_1\) one has
\[
 x'-z'\equiv (C+d-A)(b+d)+2C(A+C-b)
          \equiv b+d+2C\pmod4.
\]
This distinguishes the two possibilities and proves the stated
precomposition. A final global sign and the sign in
\(\widehat p\) disappear on the antipodal quotient.

For exhaustion, if \(MJ^\delta L\subset pL\), the divided
matrix is a lattice automorphism trivial modulo \(2L\), hence
\(\pm I\). The determinant is positive, so conjugation by
\(g j^\delta\) would be trivial on all pure quaternions. That
element would be rational scalar of norm \(p5^\delta\), impossible.
The image modulo \(p\) is therefore a nonzero totally isotropic
subspace, a line. Its lift and the norm force the image inside
the corresponding neighbor lattice, with equality by determinant.
If two normalized maps agree up to sign, their positive determinants
force the plus sign. The corresponding \(g j^\delta\) differ by
a rational scalar. Their norms force equal \(\delta\) and scalar
\(\pm1\). The \(p+1\) pairs therefore give every neighbor once.

## The separate strike operators

At \(q=7,17\) form four unary theta families by coordinate
residue modulo \(4q\) and respective weights \(2,10,1,5\).
Each weighted square then has fixed residue modulo \(8q\).
Group the first two series into a binary product, putting the
coefficient of \(n=2A^2+10C^2\) at bit
\(\lfloor n/(8q)\rfloor\). Group the other two in reverse at
\(\lfloor(2p-b^2-5d^2)/(8q)\rfloor\), omitting negatives.
For matching residues the parity of the bitwise intersection
counts solutions. Quotient by sign using the lexicographically
smaller tuple modulo \(q\), legitimate since \(p\ne q\).
Combine equal tuples and \(\delta\) by XOR and apply (1) on
the shell \(2z^2+x^2+5w^2=2\bmod q\) modulo antipodes.
Independently every norm-\(p\) tuple has at least two nonzero
coordinates, so its coordinate sign orbit has size divisible by
four. The count after quotienting by global sign must be even.

Trial division verifies \(p=1,048,589\). Here \(f=[2-x^2\ne0]\).
The table uses the [power recurrence and packing convention](quadratic_line_radius_strip_singular_grid_cmspinoddskip.md).
Each pair counts the points of the full shell where the unstruck
answer differs from \(f\), then where the supplied-prime-struck
answer is nonzero. The full polynomial is the least common
multiple over all antipodal point indicators.

| \(q\) | Shell | Odd tuple classes | Polynomial on \(f\) | Full polynomial | \(a=2^{20}\) | \(a=1150000\) |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 56 | 116 | 4 | 8 | 0, 0 | 0, 0 |
| 17 | 272 | 1,822 | 1baa0 | 2cfe0 | 120, 132 | 132, 132 |

The polynomial on \(f\) at seventeen factors as
\[
  z^5(z+1)^2(z^3+z+1)(z^6+z^5+z^2+z+1).
\]
The full polynomial has one extra \(z+1\). The three nonzero
factors are irreducible by trial division. Their roots \(z\)
give \(t+t^{-1}=z\) with multiplicative orders \(3,9,65\)
respectively. Verification reduces \(U_n,U_{n+1}\) modulo
each factor at the indicated order and \(U_{n/r}\) for each
prime divisor \(r\), with \(U_0=0,U_1=1,U_{j+1}=zU_j+U_{j-1}\).
Indeed \(zU_n=t^n+t^{-n}\) detects exactly \(t^n=1\).

Consequently the supplied-prime strike vanishes on **both
separate full spaces** exactly when \(4680\mid a\). The odd
part \(585=\operatorname{lcm}(3,9,65)\) is necessary and
\(8\mid a\) follows from the order at zero, \(2^{v_2(a)}\).
At each nonzero root the multiplicity in \(t^a+t^{-a}\) is
\(2^{1+v_2(a)}\), since the substitution is unramified there.
For simultaneous unstruck identity also require \(9360\mid a\),
by the order \(2^{v_2(a)-1}\) at zero and multiplicity
\(2^{v_2(a)}\) at each nonzero root when \(4680\mid a\).
The same conditions hold for the pair of separate strike
indicators. For example \(599040=585\cdot2^{10}\) passes both.
These conditions concern the two individual operators. The
product mask synchronizes the choices of \(g\).

## One synchronized product row

The [C implementation](quadratic_line_radius_strip_singular_grid_cmspinoddactual.c)
uses a different decomposition. Set \(h=[p=3\bmod4]\).
If \(b,d\) are even, \(A,C\) have opposite parity.
Reducing the norm modulo four shows
\((b-d)/2=h\bmod2\) and \(\delta=C+h\bmod2\).
If \(b,d\) are odd then \((b^2+5d^2)/2=3\bmod4\).
Both \(A,C\) have parity \(1-h\), and
\(\delta=h+(b-d)/2\bmod2\). Thus three left sectors suffice
(parities \(01,10,(1-h)(1-h)\)) and three right sectors
(even with the required difference, odd equal modulo four,
odd unequal modulo four). There are four permitted combinations.

Use \(Q=119\) to identify the joint residues. The residues of
\(2A^2+10C^2\) and \(2p-b^2-5d^2\) agree modulo eight in
each permitted combination. Match them modulo \(Q\), then
take the dot product of the two parity arrays indexed by the
quotient after division by \(8Q\). The arrays have 35 machine
words at the supplied prime. This implementation enumerates
integer pairs to build the series, then works by residue classes.
It does linear-in-\(p\) pair preparation without storing a list
of prime neighbors. The six bitset tables use 23,790,480 bytes.

Use the lexicographically smaller lattice representative of
each local antipodal pair, sorted separately at the two primes,
with seventeen varying fastest. At input index one the 764,722
odd sector classes give a 3,808-bit row with 1,910 ones. Its
projections by summing over the other coordinate in characteristic
two are hexadecimal 1efc678 and beb45b381bc07556acad315fa322877960.
Both agree with the separate Python operators. These marginals
test individual components of the row. The independently constructed
small neighbors also test the synchronization.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddactual.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddactual.py)
uses Python and a temporary clang binary. Calling its function
joint_row() returns the integer row with bit zero first.
All fourteen small projective operators and seven joint rows
matched the independent ternary construction. Omitting the
precomposition changed entries in all fourteen operators.
The polynomial check used the opposite pivot order and a second
recurrence computed by binary powering of a two-by-two matrix.
The supplied prime's separate theta calculations took .018
and .048 CPU seconds, with another .001 and .049 for the
strike calculation, respectively. The final replay including
compilation, joint row and controls took .62 M4 CPU seconds,
.81 wall. All attempts including the preliminary factor check
and a failed import used **1.56 M4 CPU seconds**, 1.93 summed
wall, peak RSS 54,263,808 bytes. No accelerator or cloud work.
This exact local calculation gives no measured acceleration for
the full sieve, address depth or residual center.
