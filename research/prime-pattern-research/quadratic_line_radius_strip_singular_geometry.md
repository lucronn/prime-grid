# Real shells and short lifts on a complete quadratic row

## Protocol · 2026-12-19

Use the [complete row](quadratic_line_radius_strip_singular_budget.md)
with \(T=2^{19}-1,\ H=7\cdot3^{104795156},\ B=3H^2\).
Write \(N_t=A-Bt^2=x^2+y^2\) with \(1\le t\le T\)
odd, \(x>0\) odd and \(y=2z>0\) twice an odd integer.
Predict that a full low pair modulo \(H\) can be
completed by a short linear congruence, but initial
pairs cost too much. Test the stronger possibility of
pruning a tree at \(U=3^{69000000}\) using high local
precision and very narrow real shells. Bound how often
two exact norm points share a prefix over the actual
uniform center distribution. Count collisions over all
labels, including different representations of the
same integer. No prime-independence hypothesis.

* At \((b,n)=(3,4),(4,4),(3,8)\) take \(H=7\cdot3^b\),
  \(P=35\), \(X\) the largest power of three at most
  \(8nB\), \(D\) the least power of three whose cube
  exceeds the maximum center. Use every allowed center
  in the reduced wheel and every positive label. Compare
  the full lift with direct integer square tests, count
  empty seeds, and check the collision-line condition at
  the powers of three through \(3^b\).
* At \(k=6,8,\ U=3^k,\ b=3k-4,\ D=U^2,\ n=2,\ P=7\)
  take the first eligible center. Test every prefix on
  both radii, including the short directions. Use an
  independent count of directions below the proposed
  length cutoff. Reject the identities on any mismatch.
  Use one low-priority local thread, miniature powers
  only.

## A short exact test after each low pair

Put \(X=3^{209590328},\ D=3^{69863447},\ P=P_{19}\)
and \(n=2^{18}\). The uniform center is in one fixed
class modulo \(16DP\) inside \(BT^2+(X/2,X)\).
In particular \(A=1\bmod D,\ A=2\bmod7\), and every
\(N_t\) is prime to \(P\) and five modulo eight.
The [complete-row bounds](quadratic_line_radius_strip_singular_budget.md)
give \(J>2^{220686900}\) centers and
\[
     2^{332192790}<H^2,\qquad
     \sqrt A<R=2^{166096416},\qquad
     \sqrt A/H<2^{20}.
\]
The last bound also follows from
\(A/H^2<3T^2+3^{16}/49\).

Enumerate \(0\le a,c<H\) with \(a^2+c^2=A\bmod H\).
For \(x=a+Hi,\ y=c+Hj\), all labels require
\[
                 ai+cj=\frac{A-a^2-c^2}{H}\,2^{-1}\pmod H.
\]
For each \(0\le i<2^{20}\) with \(x\) odd, divide
this linear congruence by \(g=(c,H)\) when possible.
Then \(j\) occupies a single residue modulo \(H/g\).
Keep \(0<y\le\sqrt A,\ y=2\bmod4\), and test whether
\((A-x^2-y^2)/B\) is a positive odd square. Its root
is the actual parameter. The resulting list supports
the full bit, every balanced query and every divisor
query by XOR of the selected points.

There are exactly \(32H/21\) initial pairs. For each
of the inert primes \(q=3,7\), the unit norm has \(q+1\)
solutions modulo \(q\) and each lifts \(q\) ways per
additional digit. Both coordinates can fail to be
invertible modulo \(H\), which is why the linear
congruence uses \(g\). The short range for the high
coordinates has left over \(2^{166096395}\) low pairs.

## Real and modular pruning still leave many prefixes

Take \(U=3^{69000000}\), with \(U\mid D\mid U^2\)
and \(U\mid H\). There are \(4U/3\) low pairs
\(r=(r_1,r_2)\bmod U,\ \|r\|^2=A\bmod U\).
**More than 99.5% of them** pass the following simultaneous
test for every prescribed \(t\) in the row. There are
positive integers \(x,y\) in the correct parity classes
with
\[
 \begin{aligned}
      (x,y)&=r\bmod U,\\
      x^2+y^2&=N_t\bmod16 P U^2,\\
      |x^2+y^2-N_t|&<2^{-1277000}H^2 .
 \end{aligned}
\]
The witness can depend on \(t\). These are disjoint
thin shells, since the smallest gap between the true
squared radii is \(24H^2\). The modulus includes the
full trace progression, the sieve wheel and twice
the prefix precision at three.

To prove this, consider
\[
           L_r=\{v\in\mathbb Z^2:r\cdot v=0\bmod U\}.
\]
Its determinant is \(U\) since at least one coordinate
of \(r\) is a unit. Call a prefix exceptional if the
shortest nonzero vector has length below \(\sqrt U/64\).
Write such a vector \(3^\ell w\) with \(w\ne0\bmod3\).
For each \(\ell\) there are at most
\(9U/(4096\cdot3^{2\ell})\) possibilities for \(w\),
by the enclosing square when its radius is at least one.
For each \(w\) the primitive line \(r\cdot w=0\bmod
U/3^\ell\) meets the unit norm in at most two points,
by substitution. Each lifts to \(3^\ell\) norm pairs
modulo \(U\). The exceptional count is at most
\[
          \frac{18U}{4096}\sum_{\ell\ge0}3^{-\ell}
              =\frac{27U}{4096}<.005\cdot\frac{4U}3 .
\]

For any other prefix let \(e\) be a shortest nonzero
vector of \(L_r\). Then
\(\sqrt U/64\le\|e\|\le\sqrt{2U}\), the upper bound
by matching two dot products on the square
\([0,\lfloor\sqrt U\rfloor]^2\). The vector is primitive
in the lattice. Parallel lines through lattice points
are spaced \(U/\|e\|\) apart. Choosing the nearest line
and then the nearest point on it gives covering radius
at most \((U/\|e\|+\|e\|)/2<33\sqrt U\).

Lift \(r\) to the norm \(N_t\bmod U^2\) by the unit
derivative. Combine it with any norm pair at each
prime dividing \(P\), feasible since \(N_t\) is a unit
and a nondegenerate binary norm represents every unit
over an odd finite field. Choose \(y=2\bmod8\) and
\(x=1\) or \(5\bmod8\) according as \(N_t=5\) or
\(13\bmod16\). From the resulting origin \(o\), every
point of \(o+8P U L_r\) satisfies all modular tests,
by expanding the norm. Use this coset near
\(\sqrt{N_t}(3/5,4/5)\) in the positive quadrant.
Including rounding to an integer target, the distance
is below
\[
          \rho=34\cdot8P U^{3/2}<2^{164818534}
\]
because \(109362412<\log_2 U<109362413\) and
\(\log_2 P<774905\). In particular both coordinates
are positive since \(\sqrt{N_t}>2^{166096404}\).
The squared-radius error is at most
\(\rho(2R+\rho)<2^{330914952}<2^{-1277000}H^2\).
The same witness passes every earlier ternary prefix
test with the corresponding reduced modulus.

## Exact points almost never share those prefixes

The probability estimates here are over the uniform
centers alone. Include all signed integer points of
each exact norm, relaxing even the parity conditions.
Two distinct points \(v,v'\) on labels \(t,t'\) with
\(v'=v+Ud h\) have \(d>0\) and primitive integral
\(h=(r,s)\). The case \(v=v'\) forces the same \(t\).
Subtract the two norms:
\[
       2d h\cdot v=(B/U)(t^2-t'^2)-Ud^2\|h\|^2 .
\]
Fix \(t,t',d,h\). This is a single line independent
of the center. Since \(d\le 2R/U\), its three-adic
valuation is below \(104795200-69000000\). Hence
\(3\mid (B/U)/d\) in the 3-adic integers, and
\(h\cdot v=0\bmod3\). Now \(\|v\|^2=1\bmod3\), so
\(\det(h,v)\) is a unit there. Along the line all
integer solutions are spaced by the vector \((-s,r)\).
The norm equation \(\|v\|^2=1\bmod D\) gives at most
two residue classes of the integer line parameter,
since the quadratic modulo three has unit derivative
at every root. If \(l=\|h\|_\infty\) the disk has
at most \(2+4R/(Dl)\) such points on the line.
Each point determines the center \(A\).

Put \(L=\lfloor2R/U\rfloor\). For each \(l\) there
are at most \(8l\) choices of \(h\) and \(L/l\)
choices of \(d\). A union bound over all \(n^2\)
ordered radius pairs, including \(t=t'\), gives
\[
 \begin{aligned}
 \Pr(\text{any shared prefix in one row})
 &\le \frac{n^2}{J}
       \left(16L^2+\frac{32RL(1+\log L)}D\right)\\
 &\le\frac{64 n^2 R^2}J
       \left(\frac1{U^2}+\frac{1+\log L}{D U}\right)
       <2^{-107218849}.
 \end{aligned}
\]
The two contributions are below \(2^{-107218850}\)
and \(2^{-108587353}\), using \(D>2^{110730943}\)
and \(1+\log L<2^{28}\). The estimate can overcount
the same center many times.

For two independent centers, fix one prefix \(r\).
One coordinate is a unit at three. Choose the other
in its class modulo \(U\), in at most \(2R/U+1\)
ways. Its partner then has a unique residue modulo
\(D\) lifting the chosen unit root of the norm equation,
if any. Thus the probability one row uses the prefix
is at most \(n(2R/U+1)(2R/D+1)/J\). Squaring this
and multiplying by \(4U/3\) gives probability below
\(2^{-107812388}\) of a shared prefix across the
two rows. Even over all 302 independent primary rows
of the [divisor plan](quadratic_line_radius_strip_singular_divisors.md),
the probability of any collision within or across them
is below \(2^{-107218839}\). Derived queries within
a primary row purposely reuse some of its terms.

## Replay and scope

The [exact integer tests](quadratic_line_radius_strip_singular_geometry.py)
checked 29 complete centers and 140 labels with 134
positive points. Of 18,144 full seeds, 18,010 were empty.
There were 1,674 candidates in the lifted rectangle.
At earlier powers of three the 128 collision incidences
included 105 across different labels. All gave two
simple classes on the line. At the shorter shell controls
the check generated witnesses at both radii for 972 and
8,748 prefixes respectively. The short-vector test
identified zero and four exceptional prefixes. The largest
observed squared-radius errors outside that set, divided
by \(H^2\), were 3.359 and .174 rounded up. The tiny
examples test the finite covering-radius inequality.
The much smaller production error follows from the
separate size calculation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_geometry.py
~~~

One M4 run used .15 user and .01 system seconds,
.18 wall seconds and 17,317,888 bytes peak RSS.
No large powers, training, inference, GPU or cloud work.

Visiting each surviving prefix even once at one streamed
bit and 320 GB/s costs over \(2^{109362345}\) years.
This applies to explicit prefix trees pruning only by
emptiness of the stated relaxation. An exact-radius
test or a collective sum over prefixes needs its own
analysis. The collision estimate limits reuse of true
points sharing low coordinates. It permits reuse of
intermediate computations across different residues.
There is no credited improvement on the complete-row
direct cost of 838,160–944,619 modeled T4-years, or on
the unweighted plan's 15,277–16,235 seconds available
per coefficient after charging setup, proof and replay.
A further geometric approach would need a way to
combine the occupancy parities across distinct prefixes.
