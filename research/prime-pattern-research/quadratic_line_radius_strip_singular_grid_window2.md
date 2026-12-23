# Narrow coordinate windows in two norm formulas

## Protocol · 2026-12-19

Try to localize a mark at the [powered center](quadratic_line_radius_strip_singular_grid_single.md)
by keeping a short interval of the second square in
\(w^2+x^2+\sigma y^2=A\), with \(\sigma=6,-2\).
For the indefinite form reduce by the norm-one units
of \(\mathbb Z[\sqrt 2]\). Ask whether exchange of
\(w,x\) can still cancel a pair inside the proof class.

* Check the parity of both forms against divisor counts
  on every \(N=7\bmod24\) below 12,288. Count verified
  primes and other marks separately. Compare the two
  reduced domains with the result of omitting the
  real cone bound but stopping at \(y<\sqrt N\).
* For \(A=8\bmod48\) below 6,144 use dyadic depths
  five and six. For fresh centers from 6,144 to 12,287
  use depths seven and eight. Include \(8\cdot25\cdot31^2\)
  at all four depths as a powered control. Reconstruct
  all pairs with both labels minus one modulo \(D=2^a\)
  by lifting a two-variable congruence and testing one
  square per lattice point. Require exact agreement with
  direct enumeration and no such real pair. Check the
  congruence at every other companion residue encountered
  at a proof position. Try to strengthen its lift modulus
  from \(D^2/8\) to \(D^2/4\) without an extra term.
* At the target retain a forced odd answer at depth
  24 and the TF21 wheel. Before solving the sign
  system insert 114,756 distinct neutral 2,048-bit
  form primes. Predict that any prescribed collection
  of at most \(2^{8000000}\) pairs of dyadic classes
  for each low center word misses both forms with
  conditional failure probability below \(2^{-800000}\).
  Count all choices of sign correction and height.
  Reject on a failed lift, identity or size inequality.
  Use one low-priority local replay and no target powers.

Before the replay, the first dyadic argument failed for
unequal residues. The high words of \(w,x\) have different
coefficients, so replacing them by their sum loses a term.
Use the large prime power in the actual center to recover
\(y\) instead. Test both signs of its roots modulo \(31^2\)
at \(8b\cdot31^2\), \(b=1,7,25\), then modulo \(31^4\)
at \(8\cdot31^4\), on depths seven and eight. Require
counterexamples to merging the two high words and to
dropping the primitive restriction from the unit claim.

## Which short lists can contain a witness?

Take \(a=117510945,\ D=2^a,\ X=2^{332192807}\).
Use the random powered centers constructed below.
In the primitive row, \(w>0,\ (w,930)=1,\ w^2<A\).
Write \(N_w=A-w^2\). A proof position requires
\(N_w=-1\bmod D\) and \(N_w>X\).

Under the indicated number-field GRH and conditional
on a successful base stock, the probability that
**any** proof position has a representation by
either of the two marker forms below with
\[
       |x-w|\le 2^{7999995}
\]
is at most \(2^{-832249}\). Thus, even a short real
interval chosen after seeing the center, of that
width in the original integer coordinates and
containing both \(w,x\), misses every such incidence
outside this one exceptional event. The same bound
applies separately to any prescribed list of up to
\(2^{8000000}\) possible residues of \(x\) or \(y\)
modulo \(D\). It covers a union of narrow intervals
or a sparse list of Pell coordinates within that
residue budget. The absolute lists must be fixed
given the data specified below.

More generally, for each \(A\bmod D\), prescribe
up to \(2^{8000000}\) **ordered pairs** \((c,d)\).
The list can also depend on the base stock, its
selected correction and the chosen height. The
probability of even one representation
\[
     w^2+x^2+\sigma y^2=A,\qquad
     (A-w^2,A-x^2)=(c,d)\pmod D
\]
on the list is at most \(2^{-832249}\), simultaneously
for \(\sigma=6,-2\) in the two domains below. Here
we only require the primitive row condition on \(w\).
The second coordinate need not belong to the row.
The prescribed pairs cannot depend further on the
random product used to generate \(A\). This is a bound
for each such prescription, with the choices within
it already charged.

To get the interval consequence take \(c=-1\), fix
an offset \(u\), and use \(x=w+u\). The four possible
roots of \(w^2=A+1\bmod D\) give at most four values
of \(d\). All proposed offsets together fit in the
budget. Given an absolute \(x\) use \(d=A-x^2\),
and given \(y\) use \(d=A-c+\sigma y^2\). For the
latter apply the same counting argument with a
separate list for each form. In particular, the
single pair \((-1,-1)\) rules out **all** internal
exchanges, even between far-apart proof positions.

These facts concern actual representations. They
use no random-label model. They rule out obtaining
a witness in those thin masks on a typical center
of this construction. A computation of the full
parity could still use incidences crossing the
mask. Wide coordinate projections, windows selected
using other high bits and deliberately planted
centers require separate arguments.

## The two marker formulas

For \(N=7\bmod24,\ N>0\) put \(f(N)=\tau(N)/2\bmod2\).
The [Euler formula](quadratic_line_radius_strip_singular_grid_telescope.md)
gives the first equality, with the second following
from the real norm:
\[
 f(N)=\#\{x,y>0:x^2+6y^2=N,\ x,y\ {\rm odd}\}
     =\#\{0<2y<x:x^2-2y^2=N\}\pmod2.
\]
Indeed the nearest integer in each coordinate gives
absolute norm at most \(1/2\) for the remainder in
\(\mathbb Z[\sqrt2]\) after division by the divisor.
Every ideal of norm \(N\) has a generator of norm
\(+N\), using \(1+\sqrt2\) of norm minus one. Choose
both embeddings positive. The totally positive unit
group is generated by \(3+2\sqrt2\), the least unit
above one of norm one. Conjugation and these units
give exactly one representative per conjugate pair
with \(1<(x+y\sqrt2)/\sqrt N<1+\sqrt2\). This is
the displayed cone. Equality at the ends would make
\(N\) square or twice a square, both impossible.
Both coordinates are odd by reduction modulo eight.

If every inert exponent in \(N\) is even, the ideal
count is the product of \(e+1\) over split powers
\(p^e\). The omitted even exponents contribute odd
factors to \(\tau\). If any inert exponent is odd
the ideal count is zero, and \(\tau/2\) is even:
an odd half would require \(N=pz^2\), with
\(p=7\bmod8\) split. This proves the formula including
square cofactors. For a prime each representation
count is odd.

For the real cone at any \(A=8\bmod16\), two
proof positions in one exchange would require
\(y^2=A/2+1=5\bmod8\). Thus this exchange is
impossible even without a random center. In fact
for \(c=d=7\bmod8\), equality of the classes
modulo 16 gives the same contradiction.

### Exact inversion on the definite diagonal classes

Choose the signs of all odd coordinates independently
to make them one modulo four. Fix the two low
classes \(c,d\). When roots exist they specify
\[
       w=s+(D/2)i,\quad x=r+(D/2)j',\quad
       y=t+(D/4)k ,
\]
using the unique signed roots in the indicated
periods. The squared residues are \(A-c,A-d\)
modulo \(D\) and \((c+d-A)/\sigma\) modulo \(D/2\)
respectively, dividing first by two and then by
the odd unit \(\sigma/2\). For odd signed roots
the sum of any two is two modulo four, so equality
of squares implies the claimed uniqueness. Expanding
the norm gives
\[
 A=s^2+r^2+\sigma t^2+
          D(si+rj'+(\sigma/2)tk)\pmod{D^2/8}.
\]
For \(c=d\) use \(r=s,\ h=i+j'\). This is a lattice
condition on \((h,k)\) with a unit coefficient on
\(h\) after dividing by \(D\). Each lattice point
fixes \(y\) and \(w+x=2s+(D/2)h\). Test the single
square \(2(A-\sigma y^2)-(w+x)^2=(w-x)^2\) and check
the recovered signs and domain. This gives exactly
the unordered pairs in the definite formula. The
real formula has no equal-class pair here. For
unequal classes \(si+rj'\) cannot simply be replaced
by \(s(i+j')\). A further modulus bit would also
need the omitted term \(\sigma D^2k^2/16\).

## Keeping an odd coarse answer with a random product

Use the [single powered prime](quadratic_line_radius_strip_singular_grid_single.md)
with depth \(s_0=24,\ E=2^{21}\), and the TF21 sign
stock of the deeper 30-bit construction. First fix
the special prime with common unit 310863687 modulo
\(2^{29}\) and a basis of 155,608 independent fresh
columns with both units one. The special unit is
seven modulo 32. The previous 160,000-draw bound
gives failure below \(2^{-4000}\) for obtaining
the span under its field hypotheses. Condition on
any such stock. We use an arbitrary solution on the
basis, so need no low-weight assumption.

Independently sample \(n=114756\) distinct form primes
in \((2^{2047},2^{2048}]\) with common unit one modulo
\(m=2^{23}\), uniformly without replacement. Write
\(M\) for their product. Let \(B\) include the special
prime and the selected subset of the fixed basis that
corrects the wheel signs of \(M\) and the special
prime together. Thus \(MB=1\bmod3\) and \(8MB\) is
a nonsquare at every wheel prime other than two,
three, five and 31. Take
\[
       A=8\cdot5^E MB\,31^{2j}.
\]
The argument at five needs only a complementary
index coprime to five. All new factors are distinct
nonprincipal form primes with the required ray units.
Consequently the same ideal correction gives a
single odd residue
\(-[31^jT(z-2/z)]^2\bmod2^{24}\) where \(T\) is the
special unit and \(z^3\) is the odd root of
\(r^2-r+8=0\bmod m\). Its square factor is one
modulo 64 before multiplying by \(31^{2j}\).
The order of \(31^2\) is \(2^{18}\) modulo
\(2^{24}\), by \(v_2(31^2-1)=6\) and successive
squaring. Choose the first \(j\) making this odd
residue minus one above the required height.

The complementary factor has logarithm base two
less than
\[
       3+3E+210(155608+1)+2048n < 332192808-58000000.
\]
The least height with \(A>2X\) needs at most
\(\lceil332192808/8\rceil\) steps since \(31^2>2^8\).
Within \(2^{18}\) consecutive heights the residue is
attained. The ratio per height is below \(2^{10}\).
Hence
\[
  j<2^{26},\quad 31^{2j}>2^{58000000},\quad
  2X<A<2^{334814248}<D^3/8 .
\]
The primitive 24-bit parity is odd, while the
proof class alone has over \(2^{48585459}\)
positions above \(X\) by the same CRT count as in
the 30-bit construction. The parity says nothing
about how many of them are prime.

### Sampling and entropy

Use the same [explicit Chebotarev estimate](quadratic_line_radius_strip_singular_grid_single.md)
under GRH for the full ray field over
\(\mathbb Q(\sqrt{-31})\) at \(m\), without any
additional sign. The degree over the base field is
\(g=3\cdot2^{43}\), and \(\log|\Delta_F|<36g\).
One prescribed class corresponds to one ideal per
eligible rational prime. At \(x=2^{2048},x/2\)
the bracket times \(\sqrt x/g\) is less than
\(2^{1036}\) at each end, using \(1418<\log(x/2)
<\log x<1420\). After deleting previous draws,
the available count exceeds
\[
       x/(6\cdot2^{43}\cdot1420)-2^{1037}-n>2^{1989}.
\]
The signed box \([-2^{1024},2^{1024})^2\) with both
coordinates prescribed modulo \(m\) has \(2^{2004}\)
pairs. Inverting the ray map fixes the simultaneous
sign and gives one accepted pair per eligible prime.
The expected trials per draw are less than 4,261.
The probability of any specified product is at most
\[
       n!\,2^{-1989n} < 2^{-1972n}=2^{-226298832}.
\]
Here unique factorization limits the multiplicity to
the reorderings. No equidistribution at the much
larger modulus \(D\) is assumed.

### Counting bad products by the height at 31

Fix a correction subset, height, low center word,
one form and one prescribed pair. Then the three
signed residues \(s,r,t\) above are fixed. In either
domain \(w<\sqrt A,\ |x|<\sqrt{2A},\ |y|<\sqrt A\)
in absolute value. All three high indices have
absolute value less than \(R=2^{49900000}\) by the
height ceiling. Choose \(i,j'\) in fewer than
\((2R)^2\) ways. The actual integers \(w,x\) now
determine
\[
               y^2=-(w^2+x^2)/\sigma\bmod31^{2j}.
\]
Since \(31\nmid w\) and minus one is a nonsquare
at 31, the right side is a unit. There are at most
two roots, by simple lifting. For each, \(y=t+(D/4)k\)
fixes \(k\bmod31^{2j}\), with \(2R<31^{2j}\).
There are therefore at most two possible integers
\(y\), and each fixes \(A\) exactly, hence \(M\).
This last step handles the unequal residues that
defeated the dyadic lift alone.

Charging all corrections and heights even when
they depend on \(M\), the probability is bounded by
\[
 2^{155608+26+117510945+8000000+2(49900000+1)+2-226298832}
       =2^{-832249}.
\]
The two final bits cover both roots and both forms.
The result allows the two lists to differ by form.
It does not assert the same sampling law for earlier
fixed centers or for a search over different lists
after the product has been exposed.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_window2.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_window2.py)
matched both formulas on 512 labels, with 185 primes
and 35 extra marks. Enlarging the real cone changed
123 answers. The first 256 center-depth rows gave
180 unequal internal exchanges and 88 diagonals,
the 256 fresh ones 17 and 27, and ten powered rows
23 and two. All were definite. Among 3,166
representations the extra lift bit failed 1,603
times and the merged coefficients failed 844 times.
All 530 primitive root pairs at 31 matched. Eight
nonprimitive witnesses violated the unit conclusion.
One M4 run took .05 CPU and .06 wall seconds with
16,973,824 bytes peak RSS. No fitted model, full
prime stock, production powers, GPU or cloud.

On top of the TF21 stock the new draw costs up to
488,975,316 expected pair trials, 122,488,316,658
expected random bytes rounded up and 17,856,951,648
additional symbols if processed directly. Keep the
earlier 34,991,816 expected base trials, 24,897,280,000
fresh signs, .00636 ideal matrix traffic days and
75 reserve days. The [trace prices](quadratic_line_radius_strip_singular_grid_shift.md)
at the new ceiling give 85.50–109.70 projected
T4-days for one proof and independent replay.
This leaves 180.29–204.49 days before charging all
generation, primality certification, retries, matrix
arithmetic, recombination and localization. No such
production run is warranted by the empty windows.
The [direct model](quadratic_line_deep.md) stays at
252,934–253,125 T4-years for half odds. A separate
prime-researcher checked the reduced cone, lifting
at 31, sampling and entropy inequalities. A next
test would need a way to select a companion window
from high digits of \(M\) while retaining an
evaluable identity for the incidences outside it.
