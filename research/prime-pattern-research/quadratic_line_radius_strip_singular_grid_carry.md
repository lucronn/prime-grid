# Carrying the valuation through a dyadic row

## Protocol · 2026-12-19

Replace the repeated blocks in the
[projected calculation](quadratic_line_radius_strip_singular_grid_weight.md)
by a valuation estimate on actual Hecke matrix entries.
Predict that a rise of \(t>0\) in the exponent of
\(U=\eta(\tau)^8\) costs at least \(4t\) bits, with
a rise of one costing at least six. For primes
\(l=17\bmod24\) predict a unit drop costs at least
four bits. Count paths with this valuation intact
after divisions by two. Seek a sufficient bound
linear in the degree \(d\) of the pentagonal mask.

* At \(l=17,41\), then fresh \(89,113\), test both
  choices of the \(E_6\) exponent, \(1\le e\le16\)
  prime to three and every \(E_4\) exponent from
  zero through eight. Use signed Euler and Eisenstein
  expansions, reducing modulo \(2^{40}\) throughout.
  Match the complete Hecke image through index 32
  with the appropriate unitriangular basis. Test
  every entry bound and the finite differences in
  weight. Use an additional prime 5 as a control
  for the modulus-eight restriction.
* On homogeneous terms from the first thirteen
  signed eta derivatives, check the starting
  valuation in the actual normalized projection.
  Count all resulting basis coordinates. Test the
  path inequalities on all exponent pairs through
  256. Compare the sufficient counts from depths
  six through 25, including the old depth-fifteen
  count. Reject a proposed bound on one failed
  entry. Use one local low-priority thread and
  small series.

## Result

Use the [same projected forms](quadratic_line_radius_strip_singular_grid_weight.md)
and distinct mandatory primes \(l=17\bmod24\), all
occurring to exponent one in the factored center.
For \(s\ge4\) set
\[
 \begin{aligned}
 d&=2^{s-3}-1,\quad h=1+\lfloor d/2\rfloor,\qquad
 L=\max(0,\lfloor\log_2(2d+3)\rfloor-2),\\
 M&=1+3d+v_2(d!)+L,\qquad C=\lceil d/2\rceil+1 .
 \end{aligned}
\]
The following number of those primes suffices to annihilate
every unrestricted row at that depth, at both heights
in the [primitive correction](quadratic_line_radius_strip_singular_grid_tower.md).
\[
 \boxed{\displaystyle
 N_s=1+\left\lfloor
 \frac{3(M-1)+1+\lfloor4C/3\rfloor}{15}
 \right\rfloor .}
\]
The growth is linear in \(d\). Every rise in exponent
requires a gain in 2-adic valuation. Keeping that valuation
through the whole product removes the repeated cost of
descending from the top of the space.

| Depth | Previous sufficient count | \(N_s\) |
| ---: | ---: | ---: |
| 10 | 3,048 | 108 |
| 14 | 704,168 | 1,729 |
| 15 | 2,800,980 | 3,459 |
| 20 | 2,863,639,208 | 110,683 |
| 24 | 733,012,994,728 | 1,770,928 |
| 25 | 2,932,035,900,756 | 3,541,856 |

### Weight differences control all rises

Use the tower notation \(Q=q^3,\ U=\eta(\tau)^8\),
\(\tau=3z\), with all Eisenstein series at \(\tau\).
At an even weight \(k\), the two multiplier spaces have
the combined integral basis
\[
       F_{e,a,b}=U^e E_4^a E_6^b,\qquad
       e>0,\ 3\nmid e,\quad b\in\{0,1\},\quad
       4(e+a)+6b=k .
\]
Membership in a multiplier space is determined by
\(e\bmod3\). The value of \(b\) is fixed by \(k\bmod4\).
The [integral basis argument](quadratic_line_radius_strip_singular_grid_tower.md)
applies over the integers localized at two. In particular
divisibility of all coefficients implies the same
divisibility of all basis coordinates.

Fix \(F=U^eE_6^b\) of weight \(k_0=4e+6b\).
For each \(r\ge0\) put
\[
 Y_r=\sum_{i=0}^r(-1)^{r-i}\binom ri E_4^{r-i}
              T_{l,k_0+4i}(E_4^iF).
\]
Every term has weight \(k_0+4r\) and the same multiplier.
Apply the sum separately on each Hecke branch.
On the branch \(l\tau\) the result is
\[
    l^{k_0-1} F(l\tau)
                     \big(l^4 E_4(l\tau)-E_4(\tau)\big)^r .
\]
At \(z_i=(\tau+3i)/l\) the result is
\(l^{-1}F(z_i)(E_4(z_i)-E_4(\tau))^r\).
Both differences are divisible by 16 coefficientwise
because \(l^4=1\bmod16\) and \(E_4=1\bmod16\).
One can work first in fractional powers with roots of
unity and then sum. The final rational integer coefficients
are divisible by \(16^r\). Hence every coordinate of
\(Y_r\) is divisible by \(16^r\), and the largest possible
exponent is \(e+r\) by its weight.

Binomial inversion gives
\[
 T_{l,k}(F E_4^a)=
       \sum_{r=0}^a\binom ar E_4^{a-r}Y_r .
\]
Multiplication by \(E_4^{a-r}\) retains each basis
exponent. Thus a transition \(e\to e'>e\) in this
matrix has valuation at least \(4(e'-e)\). This part
works for every prime greater than three.

### Residue restrictions and the two unit changes

Write \(v\) for the valuation of a nonzero entry.
At precisions \(2,4,8\) the basis element of index
\(e\) is supported on \(e\) modulo \(24,12,6\)
respectively. Indeed modulo eight,
\((1-t)^8=(1-t^2)^4\), modulo four the same power is
\((1-t^4)^2\), and modulo two it is \(1+t^8\).
Both Eisenstein factors are one modulo eight.
The Hecke coefficient formula and \(l^2=1\bmod24\)
therefore imply
\[
      e'=le\bmod (24/2^v),\qquad v=0,1,2 .
\]
Here and below divisibility for an entire residue sector
transfers to coordinates by triangular elimination, as
each basis element has a distinct leading exponent and
the sector support just proved.

For \(e'=e+1\) a stronger argument is needed only on
\(Y_1/16\), since the other possible terms have
\(r\ge2\). Let \(J=(E_4-1)/16\).
At odd \(t=3\bmod4\) the coefficient
\(15\sigma_3(t)\) of \(Q^t\) in \(J\) is zero modulo
four. Pair each divisor with its complement, which is
its negative modulo four. Thus the odd shifts from \(J\)
are all three modulo four in the \(q\)-coordinate.
The series \(F\) is supported on \(e\bmod4\) at this
precision. In \(Y_1/16\) the terms from \(JF\) and
\(J T_{l,k_0} F\) can therefore give odd shifts only
at \(e+3\bmod4\) since \(l=1\bmod4\). This also follows
by writing the first branch's divided difference as
\((l^4-1)/16+l^4J(l\tau)-J(\tau)\). Its constant
multiple of \(F(l\tau)\) preserves \(e\bmod4\).
Every target basis element at precision four is still
supported in its own class modulo four. The \(e+1\)
coordinate of \(Y_1/16\) is divisible by four.
Consequently the unit rise costs **at least six** bits.

For a unit drop, work modulo 16. In the basis element
of index \(e\), coefficients on the opposite parity
can be nonzero only in class \(e+3\bmod8\). To see this,
use
\[
  (1-t)^8=(1-t^2)^4
     \left(1+8\frac{t}{1+t^2}\right)\pmod{16},
\]
where the coefficient of eight is evaluated modulo two.
This follows by expanding \((1-2t/(1+t))^4\).
In the Euler product, the odd part of
\(\sum_{m\ge1}Q^m/(1+Q^{2m})\) modulo two counts the
divisors of odd integers and hence is supported on odd
squares. The other product modulo two has shifts divisible
by eight in \(Q\). The odd shifts of \((E_6-1)/8\)
also have this square support by \(\sigma_5(t)\bmod2\)
at odd \(t\). The asserted class follows from \(Q=q^3\).

The image under \(T_l\) keeps this opposite-parity
restriction since \(l=1\bmod8\). Subtract the target
basis elements of the same parity as \(e\) with their
actual coordinates. Only odd coordinates can affect
the opposite parity modulo 16, and their indices are
\(e\bmod8\) by the mod-two restriction. Thus they still
affect only \(e+3\bmod8\) there. All opposite-parity
coordinates are divisible by eight, so dividing their
remaining contribution by eight leaves basis powers
modulo two, supported on their own index modulo eight.
This excludes \(e-1\), proving **at least four** bits
for a unit drop.

### Counting transitions without restarting

Each prime switches \(e\bmod3\) between one and two.
For \(l=17\bmod24\) the preceding bounds imply
\[
     3v+4(e-e')\ \ge\
     \begin{cases}
        14 & e=1\bmod3,\\
        16 & e=2\bmod3 .
     \end{cases}
\]
In the first case a drop of two costs at least two
bits, a rise of one costs six, and all other drops
are at least five or rises at least four. In the
second case a drop of one costs four bits and a
rise of two costs eight. Other drops are at least
four and rises at least five. This accounts for
every possible transition, including coefficients
that become visible only after several divisions.

Over \(n\) operators the right side sums to at least
\(15n-1\). A path beginning at coordinate \(e_0\)
of valuation \(v_0\), and ending at an exponent at
least one with total valuation below \(M\), must obey
\[
            15n-1\le3(M-1-v_0)+4(e_0-1).
\]
Even the estimates \(e_0\le h,\ v_0\ge0\) suffice for
a linear bound. The following calculation sharpens it.

### The starting coordinates

Use \(A=12Q\,d/dQ,\ B=\partial/\partial E_2\),
\(D=2A\) and the projected forms \(G_j\) of the
[weight proof](quadratic_line_radius_strip_singular_grid_weight.md).
After clearing the binomial denominator, the input
is an integral combination of
\(\eta^7 D^m\eta\) with \(m\le d\).
In its polynomial on \(U\) times the Eisenstein
monomials, each initial power \(E_6^{c_0}\) has
coefficient divisible by \(8^{c_0}\). The only
creation of an \(E_6\) factor in differentiating
uses \(D E_4=8(E_2E_4-E_6)\).

At projection indices \(j,r\), put \(t=j+r\le d\).
The divided operator \(B^t/(j!r!)\) has integral
coefficients on monomials and preserves the
\(E_6\) power. In a path through \(A^r\), each
of the \(m_+\) creations of \(E_6\) costs at least
two bits and preserves \(E_2\)-degree parity.
Delete these steps for counting purposes. In the
remaining list no two successive steps can both
have odd coefficients. Indeed on \(U E_2^aE_4^bE_6^c\)
the coefficients of the four derivative moves
are \(4+a+4b+6c,-a,-4b,-6c\). An odd multiplier
requires \(a\) odd and then toggles its parity.
The total gained, including the initial factor,
is at least
\[
     3c_0+2m_++\lfloor(r-m_+)/2\rfloor .
\]
The modular projection cancels the positive powers
of \(E_2\). In the surviving terms reduce \(E_6^2\)
by \(E_4^3-1728U^3\). To reach \(e_0=1+3p\) requires
\(c_0+m_+\ge2p\), giving at least
\(\lfloor r/2\rfloor+3p\) bits above, and a further
\(6p\) from \(1728^p\).

For \(t\ge1\) the two remaining denominator intervals
cost at most \(v_2(t!)+\lfloor\log_2(2d+3)\rfloor\).
The multipliers \(4^j 2^L\) restore \(2j+L\) bits.
Using \(v_2(t!)\le t-1\), the coordinate of
\(2^L G_j\) therefore has valuation at least
\(9p+j-\lceil r/2\rceil-1\). At \(t=0\) the polynomial
already gives at least \(9p\). Integrality of \(2^L G_j\)
in the unitriangular basis also holds independently
by the weight proof. Thus
\[
     v_0\ge\max(0,9p-C),\qquad
     4(e_0-1)-3v_0\le \lfloor4C/3\rfloor .
\]
The path inequality proves the stated \(N_s\).
Every product of that many distinct mandatory
prime operators yields valuation at least \(M\)
in every final coordinate. Taking the complementary
coefficient index and restoring the normalized
derivatives and binomial denominator now gives
zero for every unrestricted answer, exactly as
in the tower proof.

## Replay and cost

The [single replay](quadratic_line_radius_strip_singular_grid_carry.py)
checked 990 complete Hecke expansions through
index 32, 4,200 matrix entries and their finite
differences, 102 starting coordinates and 14,620
possible exponent pairs. At shifts \(-2,-1,1,2\)
the minimum observed valuations were \(4,4,8,12\)
at 17 and 41, and \(5,5,9,13\) on the fresh primes
89 and 113. At the control prime 5 they were
\(3,3,7,11\). This gives an actual failure of
the unit-drop estimate outside its hypothesis.
The stronger observed costs at the four target
primes receive no extrapolation credit.

The run took .31 user and .05 system seconds,
.43 wall seconds and 48,398,336 bytes peak RSS on
one nice-19 M4 thread with Python 3.12, python-flint
0.9.0 and NumPy 2.5.5. No full target powers, cloud
or accelerator. The finite checks compare the matrix
bound with actual entries. Independent replication
of the proof is pending.

The depth-24 count needs fewer mandatory primes
than the [depth-fifteen budget](quadratic_line_radius_strip_singular_grid_weight.md).
The larger correction and required height range
must be charged at the new depth. The number of
unresolved positions remains enormous. The count
alone gives no probability of locating a prime
in the proof class or completing its proof.

## Theory extension · powers of two in the center

There is a separate linear bound on the **actual**
coefficients at \(2^E m\) with \(m\) odd. Keep the
projected degree, \(h\) and \(M\) above. If
\[
                 3E>2(M-1)+3\log_2 h ,
\]
each unrestricted residue parity vanishes at
\(A=8\cdot2^E m\) when \(2^E m=1\bmod3\).
No finite experiment is used for this extension.

At two the same Hecke representatives and multiplier
calculation apply, since two is prime to three. The
term \(2^{k-1}F(2\tau)\) now depends on the weight
modulo powers of two. For a rise \(\delta=e'-e>0\),
fix any \(0\le a_0\le\delta\). Use the earlier
finite differences starting with \(F E_4^{a_0}\)
of weight \(k_0+4a_0\). Only differences of order
\(r\ge\delta-a_0\) can reach \(e'\). The \(2\tau\)
term has valuation at least \(k_0+4a_0-1\). The two
other branches average the series
\[
       F E_4^{a_0}\big(E_4(\tau)-E_4(2\tau)\big)^r
\]
at \(\tau/2,(\tau+3)/2\). This average extracts
the even indices and halves the exponents, preserving
the full \(4r\) bits of divisibility. Here
\(E_4(\tau+3)=E_4(\tau)\) for the second branch.
Consequently
\[
      v\ge\min\{4(\delta-a_0),4(e+a_0)+6b-1\}.
\]
At \(\delta=1\) use \(a_0=0\) for at least three
bits. At \(\delta\ge2\) take \(a_0=\lfloor\delta/2\rfloor\)
for at least \(2\delta\) bits.

Modulo eight, \(T_2\) of a basis element is zero for
odd \(e\) and equals the target basis element of
exponent \(e/2\) for even \(e\). Indeed
\(E_4,E_6=1\bmod8\), \(2^{k-1}=0\bmod8\), and
\((1-t)^{16}=(1-t^2)^8\bmod16\) gives
\(U(q)^2=U(q^2)\bmod16\). The coefficient formula
therefore extracts exactly the indicated power.
It follows that every transition other than a
halving costs at least three bits. Every edge obeys
\[
                      2v+3\log_2(e/e')\ge3 .
\]
For a rise by one use \(e'/e\le2\). For larger
rises use \(4\delta-3\log_2(1+\delta)\ge3\)
for \(\delta\ge2\).

To extract the actual coefficient use the recurrence
\[
 T_{2^E}=T_2 T_{2^{E-1}}-2^{k-1}T_{2^{E-2}},
 \qquad T_1=1.
\]
For odd \(m\) its coefficient at \(m\) is the
original coefficient at \(2^E m\), by the direct
Hecke formula. Each second term consumes two steps
at unchanged exponent, paying \(k-1\ge3\) bits.
Thus the log bound telescopes over the recurrence
as well. Initial exponents at most \(h\) give the
claimed threshold. In restoring the normalized
derivatives, the multipliers \((2^E m)^j\) are
integers and preserve divisibility.

The uniform slope \(3/2\) in valuation per step
is sharp for these full spaces. At weight four
\(T_2 U=0\) because the opposite multiplier has
no form of that weight. Hence the coefficient of
\(U\) at \(2^{2t}\) is exactly \((-8)^t\).
At weight eight the [Sturm identities](quadratic_line_radius_strip_singular_grid_jet.md)
\(T_2 G=360J,\ T_2 J=G\) give exactly three bits
per pair even for ordinary repeated operators.
Faster growth on a smaller set of inputs would
need extra information about those inputs.

For the 31-correction let \(m=b_0\,31^{2j}\) with
\(b_0\) a squarefree product of \(n\ge1\) nonprincipal
split odd primes as in the [ray argument](quadratic_line_radius_strip_singular_grid_ray.md).
Require \(2^E b_0=1\bmod3\). Descent now leaves
**odd** pairs in \(x^2+31y^2=2^{E+3}b_0\).
The generator \((x+y\sqrt{-31})/2\) is not
divisible by two in the quadratic ring, so exactly
one of the two ideals above two occurs. Fix its
orientation as \(\mathfrak a^{E+1}\).
Conversely an ideal with only that orientation has
a generator with odd half-coordinates, since its
two components modulo two differ. The principal
condition with \(t\) conjugate choices is
\(t=-n-E-1\bmod3\). Hence the total correction
is odd precisely when \(3\nmid E+1\), using the
same binary three-class count. In the odd embedding
the initial factor becomes \(z^{E+1}\) and the
signed trace is \(B+2^{E+1}b_0/B\), with \(B\)
the accumulated unit. When \(E\ge s-2\) the second
term vanishes modulo \(2^{s-1}\). For the existing
one special and remaining neutral orientations and
\(12\mid E,\ E\ge4\), the square of this trace is
one modulo 64, since \(z=9\bmod32\) and
\(9^2 7^2=1\bmod64\). This places the primitive
labels in the same minus-one class before deeper
height selection.
