# A fixed prime in the primitive correction

## Protocol · 2026-12-19

Let \(p=13\bmod24\) be a small prime, \(8m=p+3v^2\)
with \(v>0\) odd, \((v,3p)=1\). Take \(A_e=8m p^{2e}\).
Test whether one can
increase \(e\) to reach the digit threshold and remove the
large auxiliary-prime search while retaining a known odd
sum over the TF24 candidates.

* For \(p=13,37\), test every eligible \(v\le2047\) with
  odd \(m\). Count positive odd solutions to
  \(3w^2+p y^2=8m\) directly. Include \(v\ge p\). Compare
  the first count with divisor-pair parity, the second
  with an ideal-class count. Remove rows sharing a prime
  with \(m\) and charge shifted square exceptions.
* Check the raw three-unit coefficient on small primes
  \(m=2\bmod3\) and the repeated Hecke recurrence. Test
  the role of the class group at several small pivots
  before any extension. Verify all identities on finite
  inputs and reject any assumed parity on one failure.
  Test local compatibility with the entire sieve and the
  actual step separately. Use tiny local controls and
  no production powers.

The first reduced-form census gave class numbers 4, 8
and 12 at \(p=13,37,109\). Extend to a general \(8m\)
represented by \(3w^2+109y^2\), allowing \(y>1\).
Use products of distinct small primes larger than 1,024
in classes \(\pm1,\pm5\) of the cyclic group of order 12.
Test linear selection of their signs for an automatic sieve
through 1,024. Require \(3X/4<A_e<X,\ e=0\bmod63\),
\(m=5\bmod9,\ m=1\bmod7\) and odd parity at \(N=1\bmod81\).
Compare the finite residue-state calculation against direct
positive pairs on single factors and small products. Check
the number of failures of the original fixed step and
the first prime beyond the cutoff admitting divisibility.
These are construction tests with no ranking or fitting.

## What the correction measures

Let \(m\) be any positive odd integer prime to \(3p\)
with \(m=2\bmod3\). The correction need only have **odd
cardinality**. There need not be a representation with
\(y=1\). Consider
\[
 {\cal R}(m)=\{(w,y)>0:3w^2+p y^2=8m,\quad w,y\text{ odd}\}.
\]
For the marker \(f(N)=\tau(N)/2\bmod2\) on positive
\(N=13\bmod24\), removing \(p\mid u\) from the full
answer compares \(f(p^2 M)\) with \(f(M)\).
The [square correction](quadratic_line_radius_strip_hecke_local.md)
is \([M=pz^2]\). Division of both coordinates by \(p\)
at each remaining square power gives exactly \({\cal R}(m)\),
at parameters \(u=p^e w\) and labels \(p^{2e+1}y^2\).
The raw complete answers cancel since \(8m\) has
two-adic valuation three. Hence the parity on positive
odd \(u\), \(p\nmid u,\ N=8mp^{2e}-3u^2>0\) is
\(\#{\cal R}(m)\bmod2\).

For \(63\mid e,\ e>0\), the [order-nine
calculation](quadratic_line_radius_strip_hecke_nine.md)
also cancels the raw comparisons on each **unit** sign
class modulo 27. The operator acts at \(m\) prime to
\(p\) and uses the valuation \(2e=0\bmod126\). Its use
does not depend on uniqueness of the bottom representation.
The remaining contribution on each sign class is therefore
the parity of its pairs in \({\cal R}(m)\), with signs
classified by \(u=\pm p^e w\bmod27\). These are identities
on the complete range \(0<3u^2<A_e\).

### Small class groups

Write \(D=\sqrt{-3p}\) and work in
\(\mathbb Z[(1+D)/2]\). To each positive pair correspond
the four signed generators \((3w+yD)/2\) of norm \(6m\).
Conversely the first numerator of an element of that
norm is divisible by three. The two numerator coordinates
must be odd, since \(a^2+3p b^2\) cannot be 2 or 6
modulo eight. There are no axes, and the only units are
the two signs. Both primes over two split the orientations
into conjugate pairs. Thus one counts principal ideals of
norm \(6m\) using a **fixed** prime \(\mathfrak a\) over
two. Include the unique ramified prime above three.

The [reduced-form enumeration](quadratic_line_radius_strip_small_pivot.py)
uses \(|b|\le a\le c,\ b^2-4ac=-3p\) with the standard
positive boundary sign. It gives class numbers \(h=4,8,12\)
at \(p=13,37,109\). The class of \(\mathfrak a\) has
order \(h\) in each case. A generator of a positive
power of that ideal would be nonreal with norm at least
\(3p/4\), and \(2^{h/2}<3p/4\). The ramified prime over
three has order two by the same size argument. For each
prime \(q\mid m\) in the initial \(y=1\) tests, \(-3p\)
is a nonzero square modulo \(q\). If its two classes have
exponents \(\pm j\) in this cyclic group, an exponent
\(b\) in \(m\) contributes \(j(2s-b)\) for \(0\le s\le b\).
Convolve these counts and take exponent \(h/2-1\).
For primitive pairs \((w,m)=1\), only \(s=0,b\) are
allowed, since a rational divisor of the generator divides
both coordinates. The script finds \(j\) from primitive
representations of \(2^j q\) in the maximal order.

At \(p=13\) the two classes above two are precisely
the classes that can represent a norm \(m=2\bmod3\).
The other two forms \([1,1,10],[3,3,4]\) take only
0 and 1 modulo three. Multiplying by the ramified class
permutes the two eligible classes. As in the [discriminant
−39 count](quadratic_line_radius_strip_anchored.md),
every ideal of norm \(m\) admits one choice above two.
Consequently \(\#{\cal R}(m)=I(m)/2\), with \(I\)
the ideal count. For \(8m=13+3v^2\) all its factors split,
so \(I(m)=\tau(m)\). Odd parity forces \(m=\ell s^2\)
for one prime \(\ell\) with \(v_\ell(s)\) even.

Removing known factors of \(m\) can change the answer.
At \(p=13,v=77,m=2225\) the three pairs are
\((77,1),(25,35),(1,37)\). The middle pair is lost.
At \(p=37,v=89,m=2975\) the three pairs are
\((89,1),(59,19),(15,25)\), with the last lost.
On deleting every parameter sharing a prime with \(pm\),
the [general deletion formula](quadratic_line_radius_strip_anchored.md)
also requires the other \(q=13\bmod24\) dividing \(m\).
For such \(q\) include the parity of \(3u^2+qz^2=A_e\)
at \((u,\operatorname{rad}(pm)/q)=1\). At \(p=13,v=523\),
\(m=102575=5^2\cdot11\cdot373,\ e=1\), the extra
373 term changes the screened answer to one.

## A center using only small certified primes

Set \(p=109\), \(D=\sqrt{-327}\). Let \(m\) be the
product of an odd number \(n\ge3\) of distinct primes
\(\ell=2\bmod3\) above 1,024. For each choose \(j=1\)
or 5 and a generator
\[
 \pi=(a+bD)/2,\qquad a^2+327b^2=2^{j+2}\ell,\qquad
 b\text{ odd},\quad a=b\bmod4.
\]
Then \((\pi)=\mathfrak a^j\mathfrak l\), with
\(\mathfrak a=(2,(1+D)/2)\) and one prime over \(\ell\).
The two known generators
\[
 \rho=(21+D)/2,\quad \gamma=(19+7D)/2=\rho^2/3
\]
have norms \(3\cdot2^6,2^{12}\) and have their entire
two-parts at \(\mathfrak a\). Any choice of orientations
uses either \(\pi\) with shift \(j\) or \(\bar\pi/2^j\)
with shift \(-j\). Let \(B\) be their product and \(J\)
the sum of shifts. Exactly the orientations with
\(J=7\bmod12\) give the desired principal ideal, generated by
\[
             \alpha=\rho B/\gamma^{(J+5)/12}.
\]
Its two-adic exponent at \(\mathfrak a\) is one and
the denominator cancels as an ideal. Its norm is \(6m\).

For the total parity, write \(g^{12}=1,\ S=g+g^{-1}\)
over the binary field. If \(k\) of the primes use \(j=5\),
take the coefficient of \(g^7\) in \(g^{6k}S^n\), since
\(g^5+g^{-5}=g^6 S\). As \(S^6=S^2\), the odd powers
from three onward alternate between \(S^3\) and \(S^5\).
The coefficient is one precisely for
\[
                   k=(n-1)/2\bmod2 .
\]
This permits arbitrarily many factors in the formula.

Most importantly, each chosen \(\ell\) has valuation
exactly one in \(A_e\). At \(\ell\mid u\) it has valuation
one in \(N\) as well. Since \(\ell=2\bmod3\) and
\(N=1\bmod3\), another inert prime must have odd exponent.
Then \(4\mid\tau(N)\). Deleting all known factors of
\(m\) therefore preserves every sign parity.

### Computing the sign classes without listing orientations

Keep \(J\bmod12\) and
\(r+sD=B/\gamma^{\lfloor J/12\rfloor}\bmod27\).
Multiply by the chosen factor and update the carry by
\(\gamma\) or \(\gamma^{-1}\). Keep only states of odd
multiplicity after each prime. At a given residue of \(J\)
the norm is fixed and prime to three, so each of the 27
values of \(s\) allows at most two \(r\)'s. This gives
at most 648 states. At \(J=7\bmod12\) the final multiplier
is \(\rho/\gamma=(21-D)/128\), giving
\[
                  w=(7r+109s)/64\bmod27 .
\]
Here \(p=1\bmod27\) so \(p^e w=w\bmod27\).

The second implementation takes \(t=(1+D)/2\), using
\(t^2=t-82\). Modulo 27 the 54 distinct norm-one units
are \(t^i(1+3D)^j\), \(0\le i<6,\ 0\le j<9\).
The finite check enumerates them. There are at most 54
by the same norm bound. Starting with all orientations
positive, a reversal multiplies the integral product by
\(\bar\pi/\pi\) and adds \(j\) to the total reversed
exponent \(b\). Polynomials over the binary field record
the exact \(b\)'s in each unit channel. At the end divide
by \(2^b\) and apply the displayed formula for \(\alpha\)
with \(J=\sum j-2b\). If the product after division
by \(2^b\) and the appropriate \(\gamma\)-power is
\(r+s t\), multiplication by \(\rho\) gives
\(w=7r-51s\bmod27\). Both implementations agree on
the large center and on 26 direct positive-pair counts.

### Reproducible witness

Take the first 260 eligible primes in increasing order
from 1,025 through 40,000. Try \(j=1,5\) in that order
and the least possible positive odd \(b\), choosing the
sign of \(a\) as above. Use the low bit for the first
prime. The selected subset has mask

~~~text
0xca90453ed3b1b886fc34bf675794bbc0bdbb49736b1cc090460ee2e041d6c4a73
~~~

The mask selects **129** primes with \(k=68\) and
a 1,631-bit product \(m\), \(m=5\bmod9,\ m=1\bmod7\).
It has no \(y=1\) representation. Take
\[
 e=24540642=63\cdot389534,\quad A=8m\cdot109^{2e},
 \quad X=3^{209590328}.
\]
Rational logarithm bounds with the top 65 bits of \(m\)
give \(-.159303<\log(A/X)<-.159302\), so \(3X/4<A<X\).
The large power is never formed.

The complete correction has odd counts on representatives
\(\{3,4,5,6,8,10,11\}\) up to sign modulo 27. The
unrestricted total is odd. The unit representatives
\(\{4,5,8,10,11\}\) give an odd three-unit total as well.
The [period identity](quadratic_line_radius_strip_hecke_nine.md)
transfers these unit counts to the primitive sign classes.
In particular
\[
   \boxed{\ \bigoplus_{\substack{u>0\text{ odd},\ 3u^2<A\\
                    (u,109m)=1,\ N=A-3u^2=1\bmod81}} f(N)=1\ }.
\]
The sign class here is \(u=\pm10\bmod27\).
The normalized calculation peaked at 200 states.

To find the mask, encode a minus Legendre sign by one.
For every prime \(5\le q\le1024,\ q\ne109\), require
\((24m/q)=-1\). Together with the odd factor count this
is a binary system of rank 170 with 90 free columns.
Use seeded linear combinations of the dependencies and
check the size, residues and sign counts. A preliminary
search found an odd target child at draw 3,966 with even
total. Requiring the two additional odd totals gave the
displayed witness at draw 36,478. The construction uses
exact checks for acceptance. It estimates no prime density
from this adaptive choice.

## Sieve, size and localization

Because \(3A=24m\cdot109^{2e}\), the sign conditions
exclude every prime through 1,024 other than two, three
and 109. Parity, the class modulo three and \(109\nmid u\)
exclude those three as well. The first larger unhandled
prime admitting a root is 1,039. The bit has no proven
extension to the entire TF24 sieve. A dense matrix with
one column per prime for the full 1,077,869-prime wheel
would alone use over 145 GB at one bit per entry. Full
rank and an accepted product at that scale are open.

On the [original TF24 class](quadratic_line_radius_strip_square_budget.md),
74 of the 169 unit-root tests through 1,024 are nonsquares
and one is singular. Moreover **each** \(\ell\mid m\)
prevents \(N=1\bmod\ell\), since \(N=-3u^2\bmod\ell\)
and \((-3/\ell)=-1\). Thus that original class contains
no labels from this center.

There is a different fixed class with the same cubic
certificate. Keep 5 modulo eight, 1 modulo \(3^{69863444}\),
2 modulo 49 and 1 modulo \(109^2\). At three,
\((A-1)/3=1\bmod3\), giving both unit lifts and the
indicated sign. At seven \(A=1\bmod7\) so \(u^2=2\bmod7\).
At 109, \(-3\) is a square. At all other wheel primes
choose \(C'=A-3b^2\bmod q^2\) with \(b=1\), using
\(b=2\) if the first residue would vanish modulo \(q\).
This gives a unit label and two unit roots in every
case. Set \(W=3^{34931722}P_{24}\) as in the square-step
construction. The resulting \(2^{1077870}\) odd parameter
classes modulo \(2W^2/3\) each have more than \(2^{6008935}\)
positive representatives below \(\sqrt{X/12}\).
They yield over \(2^{7086800}\) distinct TF24 labels in
\((X/2,X)\) and meet every condition of the
[cubic test](quadratic_line_radius_strip_third.md).
The parity on just this smaller set remains unknown.

Even the correction sources cannot directly land on
the needed three-adic class. For \(N=109^{2e+1}y^2\)
the size equation gives \(y\le\sqrt{8m/109}\), at most
814 bits. But the smaller of the two roots of
\(y^2=109^{-2e-1}\bmod3^{600}\) has **949 bits**.
The replay raises the square target to
\((3^{599}+1)/2\) and checks the result. The target
is 1 modulo three and hence lies in the group of order
\(3^{599}\). This also excludes the larger proof modulus.

The construction removes the preliminary large prime
search. The complete target child still ranges over
more than \(2^{166096398}\) positions, using
\(u<\sqrt X/2\) and dropping at most a fraction
\(1/109+129/1024\) plus boundary errors for the known
divisors. Literal enumeration and the missing restricted
parity prevent assigning an end-to-end gain. The existing
90.23–101.97 modeled T4-days for the two proof paths
apply to certified-step labels only. The
[direct projection](quadratic_line_radius_strip_square_budget.md)
for a whole such class under Dirichlet GRH remains
664,219–747,038 T4-years. The next test is to preserve
a nonzero sign class while adding enough of the remaining
small-prime conditions to bound the cost of their deletion.

## Checks and reproduction

At \(p=13,37\) all 315 and 333 toy counts agreed with
the ideal formula. Among \(v\ge p\), 79 of 313 and 154
of 327 were unique, with 97 and 188 odd respectively.
The primitive-pair restriction changed 18 and 25 parities.
Separate raw Euler controls give \(a(5)=1,a(29)=0\).
The complete replay uses the stored witness. Append
\(\texttt{--search}\) to repeat the seeded construction.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_small_pivot.py
~~~

Seven M4 runs including the preliminary class census,
both searches and additional controls used .03, .74,
2.75, .28, .32, .05 and .20 CPU seconds. Total 4.37 CPU
seconds, 25.32 summed wall seconds at low priority and
20,676,608 bytes peak RSS. The last verification took
.22 wall seconds. No GPU, training or cloud runs.
