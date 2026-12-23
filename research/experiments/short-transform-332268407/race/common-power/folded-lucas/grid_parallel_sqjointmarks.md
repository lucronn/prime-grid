# A joint grid calculation with 157,282 guaranteed prime groups

For \(J=201326595,\ E=3^J\) consider
\[
                  2\cdot3^E=t^2+p s^2 .
\]
There are **157,282 specified, disjoint residue classes of t** modulo
\(27\cdot2^{28}\) in which a solution exists with p prime and
\(p>10^{192114379}\). The primes from different classes are distinct.
Use signed t with \(t=1\bmod3\) and positive s. The class
\(t=1\bmod(27\cdot2^{28})\) is one example.

The calculation yields residue classes. Finding an individual solution
\((t,p,s)\) remains open. **E itself has 96,057,198 decimal digits.**
Direct enumeration and writing out \(2\cdot3^E\) are infeasible.
For the first class, 47 divides \(2\cdot3^E-1\) exactly once, so
\(t=1\) cannot give its guaranteed solution. The [EFF rules](https://www.eff.org/awards/coop/rules)
require an explicitly identified prime with a reproducible deterministic
proof. The calculation falls short of that requirement.

[Single-thread replay](grid_parallel_sqjointmarks.py) ·
[Integer walks](grid_parallel_sqfold.md) · [Class-order argument](grid_parallel_sqfamily.md) ·
[Ternary directions](grid_parallel_sqphase.md)

## Tests on numbers of a practical size for the prize

I also computed the new groups for two prime exponents e, then used
the results to select numbers with a direct Lucas proof available.
Write \(e=f+2a,\ a=115605504\). For each even j with
\(|j|<\sqrt{2\cdot3^f}\), put
\[
 Y=3^a,\quad t=1+jY,\qquad n_j=2\cdot3^fY^2-t^2 .
\]
All labels have 110,315,692 to 110,315,698 digits. They occupy
\(t=1\bmod27,\ t=1+j\bmod2^{19}\). Select the positions in cells
with odd parity after removing the inherited prime 5. A cell includes
positions outside this strip. To compare with uniform selection, fix
the selection count among those passing trial division through 65,536,
then look at survival through four million.

| e | f | All positions | Selected | Through 65,536, all / selected | Through 4 million, all / selected | Selected survivors expected |
|---:|---:|---:|---:|---:|---:|---:|
| 231,211,027 | 19 | 48,213 | 315 | 7,612 / 82 | 5,562 / 60 | 59.92 |
| 231,211,031 | 23 | 433,919 | 4,198 | 68,205 / 937 | 49,889 / 682 | 685.37 |

An independent calculation checked all 4,513 selected positions.
There were 742 survivors against 745.29 expected. All 55,451 survivors
have a suitable witness for the [exact Lucas test](grid_parallel_sqfold.md)
using auxiliary primes through 109. Their primality remains unresolved.
The selector showed no advantage in this comparison.

At smaller sizes I used \(f=11,13,15\), the same within-strip comparison
after screening through 719, and evaluated primality. Each positive was
verified with the Lucas endpoint. The modulus 9 test uses shifts
\(a=48,96,\ldots,432\) and \(B=1+v_2(a/3)\). The modulus 27 test uses
\(a=504,1008\) and \(B=2+v_2(a/126)\). The smaller trials use the raw
parity before lower-order corrections.

| Ternary modulus | Screened | Selected | Primes | Selected primes | Uniform mean | Reference SD |
|---|---:|---:|---:|---:|---:|---:|
| 9 | 18,220 | 9,399 | 603 | 308 | 312.34 | 11.77 |
| 27 | 4,033 | 1,819 | 35 | 19 | 16.86 | 2.91 |

## Why the two coordinates transfer together

For \(e=2m+1\) let \(n_t=2\cdot3^e-t^2>0\) for odd t signed
\(1\bmod3\). A mark means that the number of positive solutions
\(x^2+y^2=n_t\), x odd, is odd. Since \(n_t=5\bmod24\), Gaussian
factorization gives a mark exactly at \(n_t=p s^2\) with p prime
and \(v_p(s)\) even. In particular \(p=5\bmod24\).
A cell records the parity of the number of marks it contains.

The earlier [three-branch walk](grid_parallel_sqfold.md) generates
every incidence once with all coordinates \(1\bmod3\).
At depth zero start with \(w=(t,x,y)=(1,1,-2)\). For each of the
three choices of a single sign flip \(D_i\), use the integral matrix
\[
            L_i=(3I-2\mathbf1\mathbf1^\top)D_i .
\]
All scale squared norm by nine. The target is the histogram of
**signed** t modulo \(2^B 3^h\), with \(B\ge2\) and \(h\le3\).
The same sign applies in both residues.

At depth at least one the residues of w lie on the cone
\(w^\top w=0\bmod3^h,\ w_j=1\bmod3\). Let \(M_i\) be the branch
matrices on this finite set over \(\mathbf F_2\), \(M=\sum_i M_i\).
For \(h=2,3\), R multiplies the three coordinates simultaneously
by \(1+3^{h-1}\) modulo \(3^h\). It commutes with each branch.
The projector \(P=R+R^2\) keeps differences among the three lifts.
After summing over x and y, the complementary projector
\(I+R+R^2\) repeats the total at each lower-precision t across its
three lifts. For \(h=1\) there is only one state and we use \(P=I\).

| \(3^h\) | Cone size | Rank of P | Order of M on the image |
|---:|---:|---:|---:|
| 3 | 1 | 1 | 1 |
| 9 | 9 | 6 | 3 |
| 27 | 81 | 54 | 126 |

The replay checks the matrix powers on **every column**. An additional
identity gives one more binary bit. For each i,
\[
 M^{126}P=P,\qquad
 \sum_{a=0}^{125} M^{125-a}M_i M^aP=0 .
\]
For the one-state case the sum has 126 identical terms. The other
cases use 126 simultaneous updates \(V_i\gets MV_i+M_iU\),
\(U\gets MU\), starting at \(V_i=0,\ U=P\).

For the binary coordinate use the three integers
\(b=((t-1)/2,(x-1)/2,y/2)\). Store a point by the formal series
\(\prod_{j=1}^3(1+X_j)^{b_j}\) over \(\mathbf F_2\), discarding
total degrees at least \(D=2^{B-1}\). This works for negative exponents
by inversion. Each branch acts affinely on b with linear part
\(L_i=I\bmod2\). Its action on series multiplies by a series of
constant term one and substitutes for \(X_j\) a series with linear
term \(X_j\) and constant term zero. Its degree-preserving part is
therefore the identity.

The joint operator has degree-preserving part \(M\otimes I\). In its
126th power the degree-one increase is a sum of single insertions
of one branch's binary correction. Its ternary factors are precisely
the zero sums above. On the image of P the 126th power is \(I+H\),
where H raises degree by at least two. In characteristic two,
\((I+H)^{2^{B-2}}=I+H^{2^{B-2}}=I\) after truncation. Recombining
the three levels gives a period dividing
\[
                         126\cdot2^{B-2}
\]
in **depth** for the joint histogram. For \(h=2\) alone, three steps
raise degree by at least one after subtracting the identity, giving
the alternative period \(3\cdot2^{B-1}\).
Setting \(X_2=X_3=0\) recovers the t histogram because
\((1+X_1)^u,\ 0\le u<D\) are a basis and \((1+X_1)^D=1\) modulo
\(X_1^D\).

Independent walks on finite residues agreed at the predicted period
for \(h=3,\ B=3,4,5\), for all starting depths 1 through 17.
Halving that period gave disagreements in all 51 comparisons.

## Removing inherited primes

For \(t^2+p s^2=2\cdot3^e\), the ideal of \(t+s\sqrt{-p}\) in
\(\mathbf Q(\sqrt{-p})\) equals \(\mathfrak q_2\mathfrak q_3^e\).
Here two ramifies and three splits. Only one prime over three occurs
since t is a unit there. The class of \(\mathfrak q_2\) has order two
since norm two is impossible. Consequently \(\mathfrak q_3\) has
class order \(2d\) for some \(d\mid e\). The two choices above three
are conjugate, and the units are signs. Hence each p gives at most
one signed t on the entire sphere.

For \(e=3d'\), all marks with \(d\mid d'\) occur by cubing a mark
from \(d'\) and dividing the result by two. In fact the lower ideal
is principal since \(d'/d\) is odd. The real and imaginary coordinates
change to
\[
           t'=2t^3-3^{d'+1}t,\qquad s'=s(2t^2-3^{d'}).
\]
The multiplier of s is \(3t^2/2\bmod p\), a unit. This proves
preservation of the mark condition in both directions. Reverse the
overall sign as necessary to make the new coordinate 1 modulo three.
The map on a residue class only needs its two residues and the
coefficient \(3^{d'+1}\) in the same moduli.

At \(B=28\), the replay verifies
\[
       E=27,\quad E/3=9\pmod{126\cdot2^{27}} .
\]
The joint tables therefore equal those at 27 and 9. The coefficient
in the cubing map agrees at both precisions as well. Since E is a
power of three, removing the cubed table leaves exactly the marks
of order \(2E\). At exponent 27 the largest possible t is 3,905,277,
so distinct source coordinates already separate up to signs modulo
\(2^{28}\).

The two integer walks and an independent divisor-count sieve using
[Prime Grid](<../../../../../../Explore Prime Grid.html>)
agreed on 157,307 marks at exponent 27 and 25 at exponent 9.
Removing the images of the 25 leaves 157,282 distinct odd cells.
Their bitset, indexed by \(\lfloor |t|/2\rfloor\) at exponent 27
and packed low bit first, has SHA-256
`52dd7dfe1ce6d45c01fcce50b9972029cec538acecb37f8c3d8373c81a80e5e8`.
Of these cells, 17,385 have signed \(t=1\bmod27\).

To bound their primes, the discriminant is \(-4p\). A reduced form
\([a,2b,c]\) has \(a\le X=\sqrt{4p/3}<p\) and \(b^2=-p\bmod a\).
The reduced range fixes at most one b per residue. For each odd prime
power there are at most two roots, and at two there is at most one
since \(-p=3\bmod4\). Thus
\[
     2E\le h(-4p)\le\sum_{a\le X}\tau(a)\le X(1+\log X).
\]
Substitution of \(10^{192114379}\) for p makes the right side less
than \(0.981\cdot2E\) by interval arithmetic. Each guaranteed prime
therefore has at least 192,114,380 decimal digits.

## Why the first location can fail

For the first group \(E=995\bmod(47\cdot46)\), hence
\(2\cdot3^E-1=423\bmod47^2\). An odd valuation at 47 excludes
the required representation with a different p. Testing exact
valuation one at primes through 65,536 eliminated **90,452** of
the 157,282 least-absolute representatives. The other 66,830
are unresolved. This experiment tests one coordinate per class.
The classes contain vastly more possible coordinates.

A second control uses \(e=27q\) with q prime. After removing cubes,
the remaining orders are \(2\cdot27\) and \(2e\). For both q below,
the tables for e and \(e/3\) reduce to 27 and 9. The inherited
order-54 marks are obtained from the 157,282 source positions by
raising \(t+s\sqrt{-p}\) to q and dividing by \(2^{(q-1)/2}\).
The multiplier of s modulo p is \(q t^{q-1}/2^{(q-1)/2}\), a unit
since \(q\ne5\bmod24\). The replay uses both real-coordinate
multiplication and the reduced formula modulo 27. XOR removes these
inherited terms even in cells containing many of them.

| q | e | B | Odd cells after cube removal | Odd cells after both removals |
|---:|---:|---:|---:|---:|
| 8,257,537 | 222,953,499 | 17 | 133,370 | 0 |
| 8,716,289 | 235,339,803 | 16 | 106,930 | 121,784 |

The first row shows that all the odd cell readings can be explained
by inherited primes. Even parity still permits pairs of new primes
in any one cell. The second gives distinct underlying primes with
the indicated order. The large size bound above uses the much larger
E and applies to that case alone.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointmarks.py
~~~
