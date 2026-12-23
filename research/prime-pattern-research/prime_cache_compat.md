# Residue flexibility and a limit for wheel-only alias covers

## Scope and control

Keep the [23-shift sampler](prime_cube_compact.md) and the
[arm queries](prime_project_arms.md), with the full odd
primorial \(W\) through \(2^{20}\). Compare the original unit
assignment with any [replacement assignment](prime_cache_period.md)
chosen before the random draw. Require the same label count,
prime moment bounds, ordinary mark losses and signed proof
price. For a physical period \(U\) divisible by 32, ask how
many consecutive nonzero physical multiples can be ruled out
using **all the independent unary projections** at the fixed
wheel, including the dyadic one. A single surviving formal
multiple defeats this particular exclusion proof at that lag.
It does not establish the existence of an actual false pair.

## Compatibility

Choose \(n_3=1,\ n_5=2\) and arbitrary units \(n_p\) at the
other wheel primes. Set \(D=2^d,\ d=164585019,\ m=2DW\).
CRT gives a unique odd \(0<c_0<2W\) with
\(Dc_0=1+n_p\bmod p\) for every odd wheel prime. In particular
\(c_0=0\bmod p\) is legitimate when \(n_p=-1\bmod p\).
The unit used in the progression estimates is the **label**
\(N_e=Dc_e-1\), with
\[
 c_e=c_0+2W\left(\left\lceil3X/(4m)\right\rceil
                         +a+e\cdot\Delta\right).
\]

* The same two-step slack above \(3X/4\) at the origin
  preserves all interval and size bounds. Tag differences
  and the rounding law depend only on the step and shifts.
  At each [box modulus](prime_cube_seven.md) the added
  determinant factors have all prime divisors on the wheel,
  so every coordinate is still reduced. In the
  [joint sieve](prime_cube_joint.md) off-wheel local counts
  depend on the differences, since the common intercept
  translates all forbidden roots equally. The Fourier
  transfer works for arbitrary bounded functions on the
  resulting label intervals.
* The [norm argument](prime_cube_certificate.md) needs
  \(N=7\bmod24\) and \(N=-1\bmod D\). Both hold. Every
  possible extra ordinary mark \(pf^2\) with \(f>1\) has
  \((f,m)=1\), hence \(f>2^{20}\). In the cofactor estimate
  the prime now lies in the reduced class obtained by
  multiplying the label class by \(f^{-2}\bmod m\).
  The endpoint and tail budgets follow verbatim.
* At prime labels \((5/N)=-1\) by reciprocity. For a root
  of \(t^2-3t+1\), Frobenius sends \(\alpha\) to its
  inverse and \((\alpha+1)^2=5\alpha\). Taking the norm
  gives \(\alpha^{(N+1)/2}=-1\). Conversely a zero trace
  at \((N+1)/4\) forces order with two-part \(D\) at each
  prime divisor, all coprime to ten. The original distance
  contradiction applies. At fixed shifts, \(c_e\bmod D\)
  is still uniform on odd residues because the anchor
  length is divisible by \(D/2\). The signed implementation
  \(S_i=-(-1)^iV_i\) is an integer identity. The leading
  bit of \(c_e\) and the number of terminal doublings are
  fixed, so both trace prices and the [input formula](prime_project_postcost.md)
  apply with the new representative.

This preserves the conditional .53280652 floor at 23 full
arms under the stated assumptions, including Dirichlet GRH,
zero prior exclusions and a correct affordable reader. Charge
the changed CRT and filtering work to acquisition.

## A uniform upper bound on the first unexcluded lag

For every such assignment and every positive \(32\mid U\)
there is some \(1\le h\le2^{55}\) for which \(hU\) is in
**every** local difference set. At the dyadic modulus all
multiples of 32 pass. Indeed the possible \(4x^2\) with
odd \(x\) are exactly \(4\bmod32\) modulo \(2D\), and for
each of these the complementary value divided by three is
\(1\bmod8\), an odd square. Here and below the tests concern
only local projections.

Let \(b_p\) count forbidden classes of \(h\bmod p\). They
come in opposite pairs and never include zero. At \(p\mid U\)
there are none. At other odd wheel primes use the
[character calculation](prime_cache_unary.md). The following
groups list upper bounds. Unlisted primes through 227 have
none.

| Group | \(b_p\) at most | Primes |
|---|---:|---|
| A | 2 | 3, 5 |
| A | 4 | 7 |
| A | 6 | 11 |
| A | 8 | 13 |
| B | 2 | 17, 29, 41, 53, 61, 71, 83, 89, 101, 107 |
| B | 4 | 47, 59 |
| B | 6 | 23, 37 |
| B | 2 | 113, 131, 137, 149, 167, 173, 179, 191, 197, 227 |
| C | 2 | \(227<p\le2^{20},\ p=2\bmod3\) |

For the small table it suffices to evaluate
[the difference sets](prime_cache_period.py) once per unit
square class, since scaling \(n\) by a nonzero square scales
the whole set. At 13 the two coordinate sets for \(n=1,2\)
are \(\{0,1,4,10\}\) and \(\{1,3,12\}\), giving respectively
four and eight omissions. Let \(\rho_J=\prod_{p\in J}(1-b_p/p)\),
\(s_J=\sum_{p\in J}b_p/p\). Substituting the table gives
\[
 \rho_A>.0149,\quad \rho_B>.29,\quad s_B<9/8,\quad s_C<.943.
\]
For the last check, the 41,024 inert primes from 113
through \(2^{20}\) have sum of \(2/p\) below 1.067704.
Subtract the last ten primes in B. The count and bound
can be reproduced by striking multiples starting at each
prime's square through 1024 and rounding \(2/p\) upward
on a \(2^{-40}\) grid before summing.

Let \(Z_J(h)\) count violated primes in group \(J\),
\(I_A=[Z_A=0]\), and
\(Q_4(z)=\sum_{j=0}^4(-1)^j\binom zj\). Pointwise,
\[
 [Z_A+Z_B+Z_C=0]\ \ge\
 I_A\left(Q_4(Z_B)(1-Z_C)-\binom{Z_B}5\right).
\]
For \(Z_C=0\) this is lower Bonferroni. Otherwise it follows
from \(Q_4\ge0\). Over a complete CRT period the mean of the
right side is at least
\[
 \rho_A\left(\rho_B(1-s_C)-e_5(B)\right),
\]
where \(e_5(B)\) is the fifth elementary symmetric sum of the
\(b_p/p\) in B. Indeed \(Q_4\) upper bounds the no-violation
indicator. The independence here is exact CRT counting.

Use the table maxima to bound \(e_5\). Separate 23, 37 and
17, and average the 21 remaining entries by Maclaurin's
inequality, or by repeatedly balancing pairs at fixed sum.
The average is below .028 since
\((9/8-6/23-6/37-2/17)/21<.028\). Thus
\[
 e_5(B)\le [z^5](1+.261z)(1+.163z)(1+.118z)(1+.028z)^{21}
             <.006 .
\]
The mean is therefore above
\(.0149(.29\cdot.057-.006)>.00015\).

Count now on \(1\le h\le H_0\). For each prime in A expand
its survival function either as a sum of allowed classes or
as one minus the forbidden classes, taking the shorter.
This costs at most \(1,3,3,5,5\) terms respectively, using
the two possibilities at 13 and allowing \(b_p=0\). Group B
has at most 60 forbidden classes in total. Its degree-\(j\)
term costs at most \(\binom{60}j\) progressions, selecting
classes at distinct primes. The sum through four is 523,686
and the degree-five count is at most 5,461,512. With the C
factor this gives at most
\[
 R=225\left(82049\cdot523686+5461512\right)
\]
signed CRT terms. Nonzero classes pair with their negatives
at the same modulus and sign. Each pair has discrepancy at
most one in the positive interval, since in the residual
fraction of a period there is at most one hit before the
midpoint and at least one after it. Only one term can be
the zero class, choosing no forbidden residue and the zero
option at every allowed-class expansion. So the total
discrepancy is at most \((R+1)/2<4.9\cdot10^{12}\).
At \(H_0=2^{55}\) the main contribution exceeds
\(5.4\cdot10^{12}\). This proves the claim.

The [continuous rectangle bound](prime_cache_rect.md)
requires total gap at least one on the broad label band.
Every gap justified solely by the projections is at most
\(2^{55}U/X\). Thus even a mixture of those certified
rectangles costs at least **\(X/2^{60}\) normalized dense
positions**, counting \(U/32\) per product. This leaves
room for improving the finite cover. An affordable reader
needs a way to avoid dense traversal.

## Explicit input count

Even after all unary filters, a full clipped rectangle
takes more than \(2^{166014375}\) unary records to enumerate.
For \(p\ge5\) put \(\chi\) for the quadratic character and
\(\lambda=\chi(-3)\). The conic has \(p-\lambda\) points.
Counting the zero second coordinates or zero first coordinates
separately gives
\[
 2\nu_x=p-\lambda+1+\chi(n_p),\qquad
 2\nu_y=p-\lambda+1+\chi(n_p/3).
\]
For either coordinate \(i\) set
\(\eta_i=\prod_{5\le p\le2^{20}}\nu_i(p)/p\) over primes.
The [wheel ratio](prime_cube_wheel.md) is below 25, so
\[
 2^{-82023}\frac3{25}
       <\eta_i<2^{-82023}(25/3)^3 .
\]
This uses \(1-1/p\le2\nu_i/p\le1+3/p\le(1-1/p)^{-3}\).
At three the projected fractions are \(2/3,1\). Odd \(x\)
and \(y=\pm3\bmod16\) then give
\[
 U_x+U_y=2^k\left(\frac{\sqrt{7/32}}3\eta_x
                       +\frac{\sqrt{7/24}}8\eta_y\right)\ \pm3W.
\]
Each CRT progression costs at most one endpoint error.
The total lies strictly between \(2^{k-82029}\) and
\(2^{k-82015}\), where \(k=166096404\). This count concerns
a literal enumeration of the projected inputs. Both limits
are analytic, with no new search or hardware timing.

