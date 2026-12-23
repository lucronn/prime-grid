# Coupled grids · Unconditional mass and nonempty profiles

## Question and scope · 2026-12-19

Reset the notation for the [unmasked coupled grid](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md).
Can a validated binary profile on canonical low residues
be nonzero often enough to force large binary rank, without
using any hypothesis on primes? Charge multiplicity at an
individual signed slot by the ideal factors of a uniformly
chosen oriented representation. First bound small-ideal
divisibility on the actual high shell. Then use the
[singleton estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeissingleton.md)
to control cancellation within each profile coordinate.
The [earlier calculation and replay](quadratic_line_radius_strip_singular_grid_cmspinoddeismass.md)
use a frozen-prime law. The bounds here use the coupled
draw with both high coordinates moving.

Use \(K=166490646,\ d=111490646,\ T=2^K,\ D=2^d\)
and \(q=2^s,\ B=2^b,\ s+b\le24\) as in the grid proof.
Let \(M\) be the sum of integer contributions over the
grid, \(m_j\) the multiplicity at a signed position \(j\),
and \(S\) the number of occupied positions. Use the
[twelve orientations](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
of every integer contribution. Their union over all grids
is exactly the set of \(\gamma\in\mathcal O_E\) with
\[
 T/4\le y(\gamma)<T,\qquad 3\nmid y(\gamma),\qquad
 x(\gamma)=1\bmod4,\qquad
 H(\gamma)=2y(\gamma)^2-x(\gamma)^2=D-1\bmod2D .
\]
Here \(E=\mathbb Q(\sqrt2,\omega)\), \(\omega^2+\omega+1=0\),
\(\epsilon=1+\sqrt2\), and \(H\) is the absolute field norm.
Write \(\mathbb E_\gamma\) for the **uniform** law on that
set. Thus slots are weighted by \(m_j\) in this expectation.

The bounds below give
\[
   \mathbb E_\gamma\Omega_E((\gamma))<30,\qquad
   \mathbb E_\gamma\log_2 m_j<22.32 .
\]
At \(s=14,\ b=3\) the probability of a nonzero validated
profile exceeds \(2^{-22.3}\). With \(l=49966882\)
and the low center public this implies mean binary rank
greater than \(2^{2l-43}\). The event uses every occupied
canonical coordinate. The total parity of the profile
may still vanish and the occupied slots may be composite.

## Every small ideal has the expected divisibility density

Put \(Z=2^{53000000}\). For an integral ideal \(\mathfrak a\)
of norm \(n\le Z\), prime to six, one has
\[
   \Pr_\gamma(\mathfrak a\mid(\gamma))
                 =\frac{1+\rho_{\mathfrak a}}{n},\qquad
                 |\rho_{\mathfrak a}|<2^{-249980}.            \tag{1}
\]
No independence of the ideal events is needed.

By the [class number calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
write \(\mathfrak a=(\alpha)\), and multiply this generator
by a power of \(\epsilon\) so the two absolute complex
embeddings differ by at most a factor \(\epsilon\).
Their product is \(\sqrt n\), so their maximum is below
\(2 n^{1/4}\). Substitute \(\gamma=\alpha\beta\).
The volume of the real shell in \(\beta\) is divided by
\(n\), the determinant of multiplication. The operator
norm of multiplication in the metric \(\sqrt y\) is
at most \(2n^{1/4}\), since
\[
  y(\gamma)=
  \frac{\epsilon^{-1}|\sigma_+\gamma|^2+
        \epsilon|\sigma_-\gamma|^2}{2\sqrt2}.
\]

For explicit error bounds use the
[whole-shell Fourier calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
with the new cube parameter \(R=2^{14000000}\),
\(B_0=2^{d/2+1},\ P_0=D/B_0\). Tile in the \(\beta\)
coordinates by cubes of side \(3B_0R\). Multiplication
by \(\alpha\) permutes the classes modulo \(3B_0\),
including the associated low norm bit modulo \(2B_0\),
since adding \(B_0\) times an integral vector preserves
that bit. Thus there are again \(54B_0^3\) allowed low
classes and the same zero-frequency density. On the
dyadic side the norm condition for \(\beta\) is now
\(H(\beta)=n^{-1}(D-1)\bmod 2D\). Its low norm is
fixed and odd. The half-gradient has an odd component,
by the chain rule and invertibility of multiplication
modulo two. The sign and the condition at three are
already fixed on each low class.

For clarity, in the nonzero-frequency estimate the joint
map from residue \(r\) of \(\beta\) and odd multiplier
\(\mu\bmod Q\), \(Q\mid P_0\), still factors through
\(3\mu H(r)/r\) in the same trace matrix. The matrix has
determinant 36, allowing at most four preimages modulo
\(Q\). The absolute norm of the intermediate element is
\((3\mu)^4H(r)^3\), allowing at most eight multipliers.
Each fixes \(r\bmod Q\). The change of odd norm target
therefore leaves the interval-sum bound unchanged.
The relative error per cube is at most
\[
 \frac{72\cdot32}{54}\frac{B_0}{R^4}
        \sum_{Q\mid P_0,\ Q>R}(3+\log Q)^4
                              < 2^{-254540},
\]
using fewer than \(2^{26}\) terms each below \(2^{104}\).
Smaller nontrivial conductors vanish by complete periods.

The image of a cube has diameter in \(\sqrt y\), divided
by \(\sqrt T\), at most
\(16 B_0 R n^{1/4}/\sqrt T\le2^{-249995}\).
Using interior and intersecting cubes and expanding the
fourth powers at normalized radii \(1/2,1\) costs at most
32 times this diameter in relative volume. These estimates
apply also to the denominator \(n=1\). Taking the ratio
proves (1). Using a generator of the ideal is what makes
the geometric loss proportional to \(n^{1/4}\).

## A logarithmic charge with explicit constants

Let \(\mathfrak P\) range over prime ideals of \(E\),
write \(p_*=\mathrm N\mathfrak P\) and
\(e=v_{\mathfrak P}((\gamma))\). Only primes away from
two and three occur. Indeed \(H\) is odd and the
coordinate identities give \(H=1\bmod3\) on the selected
shell. Put \(x=\log_Z p_*\), \(\sigma=1+1/\log Z\)
with unbased logarithms natural. Then
\[
    \sum_{\mathfrak P} e x=\log_Z H(\gamma)
        <\frac{332981293}{53000000}<6.283 .                  \tag{2}
\]
The weighted first-power sum satisfies
\[
 \begin{aligned}
 \sum_{\mathfrak P\nmid6,\ p_*\le Z}
            \frac{\exp(-x)}{p_*}
 &\le \log\zeta_E^{(6)}(\sigma)\\
 &=\log\big((1-4^{-\sigma})(1-9^{-\sigma})
      \zeta(\sigma)L_8 L_{-3} L_{-24}\big)<16.63 .
 \end{aligned}                                                \tag{3}
\]
Here \(L_a=L(\sigma,\chi_a)\). The Euler identity follows
from the three quadratic subfields. There is one prime
of norm four above two and one of norm nine above three.
The higher prime-power terms in the logarithm are
nonnegative.

For the numerical upper, \(1<\sigma<1+10^{-7}\).
The character partial sums for \(8,-3\) starting at
a period boundary are at most one. Sum one period at
eight and four periods at three, bounding the tails by
the first unused reciprocal powers:
\[
 \begin{aligned}
 L_8&\le 1-3^{-\sigma}-5^{-\sigma}
              +7^{-\sigma}+9^{-\sigma}<.721,\\
 L_{-3}&\le \sum_{j=0}^3
          ((3j+1)^{-\sigma}-(3j+2)^{-\sigma})
            +13^{-\sigma}<.654 .
 \end{aligned}
\]
Pairing each negative block of \(\chi_{-24}\) with the
next positive block gives
\(L_{-24}\le1+1/5+1/7+1/11<1.434\).
Use \(1-4^{-\sigma}<.751,\ 1-9^{-\sigma}<.889\)
and \(\zeta(\sigma)\le1+\log Z<36736802\) in (3).

For repeated factors the complete reference sum is
\[
 \sum_{\mathfrak P\nmid6}\sum_{k\ge2}p_*^{-k}
       \le4\sum_{p\ge5\ {\rm prime}}\frac1{p(p-1)}
       \le\sum_{j\ge2}\frac1{j^2}<.674 .                      \tag{4}
\]
The last bound uses the terms \(j=2,3,4\) and the
integral from four to infinity. For \(p_*\le\sqrt Z\)
only powers through \(k_0=\lfloor\log_{p_*} Z\rfloor\)
are covered by (1). If a larger exponent occurs then
\(\mathfrak P^{k_0}\mid(\gamma)\) with
\(p_*^{k_0}> Z^{k_0/(k_0+1)}\ge Z^{2/3}\).
There are at most \(4\sqrt Z\) such primes and at most
\(2K+1\) factors altogether. The expected total number
of missed powers at these small primes is therefore
below \(2^{-8000000}\), by (1) and a union bound.

For \(\Omega_E=\sum e\), charge \(2ex\) to each prime.
For \(x\ge1/2\) this covers \(e\). For \(x<1/2\)
the remainder is at most
\(\exp(-x)[e\ge1]+(e-1)_+\), since
\(1-2x\le\exp(-x)\). Applying (1) through (4) gives
\[
 \mathbb E_\gamma\Omega_E
    \le2\cdot6.283+(1+2^{-249980})(16.63+.674)
                      +2^{-8000000}<30 .
\]

To charge actual slot multiplicity, the
[relative ideal formula](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
gives \(m_j=a(I)/2\), where \(a(I)\) counts ideals
above the relative norm ideal \(I=(\gamma\bar\gamma)\).
At a split place with exponents \(e_1,e_2\), the factor
is \(1+e_1+e_2\le(1+e_1)(1+e_2)\). The nonsplit factors
on the support are one. Thus
\[
             \log_2 m_j\le-1+\sum_{\mathfrak P}\log_2(e+1).
\]
Now charge only \(ex\) per prime. For \(x\ge1\) this
covers the whole term. At \(1/2\le x<1\) and \(e\ge1\),
\[
       \log_2(e+1)-ex\le\max(1-x,\log_2 3-2x)
                           \le\exp(-x).
\]
Indeed all increments after \(e=2\) are at most
\(\log_2(4/3)-x<0\). The second comparison holds at
\(x=1/2\) for the second term and improves as \(x\)
increases. Finally for \(x<1/2\) use
\(\exp(-x)[e\ge1]+.585(e-1)_+\) as the remainder,
since successive increments after the first cost at
most \(\log_2(3/2)<.585\). This handles powers above
the cutoff at large primes without assuming any
divisibility estimate beyond \(Z\). Consequently
\[
 \mathbb E_\gamma\log_2 m_j
   \le -1+6.283+(1+2^{-249980})(16.63+.585\cdot.674)
                    +2^{-8000000}<22.32 .                    \tag{5}
\]

## Occupied positions, nonzero rows and rank

Each integer contribution gets exactly twelve orientations.
Thus by Jensen and (5),
\[
       \frac{\mathbb E_{\rm grid}S}{\mathbb E_{\rm grid}M}
        =\mathbb E_\gamma\frac1{m_j}
        \ge2^{-\mathbb E_\gamma\log_2m_j}>2^{-22.32}.
\]
The [whole-shell mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
and partition into bands give
\(\mathbb E_{\rm grid}M>1.37qB\). Since \(S\le4qB\)
this already gives \(\Pr(S>0)>(1.37/4)2^{-22.32}\).

At \(s=14,\ b=3\) the stronger deterministic ceiling
is \(S<1.27qB\). At height \(y\) the signed interval
has length \(2\sqrt2 q y/T\) in slot units. The
selector removes one class modulo three, leaving at
most \((4\sqrt2/3)q y/T+2\) integer positions.
The grid's average \(y/T\) is below
\(5/8+3/(8B)=43/64\), proving the ceiling. Thus
\[
               \Pr(S>0)>(1.37/1.27)2^{-22.32}.
\]

Use one canonical representative per integer contribution,
chosen by the low orientation and whole sign. For the
binary profile recording the validated parity at every
canonical low tuple, a nonempty grid with no repeated
low tuple gives a nonzero row. The
[singleton loss](quadratic_line_radius_strip_singular_grid_cmspinoddeissingleton.md)
is below \(2^{-339}\) even over 4,096 grids.
Thus a nonzero row has probability above \(2^{-24}\)
on the general law and above \(2^{-22.3}\) at
\((s,b)=(14,3)\), including that loss.

Fix the public \(y_0\bmod m^2\) with \(m=2^{49966882}\).
Put all remaining high inputs in the rows of a matrix over
\(\mathbb F_2\) and the canonical low tuples in its columns.
Choose a column basis for each public input, of size
\(r_{\rm bin}\). Every nonzero row is nonzero on at least
one of those columns. On a good low pair its conditional
hit probability is at most \(11 qB/m^2\) by the
[one-coordinate estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeissingleton.md).
The unconditional probability of any actual tuple on a
bad pair is below \(2^{-339}\), charged once across all
chosen columns. Therefore at \(s=14,\ b=3\),
\[
       \mathbb E r_{\rm bin}
         \ \ge\ \frac{(2^{-22.3}-2^{-339})m^2}{11qB}
         \ >\ 2^{2l-43}.
\]
The same conclusion follows for any finer public words
with conditional hit upper \(11qB/m^2\) on each good
column. In particular the [two-word calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeishighwords.md)
uses 9,000,000 further low center bits and 300,000
normalized norm bits. The column basis may change with
the exposed words. Only its mean size enters the bound.
This is an averaged lower bound for the validated profile
matrix. A single read of its row sum has different
information requirements. A second paper review
checked the balanced generator, uniform density,
Euler factors, both logarithmic charges and the
conversion to mean rank. With the extra leading
coordinates of the [finer partition](quadratic_line_radius_strip_singular_grid_cmspinoddeishighwords.md)
use \(12qB/m^2\) in place of \(11qB/m^2\). The
mean rank still exceeds \(2^{2l-43}\).
