# Finite recurrences for lift parities and moving heights

## Result · 2026-12-19

Consider the actual [high lift word](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplithigh.md)
at one fixed legal group \((y,a)\). Take the parity of
the integer count over every physical signed slot at
each lift. Keep the word in its ordinary finite order,
with no relation imposed between the endpoints.

* A constant-coefficient forward recurrence of order
  \(d\le 2^{50749888}\) forces the word to vanish from
  index \(d\) onward. For a reversible recurrence the
  whole word must vanish.
* If a fixed width-\(w\) linear combination of shifts
  of the word satisfies such a recurrence of order \(d\),
  apply the same conclusion to the original word with
  \(d+w\) in place of \(d\). This includes adjacent
  differences.
* A single nonzero entry sufficiently far from the
  endpoints forces ordinary additive Hankel rank
  above \(2^{50749887}\).

These are unconditional implications about the actual
output, allowing every cancellation. A nonzero output
is a hypothesis where specified. The estimates apply
to any fixed descendant as well. They concern the
dimension of linear recurrences and separated sums.
An implicit arithmetic circuit for one queried bit is
outside their scope.

The proof adapts the [finite trace recurrence argument](quadratic_line_radius_recurrence.md).
The new step is to impose only **one** digit at each
auxiliary prime. A product of two-term exponentials
handles all the possible second digits simultaneously.
This replaces a second copy of the CRT modulus by a
factor of two per slot in the necessary sample length.

## Several arithmetic runs, including different heights

Use \(K=166490646,\ D=2^{111490646}\), the original
wheel \(M\) of bit length 47,693, \(T'=M2^{K-47693}\),
\(q=65536,\ R'=T'/q,\ C=MD,\ L=R'/C=2^h\),
\(h=54952291\). For a fixed group the starts are
\[
                  x_0=a+C t,\qquad 0\le t<L .
\]
At slot \(i\) use \(x=x_0+iR'\), with the
[oriented integer multiplicity](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
at \(x,y\). In particular there are no terms for
\(|x|\ge\sqrt2 y\) or \(3\mid x\).

More generally take \(m\) runs of length \(B\le L\),
\(1\le m\le13\). In each run take legal starts of the
[whole wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
\[
        x_{0,r}(t)=A_r+b_rt,\qquad y_r(t)=Y_r+c_rt,
        \qquad 0\le t<B ,
\]
with integer slopes \((b_r,c_r)\ne(0,0)\).
The slopes and intercepts may differ between runs.
For example choose a legal initial \(y_*\) at least
\(3R'\) below \(T'\), and \(0<a<C\) compatible with it.
Then \(y(t)=y_*+3Ct,\ x_0(t)=a+Ct\) is legal throughout
the full length \(L\). The wheel and dyadic equations
persist and the height stays in its original class at
three. Fixed-height arithmetic subsequences, including
reversals, are also allowed.

Let \(W(t)\) be a scalar over a characteristic-two
field which is zero whenever **all** the corresponding
integer rows are empty. This permits any fixed linear
combination of the actual parities, and arbitrary slot
restrictions within each row. Set \(n=123600m\).
For a homogeneous recurrence predicting every next
term from its preceding \(d\ge1\) terms, the claim is
\[
 \boxed{\displaystyle
  d\le B/2^{34n+3}\quad\Longrightarrow\quad
               W(t)=0\quad(d\le t<B).}                       \tag{1}
\]
If the oldest term has nonzero coefficient, back
substitution gives zero at every index. A fixed linear
state with linear output satisfies a recurrence of
order at most its dimension by Cayley–Hamilton. At
full length the exponent \(h-34n-3\) is 50,749,888
for one run and 321,088 even for thirteen.

## One prime per possible slot

Extend the proposed recurrence forward indefinitely.
Suppose some observed nonzero value occurs at time at
least \(d\). Keep its residue class modulo three within
\([d,B)\). Write this subsequence as \(V(j)=W(t_0+3j)\),
starting at the first such time \(t_0\ge d\).
Its observed length is at least
\(\lfloor(B-d)/3\rfloor\ge 2^{34n+1}d\).
Its state transition is the cube of the original one,
on the image after \(d\) steps, so it is invertible
there even if the original transition was singular.

In any one run the possible signed slots lie in
\[
                   -\sqrt2 q-1<i<\sqrt2 q .
\]
Since \(3\nmid R'\), the residue class of \(t\) now
deletes one fixed class of \(i\bmod3\) for that run.
The two remaining classes have at most
\((2/3)(2\sqrt2 q+1)+2<123600\) positions. Use their
union over the whole subsequence, allowing all indices
in the displayed interval even if the height never
reaches them. There are at most \(n\) run-slot pairs.
The restriction to one class of the **time** variable
comes before frequency separation, so possible aliases
from cubing the original transition cause no loss.

Fix a pool of 80,000,000 primes \(65536<p<2^{33}\)
in the two classes \(17,23\bmod24\). For \(X=2^{33}\)
the count exceeds
\[
   \frac{X(1/4-1/(80\log X))}{\log X}-65536>93000000
\]
by the [small-modulus theta estimate, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)
applied separately to the two classes at \(X>8\cdot10^9\).
For each run the integer \(b_r^2-2c_r^2\) is nonzero
and has absolute value below \(2^{2K+2}\), by the
physical range at two consecutive times. It excludes
fewer than 21,000,000 pool primes. Thus from **any**
subset \(\mathcal S\) of \(21000000+n\) pool primes,
one can greedily assign a distinct unexcluded prime
to each of the at most \(n\) pairs.

For a prime assigned to a pair, choose a lift
\(\rho^2=2\bmod p^2\), possible since \(p=\pm1\bmod8\).
In the chosen time subsequence, the expression
\[
                 x_{0,r}(t)+iR'+\rho y_r(t)
\]
is affine in the subsequence index \(j\) with slope
\(3(b_r+\rho c_r)\) a unit modulo \(p\).
Choose its unique root modulo \(p\).
A representation forces this expression to vanish
modulo \(p^2\) whenever it vanishes modulo \(p\).
Indeed the [relative norm equation](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
specializes to
\[
          U^2+3V^2=2(1+\rho)(x+\rho y)\pmod{p^2}.
\]
The multiplier is a unit and \(-3\) is a nonsquare
modulo \(p\). Both left-hand variables must be zero
modulo \(p\). No condition on \(p\mid y\) or on the
other component of the real quadratic field is needed.

## Charging just one CRT digit

Let \(G\) be the product of the assigned primes.
The specified simultaneous roots give a subsequence
index \(j=j_0+Gk\) with \(0\le j_0<G<2^{33n}\).
At the slot assigned to \(p\), only **one** \(k\bmod p\),
say \(\beta_p\), can lift to zero modulo \(p^2\):
the slope before taking this progression was a unit
and \(p\parallel G\). Work over the algebraic closure
and choose a primitive \(p\)-th root \(\xi_p\) for each
assigned prime. Form the auxiliary exponential sum
\[
               A(k)=\prod_{p\mid G}(1-\xi_p^{k-\beta_p}).
\]
On the entire observed progression,
\[
                         A(k)V(j_0+Gk)=0.                    \tag{2}
\]
If \(A(k)\ne0\), every slot of every run is impossible.
If a second digit does lift, its factor is zero.

Expansion gives at most \(2^n\) exponentials with
distinct bases \(\nu=\prod_{p\mid G}\xi_p^{e_p}\),
\(e_p=0,1\), and nonzero coefficients. Thus the left
side of (2) has linear dimension at most \(2^nd\):
take a direct sum of the decimated transition scaled
by each base. There are at least \(2^nd\) consecutive
observed samples from \(k=0\), by the length bound and
\(G<2^{33n}\). Cayley–Hamilton extends (2) to every
\(k\ge0\). No target-size progression or exponential
list has to be formed for this proof.

## No singleton frequency fiber

For a power of two \(Q\ge d\) write
\[
                  V(j)=\sum_{\alpha\ne0}
                       c_\alpha(j\bmod Q)\alpha^j .
\]
This follows by splitting the invertible transition
into generalized eigenspaces. Raising its unipotent
parts to \(Q\) gives the identity. There are at most
\(d\) distinct bases. Fix a phase with nonempty support
\(\Lambda\) of the coefficients, possible since an
observed term in this subsequence was nonzero.

For any choice of \(\mathcal S\), and its assigned
primes above, take \(k=k_*+Qv\) so \(j_0+Gk\) has this
phase. This is possible since \(G\) is odd. The bases
in (2) as a function of \(v\) are
\((\alpha^G\nu)^Q\). Equal bases require
\(\alpha^{G^2}={\alpha'}^{G^2}\), because raising to
\(Q\) is injective and \(\nu^G=1\). For a fixed
\(\alpha\) the bases from different \(\nu\) are
distinct. If a fiber of \(\alpha\mapsto\alpha^{G^2}\)
on \(\Lambda\) were a singleton, it would therefore
give an uncancelled nonzero coefficient. This is
impossible by Vandermonde independence and (2).

Take a coset meeting \(\Lambda\) of the roots of unity
of order dividing the product of **all** pool prime
squares. Inside the coset write each point by its
coordinates in the separate \(p^2\)-root groups, using
one common coset representative. For every subset
\(\mathcal S\) of size \(21000000+n\), fixing the
coordinates outside \(\mathcal S\) leaves either zero
or at least two points of the support. Indeed the
partner just proved can differ only at assigned primes
in \(\mathcal S\).

While at least \(21000000+n\) coordinates remain
unfixed, every nonempty branch must therefore have a
varying coordinate. Split on it and repeat in each
child. This forces
\[
                |\Lambda|\ge2^{59000001-n}>d
\]
by (1)'s order hypothesis and \(B\le2^h\). This
contradiction proves (1).

## Open differences and additive separation

Let \(P(E)\) be a nonzero polynomial of degree \(w\)
in the forward shift, evaluated on every valid index
of the length-\(L\) word \(F\) of one group. If the
result satisfies a recurrence with monic polynomial
\(Q(E)\) of degree \(d\), then \(Q(E)P(E)\) annihilates
\(F\) at **every** valid index through \(L-d-w-1\).
Normalizing the leading coefficient gives the asserted
order \(d+w\). For adjacent differences \(P(E)=1+E\),
so even computing the differences first saves at most
one dimension in this bound.

Finally let \(B=L/2,\ d_*=2^{50749887}\). If
\((F(i+j))_{0\le i,j<B}\) has rank at most \(d_*\),
the first dependent column among its first \(d_*+1\)
columns gives a forward recurrence of order at most
\(d_*\) on the first \(B\) entries, or the first
column is zero. By (1) the entries from \(d_*\) to
\(B-1\) vanish. Reversing both axes applies the same
argument to the run starting at \(L-2\) with step
minus one. Thus any nonzero entry in
\([d_*,L-2-d_*]\) forces rank \(>d_*\).
The last entry \(L-1\) is outside this matrix.

The estimates concern exact recurrences on the stated
finite intervals. They do not require independent
primality, a distributional guess about cancellations,
or a model trained on labels. Even one explicit bit
per dimension of the full nontransient bound exceeds
the [whole search allowance](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsignedrow.md)
of fewer than \(2^{74}\) operations at \(10^{15}\)
per second. The argument supplies no lower bound on
the cost of a succinct nonlinear rule for a single
input. This is a paper derivation.
