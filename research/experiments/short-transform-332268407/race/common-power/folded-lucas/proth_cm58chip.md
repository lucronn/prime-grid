# When does a quadratic observation distinguish a unit from a nonzero residue?

The [class-number calculation](proth_cm58orbitheat.md) uses
a signed character. In characteristic two its reduction
is \(U_n(j)=[\gcd(j,n)=1]\). A single quadratic observation
with any number of affine unit conditions reduces to linear
algebra. A pair of quadratics already permits a fundamentally
different calculation, the [cyclic cubic tests](proth_cm58cubic.md).

## What exact binary Fourier symmetry leaves undetermined

For odd squarefree \(n>1\), use a primitive \(n\)-th root
\(\zeta\) in characteristic two and the unnormalized Fourier
map \(Ff(t)=\sum_{x\bmod n}f(x)\zeta^{tx}\). Both
\(U_n(x)\) and \(V_n(x)=[x\ne0\bmod n]\) are fixed.
Summing over nonzero elements of a prime field gives
one at nonzero frequencies and zero at zero. CRT with
unit frequency rescalings gives the claim for \(U_n\).
The geometric series gives it for \(V_n\). They agree
at zero, and both are invariant under every unit multiplier.
For a product \(ab\), \(V_n(ab)=V_n(a)V_n(b)\) fails
only when both residues are nonzero and \(ab=0\bmod n\),
in which case the two inputs directly reveal proper factors.

For \(n=17\bmod24\) and a primitive cube root \(\rho\),
\[
 \sum_{0\le j<n} U_n(j)\rho^j
     =\rho\, [n\text{ a prime power}],\qquad
 \sum_{0\le j<n} V_n(j)\rho^j=\rho .
\]
Here the canonical representative matters. Negation exchanges
classes zero and two modulo three, and pairs class one within
itself. The coefficient of \(\rho\) after simplification is
therefore the parity of \(\sum_{1\le x<n/3}U_n(x)\).
By Möbius inversion this is the parity of
\(\sum_{d\mid n}\mu(d)\lfloor n/(3d)\rfloor\).
For an odd \(m\) coprime to three, \(\lfloor m/3\rfloor\)
is odd precisely at \(m=2\bmod3\). Among squarefree divisors
\(d\) exactly half give this value for \(m=n/d\), since some
prime of \(n\) is two modulo three. There are \(2^{\omega(n)-1}\)
such choices. For \(V_n\) one just counts \(\lfloor n/3\rfloor\).
This reproduces the prime flag on the [Proth family](proth_unit.md)
even for nonsquarefree labels. At squarefree composites the
two *exactly* Fourier-invariant candidates give opposite answers.

## Counting a quadratic with affine restrictions

Let \(Q(x)=x^tHx+2b^tx+c\) with symmetric \(H\) on \(d\)
variables. Allow any list of affine forms \(L_i(x)\).
For every odd \(n\) compute
\[
      \sum_{x\in(\mathbb Z/n)^d} U_n(Q(x))\prod_i U_n(L_i(x))
                     \pmod2.                                  \tag{1}
\]
CRT multiplies the parities at each prime. The lifts to
prime powers have odd multiplicity. Locally, expand each
\(U_p(L_i)=1+[L_i=0]\) and take the resulting affine equality
systems \(Ax=t\) one at a time.

Define
\[
   K=\begin{pmatrix}H&A^t\\ A&0\end{pmatrix},\qquad
   r=\binom{-b}{t}.
\]
A local term contributes one precisely when
\[
 \operatorname{rank}K=\operatorname{rank}[K\ r]
   <\operatorname{rank}\begin{pmatrix}K&r\\r^t&c\end{pmatrix}.    \tag{2}
\]
To see this, \(Kz=r,\ z=(x_0,y)\), says \(x_0\) is a
stationary point on the affine space. The reflection
\(x\mapsto 2x_0-x\) preserves \(Q\) there. Its unique fixed
point contributes \([Q(x_0)\ne0]\), where
\(Q(x_0)=c-r^tz\). Bordering \(K\) raises the rank exactly
when this is nonzero. If the affine space is empty the
term vanishes. Otherwise, in the absence of a stationary
point the restricted linear part is nonzero on the radical
of the restricted Hessian. Along that radical direction each
value occurs once per line, giving an even nonzero count.

The [replay](proth_cm58chip.py) performs elimination modulo
the input itself. For a potential pivot \(a\) start with
\(g=\gcd(n,a)\), repeatedly replacing \(g\) by
\(\gcd(n,g^2)\) until stable. The result contains the whole
primary component for every prime dividing both \(n,a\).
A unit pivot permits elimination. If \(g=n\) the entry is
zero in every residue field. Otherwise split into coprime
moduli \(g,n/g\) and recurse. The calculation can take
exponential time in the number of affine conditions. It
identifies what information those counts use even if their
evaluation were free.

## Which prime factors can change the ranks?

Take the [current labels](proth_cm58period.md) and allow all
matrix entries, right sides and constants in \(\mathbb Z[w]\)
with \(w^2=-58\), mapped to \(w=58S\bmod n\).
Bound each entry's complex absolute value by \(2^b\).
For each subset, consistency of the affine system uses
minors of order at most \(d+1\). If consistent, keep a
maximal independent row set, at most \(d\) rows. This leaves
the affine space fixed. All ranks in (2) then use minors
of order at most \(h=2d+1\).
Hadamard's bound gives the absolute norm of every nonzero
minor at most
\[
                     2^K,\quad K=\lceil h(2b+\log_2 h)\rceil.
\]
Only prime divisors of those nonzero norms can change ranks
from their characteristic-zero values. A zero norm already
means zero in the quadratic ring. Thus every prime above
the cutoff gives the same local bit, independent of its
orientation. On a composite with a factor above the cutoff,
its contribution is the same bit once or many times.

A technical point matters on smooth inputs. If the generic
bit is zero and every observed small factor gives one,
detecting whether these are all the factors can change the
answer. With actual small-factor data their exact multiplicities
permit this check by division. In particular on the current
pool, any proper factor suffices for exclusion. Among labels
with no observed factor through the cutoff, (1) is completely
determined by the displayed input forms and generic ranks.
Candidate-dependent choices may encode additional information.
The size bound applies to the additional observations alone.

## Model and checks

In the [shared random unit comparison](proth_diffusion_fareybudget.md)
give away every possible factor observation up to \(2^K\).
Use the common prior \(1.78825/13\,880\,821\), the [known
trial credit](proth_diffusion_fareybridge.md), and the
twelve-attempt coupling there. Assume the selected coefficients
use only the supplied local information, the public labels and
independent random choices. The table gives conditional upper
bounds on success under that comparison, ignoring all matrix
costs. The bounds concern a particular model for the hidden
strikes. They impose no general limit on algorithms using
other arithmetic of the integers.

| Variables \(d\) | \(b\) | Maximum norm bits in the exponent \(K\) | Twelve-try upper probability |
|---:|---:|---:|---:|
| 256 | 64 | 70,283 | 0.479% |
| 4,096 | 64 | 1,155,215 | 7.267% |
| 32,768 | 64 | 9,437,330 | 46.687% |
| 65,536 | 32 | 10,616,915 | 50.834% |

With seed 2026121793, 204 systems in one through three variables
matched direct enumeration. Of these, 84 required a coprime
split during elimination and 82 gave odd counts. These include
singular forms and nonsquarefree moduli. The single nice-19
M4 thread used 0.271 internal CPU seconds, 1.05 elapsed and
27,901,952 peak resident bytes. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58chip.py
~~~
