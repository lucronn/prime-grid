# One order of vanishing across 117,440,512 positions

A single leading exponent would specify a candidate over **112**
correlated rows. The algebraic expression has seven starting
rotations followed by four binary differences. The selection floor
is **51.3292%** under Dirichlet GRH, given an exact leading exponent
or a correct report that the cap was reached. At most one primality
test and an independent repeat are needed.

I generated the 112 full-width addresses. The unresolved calculation
is the order of vanishing at the selected branch after cancellations.
In the [row tests](proth_diffusion_pascalrow.md) ordinary minima gave
the wrong answer on 137 of 432 small rows. A direct computation of
the 112 projection series still exceeds the budget.
[Orbit replay](proth_diffusion_pascalorbit.py)

## The algebraic element

Use the parameters of the [fixed-stride grid](proth_diffusion_pascalrow.md).
Set
\[
 \begin{gathered}
 m=332192809,\qquad s=110730947,\qquad L=2^{m-s},\\
 d=55365000,\quad R=L/2^d=2^{166096862},\qquad T=2^{20},\qquad H=36 .
 \end{gathered}
\]
With \(q\) formal and coefficients in characteristic two put
\[
 W=\sum_{x>0,\ 3\nmid x}q^{x^2},\quad U=W+W^4,\quad
 J=U\sum_{k=0}^{H-1}U^{16\cdot4^k}
   =U(W^{16}+W^{16\cdot4^H}).
\]
Let \(\Pi_b\) keep exponents congruent to \(b\bmod 2^m\) without
changing them. Define \(\Phi=\Pi_1 J\).
The [simultaneous theta tower](proth_eta_field.md) over
\(\overline{\mathbf F}_2(W)\) contains \(\Phi\). Indeed each odd
square class for \(U\) is a theta class plus the corresponding
class for squares of multiples of three. Split both factors by
their square classes at the requisite precision. Multiplying all
theta indices by an odd unit \(g\) carries \(\Pi_1 J\) to
\(\Pi_{g^2} J\). This action permutes the component series while
fixing \(W\). The construction uses the finite polynomial \(J\)
throughout.

Take \(\sigma\) to act by \(g=1+2^{s-1}\). Its order is \(L\)
on the residue classes, since \(\nu_2(g^{2j}-1)=s+\nu_2(j)\)
for positive \(j\). With \(c=2^{s-2}\) write
\[
 g^{2j}=1+2^s F(j)\pmod {2^m},\quad F(j)=j+cj(2j-1)\pmod L .
\]
The binomial terms from the cubic on vanish because \(3(s-1)\ge m\).
Also \(c^2=0\bmod L\), so \(F^{-1}(w)=w-cw(2w-1)\bmod L\).
A class \(\sigma^j\Phi\) thus gives precisely the row whose
\(2+3u=F(j)\bmod L\). The positive exponents in that class are
restricted to \(17\bmod24\) by \(J\). The first *possible* norm
is \(N_0=1+2^s(2+3u)\) for \(0\le u<L\), followed by steps of
\(3\cdot2^m\).

## Sharing the address prefix

Choose \(a\) uniformly in \([0,2^d)\). Write \(w=2+3a\) and put
\[
 h=F^{-1}(w),\qquad
 \delta=3\cdot2^d(1+c(1-4w))\bmod L,\qquad \rho=\sigma^\delta .
\]
The order of \(\rho\) on these classes is \(R\). Expanding
\(F(h+\delta z)\), discarding multiples of \(c^2\), gives
\[
 \boxed{\displaystyle
 u(z)=a+2^d\left((z+3\cdot2^{s+d-1}z^2)\bmod R\right).}          \tag{1}
\]
Thus \(\rho^z\sigma^h\Phi\) selects the row at \(u(z)\). Computing
the shifted square needs only the bottom
\(m-2(s+d)+1=\mathbf{916}\) bits of \(z\).
The map in parentheses preserves the two-adic valuation of every
difference, by factoring out the input difference and leaving
an odd multiplier. It permutes the residues at each binary width.

Use fresh independent uniform \(v,r_1,\ldots,r_7\bmod R\),
independent of \(a\). The single request is
\[
 \boxed{\displaystyle
 \min\left(3T2^m,\operatorname{ord}_q
       (1+\rho^v)^{15}
       \left(\sum_{j=1}^7\rho^{r_j}\right)\sigma^h\Phi\right).}       \tag{2}
\]
Use infinite order for zero. In characteristic two the first factor
is the product of \(1+\rho^{2^i v}\), \(0\le i<4\), and expands to
the 16 rotations \(0,v,\ldots,15v\). Distinct addresses have disjoint
supports modulo \(2^m\). Duplicate addresses can cancel and are
charged below. Each row contributes \(T\) possible positions below
the cap, including zero. Discard a result below \(3\cdot2^m\) or
at the cap. Otherwise the order itself is the integer to certify.
Check membership by dividing by \(3\cdot2^m\) for \(t\), recovering
\(u\) from the remainder, and checking (1). Apply the [unconditional
certificate](proth_diffusion_pascalrow.md) and repeat independently.

In the binary section representation every row now shares the first
\(s+d-3=166095944\) steps, including \(d\) random bits. Only
the last 166,096,862 digits differ. There are four difference factors
in (2). An implementation that evaluates each factor by two recursive
calls still reaches 16 leaves per starting rotation.

## Probability with the shared slope and prefix

Use \(\lambda,\lambda_+,\nu,p_*,F,U_H,\epsilon\) of the
[row bounds](proth_diffusion_pascalrow.md), where the symbol \(F\)
in this paragraph is the mean bound on composite marks.
All prime counts omit \(t=0\). Let \(K=16\).

Each address individually is uniform because \(a\) is uniform and
(1) permutes the higher bits. This gives the row moments even
though many low bits are shared. For two different positions \(i,j\)
**in one line of rotations**, condition on \(a\) and \(z_i=r+iv\).
The step \(v\) stays uniform. Thus \(z_j\) runs uniformly over the
class of \(z_i\) modulo \(2^{\nu_2(j-i)}\). The other address is
uniform on a single class modulo \(2^{d+\nu_2(j-i)}\) by (1).

At any fixed eligible label on the second row, the resulting prime
progression still has totient ratio \(1/3\). It contains at least
\(R/8\) positions. The margin between 166,096,862 address bits
and the 166,096,419 radius bound is 443 bits. Allow three for the
gap and 30 for the explicit GRH error. Even after all pair sums the
remaining error fits inside \(\epsilon\). The same bound with
gap exponent zero holds at fixed \(a,v\) when varying one start.
The prime count on the first row is fixed under the pair
conditioning. Consequently the expected product of the two row
counts is at most \(\lambda_+^2\), using the slack in \(\lambda_+\).

Let \(p(a,v)\) be the conditional probability of a prime anywhere
in one line over its start. A first moment bound at fixed \(a,v\),
then the first two inclusion-exclusion terms averaged over \(a,v\),
give
\[
 0\le p(a,v)\le M=K\lambda_+<0.218588,\qquad
 \mathbb E p(a,v)\ge K\lambda-\tfrac12
 (K\nu+K(K-1)\lambda_+^2+\epsilon)>0.17626387.
\]
Conditional on \(a,v\) all seven starts are independent. By the
chord bound for the concave function \(1-(1-x)^7\) on \([0,M]\),
the chance of at least one eligible prime is at least
\[
     \frac{1-(1-M)^7}{M}\mathbb E p(a,v)>0.66292700 .
\]

Any duplicate costs at most \(8/R\) per pair by the same gap count
or independence of distinct starts at fixed \(a,v\). Subtract
\[
       112\,(U_H+F+p_*+\epsilon)+8\,(112)^2/R.                    \tag{3}
\]
This pays for every omitted point, every composite full mark,
any prime in the initial interval and any duplicate. On the
remaining event (2) returns an eligible prime whenever one exists.
The floor is over the finite draws, assuming exact evaluation and
Dirichlet GRH. The numerical floor at 36 levels is **51.3292%**.
With 33 it is **50.0764%**, and with 32 the same argument yields
48.6447%. Independent review checked the shared-slope conditioning,
the chord and the error allowances.

### Why expanding the entire orbit is still expensive

The full set of conjugates of \(\Phi\) over the theta base has
nonzero trace \(J\), so it is a normal basis by the cyclic
two-group argument in the [field proof](proth_eta_field.md).
In particular the \(R\) rotations by \(\rho\) of \(\sigma^h\Phi\)
are independent. On their span use the regular representation
\(k[y]/((1+y)^R)\), with \(y\) acting as \(\rho\).
The sum of seven start powers is a unit since its value at one is
one. For \(v\ne0\), \(1+y^v\) has order \(2^{\nu_2(v)}\) at one.
Thus the exact rank under all rotations of the expression in (2) is
\[
                 \max(0,R-15\cdot2^{\nu_2(v)}).
\]
For \(v=0\) the rank is zero. A representation of the full orbit
typically retains almost every dimension. The requested output
uses only one local order. Distinct rotations have disjoint
supports, so their first surviving orders combine by a minimum.
The cancellations that cost work occur within each row. A
[single wheel with quadratic addresses](proth_diffusion_pascalarc.md)
reduces the number of positions and isolates one bit per label.

## Experiments and time budget

All 6,144 rotation identities on two reduced grids passed. The
seven-start operator agreed with direct square enumeration at
13,608 positions in 3,402 rows across 42 batches. These included
24 batches with overlaps and eight empty results. Two deliberately
chosen regression inputs with no early hit selected **7,017,473**
and **6,330,881**, both certified and checked by FLINT. The small
grids test identities and edge cases. Their frequencies play no
part in the probability estimate.

Streaming all 112 addresses with a deterministic test seed at the
actual width took 1.859821 CPU seconds, including the generation
of the seed values. The whole low-priority M4 replay took 2.562141
Python CPU seconds and 2.86 elapsed with 262,963,200 peak resident
bytes. Pilot runs and review were additional. GPU and cloud use was
zero. The full-width test generates addresses only.

In the 365-day model, 1,000 setup seconds and two proofs at 3× or 4×
the 2,256,001-second T4 reference leave **17,998,994** or
**13,486,992 seconds** for (2) and remaining overhead. The evaluator
and the proof costs on this family have yet to be measured.
The [direct Mersenne projection](grid_inspector.md) remains 165,480
T4 GPU-years for a 50% discovery chance before confirmation.
Priority, public disclosure and accepted publication are additional
requirements. [EFF rules](https://www.eff.org/awards/coop/rules)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascalorbit.py
~~~
