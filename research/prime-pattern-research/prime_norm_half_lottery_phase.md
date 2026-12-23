# A 23-bit product coefficient per arm

## Protocol · 2026-12-19

On the [ten disjoint arms](prime_norm_half_lottery.md)
shorten the first arm from \(2^{22}\) to \(2^{22}-1\).
Use a single coefficient with values in
\(\mathbb F_2\times\mathbb F_{2^{22}}\) per queried arm.
Require every singleton to decode, every blank and
pair to be rejected, and a net floor above .50 at
both ten and seventeen bits per origin. Recompute
the joint moment bound with the actual arm lengths.
Compare both packed and bitwise term prices including
the primary and signed replay. Check the minimum
binary dimension under these decoding requirements
and separately for a geometric sequence in one field.
For the latter compare a two-dimensional autocorrelation
bound with exact tiny-field counts and test the norm
construction with two choices of generator.

For \(P=2^{22}-1\), constrain \(\Delta=3\bmod 3P\).
Check the three possible origin residues, the
[unary carry](prime_norm_half_lottery_tag.md), both
ends of all ten arms, and a bad slope in scaled
arithmetic with the physical field. Test the old
full-width collision and the zero endpoint repair.
On \(127+96(a+j\Delta)\) for \(\Delta=3,12,21\)
and \(0\le a<2\Delta\), use parent stride eight,
three arms of lengths three, two and one and two
disjoint choices per origin. Check the product
against positive norm counts, with FLINT labels
and a deliberately fixed carry. Exhaust all mask
triples at these lengths. Reject on any identity
failure. No empirical prime rate enters the bound.

## Result

One product coefficient on each visited arm gives a
conditional net floor above **.50365901** at ten
origin bits and **.51135842** at seventeen. The
largest arm has 4,194,303 slots. The product uses the
minimum 23 binary dimensions for additive tags that
distinguish the singletons and exclude blanks and
pairs. For a geometric progression of tags in a
single binary field the minimum is **between 30
and 36 dimensions**. The bounds apply to the
largest arm alone.

The ten product coefficients can cost up to 230
reply bits. Each contains the ordinary parity and a
22-bit field component. The [separate read](prime_norm_half_lottery_tag.md)
needs at most 33 bits by requesting the field component
only after a winning parity. The product's advantage
is that every probe directly answers both questions
with the same series. The model still requires an
affordable way to acquire its coefficients.

## The progression and its three carries

Keep the [disjoint lottery](prime_norm_half_lottery.md)
with \(H=332192840=2k,\ X=2^H,\ K=2^{k+400}\),
\(R=2^t,\ M=16R,\ W=M2^{22}\), \(t=10,17\).
Use the same low origin \(A=A_0+ma\), uniform
\(0\le a<K\), with \(m=2^{d+1}W_0\) and \(W_0\)
the odd primorial through \(2^{25}\). The residues
are two at five, three at seven and one at all other
odd wheel primes. Set
\[
\begin{aligned}
 P&=2^{22}-1=3\cdot23\cdot89\cdot683,\quad
 T=\frac{255X}{256Wm},\quad J'=\frac K{2^{24}W},\\
 \Delta_0&=3+3P\left\lfloor\frac{T-3}{3P}\right\rfloor,\quad
 \Delta=\Delta_0+3P b,\qquad 0\le b<J',\\
 s&=m\Delta,\quad S=Ms,\quad h=s/24,\quad g=S/24 .
\end{aligned}
\]
Draw the slope word independently and uniformly.
Since \(3P<2^{24}\), \(3PWJ'<K\). The initial
shortfall in the stride is below \(3Pm\).
With \(m<2^{k-456}\) and \(W\le2^{43}\) this
gives \(3PWm<2^{k-389}\) and \(mK/X<2^{-56}\).
The parent labels remain between \(X/2^{27}\)
and \(511X/512\). For independent uniform
\((i-1)R\le r_i<iR\), every \(A+r_i s\) lies
strictly between zero and \(S\), since
\(A<X/2^{26}\) and \(6Rs>A\). Take
\(b_1=P,\ b_i=2^{23-i}\) for \(2\le i\le10\).
The labels are \(A+r_i s+jS,\ 0\le j<b_i\).

At two parent indices \(l<l'\), freeze \(a+l\Delta\).
There are fewer than \(2K\) possible first indices,
each leaving an interval of slope words. The second
step \(3Pm(l'-l)\) has exactly the prime support of
\(m(l'-l)\) and is below \(2^{k-389}\). With the
first label prime the second class is reduced because
the first label exceeds every prime dividing the step.
The [two-endpoint count](prime_norm_prefix.md)
under Dirichlet GRH costs at most \(2^{k+29}\)
per interval. The new pair error is at most
\(2^{k+30}/J'\le 2^{-303}\), inside the relative
slack \(2^{-180}\) together with the first-slot error
\(2^{-371}\). Within one column the gap has only
wheel factors. Across columns it adds at most one
prime above the wheel. The original single and pair
bounds and supply of over \(2^{k+377}\) eligible prime
anchors per slot at every slope therefore apply.
Assume zero prior exclusions.

The three in the slope restores the factor lost in
dividing \(m\) by 24. Indeed
\[
   h/P=2^{d-2}(W_0/P)(\Delta/3),\qquad
   \Delta/3=1\bmod P,\qquad \gcd(g/P,P)=1 .
\]
Write \(e_i=(A+r_i s-7)/24\). The common carry
parameter \(c=e_i\bmod P\) satisfies \(4c=-1\bmod
(P/3)\) since \(A=1\bmod P\). Across anchors it
takes all three lifts of 349525 modulo \(P/3\).
In fact the anchor step \(m/24\) has gcd \(P/3\)
with \(P\). Compute \(c\) from the actual anchor.
It is fixed for all ten arms of that draw.

## One coefficient in a product algebra

Let \(\gamma\) be the variable modulo \(x^{22}+x+1\)
over \(\mathbb F_2\), with order \(P\) as checked
by [polynomial arithmetic](theta_decode.py).
In \(\mathbb F_2\times\mathbb F_{2^{22}}\) put
\[
   \rho=(1,\gamma),\qquad
   \zeta=\rho^{(g/P)^{-1}\bmod P}.
\]
Use the two unary exponents \(a_u=2u(3u-1)\),
\(u\in\mathbb Z\), and \(d_v=v(v+1)/2\), \(v\ge0\).
With \(I_i=e_i+(b_i-1)g\), read
\[
 [q^{I_i}]\,
 \frac{\left(\sum_u
     \zeta^{\lfloor(a_u+P-1-c)/P\rfloor}q^{a_u}\right)
       \left(\sum_v\zeta^{\lfloor d_v/P\rfloor}q^{d_v}\right)}
      {1+q^g}.
\]
For every contributing \(a_u+d_v=c\bmod P\),
the sum of the two floor exponents is exactly
\(\lfloor(a_u+d_v)/P\rfloor\). The carry occurs
precisely when \(a_u\bmod P>c\). Thus representations
of the same degree cancel in pairs in both components.
The [Euler and Jacobi identities](prime_norm_prefix.md)
and \(0\le e_i<g\) make this coefficient
\[
 \zeta^{\lfloor e_i/P\rfloor}
   \sum_{j=0}^{b_i-1}f(A+r_i s+jS)\rho^j ,
\]
where \(f\) is the ordinary positive norm parity.
Equivalently extract at \(I_i\) from
\(\zeta^{\lfloor e_i/P\rfloor}\rho^{b_i-1}
 E(q)^7/(1+\rho^{-1}q^g)\), embedding binary
coefficients diagonally. The first form keeps the
denominator binary. A raw phase on the degree would
be constant across slots because \(P\mid g\).

Skip even first components. At the first odd one,
scan the second component against the initial phase
times \(1,\gamma,\ldots,\gamma^{b_i-1}\). A match
proposes that slot and a miss ends the attempt.
The period \(P\) gives distinct tags throughout
each arm. Every blank or pair has first component
zero. At width \(P+1\) the first and last tags
would coincide. Replacing the last tag by \((1,0)\)
would repair it at the price of knowing its mark
for the isolated correction. The shortened design
requires no such extra query.

The [first-odd proof](prime_norm_half_lottery_tag.md)
applies with these exact widths. For a count \(z\),
\([z\text{ odd}]-z(2-z)\) is at least four at
every odd \(z\ge3\) and nonnegative elsewhere.
Every tail coefficient \(\alpha_i\) in
[equation (4)](prime_norm_half_lottery.md) exceeds
.53558. The resulting slack pays for every odd
nonsingleton stop even when all such proposals fail.
The replay recomputes the full quadratic sum at
each arm and reproduces the original unshortened
bound as a control. Removing one position slightly
improves this particular lower bound. The first
arm's quadratic pair debit falls by more than its
linear credit. Charge all 8,380,415 slots for the
ordinary composite allowance, .002002 for execution
and \(2^{-60}\) for proof distance.

## Minimum dimension

Let \(B\) be the set of \(n\) additive tags in
a binary vector space of dimension \(b\). Rejecting
the blank and every pair while accepting all
singletons requires \(0\notin B\) and
\(B\cap(B+B)=\varnothing\). For any \(x\in B\),
\(B\) and \(x+B\) are disjoint, hence
\(2^b\ge2n\). For \(n=P\) this proves \(b\ge23\).

At \(n=P+1\) and \(b=23\) equality forces \(B\)
to be the nontrivial coset of a hyperplane. Indeed
every \(x+B\) is its complement, so the stabilizer
of \(B\) contains all \(x+y\) for \(x,y\in B\)
and has size at least half the space. It is proper.
Suppose a fixed linear map generated these tags
in succession. Its image contains all but the first
element of the coset and hence spans the space,
since a different hyperplane meets the coset in
at most \(2^{21}\) points. The map is invertible.
Its image of the coset is an affine hyperplane
overlapping the original in more than half of its
points, so it preserves the coset. It would have
a cycle of length \(2^{22}\). If its order has
odd part \(u\), its \(u\)-th power is unipotent
in characteristic two. Its difference from the
identity has 23rd power zero, so the 32nd power
of that unipotent map is the identity. This rules
out the cycle even for multiplication in a general
23-dimensional binary algebra.

### A two-dimensional obstruction for one field

For \(n=P\) or \(P+1\), suppose after a common
nonzero scaling that \(B=\{\beta^j:0\le j<n\}\)
in \(\mathbb F_q,\ q=2^b\), with
\(\operatorname{ord}(\beta)\ge n\). Put \(r=(P-1)/2\).
In \(G=(\mathbb F_q^\times)^2\) take
\[
 D=\{(\beta^i,\beta^j):\max(|i|,|j|,|i-j|)\le r\},
 \qquad d_*=|D|=1+3r(r+1).
\]
The exponents are injective on the hexagon, whose
successive shells have \(6,12,\ldots,6r\) points.
In a quotient of two such points the exponent
differences \(a,b'\) satisfy
\(\max(0,a,b')-\min(0,a,b')\le2r<n\).
Thus no \((x,y)\in DD^{-1}\) has \(x+y=1\).
Otherwise translating \(0,a,b'\) into the block
would give a forbidden triple.

The normalized autocorrelation
\(w(z)=|D\cap zD|/d_*\) has nonnegative Fourier
coefficients
\[
 c_\chi=\frac{|\sum_{u\in D}\chi(u)|^2}
                {d_*(q-1)^2}.
\]
They sum to \(w(1,1)=1\), with trivial coefficient
\(d_* /(q-1)^2\). Computing them on the ambient
group covers every subgroup order of \(\beta\).
Summing \(w(x,y)\) on \(x+y=1,\ xy\ne0\) gives
zero. The trivial character contributes \(q-2\)
before weighting, and each remaining Jacobi sum
has modulus at most \(\sqrt q\). Hence
\[
         d_*(q-2)\le\sqrt q\,((q-1)^2-d_*).
\]

For the Jacobi bound, when one multiplicative
character is trivial or their product is trivial,
the nonconstant sum has modulus one. In the latter
case use the substitution \(x/(1-x)\). Otherwise
the product of the two Gauss sums for a fixed
nontrivial additive character equals the Jacobi
sum times the Gauss sum of the product character,
by grouping the double sum according to \(x+y\).
Each Gauss sum has modulus \(\sqrt q\), as follows
by squaring its modulus and writing \(x=ty\).
The inner additive sum over \(y\ne0\) is \(q-1\)
at \(t=1\) and \(-1\) otherwise.

The replay squares the inequality and checks it
in integers for \(23\le b\le30\), using
\(d_*=13{,}194{,}133{,}241{,}857\). It fails
through \(b=29\), with left/right ratio 1.060708
there and .375004 at 30. As controls, direct
unnormalized autocorrelation counts on
\((q,\operatorname{ord}\beta,n)=(16,5,5),(8,7,7),
(16,15,11)\) gave 0, 162 and 474 hits respectively.
The last two violate the necessary inequality and
the first is sum-free.

### An explicit 36-bit geometric block

For \(Q=2^{2s}\), take the norm-one subgroup
\(C\) of order \(Q+1\) in \(\mathbb F_{Q^2}\),
and \(H_0\subset\mathbb F_{2^s}^\times\) a
multiplicative subgroup. If \(z,1+z\in CH_0\),
their norms to \(\mathbb F_Q\) lie in \(H_0\).
Writing these norms as \(a,b'\), we get
\[
         z^2+(1+a+b')z+a=0 .
\]
This quadratic over \(\mathbb F_{2^s}\) splits
in \(\mathbb F_Q\). Thus \(z,1+z\in H_0\),
since \(C\) intersects \(\mathbb F_Q^\times\)
only at one. In particular every additive triple
in \(CH_0\) lies in a single coset of \(H_0\).

At \(s=10\) choose \(|H_0|=11\). The order of
two modulo 11 is 10, so the minimal polynomial
of a nontrivial element is \(1+X+\cdots+X^{10}\).
This excludes all three-term relations on distinct
powers in \(H_0\). The full subgroup \(CH_0\)
is sum-free, giving \(11(2^{20}+1)\) tags in
40 bits.

At \(s=9\), take a root \(x\) of \(X^9+X+1\).
Then \(x^{73}=x(x+1)^8=x^9+x=1\). Its order
is 73 and its degree over the binary field is
nine by the order of two modulo 73. With
\(H_0=\langle x\rangle\) the full subgroup fails,
since \(1+x=x^9\). But the 16 powers
\(1,x^3,x^6,\ldots,x^{45}\) are sum-free.
Direct reduction modulo \(X^9+X+1\) verifies
all 256 ordered pairs.

Choose a generator \(c_*\) of \(C\) and set
\(\beta=c_*x^{38}\). Its order is
\(73(Q+1)=19{,}136{,}585\) and
\(\beta^{Q+1}=x^3\). In the first \(2^{22}\)
powers, each coset of \(H_0\) occurs at one
residue modulo \(Q+1\), hence at most 16 times.
After a common scaling these powers form a prefix
of the verified 16. This excludes all triples.
By comparison \(c_*x^{37}\) has the same order
but its \((Q+1)\)-st power is \(x\), so indices
\(0,Q+1,9(Q+1)\) collide. This construction concerns
the tag dimension alone. The priced reader uses
the 23-bit product.

## Pricing and checks

The two input sizes are 41,524,210 and 41,524,218
packed bytes at ten and seventeen bits. The unary
weights only require exponents modulo \(P^2\),
with \(P^2+P<2^{44}\). Use modular quadratic
differences or widened products and 22 binary
powers of the field phase. The final scan needs
at most \(P\) shifts and conditional reductions.
There is no training. Charge 75 reserve days,
10,800 setup seconds, 16–80 input seconds and a
[deterministic primary and independent signed replay](prime_cube_compact.md)
each at 546,863,877 squares at .0066899224 T4
seconds and 761,534,917 linear actions at zero
to .001 seconds. At .001 seconds per product slot
the remaining annual allowance is **16,196,715–
17,719,849 seconds**. Charging each component bit
separately gives at most 192,749,545 term charges
and **16,012,346–17,535,480 seconds** remaining.
These are sensitivity estimates. They must cover
all extra input generation, wheel and phase
preparation, coefficient acquisition, decoding,
traffic and retries. The first index still exceeds
\(2^{332192830}\). A fast evaluator remains open.

Run [the check](prime_norm_half_lottery_phase.py)
using the [single-thread command](prime_norm_half_mix.md)
with this script name. The scaled physical panel
checked 960 products. All 64 arbitrary-mask paths
agreed, including eight odd failures. All 864 toy
prefixes agreed with direct positive norms.
Fixing \(c=0\) changed 321 of them. On 576 paths
there were 486 singleton stops, 16 missing codes
and 74 all-even paths. FLINT verified 407 proposals
and rejected 79. The coefficient arithmetic uses
the companion carry implementation, with independent
positive counts as the control. The expanded replay
used .30 M4 CPU seconds, .39 wall seconds and
34,078,720 bytes peak RSS. Together with the earlier
dimension check the two runs used .48 CPU and .65
wall seconds. No production search, GPU or cloud.
