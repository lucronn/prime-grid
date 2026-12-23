# Which carries survive summing a whole vertical prefix?

## Protocol · 2026-12-20

Continue the [pooled disk calculation](prime_norm_half_lottery_pool.md)
on the [two-packet law](prime_norm_half_lottery_runs.md).
Try recovering the cell parity without visiting the affine
groups. Write \(A=2^L,\ L=166096399,\ M=2^h,\ R=A/M\),
and take \(h=b\) at 110,730,997 or 166,096,015 except
where a different split is stated. Keep both horizontal
branches and both diagonal endpoints. Charge the original
screen, proof and independent replay. These are exact
arithmetic tests with no predictor fitting or large prime
search.

1. Fix a vertical prefix modulo \(m=2^d\), leaving
   \(C=M/m=2^c\) inputs. The high output of the dyadic
   horizontal root is an integer modulo the requested
   precision. Try summing these outputs by Taylor
   coefficients and power sums, using only the low
   permutation to price the endpoint carry. Require exact
   agreement at arbitrary precision. Test sums with
   binomial weights on both low addresses when translating
   the start. Predict suppression by at least
   \(c-\lfloor\log_2(D+1)\rfloor\) extra bits through
   weight degree \(D<C\). Test equality at power-of-two
   thresholds. Check whether the same bound holds for
   a square of the high output.
2. For the complement in the earlier note take
   \(N=2^s,\ s=L-b-4\) and the original \(N/8\) taps.
   Compute the two low-bit and one high-bit test. Hold
   the taps fixed when lifting from \(N\) to \(2N\).
   Test whether high moments, parent data and endpoint
   information suffice, including the possibility of
   artificial distributions. Require transfer to actual
   root data before attributing any result to the packet.
3. For each prefix form a polynomial in target shifts of
   size \(m\), then take only the actual stride \(M\).
   Check its first two binary coefficients at one and its
   half-shift response. Include the single-cell diagonal
   test at high periods \(2M\) and \(4M\). At \(C=2\)
   try decoding the low input from a surviving pair of
   hits. Count distinct functions after summing the suffix.
4. At a fixed target allow an arbitrary table shared across
   prefixes. Test whether the Boolean functions of the
   remaining vertical digits agree, including after the
   next degree bit. For the short stencil choose
   \(d=\lfloor(h+s)/2\rfloor\). Test the transition counts
   for selected slopes at \(N\) and \(2N\), direct ranks
   on small panels and the true second-degree term in
   the lift. For a single tap separately use the large
   box isolation result at \(q=220\) in the earlier note.
   A large shared table does not price a single scalar.

### Controls fixed before the local replay

Use seed 179 on one low-priority local thread. For the
high sums use \(h=3,\ldots,10\), every prefix depth,
positive and negative cells, both endpoints and branches,
precisions 1, 4, 9 and \(h+4\). Use the actual low target
at odd \(h\) and an alternate at even \(h\). Compare
with direct root lifting, test translated starts of valuations
0, 2 and 5, and all binomial weight pairs through total
degree seven or \(C-1\) if smaller. Exercise the shortcut
at long suffixes by subdivision into two children. Compare
parity, full sums and the square control.

For profile tests take \(h=3,\ldots,7\), both a small
and a planted target, two signed origins, depths including
0, the midpoint, \(h-1,h\), periods 8, \(2M,4M\) and
both tap choices. Directly enumerate the two coordinates
for the short cases. Check the actual-stride projections
independently by the original quadratic, and the decoder
through \(h=11\). Include zero and nonzero prefix phases.
For fixed-start words take \(c=5,6,7,8,9,\ s=3,c+2\)
and \(h=2c+s-1\), three origins with different starts,
all selected slopes and both child outcomes. Include
full root checks on at least five suffixes per marked
word. Record transition and rank counts. For the moment
ambiguity try powers \(k=2,4,8,16\), widths \(s=7,10,14\)
with step at least four and both child outcomes. Retire
any claimed identity after one counterexample. Check
physical exponents by integer arithmetic. No timing
extrapolation from the toy ranks.

### Precision control

The normalized power sums may only need the suffix length
modulo a short power of two. Try the actual \(h=b\) at both
plans and 380 output bits, with \(d=0,4,16,128,1024\).
Include both branches, a translated endpoint and checks by
two-way subdivision. Retain only the needed low bits of
the physical constants. If the answer is independent of
the start at that precision, show that explicitly. Compare
the analytic calculation to a direct exhaustive sum for
shorter suffixes before using it at the long ones.

### Follow-up after the square counterexamples

The first replay passed the mixed linear-weight tests but
the squared high output changed in all 32 prescribed
counterexamples. Test whether its **change** can nevertheless
be computed by an analytic primitive. At a target shift use
the logarithm of the squared root derivative, so the long
sum needs no high root lifts. For a diagonal shift try
integrating the square of the slope, then evaluating this
primitive on the inverse permutation. Require both signed
branches, negative origins, shifts up and down, and
agreement through \(c+1\) bits on the diagonal and
\(h+1\) bits in the target. Use all \(h=3,\ldots,10\),
all prefix depths, two choices of origin and shifts
\(1,-3,4,32\). Test a third bit of cell occupancy
against the two-bit recovery and retain an explicit
collision. Run both primitives at 380-bit precision
on the same physical constants. Test a second implementation
by direct lift at low depth and by subdivision at high
depth. Price the missing absolute moment.

## Summing all the high digits without visiting the roots

Use the [packet parameters and site identity](prime_norm_half_lottery_pool.md).
On branch \(e\) put
\[
 a_e(v)=6v^2+(6e-1)v+e,\qquad g(t)=8t^2+3t,\qquad
 f_e(v,t)=a_e(v)+g(t).
\]
For degree \(T\) let \(\Phi(t)\) be the unique 2-adic
root \(a_e^{-1}(T-g(t))\). Both quadratics have odd
divided differences. Take the vertical and horizontal
bins starting at \(B=My-M/2,\ L_x=Mx-M/2\). For
\(0\le w<m\), set \(t_*=B+w\), and take \(v_*\) in
\([L_x,L_x+m)\) with \(f_e(v_*,t_*)=T\bmod m\).
On this prefix write
\[
 Y(n)=\frac{\Phi(t_*+mn)-v_*}{m}=\ell(n)+C X(n),
 \quad 0\le\ell(n)<C,\quad 0\le n<C .
\]
Thus \(\ell\) permutes the remaining low residues and
\(X\) is the high horizontal coordinate relative to the
cell. Membership in the cell at degree modulus \(MN\)
is \(X=0\bmod N\). The previous stencil tests the low
two bits zero and the high bit zero in \(X\bmod N\).

Let angle brackets denote the arithmetic mean over
\(0\le n<C\). The first sum is exactly
\[
               S_1=\sum X=\langle Y\rangle-(C-1)/2.           \tag{1}
\]
The loss of a low digit at each address has become a
single known mean. This identity works for either branch
and every centered prefix, including \(C=1\).

### Finite computation of the 2-adic mean

For the coefficient of \(n^j,\ j\ge1\), in \(Y\) the
valuation is at least \((d+1)(j-1)\). The linear coefficient
is \(-(16t_*+3)/(12\Phi(t_*)+6e-1)\). In the quadratic
equation for the remaining coefficients each convolution
has a factor \(6m\), and the second coefficient also has
a term with \(8m\). This proves the bound inductively.
The inverse function \(J=Y^{-1}\) satisfies the same
bound since interchanging the quadratics preserves the
unit derivatives and the required factor two.

For any such series \(P\), write \(b_j=\Delta^j P(0)\).
The ordinary power \(n^r\) contributes a multiple of
\(j!\) at \(j\le r\) and zero above \(r\). Hence
\[
 \langle P\rangle=\sum_{j\ge0}\frac{b_j}{j+1}\binom{C-1}{j},
 \qquad
 \nu_2 b_j\ge(d+1)(j-1)+\nu_2(j!)\quad(j\ge1).                \tag{2}
\]
This follows by summing the Newton basis on the integer
interval. Since \(\nu_2(j!)-\nu_2(j+1)\ge-1\), for \(p\)
bits of the mean it suffices to keep
\(j\le D_*=\lceil(p+1)/(d+1)\rceil\), or \(C-1\)
if smaller. The implementation computes twice the mean
to handle the possible denominator two. Take
\(P_*=p+1+\operatorname{bitlength}(D_*+1)\) bits in the
table. If \(c\ge P_*\), replace \(C\) by zero inside
the binomial, giving \((-1)^j\). Indeed shifting an
integer argument by \(2^c\) changes its \(j\)-th binomial
by a multiple of \(2^{c-\lfloor\log_2 j\rfloor}\)
for \(j\ge1\), by Vandermonde's identity. The same
precision covers division by \(j+1\) in the table.

This uses just \(D_*+1\) roots modulo \(2^{d+P_*}\)
and \(O(D_*^2)\) short differences, with a linear
working row. Prefix setup and reductions still apply.
For \(d=0,\ p=380\) the count is **382 roots** even
when the interval has \(2^{166096015}\) inputs. The
large interval limit can be checked independently by
reverting the quadratic coefficient by coefficient and
taking \(\langle n^j\rangle=B_j\) at \(C=0\), with
\(B_1=-1/2\). This is the constant term of the finite
power-sum polynomial after dividing by \(C\).

### Why the first sum loses the selector bit

Translate the degree by \(M a\) with \(a\ne0\).
The low permutation is fixed. Exactly
\[
 X_a(n)-X(n)=a\,U(n),\qquad
 U=\frac{1}{6(\Phi_a+\Phi)+6e-1},                             \tag{3}
\]
where both roots are taken at the same height. The
denominator is odd. Its increments at an input gap
\(r\) are divisible by \(4mr\), since the two divided
differences are odd. By pairing \(n,n+C/2\) recursively,
\(\sum U\) has valuation exactly \(c\). In particular
\(\nu_2(S_{1,a}-S_1)=c+\nu_2 a\). For \(p\le c\)
the whole returned value is independent of the start.

A larger class of sums has a sharp bound. Use any
2-adic integral linear combination of weights
\(\binom n j\binom{\ell(n)}k\) with \(j+k\le D<C\).
Write \(l=\lfloor\log_2(D+1)\rfloor\). Its weighted
sum of \(X\) changes by a multiple of
\[
                         2^{c-l+\nu_2 a}.                    \tag{4}
\]
The following proof permits mixed low digits and keeps
the dependence between them.

* In the weight replace \(\ell\) by \(Y\). The error
  per term is divisible by \(2^{c-l}\) by the binomial
  translation bound. The coefficients of \(n^i\) in
  \(U\) for \(i\ge1\) have valuation at least \(i\)
  by the root bounds, the factor \(6m\) and inversion
  of the odd constant term.
* For \(Y=\sum_i y_i n^i\), extract degree \(k\) in
  \(z\) from \(\prod_i(1+z)^{y_i n^i}\). For \(i>0\)
  expand the factor using \(\binom{n^i}{r}\)
  and \(r\) copies of \((1+z)^{y_i}-1\). A degree
  \(q\ge1\) from such a copy has coefficient of
  valuation \(v\ge i-1-\lfloor\log_2 q\rfloor\),
  since \(\binom{y_i}q=(y_i/q)\binom{y_i-1}{q-1}\).
  Thus \(i\le q+v\). The constant factor contributes
  no degree in \(n\). Including \(U\) and \(\binom n j\),
  a term with coefficient valuation \(v\) multiplies
  an integer-valued polynomial of degree at most \(D+v\).
  At finite precision this expansion is finite.
* Sum in the Newton basis. Degree \(r\) contributes a
  multiple of \(\binom C{r+1}\), with valuation
  \(c-\nu_2(r+1)\) when nonzero. Since
  \(\lfloor\log_2(D+v+1)\rfloor\le l+v\), this gives
  (4). For \(j=2^l-1,\ k=0\) the constant \(U(0)\)
  gives equality. Indeed the nonconstant coefficients
  of \(U\) have valuation at least \(i+1\) at degree
  \(i\). To see the extra bit at \(d=0\), the two
  roots agree modulo \(M\) coefficientwise by (3)
  before division by \(M\). Equivalently, their
  rescaled positive-degree coefficients divided by
  \(2^{i-1}\) agree modulo two by their quadratic
  recurrences. Their sum gains a bit. For \(d>0\)
  the extra factor follows directly. The nonconstant
  terms therefore contribute one more bit.

Apply the [screened pairing](prime_norm_half_lottery_strands.md)
with the shorter block \(s=L-b-4\) and its odd primorial.
The two possible starts differ by an odd multiple of
\(2^{s-1}\). At each requested prefix with \(C\ge2\)
all these weighted sums through \(c-l+s-1\) bits agree
between completions. The whole adaptive transcript
remains equal if all added queries obey these limits,
including negative shifts, both endpoints and branches.
The earlier one-proposal ceilings .49210533 and .49210692
still apply under Dirichlet GRH to that information.
This statement allows exact nonlinear processing of
the observations. A higher precision or use of the actual
start escapes the premise.

## What the square recovers

For \(m=1\) and the odd physical \(T\), each branch
has odd \(S_1\) by the [sum of address exponents](prime_norm_half_lottery_pool.md).
For a shift with \(\nu_2 a\ge2\),
\[
 S_{2,a}-S_2=2a\sum XU+a^2\sum U^2,\qquad S_2=\sum X^2 .
\]
The first sum on the right is odd. The valuation of the
change is **exactly** \(1+\nu_2 a\). Thus (4) cannot
be extended to a square of the high output. Surprisingly
the change itself is accessible at low cost.

### A target shift from a logarithm

Put \(p(v)=12v+6e-1,\ p_*=p(v_*)\).
For \(r=v_*+m\ell(n)\), \(U=1/p(r)\bmod 2^{h+1}\)
by (3). Also
\(\sum p(r)^{-2}=C/p_*^2\bmod2^{h+1}\). Indeed expand
in \(12m\ell/p_*\). The nonconstant coefficients have
valuation at least \(d+3\), their power averages lose
at most one bit by (2), and the sum gains \(c\).
Define
\[
 P(n)=\frac1{24m}\log\left(\frac{1+24(T-g(t_*+mn))}
                               {p(v_*+mn)^2}\right).
\]
The logarithm argument is \(1+24m z\), where
\(z=(T-f_e(v_*+mn,t_*+mn))/(m p(v_*+mn)^2)\).
Use the convergent 2-adic series at one. In particular
the calculation does not require taking the large
integer logarithm of a root. With
\(G(z)=\log(1+12m z/p_*)/(12m)\),
\(P(n)=G(Y(n))-G(n)\) by squaring \(p(\Phi)\).
Replace the second summand by \(G(\ell(n))\) in the
sum. Expanding at \(\ell\) and dividing the difference
by \(C\) leaves \(X/p(r)\bmod2^{h+1}\), since the
quadratic coefficient has valuation at least \(d+1\).
Consequently
\[
 \boxed{\ S_{2,a}-S_2 =
   2a\langle P\rangle + a^2 C/p_*^2 \pmod{2^{h+1}}.\ }         \tag{5}
\]
The integral series \(G\) has coefficient valuation
at least \((d+1)(j-1)\) for positive degree \(j\),
even after translation by an integral constant.
Composition with \(Y\) preserves this bound by
multiplying the series and adding the valuations.
Thus (2) applies directly. The forward coefficient
needs just a root modulo \(m\) for setup.

### A diagonal change from the inverse permutation

Write \(D(n)=Y'(n)=-(16(t_*+mn)+3)/p(\Phi(t_*+mn))\).
A simultaneous unit move in \(x,y\) takes \(X\) to
\(X+D-1\bmod2^{h+1}\) by the Taylor bound for \(\Phi\).
The square of the derivative is rational. Choose \(H(0)=0\)
with
\[
 H'(n)=D(n)^2=\frac{(16(t_*+mn)+3)^2}{1+24(T-g(t_*+mn))}.
\]
Its derivative coefficients in degree \(j\) have valuation
at least \((d+3)j\), by expanding the quadratic denominator.
Integration loses only \(\nu_2(j+1)\). Both \(H\) and
\(H\circ J\) therefore satisfy the hypotheses of (2).
The derivative of \(H\circ J\) at \(Y(n)\) is \(D(n)\).
Subtracting its value at \(\ell(n)\) and dividing by
\(C\) gives \(D(n)X(n)\bmod 2^{h+1}\). Averaging
\(H(n)-H(J(n))\) thus computes \(\sum DX\) to that
precision by the same permutation argument.

The sum of \((D-1)^2\) vanishes modulo \(2^{c+1}\).
The constant is divisible by four and all positive-degree
coefficients are divisible by four, by the implicit
derivative formula. The normalized power sums lose at
most one bit. With \(S_2^\nearrow\) at the other endpoint,
\[
 \boxed{\ S_2^\nearrow-S_2 =
       2\langle H-H\circ J\rangle-2S_1\pmod{2^{c+1}}.\ }      \tag{6}
\]
For the inverse samples solve \(g(t)=T-a_e(v_*+mn)\)
at the working precision, then take \(J(n)=(t-t_*)/m\).
Both primitives take polynomial work in the output
precision and prefix length. The full 380-bit calculations
used short coefficients of the physical constants.

### Limits of this contraction

For \(c\ge2\) divide (6) by four and take parity.
This gives the change of the \(X=0\bmod4\) count.
Indeed paired values have the same parity. Odd squares
are one modulo eight and even squares are zero or four
according to the second bit. At the next bit there is
already a collision on actual quadratic data. Take
\(h=3,\ x=2,\ y=3,\ T=1+8a\) with \(a=0,4\).
At branch zero and its shifted endpoint the pairs
\((S_1,S_2)\bmod8\) are \((7,3),(7,7)\) for both
starts. For branch one they are \((7,1),(7,1)\).
The pooled parities at \(X=0\bmod8\) are one and zero.
The two starts need different corrections even given
all four absolute summaries at these precisions.
Equation (5) also leaves the absolute \(S_2\) at one
reference target unknown. It predicts the extra bit
seen by the square from a known change of start.

This obstruction transfers to the physical block, without
relying on the example. For the paired shift with valuation
\(s-1,\ s\ge3\), **every** nonleaf prefix has identical
\(S_1\bmod 2^s\) by (3). Every even power sum is also
identical modulo \(2^s\), since the linear change contains
an even factor and the other changes contain \(a^2\).
This holds simultaneously at all cells and endpoints,
regardless of the number of moments acquired. Yet the
combined stencil complements under that shift. These
summaries can be added to the screened-policy bound above.
Odd powers of degree \(j\ge3\) escape the premise already
at the full prefix \(m=1\), since the coefficient of
\(a\) in the expansion modulo \(2^s\) is odd by
\(\sum X^{j-1}U=\sum X\bmod2\). Its half-period change
itself is predictable.

### Testing higher moments on arbitrary output lists

There is a separate limitation on any decoder relying
only on the abstract high outputs. Take \(k\) a power
of two, \(D_0=N/(2k)\ge4\), and split positive and
negative coefficients of
\[
                  (1-z^N)(1-z^{D_0})^k                       \tag{7}
\]
into two multisets. They have \(2^k\) elements each,
paired at the same residue modulo \(N\). Pad identically
if needed. Each of the two next-bit outcomes at \(2N\)
has opposite parity between lists for the single tap and
also the original \(N/8\) taps. The first test keeps
just the corresponding endpoint. The second counts
every \(jD_0,\ 0\le j<k\), with binomial multiplicity,
and \(2^k-1\) is odd.

Every ordinary integer power sum agrees modulo
\(ND_0^k\) by successive finite differences. For
binomial moments of degree through \(2^{64}-1\),
each difference loses at most 64 bits relative to its
step, by Vandermonde's formula on the binomial basis.
Taking \(k=2^{20}\) fits \(2^k\le C\) at the physical
affine prefixes. These moments still agree to at least
58,054,793,809,622 or 309,330,236 bits respectively.
This is a counterexample for lists with a specified
parent and no other constraints on the next bit.
The lists have not been realized on the actual conic.
Additional low-address relations could distinguish them.

## An exact rank at every prefix, including a genuine next bit

Let \(N\ge8\) be dyadic. For each prefix form the binary
word of its parity at targets \(T+ma,\ a\bmod CN\).
Use the two endpoints \((x+i,y+i)\), \(i=0,1\), both
branches, and either a single cell or all \(N/8\)
horizontal taps at spacing four. The physical starts
read only \(a=Cu\). This proof uses the original
quadratics and works past the last affine bit.

In \(\mathbb F_2[z]/(1+z^{CN})\) put \(t=1+z\).
Each contribution is the monomial with exponent
\[
 \frac{f_e(v+M(i+4k),t'+Mi)-T}{m},\quad
 v=v_*+mU,\quad t'=t_*+mV,\quad U,V<C
\]
with \(U,V\ge0\), and \(v_*\) chosen separately per branch.
For the single tap the order at one is exactly \(4C-2\).
For all taps it is \(CN/2-2\). In both cases the next
coefficient after the leading one is
\[
       \beta=\frac{f_0(v_*,t_*)-T}{m}+m(C-1)\pmod2 .          \tag{8}
\]

To prove this, first remove the tap sum at fixed endpoint.
Relative to \(k=0\) the added exponent is
\(4C[(p(v)+12Mi)k+24Mk^2]\). The bracket permutes
residues modulo \(N/8\) by odd divided differences.
The tap sum is therefore \(t^{CN/2-4C}\bmod t^{CN/2}\).
Its error starts beyond both coefficients of interest.
For a single tap use multiplier one. Now the diagonal
increment is \(C[p(v)+16t'+3+14M]\). On branch zero
the two endpoints give multiplier \(t^{2C}\bmod t^{4C}\).
Branch one starts at \(4C\) or higher. All terms up to
the required order thus come from the unshifted product
of the horizontal and vertical sums on branch zero.

The separate exponents relative to the first monomial
are \(p_* U+6mU^2\) and \((16t_*+3)V+8mV^2\). Each
permutes residues modulo \(C\). Its sum of monomials
starts at \(t^{C-1}\), and the coefficient at \(t^C\)
is the sum of its integer quotients by \(C\) modulo two,
by Lucas's identity. The two quotient sums add to
\[
 \frac{p_*+16t_*+3-2}{2}(C-1)
         +\frac{7m}{3}(C-1)(2C-1).
\]
On branch zero the first term is even. The starting
monomial gives the other term of (8). This proves the
two claimed orders and their next coefficients.

For the full stencil a half-shift of the word gives
\(t^{CN-2}+\beta t^{CN-1}\), an alternating word
supported at \(a=\beta\bmod2\). On the physical stride,
decimation of \(t^r\) keeps \(t^{\lfloor r/C\rfloor}\),
again by Lucas. For \(C\ge2\) exactly the first two
orders above reach the initial projected degree.
If \(\beta=0\), the physical single-tap order is three
and the stencil order \(N/2-1\). If \(\beta=1\) they
are at least four and \(N/2\). The respective exact
cyclic ranks in the first case are \(N-3\) and \(N/2+1\).
In particular this applies to a **single tap at**
\(N=4M\), the next degree bit after \(2M\).

### Many different physical responses after the suffix sum

For \(m\ge2\) the event \(\beta=0\) means the root
\(\Phi(t_*)\bmod 2m\) lies in the initial length-\(m\)
horizontal interval. As \(w\) runs from zero to \(m-1\)
the count is within \(2\sqrt{2m}(1+\log(2m))^2\) of
\(m/2\). Here is a short interval proof. Expand both
intervals by normalized finite Fourier inversion. The
input half interval kills all nonzero even frequencies.
For an odd input frequency, translation by \(m\) kills
even output frequencies by the isometry. For an odd
output frequency, square the absolute complete sum and
group by input gap \(l\). The [secant isometry](prime_norm_half_lottery_plateaus.md)
gives uniform coverage of one class modulo four for
the quotient of the root difference by \(l\). Unless
\(2m\mid4l\) the sum at that gap vanishes. At most
four gaps remain, so the complete sum is bounded by
\(2\sqrt{2m}\). The two nonzero frequency interval
norms are bounded by \(1+\log(2m)\) each by geometric
summation. The same error holds for any single output
interval.

At \(C=2,\ m=M/2,\ N=4M\) require both base residues
\(\beta_e=(f_e(v_{*,e},t_*)-T)/m\bmod2\) to be zero.
Here \(L_x=m\bmod M\), and \(\Phi_1=-1/3-\Phi_0\).
Writing \(a_*=-1/3\bmod M\) in \([0,M)\), the permitted
interval for \(\Phi_0\bmod M\) is
\([\max(m,a_*+1),\min(M-1,a_*+m)]\) including both ends.
Its length is \((M-2)/3\) for odd \(h\) and \((M+2)/3\)
for even \(h\). The above error leaves at least \(m/4\)
such prefixes at either physical plan.

The two branch-zero addresses give base exponents of
opposite parity at stride \(M\). Those of branch one
have the same parity. Indeed when \(\beta_e=0\) the
two matching low pairs use \(U=V=0,1\), and the exponent
difference is \((p_*+16t_*+3)/2+7m\bmod2\). Each
diagonal increment is even. In the parity class absent
from branch one, the branch-zero pair survives intact
since its difference is two modulo four. The output
word has support at most eight. Try all at most 56 ordered
pairs in its support. For the correct difference \(\Delta\)
put \(z_0=(\Delta-2-14M)/4\bmod M\). Then
\(3v+4t'=z_0\bmod M\). Substituting in the first
quadratic gives
\[
    56(t')^2+(13-16z_0)t'+2z_0^2-z_0-3T=0\bmod M.
\]
Its odd divided difference gives a unique \(t'\) by
Newton doubling and thus a unique \(w\bmod m\).
At least \(m/224\) distinct physical words remain after
summing the suffix. In a binary rank-\(r\) family the
restriction to \(r\) pivot columns preserves distinctness
and does not increase weight, hence
\(m/224\le\sum_{i=0}^8\binom ri\le(r+1)^8\).
This uses the entire period of starts. A single query
can still be sparse.

## Fixed starts and the remaining vertical digits

Now fix \(T,x,y\) arbitrarily. Use \(s=L-b-4,\ N=2^s\),
\(d=\lfloor(h+s)/2\rfloor\), so \(MN=2m^2\).
For each prefix consider the Boolean word on \(0\le V<C\)
giving the combined stencil parity before summing these
digits. Keep the same taps at the next degree bit. Write
\(n=N\) at the parent and \(n=2N\) at a child, and
\(U_0=Cn\). For the two children count the lower and
upper outcomes separately.

On branch zero the high root in units \(m\) has form
\(P_w+D_w V\bmod U_0\). At the parent
\(D_w=-(16t_*+3)/p(v_*)\). At the child replace \(p\)
by \(p+6m\), because \(6mU^2=6mU\bmod4m\), while
\(8mV^2\) vanishes. The opposite slope is \(-D_w\)
by conjugacy. Equivalently use the derivative at the
full root plus \(2m\) modulo \(4m\) for the child.
The [slope isometry](prime_norm_half_lottery_pool.md)
shows that \(D_w\) covers the class three modulo four
twice at the parent and once at the child.

Restrict to \(D_w=jn-1,\ 1\le j\le C\). The diagonal
shift \(C(-D_w-1)\) on branch one vanishes. On branch
zero it is \(-2C\bmod U_0\), so the two disjoint
endpoint masks combine. With \(Z=P_w+D_w V\bmod U_0\)
the entire word becomes
\[
  1_{\{Z\bmod 2C<C\}}\,
  1_{\{\,\sigma CN\le Z<\sigma CN+CN/2\,\}}.                 \tag{9}
\]
Use \(\sigma=0\) at the parent and either zero or one
at the child. Both branch cancellation and the second
degree term of the next bit enter (9).

### Deep plan, \(c=83047818,\ s=380\)

Put \(J_0=2^{\lfloor c/2\rfloor}\) and
\(H_0=2^{\lfloor c/4\rfloor-5}\). Select \(H_0\)
successive \(j\) starting at \(\lceil J_0/(2n)\rceil\).
The slopes lie strictly between \(J_0/3\) and \(J_0\).
Transitions of (9) in one circle occur at \(N/2\)
multiples of \(C\), spaced at least \(C\) apart.
The sampled run advances
\((C-1)D_w=jU_0-C-D_w\). Its adjacent transition
count is between \(jN/2-2\) and \(jN/2\), hence
above \(J_0/16\) for these choices.

Two rows of slopes \(D_j,D_k\) can change at the same
adjacent positions only if the crossing locations
\((lC-P_j)/D_j,(l'C-P_k)/D_k\) are within one step.
Thus \(lD_k-l'D_j\) lies within \(D_j D_k/C\le1\)
of a fixed real, with strict endpoints. There are
at most two integers and at most \(\gcd(D_j,D_k)+1\)
solutions per integer, since \(l\) ranges over length
at most \(D_j\). The gcd divides \(j-k\) as both
slopes are units modulo \(n\). Across all other
selected rows fewer than \(2H_0(H_0+1)<J_0/16\)
positions can coincide. Each row has a private adjacent
change. The binary rank is at least
**\(2^{20761949}\)**, separately for the parent and
either child.

### Shallow plan, \(c=27682800,\ s=55365398\)

The low gate in (9) needs a common interval here.
The allowed prefixes are \(w=w_0+l n/4\), with
\(0\le w_0<n/4\) and \(0\le l<4m/n\), by the
same isometry. At \(t_0=B+w_0\) write
\(\Phi'(t_0)=-1+nJ_*\) and
\(u=-(3\Phi'(t_0)^2+4)/p(\Phi(t_0))\), odd.
For \(\delta=l n/4\) Taylor expansion gives
\[
 \Phi(t_0+\delta)=\Phi(t_0)-\delta+
       \frac{n^2}{8}(2J_* l+u l^2)\pmod{2M}.
\]
The cubic coefficient is divisible by eight by the
implicit equation. For the subsequent terms use
valuation at least \(j-1\) at order \(j\). Already
\(3s-3\ge h+1\). With \(g_0=n^2/(8m)\), the
intercept modulo \(2C\) is therefore
\[
     P_l=P_0+g_0(2J_* l+u l^2)+
           \lfloor(r_0-\delta)/m\rfloor ,
\]
where \(r_0=(\Phi(t_0)-L_x)\bmod m\).
The floor is zero or minus one. The modulus \(2C/g_0\)
is \(2^{205}\) or \(2^{203}\). On the half where
\(l+J_*/u\) is odd, completing the square leaves
a uniform class modulo eight at this modulus. Every
odd square is one modulo eight and each unit in that
class has four square roots, by lifting the roots in
pairs. Thus \(C/4\) or \(C/8\) choices respectively
give a phase before the floor in \([C/2,C)\bmod2C\).
Here \(C/2\) is divisible by \(8g_0\). For these
choices the low gate passes throughout \(0\le V<C/2\)
since \(D_w=-1\bmod 2C\).

Choose one such \(l_0\). Every \(l=l_0\bmod2^{205}\)
has the same property. The slope isometry maps them
onto a full class \(j=j_0\bmod2^{205}\) modulo \(C\).
Take \(J_0=2^{\lfloor c/2\rfloor}\),
\(H_0=2^{\lfloor c/4\rfloor-110}\), and \(H_0\)
successive members of this class in \([J_0/8,J_0/4)\).
Only the upper interval of (9) remains on the common
half. Dividing the progressions by \(n\) gives step
\(j-1/n\) on a circle of length \(C\) with two boundaries
per turn, separated by at least \(C/4\). The number
of transitions exceeds \(J_0/16\) since the total
advance is \((C/2-1)(j-1/n)\).

At a crossing the boundary after division is on the
grid \(l C/4\). Replacing \(j-1/n\) by \(j\) moves
the computed crossing by less than one step since
\(V/n<1\). Two simultaneous changes require
\(lk-l'j\) within \(8jk/C\le1/2\) of a fixed real.
There is at most one integer and at most
\(2\gcd(j,k)+2\) pairs because \(l\) spans length
at most \(2j+1\). Use \(\gcd(j,k)\le|j-k|<
2^{205}H_0\). Union over the other rows costs below
\(J_0/16\) transitions. The private changes prove
binary rank at least **\(2^{6920590}\)** at the
parent and at each child. These two fixed-start
bounds price a shared linear representation of the
suffix functions. They leave a direct computation
of their total XOR open.

## After the real small-prime screen and the suffix XOR

The preceding short stencil is a diagnostic. The following
bound uses single cells of the actual expanded disk. All
matrix columns use the same fixed target draw. Rows index
vertical low prefixes. A column is one folded cell, with
the suffix, both branches, four coordinate signs and
the 1,024 packet rows already summed modulo two. Include
the central cell once and allow noncentral taps throughout
the stated neighborhood. Use a common congruence once
per row, selecting any one retained slot in that row.
XORing repeated copies of the same residue across every
slot would define a different matrix.

### How many slots remain?

For fixed slope and one row, reduce the random start modulo
the primorial \(W_0\) of primes from five through
\(2^{22}+1\). Its distance in total variation to uniform
is at most \(W_0/K\), with \(\log_2 W_0<8388631\) by
the [primorial estimate](prime_norm_half_lottery_trace.md).
Under uniformity each prime independently strikes one
uniform progression of the \(n_0=32767\) slots. The
coefficients of start and slot are units at all these
primes. No independence across rows is needed.

After primes five through 67 the third-order
inclusion-exclusion lower bound is
\[
 n_0-\sum_p\lceil n_0/p\rceil+
 \sum_{p<q}\lfloor n_0/(pq)\rfloor-
 \sum_{p<q<r}\lceil n_0/(pqr)\rceil=11934 .
\]
A subsequent prime \(p\ge71\) can remove at most
\(b(L_0)\) eligible slots, \(L_0=\lceil n_0/p\rceil\).
For each of the first \(k\) earlier primes one progression
is already forbidden within the strike. Extend to a full
length \(L_0\), use the second-order upper and minimize
over \(0\le k\le12\) to get
\[
 b(L_0)=\min_k\left[L_0-\sum_{i\le k}\lfloor L_0/p_i\rfloor
           +\sum_{i<j\le k}\lceil L_0/(p_i p_j)\rceil\right].
\]
Reveal the larger primes in order. The conditional mean
of the final count is the current count times the product
of all remaining survival fractions. Its increment range
at \(p\) has length at most \(b(L_0)\prod_{q>p}(1-1/q)\).
With directed integer arithmetic at scale \(2^{48}\),
the full tail product is between 79,948,959,106,939 and
79,948,959,197,991 divided by that scale. The upper sum
of squared ranges times \(2^{96}\) is
30,899,111,614,875,407,578,159,448,381,254,131.
Using .284 and 390100 respectively in the bounded-range
martingale inequality gives
\[
 \Pr(\text{fewer than 64})\le
 \exp\left(-2(11934\cdot .284-64)^2/390100\right)+W_0/K
          < 2^{-81.7}+W_0/K .
\]
All 2,048 rows thus keep at least 64 candidates except
on probability below \(2^{-70}\). This estimate concerns
candidate supply after the small screen, irrespective
of primality. It does not waive the cost of the screen.

### Unit rows shared over all fine splits

Use the [neighboring-label witnesses](prime_norm_half_lottery_pool.md)
with \(S=2^{120}A\,2^b,\ \rho=L-b\), starting at
slot zero. Their degrees are \(T_{j0}-(2i+\sigma)S\)
for \(1\le i\le2^{\rho-132}\). A neighboring prime
gives one site with sign \((-1)^\sigma\) at modulus
\(S\), at least \(2S\) below the original degree.
The previous axis and row-spacing tests ensure that
these sites have distinct folded cells and are outside
one another's neighborhoods of radius \(2^{20}\) in
units of \(2^b\). They are inside the original disk
for every slot since the slot step \(F\) is positive.
All slot choices agree modulo \(2S\mid F\). In
particular the conclusion holds on the screen event
for any selected retained slot per row, even chosen
after seeing the complete draw.

Set \(H=110730990\). Use the [coarse lattice certificate](prime_norm_half_lottery_orbits.md)
at \(m_0=2^H\). For a strong low address \(t\bmod m_0\)
there is at most one site in the whole coordinate box
across both branches and all rows at modulus \(2m_0^2\).
The probability loss per neighboring label from removing
weak addresses is at most \(2^{81+2(L-H)-H}=2^{-91}\).
Indeed the downward shift preserves the congruence, the
same radius bound and the stride condition on the first
coordinate. Each integer site still fixes at most one
start. This applies the weak-address estimate separately
to each neighbor before taking expectations.

Thus for any spatial split \(H\le h'\le b\), any
prefix depth \(H\le d'\le h'\) and any power-of-two
degree modulus from \(2m_0^2\) through \(S\), each
strong witness has its own prefix. On the witness
columns its row is a unit vector. Any other entry
would be a second site for that coarse address, or
the same site shifted to another witness column.
The box and the disjoint neighborhoods exclude both.
This holds simultaneously for the full range of
choices, including \(2(2^{h'})^2\) and \(4(2^{h'})^2\)
and signed taps up to \(2^{20+b-h'}\) cells per axis
with odd central coefficient. The expanded disk can
include artificial interior points. This argument
prices the indicated matrix before the global disk sum.

### Shorter prefixes close to the final precision

There is a separate extension at the fixed modulus \(S\)
to \(m'=2^{83048277}\), close to the affine group size.
Write \(M=2^b,\ R=A/M,\ C'=M/m'\).
Pool the same screened rows. Bound the expected number
of ordered pairs of distinct congruent hits sharing
\(t\bmod m'\) in a single row. Use \(r=3v\) or
\(-3v-1\) on the two branches, so
\(3 f=2r^2-r+3g(t)\). The sites obey \(|r|<3A+1\),
\(|t|<A\). Equality of degrees modulo \(S\) forces
the two coordinate differences to have the same
valuation by the odd divided differences. They are
\(D(d_1,e_1)\) with \(D=m'2^l,\ l\ge0\) and both
multipliers odd. Neither difference can vanish alone
in this box. After division by \(D\) the congruence is
\[
 d_1(4r-1)+3e_1(16t+3)+D(2d_1^2+24e_1^2)=0\bmod S/D.
\]
When compatible it gives \(r=z+c_1 t\bmod S/(4D)\)
with \(4\mid c_1\). The modulus exceeds \(M\) since
\(D\le2A\). The first degree modulo \(M\) now fixes
one class of \(t\bmod M\), again by odd divided
differences. Thus at most \(3R\) heights and
\(1+28\cdot2^l/(C'2^{120})\) horizontal coordinates
are possible per displacement. Counting at most
\(56(R C'/2^l)^2\) signed displacements at level \(l\)
and summing gives fewer than \(2^8 R^3(C')^2\) pairs
before matching the start. That match has probability
\(M/S\) since the anchor interval is a multiple of
\(S/M\). Sum over 1,024 rows and use Markov at
\(R2^{-156}\). The failure probability is below
\(2^{54+2(L-83048277)-L}=2^{-101}\).

For two rows there are at most \(3A\cdot3A/m'\)
height pairs and \(8R\) choices per horizontal
coordinate after imposing the degree modulo \(M\).
The odd slope and row gap give joint matching probability
at most \(2^{10}(M/S)^2\). Summing over fewer than
\(2^{20}\) row pairs gives expected count below
\(2^{-200}R^2/m'\). The same Markov threshold costs
less than \(2^{-44}R/m'\), so both losses together
cost below \(2^{-100}\). Removing every witness involved
in these ordered collisions leaves uniquely occupied
prefixes at \(S\), and every refinement inherits that
uniqueness.

### Probability and scope

Use \(p_-=1.30288\cdot10^{-8}\) and the same normalized
second moment \(1+\eta\) as in the
[earlier witness proof](prime_norm_half_lottery_pool.md).
Under Dirichlet GRH the resulting joint probability
per packet for both signs is at least
\[
 1-\frac{2\eta}{\eta+(15/16)^2}
  -\frac{64(2^{-335}+2^{-91})}{p_-}
  -2^{-73}-2^{-70}-2^{-100}.
\]
This includes near-axis and weak-address losses by
Markov at one thirty-second of the lower prime mean
per sign. At each coarse split more than \(R2^{-154}\)
witnesses remain per sign. The shorter prefix bound
removes fewer than \(2R2^{-156}\) more. The permutation
submatrices therefore give the following binary ranks.

| \(b\) | Joint probability above | All fine splits, rank above | Shorter prefixes at \(S\), rank above |
|---:|---:|---:|---:|
| 110,730,997 | .95827 | \(2^{55365248}\) | \(2^{55365247}\) |
| 166,096,015 | .92543 | \(2^{230}\) | \(2^{229}\) |

At \(S\) either next-bit outcome can be restricted to
its own witnesses. At a smaller modulus dividing \(S/2\)
all those witnesses are in its positive child. The
argument does not imply both signs occur there. These
are rank bounds on separating addresses from spatial
cells after summation over entire suffixes, for fixed
starts and the actual retained rows. Even a bit per
basis vector at the smaller \(2^{229}\) bound takes
more than \(2^{162}\) years at 320 decimal GB/s. A
different scalar computation could avoid the matrix.

## Replay and decision

Use the [local implementation](prime_norm_half_lottery_prefixes.py).
The time output is retained without filtering for the
per-run compute and memory charges.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_prefixes.py
~~~

* All 960 Newton sums matched direct lifting. All
  16,896 weighted shift checks passed with equality on
  the 2,304 sharp tests. The square violated the proposed
  linear bound in all 32 controls. The first case had
  \(h=3,T=1,e=0,x=-3,y=-4,a=4\), giving change
  eight modulo 32. Equations (5) and (6) then matched
  960 target and 240 endpoint changes, including all
  176 two-bit parity tests. The actual third-bit
  counterexample above was found by enumeration.
* At 380 bits both proof plans used \(T_0=-1/3\) at
  the required low precision. The same low data suffice
  even with any legal start, row and slot translation.
  For \(w=179\bmod 2^d,\ d=0,4,16,128,1024\), both
  branches agreed with an independent bit lift, power
  series and Bernoulli calculation. All twenty parent
  sums matched subdivision into two prefixes and the
  translated endpoint. At \(d=0\) the low 32 bits of
  \(S_1\) were 240147579 and 1191508187. The coefficients
  of \(a\) in (5) were 2885123426 and 4251479830
  modulo \(2^{32}\). The \(a^2\) coefficients vanished
  at all 380 bits. Equation (6) gave 217589988 and
  736082152 modulo \(2^{32}\). All twenty triples
  of 380-bit answers passed subdivision. The synthetic
  test gave 48 opposite child parities and 240 matched
  power and binomial comparisons at the predicted bounds.
* All 8,060 histogram orders, next coefficients and
  stride projections passed, with 1,940 complete
  coordinate enumerations and 1,063,424 half pairs.
  Among 6,132 two-suffix prefixes the 2,055 marked ones
  were all decoded and distinct within their panels,
  including 20 with cancellation. An independent
  in-memory enumeration at \(h=3,\ldots,7\) with
  \(N=8,4M,8M\) checked 8,838 orders and phases,
  3,056,256 half pairs and 4,374 decimations. Through
  \(h=13\) it decoded all 8,206 marked pairs in
  24,564 prefixes by an exhaustive slope map.
* The first small transition run expected a uniform
  odd-square count on a window shorter than the
  spacing at \(c=5,s=7\) in the doubled period. The
  formula needs \(8g_0\mid C/2\). The three short
  windows had 24 admissions in total and were checked
  directly. The final run passed 8,928 phase comparisons,
  2,628 continuation words and 13,140 direct root tests.
  Summing binary ranks over the separate parent and child
  panels gave 744 and 372 for the deep controls and
  738 and 764 for the shallow controls. The corresponding
  distinct-word totals were 744, 372, 739 and 764.
  Independently, arbitrary-precision checks at
  \(c=6,7,8\) gave 4,032 matching phases, 504 admissions
  and 5,880 direct root comparisons. An initial control
  expected only one word per parent slope. Its two
  prefixes can have different phases. Checking the lower
  bound instead passed.
* Independent directed-integer sieves agreed on 295,945
  primes, the initial slot bound, both product bounds and
  the squared ranges above. Seven timed runs including
  partial replays and the failed short-window assertion
  used **14.18 M4 CPU seconds**, 14.83 summed wall seconds
  and 82,329,600 bytes peak RSS. The final replay used
  4.60 CPU and 4.73 wall seconds. Independent in-memory
  controls were untimed. No GPU or cloud computation.

Use the [two independent packets](prime_norm_half_lottery_runs.md)
of 1,024 by 32,767 distinct positions each. Overlap between
packets is allowed. Take zero prior exclusions, the two
and three conditions and the [optional charged screen](prime_norm_half_lottery_sharing.md)
through \(2^{22}+1\), charging prime generation, reductions,
2,048 starts per prime and all strikes. Under Dirichlet GRH
the supply per slope and slot exceeds \(2^{221461753}\)
or \(2^{166096735}\) proof-eligible prime starts. The
.52667404 and .52470821 floors assume exact bitmap acquisition
within budget. Include 110,730,897 or 83,048,388 input bytes
at 16–80 seconds per 41,524,201 bytes rounded up, 10,800
seconds setup, four .001-second actions per position,
4,194,176 bytes of reusable bitmap storage, selection,
output, 75 reserve days, one deterministic proof and
independent signed replay. Each proof path requires
553,654,609 or 498,289,591 squares and 996,578,221 or
830,483,167 linear steps, respectively .0066899224 and
0–.001 T4 seconds per operation. This leaves
15,375,589–17,368,916 or 16,448,608–18,109,703 seconds
for screening, all root and mean evaluations, any missing
moment constants, interval selection, actual scalar
parities, memory, retries and handoff.

The short mean computations do not acquire the required
bitmap. No prime ranking was trained or credited. The
[direct estimate](prime_near_precision.md) remains
**139,017–159,354 years for a 50% chance** on one M4
thread and one T4 with independent final survivors and
pilot prices. The endpoints measure price sensitivity.
No qualifying discovery. The December 20, 2026
[EFF listing](https://www.eff.org/awards/coop) and
[official rules](https://www.eff.org/awards/coop/rules)
checks in the [earlier note](prime_norm_half_lottery_balls.md)
apply. The $150,000 tier requires at least 100 million
digits, earliest verifiable UTC proof of a distinct
integer, a deterministic reproducible proof, open methods
and code, hardware and timing details, unrestricted
redistribution, independent checking and a published
citation after EFF-approved refereed review.

## Next decisive experiment

The unknown reference square is the first nonlinear
constant. Double a bin of size \(M\) to \(2M\) keeping
the same lower endpoints. For each root pair the high
indices on the two halves of the enlarged vertical
interval become \(\lfloor X/2\rfloor\) and
\(\lfloor(X+D)/2\rfloor\) up to the charged higher
Taylor bits. Here \(D\) is an odd representative of
the slope. Multiplying their squared sum by four gives
\[
 2X^2+2(D-1)X+(D-1)^2+2D(X\bmod2).
\]
The middle terms are the diagonal change just computed.
The obstruction is now a weighted count of odd carries.
Test the forward and inverse bin recurrences together
with a one-bit displacement of the lower endpoint.
Require an actual third-bit count and contraction of
the unknown reference quantities per doubling. Compare
to a direct signed trace at the next physical precision.
A recurrence requiring all child carry classes would
still need an exponential traversal.
