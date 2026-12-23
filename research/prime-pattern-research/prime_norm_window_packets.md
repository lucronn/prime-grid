# Low vertical words on a complete dyadic prime panel

## Protocol · 2026-12-20

Use the [paired permutation](prime_norm_window_permutations.md)
with \(2^{25}\) distinct labels, random allowed TF25 start,
uniform anchor and odd slope. Keep the same proof, annual
calendar and zero prior exclusions. Try to sum blocks at once
and test what is lost by taking just a linear part. Charge
all blocks, surviving sites, empty searches, carries, wheel
residues, output positions and both proof paths. A discovery
improvement requires a priced acquisition. Use exact small
examples and directed bounds on one low-priority offline
Apple M4 thread. Keep all predictive confirmation sets sealed.

1. For even \(i=2u\), fix \(u\bmod R\) and its vertical
   partner modulo \(R\). Try an exact affine lift and
   keep the remainder. Reconstruct every height from both
   branches, clip before slope inversion, compare to direct
   signed norm counts. Check endpoints, ties, negative
   lifts, repeated representations, wheel residues and
   last addresses. Require failures on removing the carry,
   one slope bit, either branch or the quadratic remainder.
   Test if both partners can ever survive the same wheel.
2. Compare with the [coarse block traversal](prime_norm_window_blocks.md).
   Try the maximal common binary precision and the **entire**
   wheel at a cut of 85,000,000 bits. Use a reduced basis
   and complete local conics. Determine whether even one
   affine local restriction survives in typical blocks.
   At 99,657,852 bits compare the partial wheel and cost of
   the remaining slot constraints. Explicit methods must fit
   the annual allowance even counting just one bit per input.
3. Test a different simplification. Can all signed sites in
   the **final** panel be distinguished by only the low
   512 bits of the vertical coordinate? Predict a probability
   of any collision below \(2^{-140}\) on the actual sampler.
   For different slots, count the second moment at a fixed
   dyadic proof residue by linear differences at the odd
   wheel and by averaging the slopes. For the same slot,
   reduce two representations to a product of norms. Try
   Cauchy on comparable factors and a binary conic estimate
   for the large factor at unequal scales. Verify the change
   of variables, including denominators at three, and test
   miniature collisions via a second implementation. Check
   whether uniqueness helps a parity calculation whose
   touched blocks can be chosen adaptively.
4. As a control replace the high affine map by shared
   overlapping slices of one uniform word. Prove the pair
   law and test pre-shifting the low slot address, binomial
   projection, carry omissions and short windows. Price any
   work still needed to sum the selected contributions.

### Additional cost test before the replay

Use the cross-slot second moment to bound adaptive queries
of whole low blocks. First disclose the complete low class
and the entire slope, then also the low 400 bits of the
anchor. Price a list of \(2^{67}\) blocks with access
to the true sites found in each queried block. Also try
a bounded message about the remaining anchor. Compare
with a full-information control. A hit in this test can
be any site at all, including a composite representation.
Test the exact second moment by summing all congruence
classes at miniature exponents. Require the slope and
wheel calculation to include zero differences and all
prime factors of the linear coefficients.

## Result

The low 512 bits of \(t\) distinguish **all integer
representations at all 33,554,432 selected positions**
except on a set of draws of probability below \(2^{-140}\).
This includes multiple representations at the same slot.
It is an unconditional probability bound under the specified
draw. No label is rejected on that basis.

This rules out saving the final sum by canceling pairs
within those blocks. It also permits an occupancy bound.
With the low class, slope and 400 low anchor bits disclosed,
even \(2^{67}\) adaptive block probes hit any selected
site with probability below \(2^{-184}\). The probe bound
allows another 80 arbitrary bits of anchor information at a
weaker threshold of \(2^{-144}\). Full use of the anchor
in an implicit calculation is open.

At 85,000,000 fixed bits, a different difficulty arises.
After the strongest affine binary test and the whole
wheel, almost all blocks still contain more than
\(2^{28617999}\) odd bins for each requested address
prefix, before testing its higher bits. The compressed
answer has an explicit reader, but no affordable one.

## Population and a useful change of sign

Use \(E=332192840=2k,\ B=k-19,\ H=2^B\) and the
[previous sampler](prime_norm_window_permutations.md).
Let \(W\) be the odd primorial through \(2^{25}\),
\(w=\operatorname{bits}(W)\), \(U=W/3\),
\(\ell\) the least odd integer at least \(w+457\),
\(d=k-\ell,\ D=2^d\). Put
\[
 P=D/16,\quad L=H/P,\quad J=2^{B+1-w},\quad
 m_0=32HW,\quad Y=m_0J,\quad n=2^{25}.
\]
Here \(L/W>2^{442},\ WJ\ge H,\ 117521799\le d\le117698032\).
Draw independent uniform \(a<J\), odd \(b<J\), and
\(c<m_0\) in the allowed classes. These have
\(c=D-1\bmod2D,\ c=1,2,3\) at \(3,5,7\) respectively,
and are units at the remaining wheel primes. Their number is
\(C=L\varphi(W/105)>LW/840\).
Use \(x_j=(a+bj)\bmod J,\ N_j=Y+c+m_0x_j\) and
\(e_*=(Y+c-31)/96\). All labels are distinct and in the
required size interval. There are zero prior exclusions.

In the signed count use \(G(i)=(3i^2+i)/2,\ F(t)=8t^2+3t\)
on \([-H,H)\times[-H/2,H/2)\), at
\(G+F=e_*+HUx_j\). Equivalently use
\[
 4z+1=(-1)^i(6i+1),\quad
 g(z)=2z^2+z,\quad f(t)=24t^2+9t,\quad
 32(g(z)+f(t))+31=4(4z+1)^2+3(16t+3)^2.
\]
Here \(z\) is in \([-2H,2H)\). At a true label
\(3\nmid4z+1\), so exactly one of the two signs returns
\(6i+1\). This embeds the two branches in one rectangle.
Both \(g,f\) are isometries at every dyadic precision,
since their difference quotients are odd. All true sites
satisfy \(g+f=P/2-1\bmod P\).

## Distinct positions and adaptive blocks

Put \(S=2^{512}\). Let \(Q\) be any power of two at most
\(2^{400}\). For fixed \(c\), \(l<Q\) and \(\tau<S\), let
\(A(c,l,\tau)\) count sites with \(t=\tau\bmod S\) across
**all** \(x<J\) with \(x=l\bmod Q\). The second moment is
\[
 \sum_{c,l,\tau} A(c,l,\tau)^2
          < \frac{2^{16}H^2 L}{S W Q}.                       \tag{1}
\]
To prove this, first separate by \(z_0=z\bmod P\).
The condition at \(P\) fixes \(t_0=t\bmod P\) as a
permutation of \(z_0\). Thus there are \(P/S\) possible
charts per \(\tau\). Cauchy costs this factor. In each
chart take \(z=z_0+Pr,\ t=t_0+Pw'\) with intervals of
lengths \(4L,L\) in the two new coordinates. Drop the size
and unit restrictions for an upper bound. Equality of
the classes \((c,l)\) requires congruence of \(g+f\)
modulo \(HWQ\). Conversely each residue of this energy
determines at most one such pair, because \(Q\mid J\).

A difference \((u,v)\) between two lift indices must obey
\[
 (4z_0+1)u+(48t_0+9)v+
 P(4ru+2u^2+48w'v+24v^2)=0\bmod LWQ .
\]
Since \(LQ\mid P\), this forces \(v=\kappa u\bmod LQ\)
with \(\kappa=-(4z_0+1)/(48t_0+9)\). As \(z_0\) varies
the slope is uniform over \(-1\bmod4\). Indeed differences
of the cross products have valuation exactly
\(2+\nu_2(\Delta z_0)\) up to the modulus. The term with
\(48\Delta t_0\) is divisible by two extra powers of two.

Modulo \(W\) this is a linear equation in \(r,w'\).
Each complete period square contributes at most
\(W\gcd(u,12v,W)\le3W\gcd(u,v,W)\). Tiling and
\(L/W>2^{442}\) give at most
\(16 L^2\gcd(u,v,W)/W\) pairs for a given admissible
difference. The factor three handles the bad coefficient
at three. If one difference vanishes, \(v=0\) and
\(u=0\bmod LQ\), of total gcd weight at most
\(W+12<L/Q\). Otherwise set
\(j=\nu_2(u)=\nu_2(v)<\log_2 L\). The probability over
the slopes is at most \(4\cdot2^j/(LQ)\).
Expand \(\gcd(u,v,W)=\sum_{h\mid(u,v,W)}\varphi(h)\).
There are at most \(8L/(h2^j)\) and \(2L/(h2^j)\)
nonzero multiples in the two ranges. Hence the average
remaining gcd weight is at most
\[
 \frac{128 L}{Q}\sum_{h\mid W}\frac{\varphi(h)}{h^2}
 \le\frac{128 L}{Q}\frac W{\varphi(W)}<\frac{2048 L}{Q}.
\]
Multiplying by \(16L^2/W\), by \(P\) charts and by
\(P/S\) proves (1).

### Two uses of the same count

For distinct slots take \(Q=1\). Their ordered addresses
have each atom at most \(2^{1+\nu_2(j-i)}/J^2\), by
the [odd-slope law](prime_norm_window_permutations.md).
After averaging \(c\), divide (1) by \(CJ^2\) to obtain
at most \(2^{26}/S\) before this gap factor.
For \(n=2^{25}\) the sum of the gap factors over all
ordered distinct positions is exactly \(25n^2\), by
grouping at the first unequal bit. The total probability
of any cross-position collision is below **\(2^{-431}\)**.

For probes, disclose \(c,b,a\bmod Q\), and optionally
any \(h\)-bit message about the rest of \(a\). Grant a
query all actual selected sites in a chosen \(\tau\).
Until the first hit all answers are empty. For fixed
public information and random tape the union of these
all-empty paths across messages therefore uses at most
\(M=2^{67+h}\) blocks. In one slot the remaining address
is uniform in its \(J/Q\) lifts before conditioning on
the message. For each public class the count in the
chosen blocks is at most \(\sqrt{M\sum_\tau A^2}\).
Averaging the uniform \(l,c\) and applying (1) bounds the
probability of **any** hit by
\[
       n\sqrt{\frac{MQ}{CJ^2}\sum_{c,l,\tau}A^2}
        <2^{(50+67+h+26-512)/2}.
\]
At \(h=0,80\) the exponents are \(-184.5,-144.5\).
This bound includes an idealized constant-cost answer
per block. It does not cover an algorithm that reads the
whole remaining anchor or obtains information from a
query even when the block has no selected sites.

## Repeated representations at one position

Fix two distinct points of the same norm sharing \(t\bmod S\).
Then the \(z\) coordinates agree modulo \(S\) by isometry.
Write their difference as \(Sg_0(u,v)\) for \(g_0>0\)
and a primitive signed pair. Neither entry vanishes by
injectivity on signed integers, and both are odd by the
norm equation. Let \(X=4z+1,\ Y'=16t+3,\ \rho=\gcd(u,3)\).
Equality of norms says
\[
 u(X+2Sg_0u)+3v(Y'+8Sg_0v)=0.
\]
Thus \(X+2Sg_0u=3v l/\rho,\ Y'+8Sg_0v=-u l/\rho\)
for an odd integer \(l\), and
\[
 \rho^2 N=(u^2+12v^2)(3l^2+16 S^2\rho^2g_0^2)=A_1 A_2 .
\]
The tuple determines both signed points. Retain just
\(A_1A_2=\rho^2(D-1)\bmod 2D\), since \(N+1\) is
an odd multiple of \(D\). For a dyadic upper endpoint
\(a_1/2<A_1\le a_1\) use \(a_2=2^{12}H^2/a_1\) as an
upper bound for \(A_2\), since \(N<128H^2\).
There are fewer than \(2^{29}\) scales by the coordinate
bounds, and two choices of \(\rho\).

### Comparable factors

Let \(r_i\) be the representation counts for the indicated
factors up to \(a_i\), allowing all integer \(u,v,l\) and
positive \(g_0\). On the physical range,
\[
   \sum r_1^2\le228a_1(1+\log(2\sqrt{a_1}))^2<2^{62}a_1,
   \qquad \sum r_2^2\le5a_2/S .
\]
For the first, equal \(v^2\) costs at most \(36a_1\).
Otherwise fix \(p=|v_1-v_2|,\ q=|v_1+v_2|\).
At most four orientations and \(2\tau(12pq)\) signed
divisor pairs remain. Use \(\tau(12pq)\le6\tau(p)\tau(q)\)
and \(\sum_{j\le x}\tau(j)\le x(1+\log x)\).
For the second, equal \(g_0\) costs at most \(4a_2/S\).
With \(G_0=\lfloor\sqrt{a_2}/(4S\rho)\rfloor\), the two
orders of distinct positive indices give at most
\[
 12(2\cdot512+5)[2G_0(1+\log(2G_0))]^2
 \le 3(2\cdot512+5)a_2(1+\log a_2)^2/S^2
\]
by factoring the difference of the \(l\)-squares.
Use zero if \(G_0=0\). This proves the second estimate.

If \(a_1,a_2\ge D\), grouping each factor by residue
modulo \(2D\) costs at most \(2a_i/D\) in its squared
norm. The unit residues pair bijectively under the
product constraint. Cauchy bounds the number of tuples
at this scale by \(2^{34}a_1a_2/(D\sqrt S)\).
Each tuple fixes one label and hence at most one pair
\((c,x_j)\). Since \(H^2/(CJD)=2^{w-5}/\varphi(W/105)<53\),
summing over all slots, scales and choices of \(\rho\)
costs less than **\(2^{-149}\)** in probability.

### Unequal factors

If one endpoint is below \(D\), the other \(b_1\) exceeds
\(2^{12}H^2/D\). Count the large factor in one prescribed
odd residue modulo \(2D\). The form after division by an
odd unit is \(x^2+\kappa y^2\), with
\(h=\nu_2(\kappa)=2\) or \(2\cdot512+4\).
Use centered intervals of lengths \(L_1,L_2\le3\sqrt{b_1}\),
with \(L_2\le3\sqrt{b_1}/S\) for the second factor
using \(y=g_0>0\). If \(L_1\ge D\), count at most two
\(x\) classes modulo \(D\) per \(y\), for a total at most
\(4L_1L_2/D\).

Otherwise fix an allowed parity of \(y\) and \(x\bmod4\).
A square root \(x=f_0(y)\bmod D\) exists uniquely for each
\(y\) of that parity, since the right side is one modulo
eight. Put \(m=\lceil d/2\rceil\). For two such \(y,z\)
the sum of the roots has valuation one. Taking differences
of their squares gives \(\nu_2(f_0(y)-f_0(z))\ge
\min(d,h+\nu_2(y-z))\). The slope
\(T(y)=-\kappa y/f_0(y)\) therefore has difference
valuation \(h+\nu_2(y-z)\) up to precision \(d\).
Squaring gives
\(f_0(y+2^m j)=f_0(y)+2^m jT(y)\bmod D\).
The quadratic error has a factor \(\kappa\), so vanishes
even modulo \(2D\) in the squared equation.

In the complete exponential sum with phase
\((A f_0(y)+B' y)/D\), summation in \(j\) forces
\(AT(y)+B'=0\bmod2^{d-m}\). At \(A\ne0\bmod D\)
the slope valuation bounds the complete sum by
\(2^{m+h+\nu_2(A)}\), including when the condition is
vacuous. A consecutive interval of length \(L_i\) has
normalized Fourier magnitudes at most \(1/(2|a|)\)
at nonzero centered frequency \(a\) and \(L_i/D\) at
zero. Summing the first bound with weight \(2^{\nu_2(a)}\)
costs at most \((d+2)^2\) by valuation. At horizontal
frequency zero count the allowed vertical indices directly.
For each parity and sign the upper bound is
\[
 \frac{L_1L_2}{D}+2^{m+h}(d+2)^2(L_2/D+d+2).
\]
Choose the containing intervals with \(L_2\le L_1\).
After all four choices the error is at most
\(2^{d/2+1024+90}\), below \(b_1/(SD)\) by over
37 million bits. Thus the large factor costs at most
\(128 b_1/D\) for the first or \(128 b_1/(SD)\) for
the second. The small factor costs at most \(9a_i\)
or \(9a_i/S\) respectively by its rectangle. The same
normalization as before gives a probability below
**\(2^{-428}\)**. Combining all three cases proves the
claimed \(2^{-140}\) bound.

## How far does the affine lift go?

Return to the paired coordinates \(i=2u\) and
\(i'=C_\lambda-2u,\ C_\lambda=(2H\lambda-1)/3\),
\(\lambda\in\{1,-2\}\) chosen so \(-H\le i'<H\).
For the two heights \(y,y'\) obtained by subtracting
\(e_*\) from the true energy and dividing by \(H\),
\[
                y'-y=\lambda(C_\lambda-4u).
\]
In fact **both partners can never pass the wheel**.
Otherwise \(U\mid C_\lambda-4u\), so \(6i+1=2H\lambda\bmod U\).
For \(\lambda=-2\) use \(H^2=-1\bmod5,\ N=2\bmod5\).
For \(\lambda=1\) use \(H=1\bmod7,\ N=3\bmod7\).
In both cases \(3(16t+3)^2=1\) at the indicated prime,
impossible at five and seven. This applies before clipping
or slot selection.

Take \(R=2^s,\ M=H/R,\ K=R/M\) with \(K\) integral
and \(M\ge8\). Use \(u=u_0+Rx,\ 0\le u_0<R\).
Let \(t_0\) be the centered root of \(F(t_0)=e_*-G(2u_0)\bmod R\).
Write \(t=t_0+Rz\), and set
\[
 \gamma=(G(2u_0)+F(t_0)-e_*)/R,\quad
 A=12u_0+1,\quad D_0=16t_0+3 .
\]
With centered \(\alpha=-A/D_0,\ \beta=-\gamma/D_0\bmod M\),
\[
 z=\alpha x+\beta-Mh,\qquad
 y=\frac{\gamma+D_0\beta}{M}
       +\frac{A+D_0\alpha}{M}x-D_0h+K(6x^2+8z^2).
\]
Choose the carry \(h\) to center **\(t\)** on its full
interval. Centering \(z\) alone fails at an endpoint.
The last term is \(6Kx\bmod4K\). The exact binary filter
on \(y\) for a proposed position \(j\) is therefore
\[
 (A+6R)x+D_0z=MU(a+bj)-\gamma\bmod4R .
\]
For the odd partner also subtract
\(M\lambda(C_\lambda-4u_0)\) on the right. The correction
in \(x\) is a multiple of \(4R\). Here \(4K\mid J\)
on both physical cuts. Check the true height, wheel,
\(0\le y<UJ\) and \(j=((y/U-a)b^{-1})\bmod J<n\)
for each emitted point. A prefix match alone is insufficient.

There is no affine expression in \(x,z,h\) for the even
height modulo \(8K\) on a whole block. Among the \(M\)
cyclic carry increments there are \(|\alpha|\) changes of
one sign, the rest zero. At least \(M-2|\alpha|\) adjacent
pairs are both zero. If this is just two, then
\(|\alpha|=M/2-1>M/3\), so three consecutive zero increments
are impossible. The two adjacent pairs broken at the cut
cannot both be such pairs. Otherwise there are more than
two pairs to start with. Thus some triple inside the block
has constant carry. Its height has second difference
\(4K(3+4\alpha^2)\), nonzero modulo \(8K\).
For a short branch piece a carry that alternates between
changes and no changes can buy one extra bit. On at least
four consecutive arguments the second difference of the
quadratic remainder is always \(12K\bmod16K\), while
\(\Delta^2h\) is zero or alternates sign when nonzero
throughout. Neither case admits an affine correction
modulo \(16K\).

### Partial wheels and full wheels on reduced bases

The homogeneous binary lattice has determinant \(4R\)
and slope \(\sigma=-(A+6R)/D_0\bmod4R\).
All \(R\) slopes are distinct and cover \(1\bmod4\).
As in (1), the numerator difference has valuation
\(2+\nu_2(\Delta u_0)\), since \(t_0\) is an isometry
in \(u_0\). Fewer than \(4T_0^2\) slopes have a nonzero
vector shorter than \(T_0<4R\). For first coordinate
\(0<|x|<T_0\), the second must be nonzero and divisible
by \(g_1=\gcd(x,4R)\), allowing at most \(2T_0/g_1\)
choices and \(g_1\) slopes each. In a Gauss-reduced basis
the product of lengths is at most \(8R/\sqrt3<5R\).

At \(s=99657852\) the matched prefix has 33,219,305 bits.
Take \(V_0=2^{16000000},\ T_0=32 V_0R/M\).
The bad fraction is below \(2^{-1219234}\). For all
other blocks, any fixed pair of residues modulo any
\(V\mid U,\ V\le V_0\) can be imposed by a translate
of the lattice scaled by \(V\). Its covering radius is
at most \(8VR/(\sqrt3 T_0)\le M/(4\sqrt3)\), using the
reduced parallelogram. The two branch pieces have lengths
at least \(M/3-2\) in \(x\), and the vertical interval
has length \(M\). Thus every local pair occurs even
inside each piece, before the real height clip. An
admissible local conic at a wheel prime has at least
\(p-1>2\) points and a line contains at most two.
This excludes an additional nonconstant affine equality
on that prime covering all those local solutions.

At \(s=85000000\) the matched prefix has 3,903,601 bits.
Take \(T_0=\sqrt R\,2^{-2000000}\), losing a fraction
below \(2^{-3999998}\). Put \(\eta=UJ/H\in[1/3,2/3)\).
For the tested parity center its \(i\) or \(i'\) at
\(H/2\) for \(\lambda=1\), at \(-H/2\) for \(\lambda=-2\).
Take \(t=H\sqrt{(1.5\eta-3/8)/8}\) at the center.
The four \(u\) centers are \(H/4,-H/4,(C_1-H/2)/2\)
and \((C_{-2}+H/2)/2\). All are at least \(H/12-1\)
from the relevant endpoints. The box of radius \(H/1024\)
in \(u,t\) keeps the tested energy within \(.01H^2\)
of \(1.5\eta H^2\). Since
\(0\le e_*-\eta H^2<HU\), this gives \(0<y<UJ\)
on the tested branch.

Optionally impose one admissible pair at one wheel prime
\(p\mid U\), or take \(p=1\) for no extra restriction.
Center coefficient intervals of lengths
\(L_i=\lfloor M/(2^{14}p\|v_i\|)\rfloor\)
about the real center in the scaled reduced basis \(p v_i\).
They stay inside the box since the two spatial errors
together are below \(H/1024\). The product and minimum obey
\[
 L_1 L_2>2^{77192802-33}/p^2,\qquad
 \min L_i>2^{36596383}/p .
\]
Modulo \(U'=U/p\) the affine map in this basis is invertible,
since the determinant and coordinate scalings have only
dyadic and removed factors. The complete conic count is
\(\prod_{q\mid U',\ q\ {\rm prime}}(q-\chi_q(-3))\).
For exact nontrivial conductor \(r\mid U'\), completing
both quadratic Gauss sums and using the prime Kloosterman
bound gives Fourier magnitude relative to the constant
term at most \(V\,2^{\omega(r)}/\sqrt r\), where
\(V=U'/\varphi(U')<11\). This follows by multiplying
the local bound \(2\sqrt q/(q-\chi_q(-3))\) over the
nonconstant prime components. Summing the geometric
magnitudes at nonzero frequencies modulo \(r\) costs at
most \(r(1+\log r)\) on either axis. Keeping the two
zero-axis terms as well gives relative error at most
\[
 V\,3^{\omega(U')}(1+\log U')^2
 \left[\sqrt{U'}(L_1^{-1}+L_2^{-1})
               +\frac{(U')^{3/2}}{L_1 L_2}\right].
\]
Use \(\omega(U)\le82025+48574163/20<2510734\)
and \(p^2<2^{50}\). The two contributions are below
\(2^{-8000000}\) and \(2^{-351900}\).
Consequently **every** local admissible pair at any
single wheel prime occurs with the remaining wheel,
prefix and clip imposed. With \(p=1\) the total in each
good block is above both \(2^{28618000}\) and
\(2^{-36}D_1/R\), where \(D_1=J/(4K)\) is the number
of addresses at one prefix. This counts representations
before parity.

### Surviving bins after parity

Use the signed \(z,t\) coordinates to combine both
branches. If two sites in the same low \(t\bmod R\)
block have equal energy, their difference is
\(Rg_0(u,v)\) as in the repeated-label proof.
Modulo \(R\), the equation
\[
     u(4z+1)+3v(16t+3)+2Rg_0(u^2+12v^2)=0
\]
allows at most four low classes \(z\bmod R\), by the
valuation-two difference argument and \(u,v\) odd.
Here \(R\mid P\), so the low graph is fixed for the
whole draw. For \(\max(|u|,|v|)=m\le4M\), there are
at most \(8m\) primitive directions and at most \(4M/m\)
positive multiples. At each low class the remaining line
has normal \((u,12v)\) with common factor at most three.
Inside the \(4M\) by \(M\) lift rectangle it contains at
most \(1+12M/m\le16M/m\) points. Summing over \(m\)
bounds ordered equal-energy pairs by \(2^{42}M^2\).

Each such pair requires a particular wheel class, costing
at most \(840/W\) in probability. The additional dyadic
bits in \(c\) can only lower the count. At given \(c,b\)
a fixed address matches the prefix of a given slot with
probability \(1/(4K)\) over \(a\). Markov and a union
over all slots bound the probability that any one prefix
has more than \(2^{111000000}\) colliding ordered pairs
by \(2^{-1108000}\). Reducing a multiplicity modulo two
loses at most its ordered distinct pairs. For each prefix
fewer than \(2^{82382001}\) blocks can lose more than
\(2^{28617999}\) terms. Taking all slots together still
leaves more than half the blocks with both
\(2^{28617999}\) odd bins and \(2^{-37}D_1/R\) odd bins
as lower bounds. Indeed the initial lower bound
\(2^{-36}D_1/R\) exceeds \(2^{28618000}\) by the
brackets on \(J\).

For each prefix form the binary matrix with rows these
blocks and columns its \(D_1\) higher addresses. Let \(z_x\)
be the total signed representation count at address \(x\).
It is at most \(6\tau(N_x)\) by Eisenstein factorization.
For \(N<2^E\),
\[
 \tau(N)^2\le4\sum_{d'\mid N,\ d'\le2^k}\tau(d')^4 .
\]
Assign successive copies of each prime factor to whichever
of two products has smaller divisor count. The ratio of
the two counts stays within two, and their product is
at least \(\tau(N)\). The numerically smaller factor
therefore suffices. Also \(\tau(d')^4\le\tau_{16}(d')\)
by recording at each exponent level the subset of four
divisors reaching that level. These nested subsets can
be recovered from their multiplicities.

At fixed wheel residue and uniform lift and address, the
labels run through \(LJ>2^k\) terms of the original
progression with step \(2DW\). Every divisor is coprime
to the step, so the probability of divisibility by
\(d'\le2^k\) is at most \(2/d'\). Consequently
\(\mathbb E\tau(N)^2\le8(1+\log(2^k))^{16}<2^{451}\).
Each prefix thus has expected sum of \(z_x^2\) below
\(2^{457}D_1\). Outside a joint exception below \(2^{-118}\),
every prefix has sum at most \(2^{600}D_1\).
Columns with \(z_x>2^{650}\) carry at most \(2^{-50}D_1\)
entries. The preceding count of good rows actually
excludes less than a quarter of them. Thus after removing
these heavy columns more than \(R/2\) rows remain nonzero.
A column basis must cover them and each column covers at
most \(2^{650}\) rows. The binary rank exceeds
**\(2^{84999349}\)** for every requested prefix on this
event. This prices recovery with arbitrary block weights.
It leaves the single all-ones sum open.

## Alternative sampler with one overlapping seed

For this control only take \(n=2^s,\ Q_0=J/n,\ L_0=n/2\).
Draw uniform \(r<n,\ A<Q_0,\ B'<L_0 Q_0\) independently.
For the bits \(j_h\) of a position put
\[
 \lambda_h=\lfloor 2^h B'/L_0\rfloor,\quad
 \Lambda(j)=\sum_{h<s}j_h\lambda_h,\quad
 x_j=[r+j+n(A+\Lambda(j))]_J
\]
using least nonnegative residues. The low words give a
permutation. At the least differing bit \(h_0\) of two
positions, condition on the low \(s-1-h_0\) bits of \(B'\).
The difference of the two \(\Lambda\)'s is then an odd
multiple of a uniform word modulo \(Q_0\) plus a constant.
Adding \(A\) makes the two high words independent uniform
at fixed \(r\), including the two known low carries.
The same smoothed estimate with \(t=n\) in the
[selection proof](prime_norm_window_permutations.md)
gives the same pair upper bound by Cauchy.
There are \(2\log_2 J-1\) random bits for these three
words, exactly the original budget.

To read \(x\), set \(j=(x-r)\bmod n\). Check
\(\lfloor(x-r)/n\rfloor-A-\Lambda(j)=0\bmod Q_0\),
including negative floors. Equivalently, for the full
parity word \(M(Z)=\sum_x M_x Z^x\), the bitmap is
\[
 [Z^0]\,M(Z) Z^{-r-nA}
      \prod_{h<s}(1+T^{2^h}Z^{-2^h-n\lambda_h})
                         \pmod{Z^J-1}.
\]
The position \(j\) is the exponent of \(T\).
The overlap correction
\(\lfloor jB'/L_0\rfloor-\Lambda(j)\) is a carry from
adding the discarded fractions, between zero and \(s-2\).
Dropping it changes the law. At \(s=3,\ i=1,j=3\)
and the four low possibilities for \(B'\bmod4\)
the uncorrected differences are odd only one quarter
of the time. Pre-shifting the input at \(x\) by
\(2B'j-n\Lambda(j)\) restores the ordinary odd slope
\(1+2B'\). This is a bijection because the low slots
are permuted and each high class is translated.
Both kernels require \(s\) binomial factors by binary
expansion. The shared seed gives no cheaper evaluation
of the full histogram.

## Cost, checks and decision

Use the [paired calendar](prime_norm_window_permutations.md)
at \(2^{25}\) positions. Under Dirichlet GRH there are
over \(2^{166096821}\) proof-eligible prime anchors per
position and slope at each initial TF25 wheel residue,
and over \(2^{214494741}\) including all those residues.
Every prime gives an odd mark, and an extra mark requires
a prime times a square of cofactor above \(2^{25}\).
Use the first odd position. The net lower bound **.82291973**
requires timely acquisition and includes false marks,
distance, sampler and .002002 execution debits.
The block calculations give no new exclusion rule and
take no success credit for uniqueness.

The packed input costs below 121,142,671 expected bytes
and at most 6,252,966,511. Use 4 MiB for the bitmap.
Price both deterministic trace-three certification and
the independent signed replay at 546,863,815 squares
and 761,534,824 linear operations apiece. With .0066899224
T4 seconds per square, zero to .001 per linear operation,
75 reserve days, three hours setup, 60 seconds input and
four .001-second actions per position, 16,070,899–17,593,969
seconds remain. This must cover the wheel, CRT, excess
setup, rejected inputs, generation, arithmetic, decoding,
transfers, handoff and retries. A year at 320 GB/s moves
under \(2^{67}\) bits. Even one bit per 512-bit block
exceeds this by \(2^{445}\). The longer cuts require at
least \(2^{85000000}\) block setups. The
[earlier traversal](prime_norm_window_blocks.md) uses
\(2^{99657852}\) shared initial coordinates on a different
sampler. The comparison here reconstructs the actual
prefix and charges the remaining high candidates on the
new sampler. None of these passes clears the cost test.

[Replay](prime_norm_window_packets.py) on one low-priority
Apple M4 thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_packets.py
~~~

* The paired lifts matched 234 windows and 34,560 roots.
  Centering the lift index alone changed 3,960 endpoints.
  Omitting the carry missed 472 true sites, deleting the
  remainder missed 944. The extra affine bit failed on
  17,280 roots. In six miniature panels with the required
  residues no two partners survived the wheel.
* On 32 panels, direct collision counts and residual lines
  agreed on 196,284 chart pairs, including 134,844 off the
  diagonal. Grouping by low word gave 948,746 pairs. On
  324 adaptive controls the selected blocks hit 6,866 anchors
  versus 9,765 with full information. The probe bound passed
  on each sample with the actual measured second moment.
* The factor change reproduced 10,543 repeated-label pairs,
  5,142 with the denominator three. All 87,040 root lifts
  and 384 slope-frequency bounds passed. A constant-root
  control failed 36,544 times.
* Reusing the reduced basis on the very same positions
  reproduced all 248 sites at 80 prefixes. The 1,920
  setups included 1,714 empty blocks and 616,672 total
  visits, with 22 terms lost to within-block parity at
  toy size. The 14,112 alternative draws passed 196,224
  addresses and all 462 pair distributions. Removing
  the overlap changed 88 pair laws.
* Independent prime-researcher checks covered 17,682
  ordered pair and block tests, 253,184 prefix checks
  and 96 full conic coverage cells. The initial extra-bit
  diagnostic needed the known carry removed before taking
  second differences. Independent seed tests found 5,738
  changed bitmaps when the overlap was dropped. A separate
  audit checked the chart average, the factor ranges and
  the \(2^{-140}\) collision budget.
* Four timed parent runs took **4.14 CPU seconds**, 4.81
  summed wall seconds and 63,176,704 bytes peak RSS.
  Independent tests reported about 1.23 CPU seconds
  plus the brief untimed diagnostic. No GPU, cloud,
  production labels or predictive holdout use.

## Next experiment

The probe bound used a uniform slope and hid all but a
short message about the high anchor. An actual estimator
sees the entire anchor. Test whether low blocks can be
selected from both words by a modular relation before
the exact root is evaluated. First allow an arbitrary
affine congruence connecting the low vertical word and
the high address. Count true survivors **across the
fixed panel** for one relation and then for a family of
relations chosen after the draw. Check whether the low
proof class and wheel jointly force a bias, retain exact
height carries, and compare the cost of finding a useful
relation with a full test.
