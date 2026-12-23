# Forward sections of the seventh Euler power on the wide row

## Scope and test · 2026-12-19

Use the [wide progression](prime_moment_row.md) at its selected
length. Test whether combining the Euler series and one binomial
before taking sections eliminates most inputs of a forward
recurrence. Count the actual nonzero coefficients in the two
stride intervals ending at the requested position. Also count
the leading orders and carries in every two-factor split of the
seventh power. The comparison is with the same coefficient before
combining its factors, on exactly the same sampled row.

The [earlier pentagonal recurrence](quadratic_line_radius_strip_singular_cancel_euler.md)
counted off-grid addresses for two independent starts. The
[normal-basis calculation](quadratic_line_radius_strip_singular_euler_section.md)
concerned an algebraic field of normalized sections and menus
chosen before the start. Here a single realized anchor fixes
the low residue. The calculations below use the ordinary finite
prefix, allow zeros to be skipped when counting support, and
include the finite right endpoint of the mask.

Let \(H=332192808,\ X=2^H,\ k=H/2,\ d=164585019\). Put
\[
 q=2^{d-2},\quad V=m/24=qW/3,\quad D=s/24=V\Delta,\quad
 l=13987640=8a,\quad a=1748455,\quad
 B=(A+(l-1)s-7)/24,\quad N_*=24B+7 .
\]
The wide law gives \(\Delta\ge 2^{k+428}\),
\(s>X/2^{30}\), \(l s<X/16\),
\(B>X/64\) and \(B-lD>0\). In particular
\(2^{16}q^2<D\). Work over any of the three degree-24
fields at the prescribed roots, or in their product
\(\mathbb F_2[T]/g(T)\). Take \(\lambda=T^{-1}\) in the
product and the corresponding inverse in each field. Put
\[
 E=\prod_{j\ge1}(1+w^j),\quad t=\lambda w^D,\quad
 G_b(t)=\sum_{i=0}^{b-1}t^i,\quad F=E(1+t),\qquad
 R=E^7G_l(t)=F^7G_a(t)^8 .
\]
With \(e_n=[w^n]E^7\), the required forward word is
\(T^{l-1}R_B=\sum_{i<l}T^i e_{(A-7)/24+iD}\). This reversal
and the final power of \(T\) are needed for the original labels.
All series have zero coefficients at negative addresses.

## Exact input and correction counts

The first product already gives a finite recurrence,
\[
               FR=E(w^8)(1+t^l).                         \tag{1}
\]
The analogous recurrence for \(F^7\) replaces \(l\) by eight.
For any \(b\le7\), a coefficient of \(F^b\) is the sum of
the coefficients of \(E^b\) shifted by \(jD\) and multiplied
by \(\lambda^j\) over the bitwise submasks \(j\) of \(b\).
The powers \(1,\ldots,\lambda^7\) are linearly independent
over the binary field in **each** component. Thus the support
is exactly the union of the translated supports. In particular,
the \(a\) inputs \( [w^{B-8iD}]F^7\) of the clipped final sum
expand to disjoint blocks of eight original positions each.
They use all \(l\) positions once.

For the direct recurrence, let
\[
 P_j=j(3j-1)/2,\quad
 C(x)=\#\{j\in\mathbb Z:P_j\le x\},\quad
 I(x,h)=\#\{(v,u):P_v=P_u+h\le x\}.
\]
Take \(C(x)=0\) for \(x<0\). For \(x\ge0\) count the
integers in \([(1-\sqrt{1+24x})/6,(1+\sqrt{1+24x})/6]\).
To count \(I(x,h)\) for \(h>0\), each signed divisor \(z\)
of \(2h\) gives at most one possible pair by
\[
        v-u=z,\qquad 3(v+u)-1=2h/z .
\]
Check integrality and \(P_v\le x\). This is an exact
description of the overlap, with \(I(x,h)\le2\tau(2h)\).
The counts below need no enumeration of these divisors.

* The nonzero earlier terms of the stencil for \(R_B\),
  counting a term by its multiplier before inspecting its
  value, number exactly
  \(C(B)+C(B-D)-I(B,D)-1>2^{k-4}\).
  This uses Euler's pentagonal theorem and \(1+\lambda\ne0\).
* The number of nonzero right-side injections through \(B\)
  is exactly
  \[
    C(b)+C(b-h)-I(b,h),\qquad b=\lfloor B/8\rfloor,\quad h=lD/8 .
  \]
  This exceeds \(2^{k-5}\) already from the first copy.
  The second copy survives even where the two supports meet.
  The three orders are \(16777215,5592405,3355443\), none
  dividing \(l\), so \(1+\lambda^l\) is a unit. For \(F^7\)
  the same count uses \(h=D\).
* At the requested position the right side vanishes because
  \(B\) is odd. The lag one in \(F\) is present at every
  earlier positive position. A recursive evaluation of (1)
  following every nonzero edge with memoization therefore
  reaches **all \(B\) earlier coefficients** from \(0\)
  through \(B-1\). Only \(R_0=1\) is a seed. The separate
  injections above are necessary in this forward evaluation.

For the two numerical lower bounds, take positive indices
\(j\le2^{k-4}\) and \(j\le2^{k-5}\), respectively, in the
first pentagonal copy. The negative indices give additional
terms. These counts price this literal evaluation. A symbolic
cancellation among multiple paths can avoid visiting edges.

## Taking the low binary digits first

Write \(\Lambda_{r,M} f=\sum_{i\ge0} f_{r+Mi}w^i\)
for \(0\le r<M\). At every dyadic \(M\mid D\),
\[
 \Lambda_{r,M}R=(\Lambda_{r,M}E^7)G_l(\lambda w^{D/M}),\qquad
 \Lambda_{r,M}F^b=(\Lambda_{r,M}E^b)(1+\lambda w^{D/M})^b .
                                                               \tag{2}
\]
Thus none of the low digits removes a translate. For the full
common guaranteed dyadic part \(M=q\), write \(B=qL+\rho\).
Because \(N_*+1=2^d c\) with \(c\) odd,
\[
       3\rho=q/2-1\bmod q,\qquad \rho=(q-2)/6=1\bmod4 .
\]
Here \(d\) is odd. The actual anchor affects \(L\), with
\(2^{167607785}<L<D\).

One can alternatively clear the denominator by multiplying
(1) by \(F^{q-1}\) and then taking the one requested section.
The exact result is
\[
 E(w)(1+\lambda^q w^D)\,\Lambda_{\rho,q}R
      =\Lambda_{\rho,q}\!\left(F^{q-1}E(w^8)(1+t^l)\right).
                                                               \tag{3}
\]
Through \(L\) the second factor on the left is one. Even
granting the new right side for free, direct division by
\(E(w)\) still has lag one and reaches all \(L\) earlier
entries of this specific section. Formula (2) avoids that
division at the cost of supplying the selected Euler coefficients.

### Every two-factor split has a large actual prefix

Split \(F^7=F^b F^{7-b}\) with \(b\in\{2,4,6\}\) even.
Let \(g_0=2^{v_2(b)}\), \(M=q/g_0\). Exactly the sections
\(c=0,g_0,\ldots,q-g_0\) occur in the even factor. The
product formula for the requested section is
\[
  \sum_{c=0,g_0,\ldots,q-g_0}
  w^{[c>\rho]}\,(\Lambda_{c,q}F^b)\,
          (\Lambda_{(\rho-c)\bmod q,q}F^{7-b}).              \tag{4}
\]
There are \(q/g_0-1-\lfloor\rho/g_0\rfloor\) carries,
equal to \((5q-16)/24\) for \(g_0=4\) and \((5q-4)/12\)
for \(g_0=2\).

All \(M\) products have a real nonzero coefficient before the
cutoff, even before any assumptions on primes. The first
terms come from indices below \(D\), where \(F^b=E^b\).
Use the following witnesses.

* For \(E\) the pentagonal indices \(P_{2i}=6i^2-i\)
  permute the residues modulo a power of two as \(i\) ranges
  over that modulus. Their difference factors as \(i-j\)
  times an odd number. For \(E^3\) Jacobi's formula gives
  precisely the triangular indices \(i(i+1)/2,\ i\ge0\).
  They also permute residues on a dyadic interval of that
  length, by the factorization \((i-j)(i+j+1)/2\).
  Frobenius supplies the even powers two, four and six.
* For the remaining odd power \(E^5=E(w)E(w^4)\), fix
  any residue \(r\bmod q\). Choose \(0<v\le120q\) with
  \(v=1\bmod15\) and \(v^2=(24r+5)/5\bmod8q\). The right
  side is one modulo eight, so the square root exists.
  Then \(n=(5v^2-5)/24=r\bmod q\). The coefficient of
  \(E^5\) counts positive \(x^2+4y^2=5v^2\) with
  \((xy,6)=1\), modulo two. Every sum-of-two-squares
  representation has one odd coordinate and the other twice
  an odd integer by reduction modulo eight. Neither is
  divisible by three. The ordinary signed and ordered count
  divided by eight is odd by the two-squares formula, since
  the exponent of five is one and every other split prime
  has even exponent. Thus this witness also survives.

These witnesses have indices below \(2^{13}q^2\) each.
The product of the two first terms survives in its own
summand of (4). Cancellations **between** summands remain
possible.

Even after normalizing the exponents by sectioning, at least
\(M/16\) of the even-factor series are linearly independent
on this prefix. After removing the scale \(g_0\), their
leading orders are the integer parts of the least pentagonal
or triangular indices in each residue divided by \(M\).
Discard residues whose least index comes from a parameter
of magnitude below \(M/8\). At least \(M/2\) residues remain.
On each pentagonal tail successive exponents differ by more
than \(M/4\), and the triangular tail has gaps greater than
\(M/8\). Thus at most eight least exponents lie in any one
interval \([jM,(j+1)M)\). Select one series for each distinct
leading order. Their leading coefficients are one, so
independence holds over each field and the binary quotient.
This tests reuse of the individual input series in (4).

## Actual nonzero terms after the entire geometric sum

For every \(n\), the finite geometric identity gives
\[
              R_n+\lambda R_{n-D}=e_n+\lambda^l e_{n-lD}.
                                                               \tag{5}
\]
For \(B-D<n\le B\) the pairs \(\{n,n-D\}\) are disjoint.
Every \(e_n=1\) forces at least one nonzero coefficient in
its pair in **each** field, irrespective of the lower bit.
This uses the same nonvanishing endpoint as the injection
count. In particular these are nonzero values of the answer
series itself after all inner parity cancellations.

**Dyadic section, unconditional.** In \((N_*-s,N_*]\) take
\(7v^2\) with \(v=1\bmod21\) and
\(v^2=N_*/7\bmod8q\). This is possible since \(N_*=7\bmod8\).
One progression has step \(168q\). The interval in \(v\)
has length
\[
       s/(7(\sqrt{N_*/7}+\sqrt{(N_*-s)/7}))>2^{k-34}.
\]
Consequently more than \(2^{1511344}\) such values occur.
They equal \(N_*\bmod24q\), and the
[ordinary Eisenstein count](quadratic_line_radius_strip_riesel.md)
is odd at each, since \(7\nmid v\) and every other split
prime has even exponent. Equation (5) forces at least this
many nonzeros within the last two stride intervals in
\(\Lambda_{\rho,q}R\). The wheel removes these witnesses
at seven.

**Full wheel section, under Dirichlet GRH.** Take instead
\(n=B-Vj,\ 0\le j<\Delta\). The corresponding integers
\(N_*-mj\) form a reduced progression of modulus \(m\)
within the physical interval. The same [endpoint
estimate](quadratic_line_radius_strip_grh.md) and
[wheel density](prime_cube_wheel.md) as for the row give
more than
\[
          2^{-25}\Delta-2^{29}\sqrt X>2^{k+402}
\]
primes for every accepted anchor and slope. Each prime gives
\(e_n=1\). Thus even the section modulo \(V\) in the last
two stride intervals has more than \(2^{166096806}\)
nonzero coefficients of \(R\) in each field. These are
intermediate entries at many different anchor positions.
This argument gives no lower bound on the number of primes
in the single selected row.

## Price and remaining test

The [row budget](prime_moment_row.md) leaves
17,026,668–18,361,533 seconds for acquisition and all
associated work after the assumed proof, independent
replay and reserves. Even the smallest explicit split
above has at least \(q/64=2^{164585011}\) independent
input series. At one streamed bit per series and 320
decimal GB/s it would take over \(2^{164584944}\) years.
Under GRH a stream with one bit per actual nonzero entry
in just the two wheel intervals would take over
\(2^{166096739}\) years at the same rate. These prices
apply to enumerating the indicated data. The lag-one
graph and the support bounds leave open a collective
method that evaluates only the sampled address.

The calculation is analytic. A small independent replay
can compare (1)–(5) with direct norm parity, count the
overlaps by signed divisors, and vary \(l\) to a multiple
of a field order as a negative control on (5). A further
forward method must skip both the intervening coefficients
and the individual complementary residue products.
