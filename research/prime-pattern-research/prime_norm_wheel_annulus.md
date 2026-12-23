# The translated annulus and its second factorial moment

## Result · 2026-12-19

Let \(Q(u,v)=6u^2+8v^2\), \(2^{880}<t<2^{930}\), and
\[
      \mathcal A=\{(u,v): t\le Q(u,v)<t+1\},\qquad
      \alpha=|\mathcal A|=\pi/\sqrt{48}=\pi/(4\sqrt3).
\]
For the positive-area intersections of the complete signed
annulus with its nonzero integer translates,
\[
 \boxed{\displaystyle
 \left|\sum_{d\in\mathbb Z^2\setminus\{0\}}
      |\mathcal A\cap(\mathcal A+d)|-\alpha^2\right|
          <2^{-46}.}                                      \tag{1}
\]
For \(U\) uniform on the real unit square and
\(Z=\#((U+\mathbb Z^2)\cap\mathcal A)\), unfolding the
square gives \(E Z=\alpha\) and the sum in (1) equals
\(E[Z(Z-1)]\). In particular
\[
 \Pr(Z=1)\ge\alpha-\alpha^2-2^{-46},\qquad
 \Pr(Z\ge2)\le(\alpha^2+2^{-46})/2 .
\]
These are continuous translation results. Transferring
them to the wheel classes needs a separate discrepancy
estimate for their translations, including the boundary.

## Overlap at one displacement

Scale the axes by \(\sqrt6,\sqrt8\), respectively.
The Jacobian is \(\sqrt{48}\). The squared displacement
is \(D=Q(d)\). For \(a,b\in[t,t+1]\) put
\[
       L=(\sqrt a-\sqrt b)^2,\qquad H=(\sqrt a+\sqrt b)^2,
       \qquad
       K_{a,b}(D)=\frac{1}{\sqrt{(D-L)(H-D)}}
                           \quad(L<D<H),
\]
with zero elsewhere. Then for \(D>0\),
\[
  \sqrt{48}\,|\mathcal A\cap(\mathcal A+d)|=F(D)
       =\int_t^{t+1}\!\int_t^{t+1}K_{a,b}(D)\,da\,db .
\]
Indeed in the scaled plane align the displacement with
the first axis. The squared distances \(a=x^2+y^2\) and
\(b=(x-\sqrt D)^2+y^2\) have Jacobian \(4\sqrt D\,|y|\).
The two signs of \(y\) give the kernel above. For every
\(a,b\) its integral over \(D\) is \(\pi\), by scaling
the interval \((L,H)\) to \((0,1)\).
The continuous reference for the scaled sum is therefore
\(\alpha\int F(D)\,dD=\alpha\pi\), giving \(\alpha^2\)
after the Jacobian division.

## Interior discrepancy

Set \(B=t^{1/8}\) and
\[
    A(z)=\#\{d\in\mathbb Z^2:0<Q(d)\le z\}.
\]
The unit squares centered at the lattice points have
radius at most \(\sqrt{14}/2<2\) in the norm \(\sqrt Q\).
Comparing the disks with radii \(\sqrt z\pm2\) and
removing the origin yields
\[
     |A(z)-\alpha z|\le4\sqrt z\le8\sqrt t
                        \qquad (B\le z\le4t-B).
\]
Here \(0\le L\le1/(4t)\) and \(4t\le H\le4t+4\).
At either endpoint of \([B,4t-B]\) the kernel is at
most \(1/\sqrt{tB}\). It decreases up to the midpoint
of its support and increases thereafter. Its variation
on this interval is thus at most \(2/\sqrt{tB}\).
Stieltjes integration by parts on \((B,4t-B]\) bounds
the absolute discrepancy for each kernel by
\[
             8\sqrt t\,\frac{4}{\sqrt{tB}}
                  =32/\sqrt B<2^{-50}.
\]
Integration over the two unit intervals preserves this
bound.

## Both endpoints, including tangencies

The two omitted **continuous** tails together contribute
at most
\[
      2\alpha\left(\sqrt{B/(3t)}
                +\sqrt{(B+4)/(3t)}\right)<2^{-383}.
\]
This follows by bounding the factor away from the
nearer endpoint below by \(3t\) and integrating the
remaining inverse square root. For lattice displacements
with \(0<D\le B\), we have \(D\ge6\), \(F(D)\le1/\sqrt t\)
and \(A(B)\le B\). Their total is below \(2^{-330}\).

For \(4t-B<D\le4t+4\), the first factor \(D-L\)
exceeds \(3t\). Holding \(b\) fixed, the function
\(H-D\) of \(a\) has derivative \(1+\sqrt{b/a}\ge1\).
Its positive part begins at or above zero and increases
at least linearly. Integrating its reciprocal square
root only where positive, over length at most one,
costs at most two. Thus \(F(D)\le2/\sqrt t\), even
arbitrarily close to tangency.

Only even integer \(D\) occur. Each representation
\(6u^2+8v^2=D\) yields the distinct Eisenstein integer
\(2v+u\sqrt{-3}\) of norm \(D/2\). The [Eisenstein
ideal count](quadratic_line_radius_strip_riesel.md) gives
at most \(6\tau(D/2)\) elements, allowing all six units.
For completeness, a split prime of exponent \(e\)
has \(e+1\) ideal choices, an inert prime at most one
and the ramified prime three one. For \(n=D/2<3t\),
each prime \(q\ge17\) has \(e+1\le2^e\le q^{e/4}\).
Each of the six smaller primes has \(e+1<2^{10}\).
Consequently the number of displacements at one such
radius is at most
\[
                6\cdot2^{60}(3t)^{1/4}<2^{63}t^{1/4}.
\]
There are fewer than \(2B\) integer radii in this
interval. The total upper lattice tail is below
\[
        2B\cdot2^{63}t^{1/4}\cdot2/\sqrt t
                  =2^{65}t^{-1/8}<2^{-45}.
\]
Adding all four error bounds and dividing by
\(\sqrt{48}\) proves (1). The zero displacement is
excluded throughout the lattice sum.
