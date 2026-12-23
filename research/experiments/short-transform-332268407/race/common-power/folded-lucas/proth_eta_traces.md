# Grouping the dyadic frequencies in a shared moment

The odd-frequency part of each [inverse-pair moment](proth_eta_moments.md)
can be grouped into **524,288 product classes**. Each class reads the
inverse relation at a modulus 21 bits shorter and also uses the next
21 bits of the product. The smaller number of classes counts outer
sums. The work inside each sum remains open.
[Replay](proth_eta_traces.py)

## Which frequencies contribute?

Use \(m=332192807,\ W=2^m,\ p=69206017,\ R=2^{21},\ D=W/R\).
In one interval with the leading six bits of \(a\) fixed, fix a nonzero
residue for \(a\bmod3\) and the opposite residue for \(b\bmod3\).
Use \(f(a)=a^j,\ g(b)=b^j\) in their respective intervals, zero at
multiples of \(p\), even values and outside the chosen support. The
band weight is constant and can be applied after summation.

Take a primitive \(W\)-th root \(\zeta\) in an algebraic closure of
\(\mathbf F_p\), and put \(\xi=\zeta^D\in\mathbf F_p\). Write
\(\widehat f(k)=\sum_a f(a)\zeta^{-ka}\) and likewise for \(g\).
The desired contribution before weighting is
\[
 \sum_{ab=1\bmod W} f(a)g(b)
 =\frac1{W^2}\sum_{k,l\bmod W}\widehat f(k)\widehat g(l)K_W(k,l),
 \qquad K_W(k,l)=\sum_{x\ {\rm odd}\bmod W}\zeta^{kx+l/x}.
\]
All inverses in exponents are modulo \(W\). Pairing \(x\) with
\(x+W/2\) kills mixed parities. For two even frequencies the kernel
is twice the kernel at \(W/2\) with frequencies halved. Thus the
even part is half the inverse sum at \(W/2\) on inputs folded by
adding the two halves.

For odd \(k,l\), the kernel is \(K_W(1,kl)\) by a change of variable.
From the [dyadic sum formula](proth_eta_cusps.md), for \(m=2r+1\)
it vanishes unless \(kl=1\bmod8\). When \(kl=v^2\bmod W\) it is
\[
 2^{r+1}\big(\zeta^{(2+W/8)v}+\zeta^{-(2+W/8)v}\big).
\]
That calculation sums roots of unity and holds in this field.
The terms cannot cancel since \(2(2+W/8)v\) has 2-adic valuation
two, whereas \(W/2\) has valuation \(m-1\).

Since \(v_2(p-1)=21\), repeated squaring gives
\(v_2(p^{2^i}-1)=21+i\). The degree of every primitive root is
\(\operatorname{ord}_W(p)=D\). On a nonempty tile with
\(i=\lfloor\log_2 a\rfloor\ge50\), both input polynomials have
degree below \(D\), using \(a<2^{166096418}\) and \(b<2^{m+28-i}\).
Thus neither transform can vanish at an odd frequency. There are
\(W^2/16\) nonzero pairs, or \(2^{332192824}\) pair orbits under
simultaneous multiplication by \(p\).

## Combining pairs with the same product orbit

The product \(z=kl\) moves by \(p^2\) under Frobenius. Each orbit
consists of the \(D/2\) lifts of one residue modulo \(2R\). Those
that are 1 modulo 8 correspond to \(u^2\bmod 2R\) for odd \(u\)
modulo \(R\) up to sign. There are \(R/4\) such classes.

For one class, the contribution with its full normalization is
\[
 \boxed{\frac1R\sum_{\substack{a,b\\ab\equiv1\bmod D}}
 f(a)g(b)\big(\xi^{u h}+\xi^{-u h}\big),\qquad h=(ab-1)/D.}
\]
To prove this, set \(B=D/2\), so \(2RB=W\) and \(W\mid B^2\).
Open the kernel and the two transforms. Sum independently over the
lifts of \(k,l\) from a fixed pair modulo \(2R\). Orthogonality
forces \(x=a,\ x^{-1}=b\bmod B\), leaving a factor \(1/(2R)^2\).
In \(x=a+Bv\), use
\(x^{-1}=a^{-1}-Bv a^{-2}\bmod W\). Summing \(v\bmod 2R\)
forces \(k=l a^{-2}\bmod 2R\) and leaves the factor \(1/(2R)\).
Now \(s=l/a\bmod 2R\) runs through the four roots
\(\pm u,\ \pm u+R\). Their phases are
\((\zeta^B)^{-s(ab-1)/B}\). The terms separated by \(R\) cancel
unless \(D\mid ab-1\), giving the displayed expression.

A second derivation fixes \(c=ab\) and first sums the frequency
pairs at exact product \(z\). The result before normalization is
\(K_W(1,z)K_W(1,zc)\). Open both kernels with variables \(x,y\).
Summing \(z=u^2+2Rt\) forces \(y=-cx\bmod B\). Write \(y=-cx+Bv\)
and sum \(v\bmod2R\). This gives
\[
 \frac1W\sum_{\substack{x\bmod W\\cx^2=u^2\bmod2R}}\zeta^{(1-c)x}.
\]
Summing the lifts of \(x\) forces \(B\mid c-1\), hence \(c=1\bmod 2R\).
The same four roots and cancellation finish the calculation.

Summing the boxed kernel over representatives \(u\) gives
\([ab=1\bmod W]-\tfrac12[ab=1\bmod W/2]\). Dropping the phase
would lose the information needed to distinguish these products.

## Checks

The first check evaluates the defining frequency sum for random
arrays at \(W=256,\ p=257\). It matches all 15 class calculations
at \(R=4,8\). The second check uses \(p=17,\ R=16,\ m=11,12\).
It enumerates the product orbits and builds both kernels in
\(\mathbf F_{17}[X]/(X^D-3)\). Here 3 has order 16 and \(X\)
has order \(W\). The field trace of a polynomial of degree below
\(D\) is \(D\) times its constant coefficient, by summing the
\(D\) roots. Each product orbit appears twice in that trace, so
the replay uses \(D/2\) times the constant coefficient before
normalization. The formula and its sum over classes agree at
every odd product, covering 4,096 and 8,192 class comparisons.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_traces.py
~~~
