# When power-residue symbols lose the distinction between primes and composites

For the Riesel block, a large class of full power-residue symbols is **always
one**, even when the order of the symbol is increased arbitrarily. The
numerator must have prime support over \(2k\) and must generate a field of
degree below \(2^{332192806}\). The degree threshold is sharp. In 48 small
controls the calculation checked 1,962 phases and 384 further orders of
phases. [Block](proof.md) · [Code](reciprocal_phase.py) · [Results](reciprocal_phase.json)

## The full product

Take \(n=k2^m-1\) with \(m\ge4\) and \(k\) positive and odd. For \(s\ge2\)
let \(d=2^s\) and let the number field \(F\) contain \(\mu_d\), the
\(d\)-th roots of unity. Choose \(\alpha\in F^\times\) whose valuations
can be nonzero only at primes above \(2k\). This allows denominators,
algebraic units and Gaussian prime factors of \(k\). Write
\[
 C_s(F,\alpha)=\prod_{\mathfrak p\mid(n)}
      \left(\frac{\alpha}{\mathfrak p}\right)_{d}^{v_{\mathfrak p}(n)}.
\]
A local symbol is the unique member of \(\mu_d\) reducing to
\(\alpha^{(\mathrm N\mathfrak p-1)/d}\) at that prime. This definition
uses **every** prime ideal over each rational divisor, with multiplicity.
Individual local factors or products over a selected orientation can give
different information.

For both primes and composites the following statements hold.

* For \(2\le s\le m-2\), \(C_s=1\).
* For \(s\ge m-1\),
  \[
       C_s^{\,2^{s-m+1}}
            =(-1)^{v_2(\mathrm{Norm}_{F/\mathbf Q}\alpha)} .
  \]
  In particular an odd valuation forces exact order \(2^{s-m+2}\).
* If \(F_0=\mathbf Q(\alpha)\) lacks a primitive \(2^{m-1}\)-st root of
  unity, then \(C_s=1\) for **every** \(s\ge2\). This holds whenever
  \([F_0:\mathbf Q]<2^{m-2}\), independently of the ambient field size.

The [earlier generalized Fermat argument](../local-screen/proof.md) uses
dyadic vanishing for a selected ideal. Here the rational generator of the
whole ideal also permits a Galois argument across all orders.

## The boundary at \(s=m-1\)

Put \(\beta=-n\). Use the Hilbert symbol with arithmetic Frobenius convention
\[
 [\alpha,\beta]_{d,v}=
 \operatorname{rec}_v(\beta)(\alpha^{1/d})/\alpha^{1/d}.
\]
At odd places over \(n\), the product of these symbols gives \(C_s\)
by tame evaluation. At odd places over \(k\), \(\beta\equiv1\) lifts
to a local \(d\)-th power by Hensel's lemma. Other odd places pair two
units, and every infinite place is complex. By the global product formula,
\(C_s\) is the inverse of the product at the dyadic places.
[Hilbert symbols and reciprocity, Milne, Class Field Theory, Ch. VIII](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=247)

In \(\mathbf Q_2\) there is \(u\in1+4\mathbf Z_2\) with
\[
                   \beta=u^{2^{m-2}},\qquad u\equiv5\bmod8 .
\]
Indeed the 2-adic logarithm identifies \(1+4\mathbf Z_2\) with
\(4\mathbf Z_2\) and preserves the valuation of the difference from 1.
Here \(v_2(\log\beta)=m\). Divide by \(2^{m-2}\) and exponentiate.
Bilinearity now proves the first assertion.

At \(s=m-1\), the symbol \([\alpha,u]_{d,v}^{2^{m-2}}\) reduces to
\([\alpha,u]_{2,v}=[u,\alpha]_{2,v}\). Adjoining \(\sqrt u\) gives the
unramified quadratic extension of \(\mathbf Q_2\), since the polynomial of
\((1+\sqrt u)/2\) reduces to \(X^2+X+1\) modulo 2. At a prime
\(\lambda\mid 2\) of residue degree \(f_\lambda\), this polynomial
splits if \(f_\lambda\) is even and remains irreducible if it is odd.
Thus the quadratic symbol is
\((-1)^{f_\lambda v_\lambda(\alpha)}\) with integer-normalized valuation,
by unramified Frobenius. Multiplication gives the norm sign. For \(s>m-1\)
raise each local power-residue symbol to \(2^{s-m+1}\) to recover
the same boundary symbol in the same field.

For sharpness let \(s=m-1\), \(F=\mathbf Q(\zeta_{2^s})\), and
\(\alpha=1-\zeta_{2^s}\). Its norm is \(\Phi_{2^s}(1)=2\), so
\(C_s=-1\), and its degree is exactly \(2^{m-2}\). This example gives
the same answer for either primality status.

## Why small numerator fields give one at every order

First take \(F=F_0(\mu_d)\) and form
\[
                     B=\prod_{\lambda\mid2}[\alpha,u]_{d,\lambda}.
\]
Each automorphism over \(F_0\) fixes \(\alpha\), acts identically on
the copy of \(\mathbf Q_2\) when transporting completions, and permutes
the dyadic places. Equivariance of the Hilbert symbol therefore fixes
\(B\). Since \(F/F_0\) is Galois, \(B\in F_0\cap\mu_d\).
Under the stated hypothesis its order divides \(2^{m-2}\). Consequently
\[
                         C_s=B^{-2^{m-2}}=1.
\]

In a larger field every product is raised to the relative extension
degree. Indeed, at a prime of residue size \(Q\), reduction into a
residue extension of degree \(f\) raises the symbol to
\(1+Q+\cdots+Q^{f-1}\equiv f\bmod d\). The ideal multiplicity also
acquires the ramification index \(e\). Summing \(ef\) over the primes
upstairs gives the extension degree. This proves the result for any
ambient field. The block has \(m=332192808\). The degree threshold
concerns the field generated by the numerator and allows compressed
descriptions of large fields.

## A Gaussian example and direct checks

Let \(k=5,\ \alpha=2+i,\ F=\mathbf Q(i)\). For a prime \(n\), the
unique prime over \(n\equiv3\bmod4\) has norm \(n^2\), and Frobenius
is conjugation. The quartic result thus requires
\[
      (\bar\alpha/\alpha)^{(n+1)/4}
             =\alpha^{(n^2-1)/4}=1\bmod n.
\]
At \(n=79\) both the quartic product and the direct power equal 1.
At \(319=11\cdot29\), the ideal over 11 gives 1 and the two over 29
give \(i^3,i\). Their product is 1 while the direct power of
\((3-4i)/5\) gives \(16+124i\). Computing the direct power by binary
exponentiation on the block would still take \(m-2\) squarings after
the odd exponent.

The replay takes \(m=4,5,6\) and every odd \(1\le k\le31\), giving
16 primes and 32 composites, nine with repeated factors. It checks
a dyadic root modulo 256 and works in the cyclotomic fields of orders
\(d\) and \(2d\) at every \(2\le s\le m+1\). For each prime \(q\mid n\)
it factors the cyclotomic polynomial modulo \(q\), checks the degrees
against the order of \(q\), and evaluates the powers in each resulting
residue field. This decodes every local answer against its own reduction
of the same primitive \(d\)-th root.

Of 14,841 local evaluations, 13,715 were nontrivial. In 1,577 products
those local values canceled to 1. The checks include 192 predicted
negative signs, 548 small-field products above the boundary and
384 exact order checks above it. The Gaussian example also uses
independent integer-pair multiplication.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B reciprocal_phase.py
