# A Fourier test for the factor-pair sum

The [replay](proth_diffusion_auxtrace.py) computed the highest
frequency layer of a modular hyperbola over 360 rectangles and
matched direct parity in all cases. Grouping frequencies by
successive powers of three reconstructs the original product test.
The resulting transform still has exponentially many independent
components for the family of translated rectangles.

## Collapse of complete inverse sums

Work in characteristic two. Let \(q=3^s,\ s\ge2,\ n=2\bmod3\)
and take a primitive q-th root \(\zeta\). Each unordered pair with
product n has exactly one orientation with \(x=1\bmod3\).
Consider the indicator of \(xy=n\bmod q\) on that branch, before
imposing coprimality. The primitive part is
\[
 K(x,y)=[x=1\bmod3]\big([xy=n\bmod q]+[xy=n\bmod q/3]\big).
\]
Indeed the sum of the three-by-three lifts of a point of the
lower graph has odd multiplicity, and its Fourier projection to
the lower modulus is the indicator lifted from there.

For a frequency pair \((a,b)\) with at least one unit, the Fourier
sum is \(\sum_{x=1\bmod3}\zeta^{ax+bn/x}\).
Translating x by \(q/3\) gives zero unless \(a=bn\bmod3\),
by summing a geometric progression of length three.
In the remaining case write \(b/a=u^2/n\bmod q\), taking the
unique root \(u=1\bmod3\). The involution \(x\mapsto u^2/x\)
preserves the phase and leaves just its fixed point u. The sum is
\(\zeta^{2au}\). Inverting and grouping over unit a gives
\[
 K(x,y)=\bigoplus_{u=1\bmod3}
       T_q(2u-x-u^2 y/n),\quad T_q(z)=[q/3\mid z]+[q\mid z].
\]
The last formula follows by subtracting the nonunits from all
frequencies. For \(x=X+\alpha j,\ y=Y+\beta k\) with \(3\nmid\alpha\),
\(0\le j<W,\ 0\le k<V\), let
\(t=u^2/n,\ S=-t\beta/\alpha,\ A=(2u-X-tY)/\alpha\bmod q\).
A single u contributes the parity of four Euclidean floor sums
\[
 \sum_{D=q,q/3}\sum_{k=0}^{V-1}
  \left(\left\lfloor\frac{A+Sk}D\right\rfloor
  -\left\lfloor\frac{A+Sk-W}D\right\rfloor\right).
\]

## Why further grouping reaches the same search

Restrict u to \(u_0\bmod3^h,\ 1\le h\le\lfloor s/2\rfloor\).
The contribution equals \([x=u_0\bmod3^h]K(x,y)\).
To see this, consider roots of the phase modulo \(3^\ell\) for
\(\ell=s-1,s\). Each lower root lifts three times in the parity
sum. For \(3\mid y\) the derivative is a unit and both counts agree.
For unit y the equation is
\[
                  (u-n/y)^2=n(n-xy)/y^2 .
\]
If the center lies in the class, reflection about it cancels
everything except the center. The two fixed-point tests give
\(T_q(n-xy)\). If the center lies outside, let
\(v=v_3(u_0-n/y)<h\). Divide by \(3^{2v}\) to obtain a unit square
on a fixed branch modulo \(3^{h-v}\). At both levels the branch
lifts uniquely if compatible, giving \(3^v\) solutions or zero
in each case. Here \(\ell-2v\ge h-v\). Thus choosing h near half
the depth localizes each group to x and y residues near the size
of the balanced intervals.

## Rank for an aggregate of labels

Take any nonempty bit support in the
[63-bit calculation](proth_diffusion_unitary.md). For \(s\ge20\)
its \(n_i\) are distinct modulo \(q/3\) because
\(v_3(n_i-n_j)=1+v_3(i-j)\le18\). Put \(L=q/3\).
The nonzero block of the XOR of the kernels is indexed by
\(x=4^a,\ y=n_0 4^b\bmod q\), with indices modulo L.
Indeed \(4\) has order L by lifting powers of three.
Write \(n_i/n_0=4^{j_i}\). After reversing one index the block is
circulant with polynomial
\[
      (Z^{L/3}+Z^{2L/3})\sum_i Z^{j_i}\pmod{Z^L-1}.
\]
Since 2 has order \(2L/3\bmod L\), the cyclotomic polynomial
\(\Phi_L=1+Z^{L/3}+Z^{2L/3}\) is irreducible over the binary field.
The \(j_i\) are distinct modulo \(L/3\), so the sum cannot contain
\(\Phi_L\). The gcd with \(Z^L-1\) is exactly \(Z^{L/3}-1\).
The rank is \(2L/3=2q/9\). Summing over translated intervals of
fixed lengths strictly between zero and q preserves this rank.
On every primitive additive frequency the two geometric factors
are nonzero, and K has only primitive frequencies in each variable.

For q greater than the target number this rules out a compact
sum of separate functions of the two translations for this kernel.
The statement concerns all translations together. A direct scalar
calculation for one particular rectangle could have lower cost.

## Checks

The code checked 6,552 primitive frequency pairs against direct
binary polynomials, 47,879 grouped monomials and 65,520 individual
floor-sum evaluations across the 360 rectangles. Sixty rectangles
had odd parity. The ranks at q of 9, 27, 81, 243 and 729 were
2, 6, 18, 54 and 162 both before and after interval summation.

~~~sh
rtk proxy nice -n 19 python3 -B proth_diffusion_auxtrace.py
~~~
