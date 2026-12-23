# How much of a Lucas–Lehmer seed can be lost?

Write \(M=2^p-1=fC\) for one of the 16 unresolved records. **Assume \(C\)
prime.** Let \(X_{i+1}=X_i^2-2\bmod M\), with each value in \([0,M)\).
Even if one fixes a cyclic window of **166,097,790 seed bits**, every pair of
64-bit windows of \(X_{p-2}\) and \(X_{p-1}\) is possible. The seed also
agrees with 4 modulo \(f\), so all its iterates agree with the ordinary
Lucas–Lehmer calculation modulo \(f\).

The result concerns variable seeds. The real test fixes the entire integer
\(X_0=4\). Preserving only those seed bits and the factor residues admits
other trajectories even when enforcing the full recurrence. Primality of
the 16 cofactors remains open. The argument counts possible trajectories
without constructing the seed that realizes any particular words.

## Reducing the exponents at both ends

Put \(s=(3/C)\), and work in the quadratic algebra \(u^2=3\) over
\(\mathbb F_C\). The norm-one group \(G\) consists of \(x+uy\) with
\(x^2-3y^2=1\). It has size \(C-s\), using the split algebra for \(s=1\)
and the quadratic field for \(s=-1\). Write \(\alpha=2+u\),
\(\operatorname{tr}(z)=z+z^{-1}\), and \(m=2^{v_2(C-s)}\). The identity
\(f(C-s)=2^p-(fs+1)\) makes \(m\) the power of two dividing \(fs+1\)
exactly, since \(f\) is odd and \(v_2(fs+1)<p\).

Take \(a\) consecutive states from step zero and \(b\) consecutive states
starting at step \(p-2-h\), with \(a,b\ge1\), \(0\le h<b\), \(k=a+b\).
For \(t\in G\), impose
\[
 X_0\equiv4\pmod f,\qquad
 X_0\equiv\operatorname{tr}(\alpha\,t^{2^{h+2}m})\pmod C.
\]
The CRT gives a unique seed for each \(t\), since \(\gcd(C,f)=1\).
The multiplier has odd order. The identity
\(\operatorname{tr}(z)^2-2=\operatorname{tr}(z^2)\) gives
\(X_i=\operatorname{tr}(\alpha^{2^i}t^{e_i})\bmod C\), with
\[
 e_i=2^{h+2+i}m\quad(0\le i<a),\qquad
 e_{p-2-h+j}=2^j m(fs+1)\quad(0\le j<b).
\]
The second formula uses \(2^p=fC+1\equiv fs+1\bmod C-s\).
All absolute orders are distinct. The first group consists of powers of
two and the second has common odd part \(|fs+1|/m>1\), verified on each
record. This last check matters for preventing cancellation in the next step.

## Counting the compatible windows

A window of width \(w_i\) starting at bit \(r_i\) is the low word of
\(2^{-r_i}X_i\bmod M\), since multiplication by 2 rotates a \(p\)-bit
Mersenne residue. The rotated value has fixed residues modulo \(2^{w_i}\)
and \(f\). In \([0,M)\) this gives an arithmetic progression of at least
\(\lfloor C/2^{w_i}\rfloor\) terms. Multiplying back by \(2^{r_i}\)
modulo \(C\) gives a progression \(A_i\) with unit step and no repetitions.
For its indicator, the normalized Fourier coefficients have absolute sum
at most \(2+\ln C\). Indeed the zero coefficient is at most 1 and the
nonzero absolute values, after permuting by the step, are bounded by
\(1/(2|j|_C)\) from the geometric sum, with \(|j|_C\) the least absolute residue.

Expand the product of these indicators over \(t\in G\). For a nonzero
frequency vector, the additive phase is a linear combination over
\(\mathbb F_C\) of the traces above. On the projective conic, after
adjoining \(u\), \(t=x+uy\) is a coordinate and \(t^{-1}=x-uy\).
The only poles are the two points at infinity, \(t=0,\infty\). Both have
order \(d\), the largest \(|e_i|\) among the nonzero frequencies, since
the corresponding leading coefficients are nonzero and unique.
Here \(d<C\), so the pole orders are prime to the characteristic.

The classical Weil bound for additive character sums of a rational function
on a genus-zero curve gives \((\sum_P(d_P+1)-2)\sqrt C=2d\sqrt C\)
over the rational points away from the poles, with \(P\) ranging over the
geometric poles. This includes the case of two conjugate poles.
Thus with \(\Delta=\max_i|e_i|\) the number of parameters \(t\) is
\[
 (C-s)\prod_i\frac{|A_i|}{C}
 \quad\text{with absolute error at most}\quad
 2\Delta\sqrt C\,(2+\ln C)^k.
\]
Multiplicity of parameters giving the same seed has no effect on existence.

For all 16 records, \(C>2^{332196337}\), \(2+\ln C<2^{28}\), and
\(\max(4m,m|fs+1|)<2^{160}\). The initial and final blocks give
\(\Delta<2^{159+k}<C\) for the following sizes.

* With \(k\) windows of 64 bits the main term is at least
  \(C/2^{65k+1}\). The error is below \(2^{29k+160}\sqrt C\).
  Even \(k=1{,}767{,}000\) satisfies \(94k+161<332196337/2\).
* For the seed, endpoint and successor take \(a=1,b=2,h=0\).
  Now \(\Delta<2^{161}\). With widths \(w,64,64\) the main term is at
  least \(C/2^{w+132}\) and the error is below \(2^{246}\sqrt C\).
  Taking \(w=166{,}097{,}790\) gives \(w+378<332196337/2\).

## Reproduction

Run `nice -n 18 python3.13 -B verify.py` in this directory. The verifier checks
the archived inputs, integer bounds and three finite examples covering all
cofactor classes. For each example it enumerates the conic, reconstructs
each distinct CRT seed, iterates the ordinary recurrence modulo \(M\)
and compares the results with the reduced trace formula at steps
\(0,1,p-3,p-2,p-1\). All 32 low-bit patterns occur in each example.
These small checks test the parametrization. The large-record conclusion
uses the stated Weil bound and the prime-cofactor assumption.
