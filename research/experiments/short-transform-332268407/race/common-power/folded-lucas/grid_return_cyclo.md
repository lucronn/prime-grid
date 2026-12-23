# A 42-bit address for each 100-million-digit label

Reduction modulo **4,398,046,511,087** distinguishes all 50,331,648
numbers on the [360-step grid](grid_return_supply.md). Two tables
of 1,318,761 and 1,594,323 quotients suffice to verify this exactly.
The [replay](grid_return_cyclo.py) also checked the decoder on four
synthetic hits selected from the [11,459,326 actual
survivors](grid_return_mixed.md).

With a shared cyclotomic root count, **24 bits** give the total number
of primes among the survivors. Another 42 bits per hit determine all
their addresses. This uses one count for a single hit, two for two
hits and so on. I evaluated the address map and the small examples.
The root counts on the large product remain unknown.

## Certifying every address together

Let \(q=2^{42}-17\), prime by trial division. Each label has the
form \(n=1+2^m ab\) where \(m=332192810\), with \(a,b\) chosen
from the first and last 13 blocks respectively. All blocks are
units modulo \(3q\). A collision between two different labels forces
\[
              a/a'=b'/b\bmod q.
\]
Each quotient is a product of the corresponding blocks with exponents
in \(\{-1,0,1\}\), except at 5 where the range is \(-2,\ldots,2\).
The left quotient has to be one modulo 3 because both row products
are one modulo 3. Every right quotient already meets this condition.
The two tables of possible residues modulo q intersect only at one.
In each table one occurs just once, for the zero exponent vector.
Thus the two labels must be identical.

For a recovered residue \(z=n\bmod q\), build a table of the
8,192 values \(b^{-1}\bmod q\). For each of 6,144 rows look up
\(2^m a/(z-1)\bmod q\). The matching row and column are unique.
The division is valid since \(ab\) is a unit.

## A polynomial whose roots identify the prime labels

Let P be the product of the selected labels. Use the
[cyclotomic root count](grid_sphere_shortlift.md) at several
consecutive powers of two, starting at \(T=2^{110731054}\).
For \(U=T,2T,4T,\ldots\) define
\[
 R(U)=\#\{x\bmod P^2:x(x^U+1)^2=0\bmod P^2\},\qquad
 D(U)=\frac{R(U)-1}{U}.
\]
The factor \(x^U+1=\Phi_{2U}(x)\) has U roots modulo an odd
prime power \(p^e\) exactly when \(2U\mid p-1\). This follows
from cyclicity. For \(p^e\parallel P\), the equation modulo
\(p^{2e}\) has one solution divisible by p, namely zero. Each
unit root of \(x^U+1\) modulo \(p^e\) gives \(p^e\) lifts.

No composite label has a prime divisor equal to 1 modulo \(2T\).
Indeed with \(B=2T\), such a label would be
\((1+Bv)(1+Bw)\), with positive v and w and \(B\mid v+w\) since
\(B^2\mid 2^m\). Then \(vw\ge v+w-1\ge B-1\), giving
\(n\ge1+B^3\), above the grid. Each prime label occurs only once
in P by the same argument. Every prime label meets \(2U\mid p-1\)
for the first 50,331,648 choices of U. Hence for prime labels p
\[
              R(U)=\prod_p(1+Up),\qquad
              D(U)=e_1+U e_2+U^2e_3+\cdots,
\]
where the \(e_i\) are elementary symmetric sums of those primes.

Since \(T\) is divisible by \(2^{24}\) and each prime label is
one modulo \(2^{24}\), \(D(T)\bmod2^{24}\) gives the exact count k
on the survivor mask. An unscreened count takes 26 bits. At k hits,
interpolate D modulo q using its first k evaluations. The checked
order of 2 modulo q is 2,199,023,255,543, so all required points
are distinct. The coefficients give the monic polynomial
\[
               X^k-e_1X^{k-1}+e_2X^{k-2}-\cdots+(-1)^k e_k.
\]
Its k roots are the k addresses. This also works if any address is
zero. For two hits use
\(e_1=2D(T)-D(2T)\) and \(e_2=(D(2T)-D(T))/T\) modulo q.

## Checks and costs

Direct enumeration on products of 17, 65, 97 and 145 checked ten
root counts at \(U=4,8\). It counts pairs modulo P satisfying
\(x(x^U+1)=y(x^U+1)=0\). At each prime power this has the same one
zero branch and \(p^e\) choices for y at every unit root, giving
the same count even with shared divisors.

For synthetic hits at grid positions (0, 29) and (143, 10), the two
residues of D were 891483953302 and 4015544291391. The replay
recovered these positions and verified interpolation after adding
(3032, 4) and (6143, 0). The final run used 0.80 CPU seconds including
the small examples and address certification. These timings exclude
full-size root counting. A single dense residue modulo P for the
survivor mask exceeds 475 decimal TB. Short output alone gives no
measured reduction in discovery time.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_cyclo.py
~~~
