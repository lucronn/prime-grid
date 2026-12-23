# Prime counts from quartic roots and additive periods

The [packed grid](grid_axis_packed.md) admits an exact count from
**five sums with a total of 110 bits**. The sums count ordered tuples
of roots of \(x^4=1\) on each label. If the number of primes is odd,
one parity bit per split suffices to isolate a winner in at most
23 splits. Another formula uses the four shifts 1, 3, 9, 27 of the
fourth powers of units and a three-periodic integer weight.

The [replay](grid_axis_periods.py) checks the identities against
FLINT on 55 reduced labels and all 4,096 subsets of a twelve-label
sample. The unresolved step is getting the sums cheaply. Enumerating
even the single-coordinate range for the smallest prize candidate
would visit over \(2^{332192810}\) residues. The output sizes below
measure what one needs to read.

## Five tuple totals

Use \(Q=2^k,\ k=114371854,\ n=1+Q(Ft_j)^2\).
The inputs are five modulo twelve. Every prime factor of n is one
modulo four, and the [proper-divisor check](grid_axis_packed.md#a-shared-check-that-excludes-proper-divisors-of-one-residue)
excludes any proper divisor greater than one equal to one modulo Q.

Each n is one more than a positive square and less than the next
square. If \(n=p^a\) with a odd, the second factor in
\(n-1=(p-1)(1+p+\cdots+p^{a-1})\) is odd. Thus \(Q\mid p-1\), which
forces \(a=1\). Consequently n is prime exactly when it has one
distinct prime divisor. Write \(\omega(n)\) for their number.
Each odd prime power dividing n with full multiplicity has four
fourth roots of one, by cyclicity of its units. The Chinese remainder
theorem gives
\[
 R(n)=\#\{x\bmod n:x^4=1\}=4^{\omega(n)},\qquad C(n)=R(n)/4 .
\]

For \(d\ge1\), define the polynomial with odd denominator
\[
 f_d(z)=\prod_{i=1}^{d}\frac{z-4^i}{1-4^i}.
\]
It takes the value 1 at 1 and vanishes at the next d powers of four.
For \(j>d\), \(v_2(f_d(4^j))=\sum_{i=1}^d2i=d(d+1)\).
Thus \(f_d(C(n))\) is the prime bit modulo \(2^{d(d+1)}\).
For \(d=5\) the precision exceeds 24 bits, and the largest possible
number of selected primes is only \(2^{23}\).

For a selection J let \(T_i=\sum_{j\in J}R(n_j)^i\). This counts
ordered i-tuples, allowing repetition, with all coordinates on the
**same label**. Expand \(f_5(z)=\sum_{i=0}^5 b_i z^i\bmod 2^{24}\).
The constant coefficient vanishes at this precision. Use the table
to take each residue of \(T_i\), divide by \(4^i\) exactly, then sum
\(b_i(T_i/4^i)\) modulo \(2^{24}\).

| i | \(b_i\) | \(v_2(b_i)\) | Bits of \(T_i\) sufficient |
|---:|---:|---:|---:|
| 1 | 9,437,184 | 20 | 6 |
| 2 | 9,859,072 | 12 | 16 |
| 3 | 3,778,112 | 6 | 24 |
| 4 | 911,324 | 2 | 30 |
| 5 | 9,568,741 | 0 | 34 |

Each width is \(24+2i-v_2(b_i)\). The least nonnegative residue of
the final sum is the exact count.

**Degree required.** For a scalar polynomial giving the bit modulo
\(2^{24}\) on all powers of four, degree five is minimal. Indeed a
degree at most four polynomial is determined by its values at
\(4,4^2,\ldots,4^5\). In the Lagrange interpolation formula evaluated
at 1, the numerators are odd and the five denominator valuations are
8, 14, 18, 20, 20. If all five values vanish modulo \(2^{24}\), its
value at 1 must be divisible by 16. The argument includes rational
polynomials defined at these inputs. It concerns universal scalar
polynomial filters. Whether each root count occurs among the actual
survivors is unknown.

## Isolation

The first query can use just
\(T_1/4\bmod 4\) since \(C(n)=1\) at primes and is a multiple of
four at composites. Keeping only its low bit gives prime parity.
For any known nonzero residue of the count, query the left half at
the same precision. Keep left when its residue is nonzero and right
otherwise. The retained count stays nonzero. At a singleton apply
the [individual Euler proof](grid_axis_packed.md#common-power-and-readout).

If the whole count is zero modulo four, try degrees 2, 3, 4 and 5,
using 6, 12, 20 and 24 bits of the count respectively. Stop at the
first nonzero count residue. Zero at the last stage means there are
no primes in the selection. Using a consistent residue throughout
the splits works even for multiple hits. The splitting cost depends
on how the selected tuple totals are evaluated.

## Four shifts and an integer projection

Work with the canonical representatives \(0,\ldots,n-1\).
For each a coprime to n set
\[
 U_a(X)=\sum_{x\bmod n,\ (x,n)=1} X^{a x^4\bmod n},\qquad
 V(X)=\sum_{a\in\{1,3,9,27\}} U_a(X).
\]
For prime n the quadratic character of 3 is negative because
\(n=5\bmod12\). Thus 3 generates the quotient of the units by the
fourth powers, of order four. The four summands cover each nonzero
exponent with multiplicity four. For composite n every nonempty
fiber of the fourth-power map on units has size \(R(n)\), a multiple
of 16. Therefore, coefficient by coefficient,
\[
 V(X)\equiv 4\,{\bf1}_{n\ {\rm prime}}
        \left(\sum_{y=0}^{n-1}X^y-1\right)\pmod{16}.
\]
At a primitive cube root \(\rho\) the parentheses equal \(\rho\)
because \(n=2\bmod3\). The same information is available by putting
\(w(0)=-1,\ w(1)=1,\ w(2)=0\) and repeating with period three. The
integer
\[
 \frac14\sum_{a\in\{1,3,9,27\}}
     \ \sum_{x\bmod n,\ (x,n)=1} w(a x^4\bmod n)
\]
is the prime bit modulo four. The reduction to a canonical exponent
modulo n comes before applying w. The unit restriction excludes
short fibers at nonunits.

### Short output for the periods

At any nontrivial nth root \(\zeta\) whose reduction modulo two
retains its order, the unramified Frobenius \(\sigma(\zeta)=\zeta^2\)
fixes \(U_a(\zeta)\) after four steps, since \(16x^4=(2x)^4\).
These values belong to an unramified ring of degree dividing four.
At precision \(2^{26}\) each takes at most 104 bits in that ring.
After dividing V by four the remaining precision is \(2^{24}\).
In fact
\[
    \left(-V(X)/4\right)^{12}={\bf1}_{n\ {\rm prime}}
    \quad\bmod\left(2^{24},1+X+\cdots+X^{n-1}\right).
\]
For primes the base is exactly 1 in the polynomial quotient. For
composites the coefficients before powering are divisible by four.
This eliminates the need for the high-degree period as an output.
Direct evaluation via a field containing \(\zeta\) can still be costly.

## The high-order period in characteristic three

For comparison, in \((\mathbf Z/3^{15})[X]/(X^n-1)\) put
\(q=Q/2,\ \sigma(P)(X)=P(X^3)\), and
\[
 A(X)=\sum_{x\bmod n} X^{x^Q},\qquad B=A-\sigma^q A,\qquad
 A_\chi(X)=\sum_{x\bmod n}\left(\frac{x}{n}\right)X^{x^q}.
\]
The character in this last expression is the Jacobi symbol. We have
\[
 B=2A_\chi,\qquad [X]B=Q\,{\bf1}_{n\ {\rm prime}},\qquad
 \sum_{i=0}^{Q-1}\sigma^i(B^2)=
 2Q^2\left(\sum_{a=0}^{n-1}X^a-n\right){\bf1}_{n\ {\rm prime}}.
\]

For a composite label all prime divisors satisfy \(v_2(p-1)<k\).
The order of 3 modulo n divides \(qu\) for some odd u, by taking
the LCM of the orders modulo each prime power. Then \(3^q\) has
odd order, so is a Qth power among units. Rescaling all inputs
shows that \(\sigma^q A=A\). In the character sum, rescaling by
\(3^u\) fixes each exponent and changes every weight's sign since
\((3/n)=-1\). This proves both vanishings.

For prime n let H be the subgroup of Qth powers and \(h=(n-1)/Q\),
which is odd. Multiplication by 3 cycles through the Q cosets of H.
The multiplier \(3^q\) takes H to \(-H\), the unique coset of order
two. As a vector of coefficients B is Q times the difference of
their indicators. The nonzero qth powers comprise \(H\cup(-H)\).
For each such y the q preimages x have character
\(x^{(n-1)/2}=y^h\), hence sign + on H and sign − on \(-H\).
This proves the first two formulas.

For the last formula the constant coefficient of \(B^2\) is
\(-2hQ^2\), since negating the index negates the coefficient of B.
Summing the shifts makes all nonzero coefficients equal, by coset
transitivity. The sum of all coefficients is zero by evaluation at
1. These facts give the stated identity over the integers before
reduction. At an nth root of order n, the parenthesis becomes \(-n\),
and \(-2nQ^2\) is invertible modulo \(3^{15}\). The sum of the
normalized traces over any selection is exact at this precision
because \(3^{15}=14348907>2^{23}\).

### Obstruction to explicit evaluation

For prime n reduce the period at a primitive nth root modulo three.
Any field containing that root has degree divisible by
\(\operatorname{ord}_n(3)\), itself a multiple of Q. Even the
single period \(A(\zeta)\) has degree exactly Q. In fact
\(\sigma^Q A=A\) by rescaling by 3. If \(\sigma^q A(\zeta)=A(\zeta)\),
then \(B(\zeta)=0\). Applying Frobenius and using H-invariance gives
\(B(\zeta^a)=0\) for every nonzero a. Also \(B(1)=0\). This contradicts
the nonzero coefficient Q modulo three in a polynomial of degree
less than n with n distinct roots. Thus the degree has to be Q
since Q is a power of two. The same reasoning gives degree Q for
\(B(\zeta)\), as its qth Frobenius image is its negative.

Replacing Q by q in A gives degree exactly q. The qth powers now
form a subgroup of index q, the two cosets at shifts 0 and \(q/2\)
differ, and the leading coefficient of the coset difference at
exponent 1 is q, again nonzero modulo three. This rules out dense
extension arithmetic for these periods on prime inputs. The direct
trace and coefficient formulas can be studied independently of an
explicit representation of the field element.

## Replay

The small labels are all \(1+2^k b^2\le68000\), even k from 2 to
16, b positive odd and coprime to three, passing direct exclusion
of proper divisors one modulo \(2^k\). Each proper split with both
factors one modulo \(2^k\) has a factor at most the square root.
The replay uses full coefficient arrays on these controls.

* All 55 labels agreed with FLINT primality decisions. The counts of
  \(C(n)=1,4,16\) were 28, 22, 5. All characteristic-three trace
  coefficients and the three-periodic integer projection matched.
* The four-shift twelfth power matched in the polynomial quotient on
  all 14 labels up to 3,200.
* The exact tuple count and nonzero-residue isolation passed on all
  4,096 subsets of five prime and seven composite labels. Arithmetic
  controls exercised the polynomial at \(4^j\) through \(j=64\).
* The run used 1.61 single-thread CPU seconds after imports.
  No full-size prime count was evaluated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_axis_periods.py
~~~
