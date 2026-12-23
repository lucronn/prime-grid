# Congruence endpoints of the signed Farey sum

## Protocol · 2026-12-19

Test a modular symbol and a potential difference for the
[real word](quadratic_line_radius_strip_singular_grid_cmspinwordlift.md).
Use the ordinary selected character first, then the integer coprime
and primitive corrections. The ordinary character should be a
difference of two column characters before addressing. Predict that
the signed address breaks the triangle relation and leaves a four-block
closed word of signed mass one on every congruence refinement. Check
both signed representatives and folding the two signs. Distinguish a
universal positive-word identity from one required only on the actual
geodesic.

For the geodesic predict that a prime \(p=1\bmod8\) absent from a
modulus \(L\) gives an actual length-\(L\) run segment with equal
basis endpoints modulo \(L\) and odd sums for **both** corrected
weights. Require \(10T\mid L,\ p^2L\le D\), with address stride
\(T=2^{j+1}\). The ordinary sum on this segment should be zero.
Check the block proof with every parent at \(j=2,3,4\), first
\(p=17\), then \(41,73\), at the smallest heights sufficient for
the stated bound and the following height, and include the negative
control \(p\mid L\). For small independent heights \(K=2,\ldots,5\)
then \(6,\ldots,9\) check the selected character, the four-block
loop and the corresponding signed two-branch identity. Reject on
any mismatch. Check arithmetic progressions on a single genuine
run, using the exact norm relation to locate it. No full walk at
the larger test heights and no production integers.

## The untwisted difference and its failure at the address

Write \(D=2^{K+1}, M=2D^2,\ Q(p,q)=p^2-Mq^2\). For the ordered
columns \(u=(p,q),v=(r,t)\) of a unimodular matrix \(F\), put
\(d=Q(u),\ e=-Q(v),\ z=Mqt-pr\), so \(de=M-z^2\). Let
\(\lambda\) be the Legendre symbol at five. Since \(M\) is a
nonsquare at five, both column norms are units there. For odd
\(z\) we have \(d=1\bmod8\). Thus the ordinary selected mark is
\[
 [de\bmod5\in\{2,3\}]\chi_{-40}(d)
     =\frac{\lambda(d)-\lambda(e)}2
     =\frac{\lambda(Q(u))-\lambda(Q(v))}2.                    \tag{1}
\]
Before the address mask, the last expression telescopes around
every triangle of column vectors taken up to sign. The integer
coprime mark \(U\) additionally requires \((d,e)=1\), while
\(R\) uses the [primitive correction](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md).

At a parent \(z_0=5^y\bmod2T,\ T=2^{j+1}\), multiply by
\[
        g(z)=[z=z_0\bmod2T]-[z=z_0+T\bmod2T].
\]
One may also test \(g(z)+g(-z)\) on a single representative
of the two signs. The folded version is invariant under changing
the sign of \(z\), so interchanging the two column directions
reverses the mark. But in a Farey triangle with \(p,r\) odd
the third vector \(u-v\) has even top coordinate. Both other
marks vanish. At **any** marked edge of nonzero weight, the
triangle defect is exactly its own weight. Thus even the folded
mark fails the ordinary triangle relation for a modular symbol.
This includes odd weights modulo two.

### A second cancellation before applying the address

For an old triple with a single \(z=1\bmod4\) representative
and either \(s=\pm z\), the direct branch children at \(4M\)
are
\[
 A_s=(d,4e+4s-d,2s-d),\qquad
 B_s=(4d-4s-e,e,2s+e)
\]
whenever both new norms are positive. For a new triple
\((d',e',w)\) with \(w=1\bmod4\), the old \(A\) data are
\(s=(w+d')/2,\ e=(e'-d'-2w)/4\), or the old \(B\) data are
\(s=(w-e')/2,\ d=(d'-e'+2w)/4\). The first and second tests
for a positive norm have opposite signs. Equality would make
\(4M=(d'+w)^2\). The recovered \(s\) is odd, and the norm
identity gives the required residues of the other old norm.
Taking the signed representative of \(\pm s\) gives uniqueness.

For \(A_s\) and **\(B_{-s}\)**, the variable norms are both
\(-(d+e+s)\bmod5\). Whenever both children exist, (1) therefore
adds to the old weight. Their labels differ by
\(4s-d-e=4\bmod8\). They have opposite signs at \(j=1\)
and disjoint parent addresses at every \(j\ge2\). The
untwisted cancellation does not give a signed recurrence.

## A closed positive word of mass one

Consider a potential on a finite congruence quotient that gives
the signed mark by a difference of successive endpoint values
for both letters \(A,B\) of the [word lift](quadratic_line_radius_strip_singular_grid_cmspinwordlift.md).
It would give zero on every closed positive word. Allow any
finite list of primes in the two corrections. Refine the
modulus to \(L\) divisible by \(10T\) and all these primes.
A potential on a coarser quotient would pull back to one here.

Take \(j\ge2\). At an odd-odd top row the positive block
\[
 K(a)=BA^{a-1}B=
 \begin{pmatrix}a&a-1\\a+1&a\end{pmatrix},\qquad a\ge1,
\]
has exactly one possible mark, at its initial vertex. Between
the two \(B\)'s the first top entry is even. In coordinates
\((C,E)=(u-v,u+v)\) the block maps this pair to
\((E,2aE-C)\). Choose the following residue classes.

* Start at \(F=A^b\), where \(b=-z_0\bmod 2T\) and \(b\)
  vanishes on the odd part of \(L\).
* Let \(a\) vanish at the dyadic part and all odd components
  except five. At the five-part take \(a=1\) if \(M=2\bmod5\)
  and \(a=-1\) if \(M=3\bmod5\).
* Let \(l\) be odd and vanish on the odd part. Use positive
  representatives of \(a,l,-a,-l\bmod L\) for four blocks.

Their product is the identity modulo \(L\), by direct
multiplication on each prime-power component where either
\(a=0\) or \(l=0\). At the start we have \(z=-b\),
\(d=1,\ e=M\bmod5\), giving weight one. After the first
block the label is \(a((M-1)a+M+1)\bmod5\), unselected in
both cases. For the last two starts, let \(c_i,c_{i+1}\)
be the top entries of \(C,E\) divided by two. The label is
\(c_i^2-c_{i+1}^2\bmod2T\). Initially \(c_0\) is odd,
\(c_1\) even. Then \(c_2=-c_0,\ c_3=-2lc_0-c_1,\ c_4=c_0\)
modulo \(2T\). As \(c_3^2-c_1^2=4\bmod8\), the last two
labels avoid both signs of the address. At the extra odd
primes the starting columns merely permute up to sign, with
both norms units. Thus the four marks are \(1,0,0,0\)
for either convention, also with either finite correction.

This rules out a universal positive-word potential, even
modulo two. It uses an admissible congruence word. An identity
only on the prescribed real geodesic needs another test.

## A closed interval on the actual geodesic

Now take a prime \(p=1\bmod8\) with \(p\nmid L,\ p^2L\le D\)
and \(H=10T\mid L\). Write \(m=L/H\). On a genuine maximal
run with \(d=p\) and a chosen root of \(M\bmod p\) the
[run formula](quadratic_line_radius_strip_singular_grid_cmspindetpath.md)
gives all \(z_i=z_*-pi\) in \([-\lfloor\sqrt M\rfloor,
\lfloor\sqrt M\rfloor]\) starting from the largest. Indeed
an odd representative in this interval supplies a vertex with
first norm \(p\); the run extends by \(A\) to both extremes
of that root progression. There are enough vertices for
\((p+m)H\) steps since this is at most \((p+1)L\), while
the interval supplies at least \(2D/p-2\) steps.

In each block of \(H\) steps exactly ten positions meet the
parent, in a progression of stride \(T\). Six pass selection
at five, three of each sign, repeating in every block. The
ordinary signed sum is zero. On the other hand
\[
 e_i=(M-z_i^2)/p=e_0+2z_*i-pi^2
\]
vanishes modulo \(p\) in exactly one index class. Each of the
six selected positions thus receives a common-prime correction
in one block per \(p\) blocks. These six block classes are
distinct since their position offsets differ by \(hT\) with
\(0<|h|\le9<p\). The coprime and primitive sums modulo two
on successive blocks therefore give the same nonconstant binary
sequence with six ones per period \(p\).

If all \(m\)-block intervals had even sum, taking differences
would make this sequence invariant under a shift by \(m\).
As \(p\nmid m\), it would be constant. Hence some \(L\)
consecutive steps have **odd** sums for both \(U\) and \(R\).
The basis endpoints agree modulo \(L\) since \(A^L=I\bmod L\).
This contradicts an endpoint potential on the physical path
for either exact corrected sum. At \(p\mid m\) this particular
test returns zero.

### A missing prime at the production height

For \(D=2^{166490647}\) and \(L<D/2^{1034}\) such a missing
prime always exists. Set \(X=2^{128}\) and consider
\(\prod_{i=1}^X((2i)^4+1)\) symbolically. All its prime factors
are odd, have \(p=1\bmod8\) by order eight, and are below
\(2^{517}\). The logarithm of the product exceeds
\(4X(\log X-1)>4\cdot87X\). If all these primes divided
\(L\), there would be at most \(n=2^{28}\) of them. The
\(h\)-th prime in the list is at least \(8h+1\), so
\[
 \sum_p\frac{\log p}{p-1}
 \le\frac{\log(9n)(1+\log n)}8<59 .
\]
For each prime power there are at most four roots by simple
lifting. Counting them among \(1\le i\le X\) bounds the log
product above by \(4X\cdot59+4n\cdot517\log2\), a contradiction.
The missing prime satisfies \(p^2L<D\).

Consequently any exact endpoint table that includes the address
and five, for either corrected observable on the actual cycle,
needs \(L\ge D/2^{1034}\). Its initial run already visits that
many distinct basis residues if it stores literal residues.
For arbitrary starting modulus \(L_0\), apply the proof to
\(\operatorname{lcm}(L_0,10T)\). In particular this rules out
\(L_0<2^{K-j-1038}\). The argument limits a potential giving
all subinterval sums. A weighted recursion computing only the
full period or a controlled approximation might still succeed.
An odd subinterval sum by itself can be far below the allowed
normalized error.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinedgesum.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinedgesum.py)
checked 3,234 selected-character identities and 590 positive branch
pairs. Replacing their ordinary sum by the signed difference changed
355. All 2,024 closed positive words had signed mass one with both
address conventions. The actual-run test covered both roots for
17, 41 and 73 and \(m=1,2,3,5\). All 672 cases found an odd
interval under both corrections and zero ordinary sum. All 168
controls with \(m=p\) returned zero. Time **.08 M4 CPU seconds**,
.09 wall, 19,759,104 bytes peak RSS. No production powers, model
training or external computation. The next test is a recurrence
for the entire marked period allowing intermediate boundary
dependence beyond a single congruence endpoint potential.
