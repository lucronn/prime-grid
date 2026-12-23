# How sparse sources can give short signed solutions

Changing the right-hand side of the [signed equations](proth_divisor_signed.md)
can make a solution easy to represent. For example, a source at 1 and
a sink at 3 give a solution supported just at 1 on every modulus in
the family.

I found a constraint on any such shortcut. On a prime input, with
at most \(2^{20}\) sources, a solution having small linear state in
**any** binary or ternary digit order must consist of short segments
of multiplication by 3. Their endpoints can be checked using exponents
of at most 44,000 bits. Some endpoint identities hold on every input.
Others genuinely depend on the modulus. A test using the latter would
have to find the short congruences that distinguish primes.

This result concerns the entire solution vector. Computing just the
determinant or an output coordinate remains open.
[Integer bounds and small controls](proth_divisor_sparse.py)

## Statement

Suppose \(p\) is a prime among the [26-factor inputs](proth_divisor_order.md).
In particular
\[
 p=1+2^m h,\qquad m=332192816,\quad h<2^{3225},
 \qquad p\equiv17\pmod{24}.
\]
The coefficient field is \(\mathbf F_\ell\) for an odd prime
\(\ell<2^{28}\), including 3 and the count modulus 134217773.
For \(1\le x\le(p-1)/2\) let \(P\) send \(e_x\) to the signed
representative of \(e_{3x\bmod p}\), using \(e_{-x}=-e_x\).
Take
\[
                       (I-P)y=b,\qquad |\mathrm{supp}(b)|\le 2^{20}.
\]
Extend both vectors to odd functions on \(\mathbf F_p^\times\).
Write \(S=\{x:y(x)\ne0\}\) and \(T=|S|\), counting both signs.

For a particular order of the position digits of \(x\), flatten the
values into a matrix at a cut, with prefix digits specifying rows
and suffix digits specifying columns. A linear digit reader of width
\(r\) over the coefficient field factors every such matrix through
\(r\) coordinates. This includes an exact tensor train. The following
lower bounds apply for **each** order, even if values outside the
valid interval may be chosen freely.

| Full support size | Lower bound at some cut |
|---|---:|
| \(2^{44000}\le T\le p/2^{44000}\) | \(2^{50}\) |
| \(T>p/2^{44000}\), coefficient field \(\mathbf F_3\) | \(3.3\cdot10^{12}\) |
| \(T>p/2^{44000}\), any of the stated fields | \(1.87\cdot10^{11}\) |

In the remaining range \(T<2^{44000}\), the endpoint description
below is necessary. For the single source at 1, the order of 3
is at least \(2^m\) and the remaining range cannot occur.

## Segments and their endpoints

Since 3 is a nonsquare at \(p\), its order \(d\) has 2-part
\(2^m\). On every coset of \(H=\langle3\rangle\), the equations are
\(y(x)-y(x/3)=b(x)\). A homogeneous solution is constant there,
hence zero by oddness since \(3^{d/2}=-1\bmod p\). This proves
uniqueness and excludes any nonzero coset without a source.

Split the nonzero values into segments on each coset by cutting at
every nonzero \(b(x)\), including changes between two nonzero values.
Thus \(S\) is a union of at most \(L=2^{21}\) intervals in the
multiplicative order, and each segment has constant value. A segment
starting at signed label \(a\) and of length \(t\) contributes that
value times \(E_a-E_{a'}\) to the extended right-hand side, where
\(E_x\) is the ordinary point mass on the full group and
\[
          3^t a\equiv a'\pmod p,\qquad a,a'\in\mathrm{supp}(b).
\]
Here the support on the right includes both signs. This follows by
telescoping the \(t\) point masses of the segment. The lengths sum
to \(T\). Consequently when \(T<2^{44000}\) there are at most
\(2^{21}\) such congruences, each with \(t\) of at most 44,000 bits.
One can check their endpoint sums and powers directly. Conversely,
on any odd modulus coprime to 3 satisfying those congruences, the
same segments give a solution whenever the right-hand side is
specified by the same labels and coefficients. Project to the odd
part by subtracting the reflected vector and dividing by two if
needed. Checking solvability certifies primality only for a choice of
right-hand side that excludes every relevant composite.

Two situations show how short segments can arise.

* Use signed integer representatives of the endpoints and set
  \(H_0=\max |a|\) among the sources. If
  \((3^t+1)H_0<p\), the congruence lifts to \(3^t a=a'\)
  as integers. If this holds for every segment, the telescoping
  identities hold after reduction on all the moduli in the family.
* Suppose all the labels are specified as signed powers
  \(\pm u3^j\) of a common starting unit, with exponents spanning
  an interval of length at most \(2^{m-2}\). If \(T<2^{44000}\),
  an endpoint equality implies
  \(3^{t+j-j'}=\pm1\bmod p\) with \(|t+j-j'|<d/2\).
  Thus the sign must be positive and \(t+j=j'\). Again these
  identities work for the whole family.

For example \(e_1-e_{81}\) telescopes with length four at 449 and
by the same identity on other moduli. In contrast \(e_1-e_{17}\)
at 113 uses \(3^5\equiv17\bmod113\). At the composite 65,
\(3^5\equiv-17\), and \(-1\) is outside the order-12 subgroup
generated by 3. Summing the extended equations on that subgroup
would give \(0=2\) in the coefficient field, so this particular
right-hand side is inconsistent there.

## An intersection estimate for intermediate support

For \(2^{44000}\le T\le p/2^{44000}\) and any nonzero
\(\Delta\in\mathbf F_p\), I get
\[
                       |S\cap(S-\Delta)|<2^{-180}T.             \tag{1}
\]
All constants follow from counting. For products of intervals of
powers of 3, the size is at most the sum of their lengths. Summing
over the choices of intervals gives
\[
             |SS|\le 2LT,\qquad |SSSS|\le4L^3T.
\]

Suppose \(W=S\cap(S-\Delta)\) violates (1). Make a bipartite graph
with both vertex sets equal to \(SS\), of size \(n\). Insert the edges
\[
              (ux,u(x+\Delta)),\qquad u\in S,\ x\in W .
\]
The difference recovers \(u\) and then the first endpoint recovers
\(x\). The edge density \(\alpha=T|W|/n^2\) is at least \(2^{-224}\),
and all directed edge differences from left to right lie in a set of
size \(T\).

Call two left vertices bad as an ordered pair if they have fewer
than \(\alpha^2 n/32\) common neighbors. Let \(U\) be the neighborhood
of a uniform right vertex. Each bad pair has probability below
\(\alpha^2/32\) of lying in \(U\), whereas
\(\mathbb E|U|^2\ge\alpha^2 n^2\). Choose \(U\) with
\[
         |U|^2-16\,\#\{\text{bad pairs in }U\}\ge\alpha^2 n^2/2.
\]
Remove the vertices having more than \(|U|/4\) bad partners in
\(U\). The remainder \(A\) has size \(a\ge3|U|/4\ge\alpha n/2\).
For any two vertices of \(A\) there are at least \(|U|/2\) good
intermediates in \(U\). Hence there are at least
\(\alpha^5 n^3/4096\) walks of length four between the two
vertices.

Pick one ordered pair in \(A\) for each difference in \(A-A\).
The four edge differences of a walk specify its total difference
and thus its starting point for these representatives. They then
recover the walk. At most \(T^4\) such quadruples exist, giving
\[
 \frac{|A-A|}{a}\le\frac{8192}{\alpha^6},\qquad
 \frac{|AA|}{a}\le\frac{8L^3}{\alpha}.
\]
Both bounds are at most \(K=2^{1357}\). The elementary estimate
proved next forces \(\min(a,p/a)\le256 K^{32}=2^{43432}\).
But \(a\ge T/2^{225}\) and \(a\le2^{22}T\) give
\(a\ge2^{43775}\) and \(p/a\ge2^{43978}\), proving (1).

### The sum-product estimate used above

For nonempty \(A\subset\mathbf F_p^\times\) with \(a=|A|\) and
\(|A-A|,|AA|\le K a\), we need
\[
                         \min(a,p/a)\le256K^{32}.                \tag{2}
\]
We use the triangle inequality
\(|U-V||X|\le |U-X||X-V|\): fix one pair representing each
difference and insert any intermediate point from \(X\).
The resulting two differences recover all the choices.

For \(D=-A\) take a nonempty \(X\subseteq A\) minimizing
\(c=|X+D|/|X|\le K\). For any finite \(C\),
\(|X+C+D|\le c|X+C|\). Indeed, add the translates \(X+u\) for
\(u\in C\) in any order. If the new points come from \(X_u\subseteq X\),
the new points after also adding \(D\) number at most
\(|X+D|-|(X\setminus X_u)+D|\le c|X_u|\), by minimality.
Iterate to get \(|X+jD|\le K^j|X|\), where \(jD\) is a sum of
\(j\) copies. The triangle inequality through \(X\) now gives
\(|jA-jA|\le K^{2j}a\).

By counting equal products and applying Cauchy–Schwarz,
\(\sum_{b,c\in A}|bA\cap cA|\ge a^3/K\).
Fix a \(c\) with sum over \(b\) at least \(a^2/K\). The set \(B\)
of \(b\) with \(|bA\cap cA|\ge a/(2K)\) has size at least \(a/(2K)\).
For such \(b\), the triangle inequality through this intersection
gives \(|bA-cA|\le2K^3 a\). A maximal disjoint collection
of translates \(u-cA,\ u\in bA\), has size at most \(2K^3\).
By maximality \(bA\) lies in the corresponding translates of
\(c(A-A)\). Thus any signed sum of \(j\) sets \(bA\) for \(b\in B\)
has size at most \((2K^3)^jK^{2j}a\).

If \(|B|=1\), (2) follows immediately. Otherwise take the ratio set
\(R=(B-B)/(B-B)\), omitting zero denominators. If \(R\ne\mathbf F_p\),
some \(\xi\in R\) has \(1+\xi\notin R\), since addition by 1
traverses the field. Then \(|B+(1+\xi)B|=|B|^2\) by injectivity.
Clearing the denominator puts its dilation in six signed sets as
above, so \(|B|^2\le64K^{30}a\).

If \(R=\mathbf F_p\), a uniform \(\xi\) gives at most
\(|B|^2+|B|^4/p\) collisions on average in the map
\((u,v)\mapsto u+\xi v\) from \(B^2\). Some \(\xi\) therefore has
\(|B+\xi B|\ge\min(|B|^2,p)/2\) by Cauchy–Schwarz. Clearing the
denominator gives an upper bound \(16K^{20}a\) using four sets.
Both cases imply (2).

## Turning intersections into matrix rank

Write \(H_1=2^{29}\), an upper bound on the number of digits in
either radix. Partition the valid interval by the first position
where a digit is below the upper endpoint, fixing all higher digits.
The interval \(0\le x<(p+1)/2\) has at most \(2H_1\) such full
radix boxes. To exclude zero one may instead first split
\(1\le x<(p+1)/2\) by the highest nonzero digit, then apply the
upper-endpoint partition only in the top portion. This gives at
most \(4H_1\) boxes. One box contains at least \(T/(8H_1)\) active
entries because exactly \(T/2\) occur in the valid half.

Fix \(r=2^{50}\) and process the unfrozen positions in the prescribed
order. At each cut call a row heavy if its support has size at least
\(\theta=T/(100rH_1^2)\). The full box starts heavy and each
singleton at the end is light, since \(\theta>1\). If every cut had
fewer than \(r\) heavy rows, discarding light children of heavy rows
would remove at most \(3rH_1\theta<T/(8H_1)\) entries in total.
So some cut has \(r\) heavy rows.

For any two of these rows, the corresponding entries in a shared
column differ in their position indices by one fixed nonzero
\(\Delta\bmod p\). By (1) fewer than \(2^{-180}T\) columns are
active in both. Since \(r2^{-180}T<\theta\), each selected row
has a column active only in that row among those selected. These
columns exhibit an invertible diagonal minor.

## Large support

For \(T>p/2^{44000}\) use the fourth moment from the
[signed determinant study](proth_divisor_signed.md).
Here are the changes for multiple sources. Put
\(\rho=T/(p-1)\) and for \(c\in\mathbf F_\ell^\times\) let
\(g_c(x)=\exp(2\pi i c y(x)/\ell)\). Its mean \(\mu_c\) over
nonzero residues is real by oddness. The nonzero phases have real
part at most \(1-8/\ell^2\), and all phases have real part at least
\(-1+2/\ell^2\) since \(\ell\) is odd. Hence
\[
                    1-|\mu_c|\ge 2\rho/\ell^2>2^{-44056}.
\]

The normalized multiplicative Fourier coefficient magnitudes of
an interval in \(H\) sum to at most \(2+\ln d\): the nonzero
frequency \(j\) has magnitude at most \(1/(2\min(j,d-j))\) by
the geometric sum. Passing to any coset in the full group preserves
this bound, since each character has \((p-1)/d\) extensions sharing
the magnitude. Thus \(g_c\) has Fourier norm at most
\(1+2L(2+\ln d)<2^{51}\).

Choose the box \(M\le x<2M\) with \(M\) the largest radix power
at most \(p/4\). Take free row digits in the given order until the
number of rows \(A\) first reaches \(2^{40000000}\). Partition the
remaining digits into two sets giving \(C,D\) columns and shifts,
with \(D\) first reaching \(2^{42000000}\). Then \(ACD=M>p/12\),
\(p/C<2^{82000008}\). If \(k\le2^{18}\) distinct rows with indices
\(a_i\) have a relation with nonzero coefficients \(c_i\), put
\[
 F(z)=\prod_{i=1}^k g_{c_i}(z+a_i)-\prod_{i=1}^k\mu_{c_i}.
\]
Include the fixed offset \(M\) in each row index. On every
column-plus-shift sum, \(F\) equals the same constant of magnitude
\(\gamma>2^{-44056}\).

For clarity, expand the fourth power of the absolute sum over
shifts and extend the column variable to the full field. At most
\(3D^2\) ordered tuples lack a singleton shift, each contributing
at most \(16p\). For the others, digit uniqueness makes all roots
from a singleton disjoint from those for other shifts. Centering
removed the all-principal coefficient, so each term has a
nonprincipal character there. The multiplicative Weil estimate
gives at most \(4k\sqrt p\) with at most \(4k\) exclusions.
Charge the actual values at exclusions separately using
\(|F|\le2\), setting \(y(0)=0\). The Fourier norm per centered
factor is at most \(2^{52k}\). It follows that
\[
 \gamma^4\le\frac{48p}{CD^2}
       +\frac{(4k\sqrt p+4k)2^{208k}+64k}{C}
       <2^{-1000000},
\]
a contradiction. Sums of \(2^{17}\) distinct rows are therefore
all different. At rank \(r'\) this requires
\[
       \ell^{r'}\ge\binom{A}{2^{17}}
             \ge 2^{(40000000-17)2^{17}},
\]
giving both rank bounds in the table.

## Replay

The checker verifies the large inequalities using integer bounds.
It also solves 20 small examples over each of the fields of orders
3 and 134217773, reconstructs all 40 segment sums and checks the
graph estimates in 16 cases. At \(p=23297\)
a length-64 segment and its reflection give diagonal minors of
sizes 13 to 14 on a binary box and 6 to 7 on a ternary box over
four digit orders. The small cases test the constructions. The
asymptotic thresholds above follow from the proofs.

    rtk proxy nice -n 19 python3 -B proth_divisor_sparse.py
