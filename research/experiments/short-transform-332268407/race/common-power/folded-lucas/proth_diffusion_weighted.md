# When the weighted gap counts stop changing

Weight the [two continued-fraction paths](proth_diffusion_transport.md)
by all the middle entries that a digit skips. The parity of the
number of gaps of **exactly one** in this expansion is a necessary
test for primality. Counting gaps up to sign modulo a power of two
gives a finite table. There is a threshold after which this whole
table is independent of the exponent.

For the candidate \(1+29\cdot2^{332192807}\), the threshold covers
the lowest **30 bits** of the gap. The proof covers 268,435,456
classes at that width. I calculated all 512 classes for the low
11 bits in 0.431 CPU seconds. A previously published prime and a
known composite have identical tables through 22 bits.
[Computation](proth_diffusion_weighted.py) ·
[Separate checks of the arithmetic](proth_diffusion_pullback.py)

## Definition and scope

Take \(d>0\) even with nonsquare odd part, \(L=d4^r,\ n=4L+1\).
This includes the nonsquare \(d=4+6t\) in the current progression.
If the odd part were square, odd valuation at two would give
\(d=2\bmod3\), and even valuation would make \(d\) square.

For \(M=2^w,\ w\ge3,\ Q=M/4\), take any binary function \(f\) on
the odd classes modulo \(M\) up to sign. Work over \(\mathbf F_2\).
Define the sum
\[
 H_{d,r}(f)=
 \sum_{\substack{a,b,c>0,\ ac+b^2=L\\a\ {\rm odd},\ c\ {\rm even}}}
 f(a-c).
\]
The full table has \(Q\) entries, one for each indicator \(f\).
The **stabilization formula** is
\[
 \boxed{\displaystyle
 H_{d,r}(f)=
 \sum_{t>0,\ t^2<d}\ \sum_{a\mid d-t^2,\ a\ {\rm odd}} f(a)
 +\sum_{s=1}^{Q/2-1}\ \sum_{\substack{t>0\ {\rm odd}\\t^2<d4^s}}
     \sum_{a\mid d4^s-t^2} f(a),\quad r\ge Q/2 .} \tag{1}
\]
The transfer below computes the right side without looping over
the exponentially large ranges of \(t\).

The parity here counts **all** positive representations at gap one.
Indeed \(x=a+c,\ y=2b\) satisfy \(x^2+y^2=4L+(a-c)^2\).
At gap one every positive odd-first representation occurs once
since \(d\) is nonsquare. Thus a prime requires odd parity. For
squarefree inputs this gives the exact prime bit by Gaussian
factorization. Repeated factors can give false passes. At
\(385025=5^2\cdot15401\) the replay finds three points, two
primitive. The [primitive test](proth_diffusion_cycles.md)
checks \(\gcd(x,y)=1\) separately.

### Computing the weight from the two paths at d = 58

At a reduced state \((A,B)\) of digit
\(k=\lfloor(\sqrt L+B)/A\rfloor\), insert the middle entries
\(B-jA,\ 1\le j<k\), with other lead \((L-(B-jA)^2)/A\).
Include the reduced transitions on each half as before. At the two
reflection endpoints keep only positive inserted middles. At
interior states take both signs by absolute value and skip zero.
Keep opposite-parity leads, in either order since \(f\) is even.

In fact \(A\ge\sqrt L\) forces \(k=1\). For smaller \(A\), the
inserted middles are precisely the signed representatives in
\((A-\sqrt L,\sqrt L-A)\) of the residue class of \(B\bmod A\).
The other lead is then larger than \(A\). Each unreduced pair with
smaller lead \(A\) arises this way, by taking the unique congruent
\(B\in(\sqrt L-A,\sqrt L)\). A gap of one already meets the
reduction inequalities since \(a+c<2\sqrt L\) for \(b>0\).
All opposite-parity triples have primitive forms since no odd
prime square divides \(58\cdot4^r\). Reflection reverses the
inserted list and negates it. This proves the weighting rule
using the [two periods and four fixed states](proth_diffusion_half.md).

## A transfer that halves the series index

Use formal \(q\)-series over the binary field. Write \(U\) for
selection of even coefficients with their exponents halved. Set
\(X=z+z^{-1},\ Y=v+v^{-1}\), and \(P_a(X)=z^a+z^{-a}\).
Write
\[
 \Theta_z=\sum_{b\in\mathbb Z} z^b q^{b^2}=O_z+B_z,
 \qquad E_z=O_z/\Theta_z,\qquad A_z=E_z+E_z^2,
\]
where \(O_z\) has odd \(b\) and \(B_z\) has even \(b\). The
logarithmic \(q\)-derivative of the Jacobi triple product gives
\[
 E_z=\sum_{a>0,\ c>0\ {\rm odd}} P_a(X) q^{ac},
 \qquad A_z=\sum_{a,c>0\ {\rm odd}} P_a(X) q^{ac}.
\]
The first sum allows every positive \(a\). Its terms with even
\(a\) are exactly the square of that series. Write \(A_i,O_i\)
for coefficients of \(X^i\) in the two series \(A_z,O_z\). Their
indices \(i\) are odd and positive. In particular
\(A_1=O_1=\Delta=\sum_{t>0\ {\rm odd}}q^{t^2}\), by divisor pairing.

The transfer identity is
\[
 U(A_z A_v)=(A_{zv}+A_{z/v})(1+E_{z^2}+E_{v^2}). \tag{2}
\]
To check it put \(p=zv,\ l=z/v\). Half-sums and half-differences
of two odd coordinates give
\(U(O_zO_v)=O_p B_l+B_p O_l\).
Two coordinates of equal parity give
\(\Theta_z^2\Theta_v^2=B_pB_l+O_pO_l\).
Now \(A_z=O_z B_z/\Theta_z^2\) and \(U(B_z)=\Theta_z^2\).
Multiply the two preceding identities. Their product is
\((A_p+A_l)\Theta_p^2\Theta_l^2\). Divide by
\(\Theta_{z^2}\Theta_{v^2}\) and use the equal-parity identity
again, this time at \(p,l\). This gives (2).

### The finite array calculation

Let \(F_N(z,v)=[q^N] A_z A_v\). For even \(N\), selection at
\(q^N\) on the right of (2) keeps just the odd parts of the
two \(E\)'s multiplied by the odd \(A\)'s. Thus \(F_{2N}=T F_N\),
where \(T\) sums four substitutions
\[
 (z,v)\mapsto(zv,z^2),\ (z/v,z^2),\ (zv,v^2),\ (z/v,v^2).
\]
On a product \(P_a(X)P_b(Y)\) the four output index pairs are
\[
 (a,a+2b),\ (a,a-2b),\ (a+2b,a),\ (a-2b,a).
\]
Use sign classes modulo \(M\) in both coordinates. This is
well-defined because the two choices of sign occur together.
Summing across the second coordinate takes the coefficient of
\(Y\), as every odd \(P_b\) has linear coefficient one. This
projects \(F_N\) to the divisor sum with an odd positive square.
Initialize using the odd splits of \(d\) and the divisor lists
of both summands. Project after every two applications of \(T\)
to accumulate (1). The separate first sum includes the even
positive squares too.

The implementation uses two preimages per directed entry. Index
a class by \(i\) for its representative \(2i+1\). For row \(i\)
and target \(k\), take \(c=|i-k|\) for opposite parities and
\(c=i+k+1\) otherwise. Set \(j=(c-1)/2\). XOR the old entries
\((i,j),(i,Q-1-j)\) and add the transpose of the resulting array.
The replay compares this with direct expansion of all four pairs.

## Proof that the corrections vanish

Two bounds suffice, one on the number of halvings and one on
how gap weights mix the two coordinates.

### Weight of a binary series

For a monomial in the \(A_i\), split each exponent into binary
digits and charge \(i+1+2s\) for a factor \(A_i^{2^s}\). Add the
charges. Carrying equal factors into a square can only lower or
preserve the charge. Work with positive-weight monomials.

Every application of \(U\) lowers this weight by at least two,
or kills the term. For squared factors the charge drops by two.
An odd number of unsquared factors gives only odd \(q\) powers.
Pair the unsquared factors otherwise. Products of even series
can be halved factor by factor. To check one pair, the two arguments
\(Z_+,Z_-\) of \(A\) in (2) satisfy
\[
 Z_++Z_-=XY,\qquad Z_+Z_-=X^2+Y^2 .
\]
Thus \(Z_+^k+Z_-^k\) has minimum total degree at least \(k+1\)
for odd \(k\), by the two-term power-sum recursion. The \(A_k\)
costs \(k+1\). Since \(E_z=\sum_{s\ge0} A_z^{2^s}\), a term of
\(E_{z^2}\) has degree \(2^{s+1}i\) and charge
\(i+1+2s\le2^{s+1}i\). The same bound holds for \(v\). This
limits the output weight of \(U(A_i A_j)\) to \(i+j\), as required.

For \(O_k\) the weight is at most \(4k-2\) and there are at most
\(k\) binary factors in each monomial. To prove both bounds together use
\[
 O_z=A_z\Theta_z^2/B_z,\qquad
 B_z=1+\sum_{h\ge1,\ l\ {\rm odd}>0}X^{2^h l}O_l^{4^h}.
\]
In the latter display the coefficient at \(2^h l\) costs at most
\(4l-2+4hl\le4\cdot2^h l\) by induction. In \(\Theta_z^2\)
the analogous terms have degree \(2^{h+1}l\) and cost at most
\(4l-2+(4h+2)l\le4\cdot2^{h+1}l\), also allowing \(h=0\).
Both bounds with cost at most four times degree persist under
multiplication and geometric inversion of \(B_z\). The final
\(A_i\) costs \(i+1\le4i-2\). The factor-count bound follows
from the same expansion since each factor takes positive degree.

### Pulling a weight back to odd divisors and square roots

The odd sign classes modulo \(M\) correspond bijectively to
\(x=(a^2-1)/8\bmod Q\). The two odd roots congruent up to sign
modulo \(M\) describe the same class. Equivalently the residues
of odd squares modulo \(2M\) are exactly the classes \(1\bmod8\).

Use the binary functions \(\binom xi\bmod2\), \(0\le i<Q\).
By Lucas' theorem they are the squarefree monomials in the bits
of \(x\), of degree \(i\) when bit \(h\) has weight \(2^h\).
The functions \([X^{2i+1}]P_a(X)\) are a triangular alternative
basis with the same degree and leading coefficient one. Indeed
the Dickson polynomial recurrence gives, modulo two,
\[
 [X^{2i+1}]P_a(X)=\frac a{2i+1}\binom{(a-1)/2+i}{2i}
 \equiv \frac{2^i}{(2i)!}\prod_{h=0}^{i-1}
       \left(x-\frac{h(h+1)}2\right).
\]
The last polynomial is integer-valued over the 2-adic integers
by density of the allowed \(x\) and integrality of the binomial
on them. Its binomial expansion therefore has integral 2-adic
coefficients by successive differences. The leading coefficient
in that basis is \(2^i i!/(2i)!\), an odd unit. Identical statements
hold for \(t\) and \(y=(t^2-1)/8\). Products of these two bases
are precisely the weights from \(A_{2i+1}O_{2k+1}\) when the
series exponent is \(ac'+t^2\) with \(a,c',t\) odd and positive.

For \(b=2^j t,\ 1\le j<r\), take \(c=4^j c'\), so
\(ac'+t^2=d4^{r-j}\). Put \(u=4^{j-1}\). Since \(g=a-c\)
satisfies \(g\equiv a+4^j t^2/a\bmod M\) once \(M\mid L\), we have
\[
 F=\frac{g^2-1}{8}\equiv
 x+u(1+8y)+2u^2(1+8y)^2(1+8x)^{-1}\pmod Q. \tag{3}
\]
Writing \(f\) in the square coordinate, the correction
\(f(F)+f(x)\) has degree at most \(Q-1-u\) with weights
\(2^h\) on bit \(h\) of \(x\) and \(4\cdot2^h\) on bit \(h\)
of \(y\). A negative bound means the correction vanishes.

For details, expand the inverse as a finite geometric sum modulo
\(Q\). Each correction term of (3) becomes a sum of \(2^l m\)
with \(m\) a Boolean monomial of weight at most \(2^l-u\).
The constant \(u\) has zero weight. For \(8uy\), the cost of
bit \(h\) is \(4\cdot2^h\le8u\cdot2^h-u\). In the last term
each nonconstant bit from \(8y\) or \(8x\) costs at most its
coefficient, with each such coefficient at least eight. Their
sum of costs is bounded by the product of those coefficients.
The prefactor \(2u^2\) then leaves slack at least \(u\).
Write negative coefficients in binary modulo \(Q\), which
preserves the bounds. In \((1+Z)^F\bmod(2,Z^Q)\) each
summand \(2^l m\) gives the factor \(1+mZ^{2^l}\).
Subtracting \((1+Z)^x\) requires selecting at least one correction.
Thus coefficient \(h\) costs at most \(h-u\). This proves the claim
and handles carries. Changing to the triangular bases above preserves
the bound \(i+4k\le Q-1-u\).

### Combining the two bounds

For \(r\ge Q/2\) we have \(4^r\equiv0\bmod M\) for \(w\ge4\).
At \(w=3,\ r=1\), the factor \(d\) still gives \(M\mid L\).
The contribution from \(b=2^r t\) is the first sum of (1) whenever
\(M\mid 4^r\). The \(w=3,\ r=1\) boundary is treated below.

Let \(v=\nu_2(d)\ge1\) and \(d_0=d/2^v\). On layer \(j<r\)
the correction is a combination of \(A_{2i+1}O_{2k+1}\) of
weight at most \(2i+8k+4\le2Q+2-2u\).
After \(2(r-j)+v\) halvings, at most \(2+4j-2u-2v\) remains.
This is nonpositive for \(j\ge2\). For \(j=1\) the only possible
remaining term is \(A_1=\Delta\), whose coefficient at \(d_0\)
is zero since \(d_0\) is nonsquare.

We may therefore replace the gap by just \(a\) in every layer.
The sum depending only on \(a\) uses \(A_{2i+1}\Delta\),
\(i<Q\), of weight at most \(2Q+2\). For \(s=r-j\ge Q/2\)
the \(2s+v\) halvings kill every such term. This proves (1).

For \(w=3,\ r=1\) the boundary term can change class only if
\(t\) is odd. Subtracting four interchanges both sign classes.
The number of interchanges modulo two is the number of positive
odd pairs \(t,l\) with \(t^2+l^2=d\), by divisor pairing at
\(d-t^2\). Swapping the pair has no fixed point since \(d=2t^2\)
is excluded. This completes the small boundary case.

## Cost and collisions

For \(r=166096402\), (1) applies through \(w=30\) since
\(2^{27}\le r<2^{28}\). This is a statement about the whole table,
including every binary combination of its entries. The new algorithm
uses \(Q\) transfers of \(Q^2\) byte entries in the dense
implementation. At \(w=30\) one array would use \(2^{56}\) bytes.
At \(w=31\) the theorem no longer guarantees stabilization. This
gives no implication of a useful signal there.

At \(r=45\) and \(r=1359129\) the earlier
[endpoint collision](proth_diffusion_transport.md) also has identical
weighted tables through \(w=8\). The low bit of the width-eight table
is zero at both, even though the first input is prime. The second
has \(n\bmod3527^2=9120822=2586\cdot3527\), hence no sum of two
squares since \(3527=3\bmod4\) occurs exactly once.

For a larger example, PrimeGrid lists the 474,050-digit prime
\(29\cdot2^{1574753}+1\), corresponding to \(r=787375\). Its entire
width-22 table, the table of that composite and the prize-size table
coincide by (1), since each \(r\ge524288\). This comparison uses the
published primality result. All 1,048,576 matching bits together
cannot determine the exact gap-one parity throughout the progression.
[PrimeGrid PPS](https://www.primegrid.com/primes/primes.php?project=PPS&search=%4029%2A)

| Width | Classes | Odd counts | Table or SHA-256 | CPU seconds |
|---:|---:|---:|---|---:|
| 6 | 16 | 6 | 6505 | 0.00014 |
| 7 | 32 | 16 | 8d522fb4 | 0.00028 |
| 8 | 64 | 30 | 26cbe0e10a55fcd0 | 0.00111 |
| 9 | 128 | 70 | b5cf500b01bf5db83b711d61da5f0f7d | 0.00684 |
| 10 | 256 | 122 | ccd744c66dc08d641019e19b1e696eefe939a83d070a26df900154740fa3aabf | 0.05126 |
| 11 | 512 | 250 | be5ca311eb033e962269d75e68657cfe46bfcc18314d995b61e8a7fa0c908aee | 0.43135 |

Bit \(i\) is the parity for gaps \(\pm(2i+1)\). The first four
outputs are hexadecimal integers. The two hashes use the low byte
first. The result concerns the expanded walk with both paths combined.
Keeping only reduced triples, checking the coordinate gcd inside
the sum, using signed counts beyond parity or reading other features
changes the calculation.

## Can more bits be kept cheaply?

For the single class \(g=\pm1\bmod M\), the table of (3) as a
function of the independent coordinates \(x,y\) has binary matrix
rank exactly \(\max(1,Q/(8u))\). In fact the right side equals
\(x+A+2A^2/(1+8x)\) with \(A=u(1+8y)\). For fixed \(A\)
the difference between two outputs is the difference of their
\(x\)'s times an odd unit. For fixed \(x\) the difference of two
outputs is the difference of their \(A\)'s times an odd unit.
Each column is consequently a single one, at a different row
for each distinct \(A\bmod Q\). This proves the rank. At
\(w=31,\ j=1\) the lookup itself takes at least 67,108,864
products of separate binary functions of \(x\) and \(y\) if expanded
as an XOR of such products.

Even at the actual exponent, all these pairs of residues can occur
on **unmarked reduced edges**. Here is a construction at \(d=58\)
for even \(r\ge6(w+j)+32\), covering \(w+j\le27682728\) at prize
size. Put \(P=2^{w+j},\ J=2^r,\ V=2^{r/2-2},\ Z=\sqrt{PV}\).
Then \(V\ge2^{14}P^3,\ J=16V^2\). Take \(f_0=1\) or 29 and put
\[
 s=\sqrt{58}/f_0,\quad u_0=V+z,\quad
 a=f_0u_0^2-58/f_0,\qquad
 k=\lceil J/(u_0+s)\rceil,\quad b=J f_0 u_0-ka .
\]
For odd \(z\), the two choices of \(f_0\) give \(a=7,3\bmod8\).
Every odd sign class has a representative of one of these types.
Choose such a representative modulo \(P\). The required
\(u_0^2=(a+58/f_0)/f_0\bmod P\) is 1 modulo eight and hence
has an odd root. This fixes \(z=z_0\bmod P,\ 0<z_0<P\).

To obtain \(b=2^j t\bmod P\), choose \(k=-2^j t/a\bmod P\).
The exact formula
\[
 k=16V-16z+\left\lceil H(z)-16s\right\rceil,
 \qquad H(z)=\frac{16(z+s)^2}{V+z+s}
\]
shows that the ceiling must have residue
\(16z_0-2^j t/a\bmod P\). On the progression through \(Z\) we
have \(H(z_0)<1\), while the final value is at least \(2P\)
because the last \(z\ge Z-P\ge Z/2\) and the denominator is
at most \(2V\). Each increment is below one half by
\(P H'(z)\le32P(Z+P)/V<1/2\).
Choose the first crossing of a matching integer among the next
\(P\) values of the ceiling after the starting value.
Then \(\delta=k-J/(u_0+s)>1/2\) and \(\delta<1\).
We get \(b=\sqrt L-\delta a\), so the state is reduced as
\(0<a<2J<\sqrt L\). The congruence \(b^2=L\bmod a\) follows
from the definition of \(a\). Finally
\((L-b^2)/a=\delta(2\sqrt L-\delta a)>\sqrt L-a/2\),
so the gap exceeds \(4J\). This construction proves the pointwise
rank obstruction on actual input states. A method exploiting
cancellation in the total sum need not form this lookup.

## Checks and replay

The weighted path and direct divisor implementations matched on
719,352 contributing triples over eleven scales at \(d=58\), including
the two cancelling marks at \(r=5\). The transfer matched direct
divisor enumeration in 96 cases at eight discriminants and widths
3–6, starting at the claimed threshold. Each of those runs checked
the array update against the four signed index pairs. Folding every
computed width through 11 to the preceding width also agreed.

A separate replay checked 87,376 words of binomial-basis coefficients
in the change of variables, tested the rank at widths 3–9 and
layers 1–4, and constructed 23,808 false edges at the boundary
\(r=6(w+j)+32\). The five \((w,j)\) pairs were
\((4,1),(5,1),(5,2),(5,3),(7,1)\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_diffusion_weighted.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_pullback.py
~~~

One low-priority Apple M4 thread used 1.046 CPU seconds inside the
first script, 1.32 s elapsed and 60,882,944 bytes peak RSS. The
second used 0.266 CPU seconds, 0.48 s elapsed and 35,258,368 bytes
peak RSS. Both used zero GPU and Colab time.
