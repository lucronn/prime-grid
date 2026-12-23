# Short bases for the divisor-family gcd

Independent draws of 83,310,391 bits suffice to detect a prime in
the [divisor family](proth_divisor_count.md). Taking 44 bases gives
the exact product of the target primes with failure probability
below \(2^{-86}\). Taking every prime base through
\(2^{36\,222\,000}\) gives the product deterministically.

The first approach uses shorter individual bases than the
[progression test](proth_divisor_gcd.md) and more random bits in
total. Both versions here still need a gcd on implicitly specified
powers. The initial argument \(A\) alone has more than
\(2^{332192984}\) bits in expanded form. These bounds give no
practical speedup so far. [Replay](proth_divisor_group.py)

## Signal and local obstructions

Take \(m=332192808,\ B=2^m\) and let \(W\) be the product of the
first 27 primes congruent to 1 modulo 6. For each \(w\mid W\) put
\[
 N=Bw,\qquad e=m+178=332192986,\qquad
 A=\frac{3^{N/2}+1}{2},\qquad
 D=\prod_{\substack{h\mid w\\1+Bh\ {\rm prime}}}(1+Bh).
\]
Here \(A\) is odd and \(\log_2 A<N<2^e\).
Set \(s=\lceil e/4\rceil+262144=83310391,\ X=2^s\).
Draw \(a_1,\ldots,a_{44}\) independently and uniformly from
\([1,X]\) by adding one to each independent \(s\)-bit draw. This
costs 3,665,657,204 random bits, about 458.2 decimal MB. Compute
\[
 G=\gcd(A,a_1^N-1,\ldots,a_{44}^N-1).
\]

Each target prime \(p=1+Bh\) is \(17\bmod24\), so 3 is a quadratic
nonresidue modulo \(p\). As \(w/h\) is odd, \(3^{N/2}=-1\bmod p\).
Fermat's theorem and \(a_i<p\) give \(D\mid G\) for every draw.
Hence \(G>1\) is a one-sided test for the presence of a target prime.

Conversely, for any prime \(q\mid A\) the order of 3 modulo \(q\)
divides \(N\) and has 2-part exactly \(B\). Write
\[
 d=\gcd((q-1)/B,w),\qquad j=(q-1)/(Bd),\qquad
 H_Q=\{x\bmod Q:x^N=1\bmod Q\}.
\]
The group \(H_q\) has size \(Bd\) and index \(j\). Index one
characterizes the targets. Every other index is at least six.
Indeed \((3/q)=(-1)^j\) since the order of 3 divides \(Bd\) and
has full 2-part there. By reciprocity \(q\equiv1\bmod4\) gives
\((3/q)=(q/3)\). As \(B,d\equiv1\bmod3\), odd \(j\) requires
\(j\equiv1\bmod6\), and even \(j\) requires \(j\equiv0\bmod6\).

For a nontarget prime use the bad modulus \(Q=q\). For a target
prime \(p\) use \(Q=p^2\) to control excess multiplicity. The
units modulo \(p^2\) are cyclic, and \(p\nmid N\) since \(p>277\).
Thus \(|H_{p^2}|=p-1\). There are fewer than \(2^e\) bad moduli,
one for each distinct prime divisor of \(A\). With
\(\rho_Q=|H_Q\cap[1,X]|/X\), the chance that all draws lie in
\(H_Q\) is \(\rho_Q^{44}\). It suffices to bound the sum of these
probabilities.

## A divisor estimate

Let \(\tau_k(n)\) count ordered factorizations of \(n\) into \(k\)
positive integers. Then \(\tau_k(n)^2\le\tau_{k^2}(n)\).
For each prime exponent, two ordered splits give row and column
margins of a \(k\times k\) nonnegative integer matrix. Fill the
matrix greedily, assigning the smaller remaining margin at each
entry. Row and column sums recover the two splits. Summing over
the first \(\ell-1\) factors in \(\tau_\ell\) gives
\(\sum_{n\le T}\tau_\ell(n)\le T(1+\ln T)^{\ell-1}\). Thus
\[
 \sum_{n\le T}\tau_k(n)^2\le T(1+\ln T)^{k^2-1}.
\]
We use \(1+5\ln X<2^{29}\) throughout.

## Prime moduli up to \(2^{e+1024}\)

For every nonprincipal character \(\chi\bmod q\), extended by
zero at multiples of \(q\), a short Burgess averaging argument
gives
\[
 \left|\sum_{a=1}^X\chi(a)\right|/X<2^{-62}.
\]
Take \(r=512,\ V=\lceil q^{1/(2r)}\rceil\) and
\(U=\lfloor X/(2^{64}V)\rfloor\). Then
\(XU\le X^2<q,\ V\le2q^{1/1024}\) and
\(U\ge X/(2^{66}q^{1/1024})\).
Average the sums shifted by \(uv\) over
\(1\le u\le U,\ 1\le v\le V\). The normalized endpoint error
is at most \(2UV/X\le2^{-63}\).

For \(y\bmod q\) let \(c_y\) count the pairs \(a,u\) with
\(1\le a\le X,\ 1\le u\le U,\ a/u=y\bmod q\), and put
\(T_y=\sum_{v=1}^V\chi(y+v)\).
Multiplicativity bounds the absolute normalized shifted average
by \(\sum_y c_y|T_y|/(XUV)\). Here \(\sum c_y=XU\) and
\(\sum c_y^2\le XU\,2^{87}\), since each collision gives an
integer equality \(au'=a'u\) by \(XU<q\). Apply the divisor
estimate with \(k=2\) and \(T=XU\).

The complete character moment satisfies
\[
 \sum_y |T_y|^{2r}
 \le r^{2r}V^r q+2r V^{2r}\sqrt q
 \le 2^{9217}V^{2r}\sqrt q .
\]
In the expansion, tuples with no singleton use at most \(r\)
distinct shifts, giving at most \(V^r r^{2r}\) tuples. For every
other tuple, replace conjugate factors by the character raised
to its order minus one. The resulting polynomial has a root whose
multiplicity is coprime to the character order, and at most \(2r\)
distinct roots. The standard multiplicative Weil bound gives
\(2r\sqrt q\) for its complete sum. Finally \(V^r\ge\sqrt q\).

By Hölder,
\[
 \left(\sum_y c_y|T_y|\right)^{2r}
 \le (XU)^{2r-2}\sum_y c_y^2\sum_y|T_y|^{2r}.
\]
After division by \((XUV)^{2r}\) the bound is
\[
 2^{87+9217+66} q^{1/2+1/1024}/X^2
 <2^{-180\cdot1024}.
\]
Taking the \(1024\)th root and adding the endpoint error proves
the character estimate.

Orthogonality of the \(j\) characters trivial on \(H_q\) gives
\(\rho_q\le1/j+2^{-62}\). For \(j\le2^{50}\) this is at most
\((1+2^{-12})/j\). Since \((1+2^{-12})^{44}<1.02\) and the pair
\(d,j\) determines \(q\), summing over \(d\mid W,\ j\ge6\)
bounds this contribution by
\[
 1.02\cdot 2^{27}\frac{1+6/43}{6^{44}}.
\]
For \(j>2^{50}\), use \(\rho_q<2^{-49}\). At most \(2^{1202}\)
integers \(q\equiv1\bmod B\) lie in this range of moduli, giving
a contribution at most \(2^{1202-49\cdot44}\).

## Larger primes and target squares

All \((\rho_Q X)^5\) ordered fifth products of short roots
occupy at most \(|H_Q|(1+X^5/Q)\) integer values since the
products belong to \(H_Q\) modulo \(Q\). Cauchy–Schwarz and the
divisor estimate with \(k=5,\ T=X^5\) imply
\[
 \rho_Q^{10}\le 2^{24\cdot29}
 \left(\frac{|H_Q|}{X^5}+\frac{|H_Q|}{Q}\right).
\]
Use \(\rho_Q^{44}\le\rho_Q^{40}\) and
\((a+b)^4\le8(a^4+b^4)\). All groups have size at most \(N<2^e\).
For every target square, \(|H_Q|/Q<1/p<2^{-m}\). For every
remaining prime, \(|H_Q|/Q<1/j\) with \(j>2^{1024}\). Using
\(\sum_{j>2^{1024}}j^{-4}\le2^{-3072}/3\), the total for
these two types of moduli is at most
\[
 2^{2787}\left(2^{e+4(e-5s)}+2^{27-4m}+2^{27-3072}\right)
 <2^{-256}.
\]
Adding the three contributions gives a bound with base-two
logarithm about \(-86.5213\). A union bound over 28 adaptive
[selection queries](proth_divisor_count.md) using fresh draws
gives a failure probability below \(2^{-81}\).

## Deterministic prime bases

Put \(Y=2^{36\,222\,000}\). Every bad subgroup has
\(\rho_Q\le1/6+2^{-62}\), by the character estimate for small
primes and the \(2^{-256}\) bound on the sum of 44th powers for
the other moduli. If every prime through \(Y\) lay in such a
subgroup, so would all integers through \(X\) with prime factors
at most \(Y\). The fraction of these smooth integers is at least
\[
 1-\sum_{Y<p\le X}\frac1p
 \ \ge\ 1-\ln(\ln X/\ln Y)-4/\ln Y
 \ >\ 0.16699\ >\ 1/6+2^{-62}.
\]
This contradiction gives \(\gcd(A,\{p^N-1:p\le Y\text{ prime}\})=D\).

For the prime harmonic estimate let \(\Lambda\) denote the
von Mangoldt function, \(L(z)=\sum_{n\le z}\Lambda(n)/n\)
and \(\psi(z)=\sum_{n\le z}\Lambda(n)\). For integers \(z\),
expand \(\ln(z!)=\sum_{n\le z}\Lambda(n)\lfloor z/n\rfloor\)
to obtain
\[
 \ln(z!)/z\le L(z)\le\ln(z!)/z+\psi(z)/z.
\]
The prime-power valuations of the central binomial coefficient
give
\(\psi(2^k)-\psi(2^{k-1})\le\ln\binom{2^k}{2^{k-1}}\le2^k\ln2\).
Summing and rounding up to the next power of two yields
\(\psi(z)<4z\ln2<3z\).
Using \(\lfloor t\rfloor\) in the upper bound and
\(\ln(Y!)\ge Y\ln Y-Y\) gives \(L(t)-L(Y)\le\ln(t/Y)+4\)
for real \(t\ge Y\). Partial summation against the decreasing
function \(1/\ln t\) gives the claimed upper bound after including
all prime powers. The replay checks the numerical margin using
\(s/36222000<2.3,\ \ln2.3<0.833,\ \ln2>1/2\).

## Small replays

The checker propagated exact gcd frequencies over all length-44
strings of independent bases in \([1,2^{m-1}]\). For
\((m,w)=(4,1),(4,7),(4,13),(6,13),(6,91),(8,7)\) the target
products were \(17,1921,17,1,449,257\). Every gcd was a multiple
of the target. Using all prime bases in each toy interval gave
the target exactly. The full-size error bounds use the larger
parameters above.

At \(q=1249,\ N=208\) the index is exactly six, with eight of
the 208 roots through 32. The replay checked subgroup sizes
and fifth products at 193, 1249, 4993, \(17^2\) and \(113^2\),
and checked the averaging inequalities using quadratic characters
at 97, 193 and 521 with \(r=2,3\). The full-size calculations
checked the bounds only.
