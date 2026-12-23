# Summing the signed paths and counting the square tests that survive

The [alternating coefficient](proth_diffusion_alternating.md) has a signed
path expansion. The two signs sum separately to simple divisor counts.
This eliminates all interior terms before evaluating either count.
The two boundaries give exactly the two orientations of the original
square test. At 8,192 coefficients the divisor method took 0.00501 CPU
seconds for the separate signs and levels, compared with 1.91199 for
the path expansion including substitution. Direct pentagonal generation
of their combined row took 0.000037 seconds.

At prize size, even after removing duplicate arguments and allowing
square tests to arbitrary precision at every prime through 210 million
and all the [aligned primes](proth_diffusion_pascalaligned.md), either
[opening query](proth_diffusion_pascal.md) has more than
\(2^{154494706}\) distinct locally admissible square arguments.
This lower bound counts terms in the explicit expansion. A way to
compute their XOR directly could bypass it.

[Replay](proth_diffusion_pascalpaths.py) · [Local bound and proof](proth_diffusion_pascallocal.md)

## A signed expansion with a second variable

Work over the binary field. For an eventually zero sequence of signed
integers \(v_j\), require
\[
 a_j=v_j+2v_{j+1}\ge0,\qquad a_j\subseteq 2v_j+1,
 \qquad c_j=(2^{j+1}+(-1)^j)/3.
\]
The subset condition tests the set bits of \(a_j\) against the entire
two-adic expansion on the right. Define
\[
 n=\sum_{j\ge0}4^j v_j=\sum_{j\ge0}2^j c_j a_j,\qquad
 D(x,u)=\sum_{\rm paths}x^n u^{v_0}=\sum_{v\in\mathbb Z} f_v(x)u^v.
\]
The equality follows from \(c_0=1,\ c_j+c_{j-1}=2^j\).
Also \(v_0=\sum_j(-2)^j a_j\), giving \(|v_0|\le n\) and finite
coefficients. At \(v_j=0\) the digit is even and contained in one,
so the tail is zero. If \(d=\nu_2(v_j)>0\), the digit is divisible
by \(2^{d+1}\), forcing \(\nu_2(v_{j+1})=d-1\). In particular
\(\nu_2(n)=\nu_2(v_0)\) for nonempty paths.

Write \(C(w)=1+wC(w)^2\). The transfer is
\[
 D(x,u)=C(xu)\ D\big(x^4,(xu)^{-2}C(xu)^{-4}\big).                 \tag{1}
\]
Indeed the first digit with child \(v_1=t\) contributes the
coefficient of degree \(a_0\) in \(C(w)^{1-4t}\). To see this,
substitute \(w=s/(1+s)^2\), so \(C=1+s\). Logarithmic constant
terms are preserved since every nonzero integer power of this
\(w\) has degrees of just one finite two-adic valuation. Thus
\([w^a]C(w)^p=[s^a](1+s)^{2a+p}\) even for negative \(p\).
Binary expansion gives precisely the submask test. Use
\(v_0=a_0-2t\) and \(n=v_0+4n_{\rm tail}\) to get (1).

## The exact series that records the entry state

Put \(d(q)=\Delta(q)=\sum_{n>0,\ n\ {\rm odd}}q^{n^2}\) and define
\[
 \Theta(Q,w)=\sum_{i\in\mathbb Z}Q^{i^2}w^i,\qquad
 X(Q,w)=\sum_{i\in\mathbb Z}\frac{wQ^{2i}}{(1+wQ^{2i})^2},
 \qquad y=\frac{X(q^2,qz)}{d(q)} .
\]
Then \(y=z+O(q^2)\) and
\[
 \boxed{D(d(q),1/y)=P(q,z)=
       \sum_{\substack{b\in\mathbb Z\\b\ne1\bmod3}}
                     q^{(2b^2-b)/3} z^b.}                        \tag{2}
\]
In particular \(X(q^2,q)=d(q)\) by odd divisor parity.
At \(z=1\) the two classes \(b=3j,3j+2\) give Euler's pentagonal
series \(E(q)\). Thus \(\sum_v f_v(x)=E(Q(x))\) for the
compositional inverse \(Q\) of \(\Delta\).

Here are the needed theta identities. For \(0<\operatorname{ord}w<
\operatorname{ord}Q\), write
\[
 L=X(Q^2,w),\quad R=X(Q^2,Q^2/w),\quad
 T=\Theta(Q^2,w)^2,\quad B=\Theta(Q,w)+T .
\]
Splitting the periods gives \(X(Q,w)=L+R\). We have
\[
                       LB=d(Q)T,\qquad RT=d(Q)B.
\]
For the first identity \(B\) is the odd part of \(\Theta\), and
the signed odd Laurent coefficient of \(L\) at \(j\) is
\(1/(1+Q^{4j})\). Hence the coefficient of \(w^{2a}\) in \(LB\)
divided by \(Q^{4a^2}\) equals
\(\sum_{j\ {\rm odd}}Q^{j^2-4aj}/(1+Q^{4j})\).
At \(a=0\) pair opposite indices to get \(d(Q)\).
The difference from \(a-1\) is zero by pairing \(j\) with \(4a-j\).
Substituting \(Q^2/w\) for \(w\) interchanges \(T,B\) up to their
common factor \(w/Q\), proving the second identity. It follows
that \(LR=d(Q)^2\) and \((L+R)/L=(\Theta(Q,w)/T)^2\).
Also \(X(Q,w)X(Q,Q/w)=d(Q)\) by replacing \(Q\) with its square
root in the product identity. These identities extend to order-zero
\(w\) by taking coefficients rational in \(w\) before expansion.

Set \(Q=q^2,\ w=qz\). In (1) take \(x=d(q)\), \(u=1/y\).
Then \(xu=d(Q)/(L+R)\), and \(C(xu)=1+d(Q)/L=\Theta(Q,w)/T\)
by its equation and constant term. The child argument is \(L/R\),
which is \(1/y\) at \(q'=q^4,\ z'=q^2/z^2\) since
\(X((q')^2,q'z')=R^2\).

For the right side of (2) set
\[
 H(Q,w)=\sum_{3\nmid i} Q^{(i^2-1)/3}w^{i+1}.
\]
We have \(P(q,z)=H(q^2,qz)\) and
\[
 H(Q,w)\Theta(Q^2,w)^2=\Theta(Q,w)H(Q^2,Q^2/w)^2.
\]
Both sides count \(Q^{(a^2+3b^2-1)/3}w^{a+b+1}\) with \(3\nmid a\).
On the left \(b\) is even. On the right \(a=-(2i+3)\) is odd.
Their XOR retains exactly equal parities. The map
\((a,b)\mapsto((a+3b)/2,(a-b)/2)\) preserves both exponents,
equal parity and the restriction at three. Its fixed points
would have \(a=3b\). This proves the same transfer as in (1).
At each step the ratio \(\operatorname{ord}w/\operatorname{ord}Q\)
goes from \(s\) to \(1-s/2\), staying between \(1/2\) and \(3/4\).
The child tends coefficientwise to one on both sides as the order of
\(Q\) quadruples. For the path side use \(|v_0|\le n\), which bounds
the order of a nonconstant term below by \(n\operatorname{ord}(Q)/4\).
This proves (2).

## Two divisor counts

The Laurent powers in \(y\) are all odd. The reciprocal is the same
series at \(1/z\) by the complementary product above. Every exponent
of \(y^k\) for \(k\ne0\) thus has valuation \(\nu_2(k)\). This gives
\[
 f_v(d(q))=\operatorname{CT}_z P(q,z)y^v .
\]
To sum over the negative states expand \(K=1/(1+y)\) at infinity in
\(z\), so \(K=\sum_{j\ge1}y^{-j}\). This is legitimate coefficientwise
in \(q\) since the largest \(z\)-degree in \([q^s]y^{-j}\) is at
most \(s-j\), by the signed odd Lambert expansion. In this expansion
\[
 K=\sum_{n>0}\frac{z^{-n}+q^{2n}z^n}{1+q^{2n}} .
\]
Indeed \(K+K^2=1/(y+1/y)=d(q)/X(q,qz)=X(q,1/z)\). The
displayed sum satisfies the same equation by removing the even
indices, and the two constant terms in \(q\) agree.

For \(b,c>0\) require \(c\) odd and exactly one of \(b,c\) divisible
by three. The two sums are
\[
 \boxed{\begin{aligned}
 \sum_{v\ge0} f_v(d(q)) &=1+\sum_{c>2b} q^{bc/3},\\
 \sum_{v<0} f_v(d(q)) &=\sum_{c=2b-1\ {\rm or}\ c>2b+1}q^{bc/3}.
 \end{aligned}}                                                   \tag{3}
\]
For the second line take the constant term of \(PK\). Positive
frequencies \(b\) give \(c=2b-1+6j,\ j\ge0\). Frequencies \(-b\)
give \(c=2b+1+6j,\ j\ge1\). Adding \(P(q,1)\) toggles the two
edges and the constant. To keep only \(\nu_2(v)=k\) project \(P\)
onto \(\nu_2(b)=k\) **before** applying \(K\). This follows from
the Laurent support of \(y^{-v}\) and also removes the empty path.
The replay generates both regions in \(O(n\log n)\) integer loop
iterations through degree \(n\) by bounding \(c\le3n/b\).

## Where the cancellation stops

Multiply (3) by the [even-coordinate series](proth_eta.md)
\(\sum_{u>0,3\nmid u}q^{2(u^2-1)/3}=E(q^3)^6/E(q)^2\)
over the binary field. At the index \((h4^r-2)/3\), \(h=2+3t\),
we need \(bc+2u^2=h4^r\). Thus \(b=2a\). The common terms
\(c>4a+1\) cancel. What remains is precisely
\[
 u^2+a(4a+\epsilon)=h2^{2r-1},\qquad
 (8a+\epsilon)^2+16u^2=1+h2^{2r+3},
 \qquad a,u>0,\quad \epsilon=\pm1 .
\]
The empty path adds the case \(a=0,\ h=2w^2,\ u=2^r w\).
At either boundary the conditions at three follow from the equation
modulo three and \(4a+\epsilon\not\equiv a\bmod3\).
Every positive odd coordinate has one of these orientations since
its square is one modulo sixteen. With \(\ell=\nu_2(u)<r\) we have
\(\nu_2(v_0)=\nu_2(b)=1+2\ell\) in the projected sums.
At prize size a nonempty term cannot have \(2^r\mid u\) because
then \(4^r\mid b\) and \(bc\ge4^r(2\cdot4^r-1)>h4^r\).

## Checks

All 12,720 individual signed coefficients at precision 80 agreed
with the independent Laurent extraction. The full sign and valuation
tables agreed at all three precisions below. On 232 smaller grid
positions the two counts matched both direct divisor enumeration
by level and the combined direct square count. At 70 positions
both signs were odd and canceled. The raw bit was odd at 91.

| Precision | Entry states | Nonzero rows | Path CPU | Including substitution | Divisor CPU | Combined Euler CPU |
|---:|---:|---:|---:|---:|---:|---:|
| 2,048 | 1,971 | 13 | 0.03745 | 0.08005 | 0.00105 | 0.000019 |
| 4,096 | 3,985 | 15 | 0.19017 | 0.51026 | 0.00242 | 0.000029 |
| 8,192 | 8,024 | 15 | 0.68291 | 1.91199 | 0.00501 | 0.000037 |

These are individual timings in seconds. The last column produces
only the combined series. The [boundary count](proth_diffusion_pascallocal.md)
explains the remaining work at prize size and gives the replay command.
