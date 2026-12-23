# Summing all binary upper requests against the actual first row

At the prize exponent, **33,503 cached states** suffice to combine
all upper binary choices with the unrestricted first row of the
[section recurrence](proth_diffusion_sections.md). This takes 1.1954
CPU seconds for every transformed index from 1 through 201,326,591.
There are 97,854 surviving paths, 20,514 nonempty indices and 14,504
indices with odd multiplicity. The contribution at multiplier 29
is zero. This restriction misses all three matched prime controls.
[Replay](proth_diffusion_binary_cut.py)

## Reduction to two disjoint integers

Let the candidate be \(1+h2^e\). Set \(b=e-3,\ m=b-1,\ H\ge h\).
Choose \(E\) the first power of two strictly greater than \(H\),
and \(B=\lceil(b+\log_2 E)/2\rceil\). We use \(1\le u\le H\)
as transformed index. The request starts at the section row
\(T_B(E2^{b-B},u2^{b-B})\). At \(j=2,\ldots,B\) allow only
\(r_j=0,1\). Both pass the binary condition there. Keep the
**entire** row at \(j=1\). Put
\[
 x=\sum_{j=2}^B r_j2^{j-2},\qquad
 C(x)=\sum_{j=2}^B r_j4^{j-2}.
\]
These upper choices give the first-row request at
\[
 n=E2^m-2x,\qquad p=u2^m-4C(x)+x.
\]
Every upper subtraction is nonnegative, so \(p\ge0\) suffices to
retain all intermediate heights. In the column index \(E2^m\)
exceeds \(2x\), ensuring each preceding column remains positive.

The first step of the homogeneous recurrence yields
\[
 R_1(X,t)=\left(\sum_{a\ge0}t^{4^a}\right)\frac X{1+X+tX^2}.
\]
Indeed the even \(X\) terms of \(X^2/(1+X)\) give \(X/(1+X)\)
after halving, and then \(X\mapsto X/(1+tX^2)\).
For \(\sigma=4^a,\ y=p-\sigma\), the Fibonacci coefficient at
\(X^nt^y\) in the rational factor is
\(\binom{n-1-y}{y}\). For \(0\le2y<n\), Lucas' theorem says this
is odd exactly when \(y\,\&\,(n-1-2y)=0\).
Write \(z=y+2x\). Equivalently, the exact conditions are
\[
 \boxed{y=u2^m+x-\sigma-4C(x)\ge0,\qquad y\,\&\,z=0.}             \tag{1}
\]
In fact \(z<E2^m\) since \(C(x)\ge x\). When \(2y<n\) the word
\(n-1-2y\) is the complement of \(y+z\) within this power of
two. Requiring every set bit of \(y\) to be present in \(y+z\)
is equivalent to no carries, since the first carry would erase
such a bit. Conversely disjoint \(y,z\) imply
\(y+z<E2^m\), proving \(2y<n\).

We may allow arbitrary \(x\ge0\). The function \(4C(x)-3x\)
increases strictly, since incrementing \(x\) increases \(C\)
by at least one. At \(x=2^{B-1}\) it already exceeds \(H2^m\)
for the dimensions used here, forcing \(z<0\).
At \(x=0\), (1) requires \(u2^m=\sigma\). Otherwise
\(\sigma\) must equal the least set bit of \(x\), which must be
an even power of two. Indeed \(y\) must be divisible by twice
this bit or else its lowest bit would also appear in \(z\).
Both \(4C(x)\) and \(u2^m\) are divisible by twice this bit.

## Halving the exponent with a signed state

For parameters \(m,a,b'\) count \(x>0\) with least set bit
\(\sigma=4^j\), requiring
\[
 Y=a2^m+x-\sigma-4C(x),\quad Z=b'2^m+3x-\sigma-4C(x),\qquad
 Z\ge0,\quad Y\,\&\,Z=0.
\]
Return separate counts for \(Y\ge0\) and \(Y<0\). A negative
operand is read in two's complement with infinitely many leading
ones. Initially \(a=b'=u\), and the desired count uses \(Y\ge0\).
For small \(m\) use direct enumeration.

Take \(n=\lfloor m/2\rfloor-1,\ M=2^{2n+2},\
 \lambda=2^{m\bmod2}\), and split \(x=X2^n+r,\ 0\le r<2^n\).
Then
\[
 \begin{aligned}
 Y&=(\lambda a-C(X))M+Y_0,&
 Y_0&=X2^n+r-\sigma-4C(r),\\
 Z&=(\lambda b'-C(X))M+Z_0,&
 Z_0&=3X2^n+3r-\sigma-4C(r).
 \end{aligned}
\]

The implemented split checks \(3\sqrt{3\lambda b'}<2^{n+1}\)
with an integer upper bound. By induction on
the top bit, \(x^2\le3C(x)\). For the induction write \(x=L+s\)
with \(L\) the leading power of two and \(0\le s<L\).
Then \(L^2+2Ls+s^2\le3L^2+3C(s)\).
From \(Z\ge0\) and \(x\ge5\) we have
\(x^2\le3b'2^m/2\), so \(3x<M\). Smaller \(x\) satisfy the same
last bound directly. Also \(4C(r)<M/3\). Thus both residuals
lie strictly between \(-M/3\) and \(M\). If \(Z_0<0\), then
\(Y_0\le Z_0<0\) and both residues modulo \(M\) have their top bit
set. Hence **\(Z_0\ge0\)** is forced. It follows that
\(C(X)\le\lambda b'\). The choice \(X=0\) would give
\(Z_0\le -r-\sigma<0\) since \(r=x>0\).

For each remaining \(X>0\), obtain both signs at once.

* For \(r>0\), the residual condition is exactly the smaller state
  \((n,X,3X)\) evaluated on \(r\), since its least bit is that of
  \(x\). No extra upper bound on \(r\) is needed. From
  \(4C(r)\le3X2^n+3r\) and \(X\le\lfloor\sqrt{3\lambda b'}\rfloor\),
  the checked bound \(3(X+1)<2^{n+1}\) in the replay excludes
  \(r\ge2^n\). Indeed \(4C(r)-3r\) is increasing and at \(2^n\)
  is \(4^{n+1}-3\cdot2^n\).
* For \(r=0\), let \(s\) be the least bit of \(X\).
  Add one nonnegative case if \(2^n s\) is a power of four
  and \((X-s)\,\&\,(3X-s)=0\).

For each sign \(\epsilon=[Y_0<0]\), test the high pair
\[
            (\lambda a-C(X)-\epsilon,\ \lambda b'-C(X))
\]
for disjointness. Its first component gives the resulting sign.
This is exact because \(Z_0\) has no set bits above the low word
and the negative \(Y_0\) contributes one borrow.

### All transformed outputs together

At the top \(a=b'=u\), put \(A=\lambda u-C(X)\).
For \(\epsilon=0\), disjointness requires \(A=0\).
For \(\epsilon=1\), obtaining nonnegative \(Y\) requires \(A>0\)
and \((A-1)\,\&\,A=0\). Thus \(A\) is a power of two.
Iterate over upper words once and add their counts to the
corresponding indices \(u\). At the archive size \(C(2^{15})\)
exceeds \(2H\), so fewer than 32,768 upper words are required.
Each subsequent state halves the exponent up to rounding and a
unit shift. The possible words shrink to at most
\(\sqrt{18X}\) when the parent upper word was \(X\).
This avoids forming any integer at prize precision.

## Checks and limitations

An independent enumeration used the original Fibonacci criterion
without the least-bit restriction, signed states or disjoint pair
transformation. All 205 transformed counts agreed for
\(13\le m\le17,\ 1\le u\le41\). At the target the digest of
the sorted indices with odd multiplicity, each encoded as four
little-endian bytes, is
`d0d54945dca5397cb73f2db637a78ef94b73fb019c5b4c3c151e8345d894e590`.

The [earlier all-binary calculation](proth_eta_paths.md) has
support only on powers of two before substitution. Here the
first digit is unrestricted, and at \(u=11,12,14,18,26\) there
are three hits apiece. Substitution \(t=\Delta(q)\) through
\(q^{3071}\) gives 343 marked labels among the first 1,024
and 31 among the 76 eligible ones there. These are partial XORs.
No rejection or primality conclusion follows. At \(h=29\)
the only contributing powers of \(\Delta\) are \(u=5,21,29\).
All three have zero paths at the target. At the matched exponents
27, 93, 1175 and 1191 the partial output at 29 also vanishes.
The [verified raw bits](proth_diffusion_scalar.md) are respectively
one, one, one and zero. The remaining paths with at least one
nonbinary upper digit are necessary even for these prime controls.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_binary_cut.py
~~~

On one low-priority Apple M4 thread, the full replay took 3.8914
internal CPU seconds, 8.57 seconds elapsed and 115,556,352 bytes
peak resident memory. The time for the transformed row includes
cold recurrence caches with the small spread table precomputed.
GPU and Colab use was zero.
