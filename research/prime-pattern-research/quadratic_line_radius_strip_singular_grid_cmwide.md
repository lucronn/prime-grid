# Can fixed binary states compute a single signed slot at all heights?

## Protocol · 2026-12-19

The [spectral pairs](quadratic_line_radius_strip_singular_grid_cmslope.md)
give infinitely many distinct slopes in a single two-variable
generating series. Test whether they rule out a fixed number
of binary states for the **actual scalar** at fixed lag,
even when the procedure sees the height and the cyclic
exponent in parallel. Treat every address with any fixed
number of low zero bits in the exponent. In particular
multiples of four are exactly the roots one modulo eight.
Do not infer an obstruction just from the number of
independent streams in a relaxed model.

Sum the outputs of a hypothetical binary linear representation
against their group monomials to capped precision. Split
the binary input into low and high digits of the height.
Allow the address length to vary with the height and account
for the resulting extra transition factors. Seek a finite
rank bound for this matrix and a conflicting lower bound
from two Vandermonde filters on the true projective traces.
Prove the bound for a square block of heights before scaling.
Check the actual rank at short power-of-two widths using
direct closed walks, with the signed output filter applied.
Check the valuation of the isolated roots against the
predicted precision and test insufficient precision and
wrong addressing as controls. Compare least-significant
and most-significant digit ordering. Price the result at
lag 22 in a range that includes the specified height.

The proposed method is uniform in group exponents and
heights. It need not apply to just the much sparser
scheduled requests, a rule reading ordinary root digits,
or a computation specialized to one height. Use tiny
local tests, no candidate generation or training.

### Follow-up on the low-zero class

At \(q=4\) the leading projected coefficient is
unconditional for odd indices \(i\) of the pairs.
At even \(i\) the next two normalized digits matter.
The eight-digit pilot found that for \(i=2,6\)
the first **two** blocks both cancel. Test whether
these indices give a zero contribution for this entire
address class at \(2K+1=1\bmod4\). Check 16 pairs
through 32 digits using the jet solver and include the
opposite length class as a control. If this fails,
identify the first nonzero block and test whether (2)
of the spectral-pair proof propagates it to all indices.

## Model and result

Fix the lag \(a\), let \(K\) grow and write
\[
 n=2K+1,\qquad h=K-a-3,\qquad e=h+1,\qquad D=2^e .
\]
Take \(Y=[5]=1+z\). At sufficiently large \(K\) the
[closed transfer](quadratic_line_radius_strip_singular_grid_cmcycle.md)
gives the answer at the signed root
\(w=5^{j/2}\bmod 2^{h+2}\) by
\[
                 b(K,j)=[Y^j]\operatorname{tr}(\mathcal A^n)
                            \pmod {Y^D+1}.
\]
Here \(j\) is even and \(0\le j<D\). The trace correction
is invisible because \(n\ge h+2\). Fix any power of two
\(q\ge2\) and require correctness only for \(q\mid j\),
equivalently \(w=1\bmod 2q\). The equivalence follows
from \(v_2(5^m-1)=2+v_2(m)\) for nonzero \(m\).

Consider fixed \(d\)-dimensional binary matrices \(M_{u,v}\)
and fixed endpoint vectors, returning the scalar
\[
        l^\top M_{K_0,j_0}\cdots M_{K_{e-1},j_{e-1}}r
\]
over the two-element field. Here the subscripts denote
individual digits, padded to the specified length. This
includes deterministic binary automata by using one state
per coordinate. Reversing the digit order, transposing
all four matrices and exchanging endpoints gives the same
model. All matrices and endpoints may depend on \(a,q\).

**No finite dimension suffices for all sufficiently large
heights**, even for this restricted scalar. The result
uses the actual slopes and both conjugate units. It also
gives a finite bound on a specified range of heights.

## The group projection with the true roots

In the \(z\)-adic limit let \(\Pi_q\) keep only group
exponents divisible by \(q\). Modulo any dyadic precision
at least \(q\), or in the compatible limit, one has
\[
      \Pi_q z^{qf+c}=z^{qf}\quad(0\le c<q).
\]
Indeed \(z^q=1+Y^q\), and the only retained monomial
of \((1+Y)^c\) is its constant. The projection is linear
over the series in \(z^q\). It can lower the order by
at most \(q-1\), with equality for any leading degree
equal to \(q-1\bmod q\). Consequently it commutes with
folding to a smaller dyadic precision still at least \(q\).

List the [eigenvalues](quadratic_line_radius_strip_singular_grid_cmslope.md)
as \(\lambda_{2i}=z^{2i+1}\gamma_i,\ \lambda_{2i+1}=
z^{2i+1}\bar\gamma_i\) and put \(s_p=2\lfloor p/2\rfloor+1\).
Fix a multiple \(T\) of \(q\) that is a power of two.
Set \(B=qT/2\), take \(k_0\) a sufficiently large multiple of
\(B\), and put \(n_0=2k_0+1\). For \(0\le x,y<T\) use
\[
 K=k_0+qx/2+B y,\qquad
 A_{xy}=\Pi_q\operatorname{tr}(\mathcal A^{2K+1})
       =\sum_{p\ge0}c_p(\lambda_p^q)^x(\lambda_p^{2B})^y,
       \qquad c_p=\Pi_q\lambda_p^{n_0}.                     \tag{1}
\]
The powers pulled through the projector are series in
\(z^q\) by Frobenius. The equality holds to every common
precision allowed by the shortest address length. For
the \(2T/q\) indices \(p<T\) with \(s_p=q-1\bmod q\)
the order of \(c_p\) is \(n_0s_p-(q-1)\).

### All pairs survive at \(q=4\)

Here \(n_0=1\bmod4\) so
\(c_p=\lambda_p^{n_0-1}\Pi_4\lambda_p\).
For an even root index \(p=2i\), factor out the multiple
of four from its order by writing
\[
 \Pi_4\lambda_{2i}
 =z^{s_{2i}-(s_{2i}\bmod4)}
       \Pi_4\!\left(z^{s_{2i}\bmod4}\gamma_i\right).
\]
The first nonzero term of the last factor is
\[
 \begin{cases}
   (1+\omega)z^8 & i=2\bmod4,\\
   \omega & \text{otherwise}.
 \end{cases}                                                \tag{2}
\]
For odd \(i\) this follows at once from the forced
order. For even \(i\), sum the blocks of four consecutive
coefficients after the shift by one. The first three
blocks use only digits zero through ten of \(\gamma_i\).
The index shift at 16 in the spectral proof makes these
digits periodic modulo 16. The following finite calculation
therefore proves (2). In the finite field encode \(1,\omega\)
as 1 and 2 and add by XOR. Solve the two lower jets through
11 digits as in the [replay](quadratic_line_radius_strip_singular_grid_cmslope.py).
For \(i=0,4,8,12\) the first block is 2. For
\(i=2,6,10,14\) the three blocks are \(0,0,3\) in
each case. Conjugation supplies the other root. The
apparent vanishing in the eight-digit pilot was temporary.

## A finite rank certificate

Let \(S\) consist of the forced indices above, or all
\(T\) indices when \(q=4\). Define
\[
 C_p=\sum_{\substack{j<T\\j\ne p}}\min(s_p,s_j),\qquad
 L=n_0(T-1)-(q-1)+(q+2B)(T^2/2-T+1).
\]
Choose a dyadic precision \(R>L\) with
\(R\le2^{k_0-a-2}\). For \(q=4\) take \(n_0>8\).
**Every lift** of the observed matrix \(A\bmod z^R\)
to series has rank at least \(|S|\) over the Laurent
series field with four coefficient elements.

To see this, for \(p\in S\) apply the row filter
and column filter whose respective coefficient lists are
\[
  U_p(X)=\prod_{j<T,\ j\ne p}(X+\lambda_j^q),
  \qquad
  V_p(X)=\prod_{j<T,\ j\ne p}(X+\lambda_j^{2B}).
\]
The diagonal entry \(p,p\) from the first \(T\) summands
of (1) has order
\[
          \ell_p=v_z(c_p)+(q+2B)C_p\le L.                     \tag{3}
\]
The valuation of a difference of two distinct eigenvalues
is the smaller slope. On equal slopes the two leading
coefficients differ, also after either Frobenius power.
The largest \(C_p\) occurs at the last slope, with
\(\sum_{j<T}s_j=T^2/2\). That final slope is \(q-1\bmod q\).
In (2) the extra delay eight at smaller slopes cannot
overtake the last. All off-diagonal entries from the
first \(T\) summands vanish.

At any omitted index \(j\ge T\), the projected coefficient
has order at least \(n_0(T+1)-(q-1)\). The row filter
\(U_p\) there costs \(q\sum_{l<T,l\ne p}s_l\ge q C_p\).
Every column filter costs at least
\(2B(T^2/2-T+1)\ge2B C_p\). Thus in row \(p\) all
omitted terms have order strictly above \(\ell_p\).
Changing the lift costs at least \(R\), since the filters
are integral. Divide each filtered row by \(z^{\ell_p}\)
and reduce at zero. The remaining diagonal has nonzero
entries, proving the claim. This rowwise argument avoids
requiring that a whole determinant fit into the cap.

## What a fixed digit procedure would imply

Sum its answers over the allowed \(j\) with weights
\(Y^j\), modulo \(z^R\). At digit \(i\) the corresponding
matrix is \(M_{K_i,0}\) below \(\log_2 q\), and
\[
             M_{K_i,0}+(1+z^{2^i})M_{K_i,1}
\]
thereafter. Choose a common cut \(m\) large enough for
all the \(K\)'s to fit in \(m\) digits and for \(2^m\ge R\).
Require \(m\le k_0-a-2\). Such a choice exists for
arbitrarily large \(k_0\) at fixed \(T,a,q\).
Above this cut the matrix is the constant
\(J=M_{0,0}+M_{0,1}\). The first \(\log_2 B\) digits
of \(K\) depend only on \(x\), and the other digits
through \(m-1\) only on \(y\), because the rows have
no carry into column digits. Hence the aggregate has
a lift of the form
\[
          l^\top P_x Q_y J^{\,k_0-a-2-m+B y}J^{qx/2}r.
\]
The two vectors \(l^\top P_x\) and \(J^{qx/2}r\)
depend only on \(x\). Contracting their \(d^2\) products
against the middle matrix gives rank at most \(d^2\).
The length-dependent padding explains the second factor
of \(d\). A common fixed length would require just \(d\).

It follows that \(d^2\ge2T/q\), and \(d^2\ge T\)
at \(q=4\). Taking \(T\) arbitrarily large proves the
uniform result. This proof does not require a distribution
assumption about marks or independent intermediate bits.

### A range containing the lag-22 request

Take \(q=4,\ T=8192,\ B=16384,\ k_0=166084608\).
All even heights through 300302334 occur, including
166096422 at \(x=5907,y=0\). Here \(L=3820175466496\)
and \(R=2^{42}\) suffices, so take \(m=42\).
A procedure valid on this range and every root one
modulo eight needs **at least 91 binary coordinates**
in the stated linear model, or at least 91 states for
a deterministic automaton by its one-hot representation.
Even this dimension is small relative to the work allowed
per answer. It is the growth over unbounded heights, and
the absence of an assumption about the internal states
of the transfer, that make the uniform obstruction stronger
than just a large explicit enumeration. The proof allows
specialization to a single height, a growing low-bit
restriction such as the actual sparse starts, or other
ways of supplying \(w\) to the algorithm. No threshold
in T4-days follows.

## Reproduction

The [replay](quadratic_line_radius_strip_singular_grid_cmwide.py)
uses direct closed walks of depth seven through length
93, folding longer addresses to 256 group positions.
The signed tree agreed on 576 slots including 208 ones.
Changing to the neighboring root class broke 238.
With \(T=4\), the two conjugates at each of the two
slopes gave orders 54 and 124 for \(q=2,\ k_0=12\),
then 92 and 196 for \(q=4,\ k_0=16\). Every filtered
off-diagonal term had strictly higher row order.
Dropping the last required digit erased the last pivots.
For opposite odd lengths three modulo four the delay
of eight moves to \(i=1\bmod4\), in all four cases
through index 15. Transposing the 992 test words
preserved the answer, while reversal alone broke 437.

In the first block pilot a translated mask stopped
before the last partial block. That dropped a term
which can change every lower digit under the inverse
substitution. Extending the mask and comparing with
direct four-digit sums corrected 29 component errors.

Independent review checked the rank proof and the
numerical cap. A separate right-kernel calculation on
the cone transfer, using binary elimination, reproduced
the first nonzero projected blocks for all 16 residues
through 11 digits at both length classes. Cost .03
M4 CPU seconds, .06 wall, peak RSS 15,613,952 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmwide.py
~~~

The initial rank run, eight-digit pilot, two extended
block checks and complete replay used .85, .04, .13,
.14 and .94 M4 CPU seconds. Total **2.10 CPU seconds**,
2.21 summed wall, peak RSS 20,201,472 bytes.
No target powers, new labels, fitted model, GPU or
cloud. A remaining question is whether the band of
roots with zero digits growing with height has a much
lower rank at the single requested group projection.
