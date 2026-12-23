# A dyadic dissection through all 2040 multiplier bits

## Question and scope · 2026-12-19

Use the actual [two- or 64-block draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.md)
and the [primitive marker](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnear.md).
Can a common low section of the two unary norm series
be evaluated at all weighted addresses before checking
the high equality? Count both signs, the gcd, repeated
slots and the cost of extracting a requested tag.
Test the particular proposal of expressing the folded
kernel as a short sum of products of separately computed
coordinate functions. A rank bound for that proposal
does not bound methods that use the final high equality
first.

Put
\[
 \begin{gathered}
 p=166094356,\quad k=p+2048,\quad P=2^p,\quad X=2^k,
 \quad U=2^{2040},\quad b_*=224U+3,\\
 b=b_*+6u,\quad 0\le u<U,\quad L=1+Pb,\quad N_b=L^2-2,\\
 M_0=2^{p-3},\qquad M=M_0U=2^{k-11}.
 \end{gathered}
\]
Here \(M\) is a norm-section width. Use \(R=2^{25}\)
and \(D=RU\) for the address generator. Block \(j\)
has length \(n_j\le R\), slot offset \(o_j\), and
independent uniform seeds \(a_j,c_j\bmod D\). Write
\[
 u_{ji}=\left\lfloor\frac{(a_j+c_j i)\bmod D}{R}\right\rfloor,
 \qquad w_{ji,s}=z^{s(o_j+i)},\qquad s=1,3 .
\]
Take the same generator in the field of \(2^{26}\)
elements throughout. There are \(n=\sum n_j\le2^{26}-1\)
occurrences. The target consists of two field elements,
52 bits in total.

## Sign-normalized unary series

For a solution of \(x^2+3y^2=N_b\), necessarily
\(x=2\bmod4\) and \(y\) is odd, by reduction modulo
eight. Hence \(x^2=4\bmod32\) and \(y^2=9\bmod32\).
Of the four sign choices exactly one has
\[
                   x=8a+2,\qquad y=16e+3,\qquad a,e\in\mathbb Z .
\]
Neither coordinate can vanish. For \(Q=x^2+3y^2\),
\[
  (Q+1)/32=1+\phi(a)+\psi(e),\quad
          \phi(a)=2a^2+a,\quad \psi(e)=24e^2+9e .           \tag{1}
\]
Both polynomials permute the residues modulo every
power of two. Each difference is the difference of
arguments times an odd number. In particular an
inverse is obtained one bit at a time.

Let \(E_b=(N_b+1)/32=2^{p-4}b+2^{2p-5}b^2\). Its
entire address and remaining high part satisfy
\[
 \begin{split}
 E_b\bmod M&=2^{p-4}(b\bmod 2U),\\
 \lfloor E_b/M\rfloor
 &=2^{p-2042}b^2+112+\left\lfloor\frac{3+6u}{2U}\right\rfloor .
 \end{split}                                                \tag{2}
\]
The last floor is zero, one or two. The low residue
determines \(u\) uniquely since \(3\) is a unit
modulo \(U\). Retaining the first line alone omits
the long zero run and the entire high square.

For an exact series calculation work over the output
field in the Laurent ring with \(Y^M=T\), using the
unique powers \(Y^r,\ 0\le r<M\), as a basis over
Laurent polynomials in \(T\). Write
\(\mathcal E(v)=Y^{v\bmod M}T^{\lfloor v/M\rfloor}\).
Then \(\mathcal E(v)\mathcal E(w)=\mathcal E(v+w)\),
including the carry or borrow. Define finite unary sums
\[
 A_d=\sum_{\substack{|8a+2|<X\\ d\mid 4a+1}}\mathcal E(\phi(a)),
 \qquad
 B_d=\sum_{\substack{|16e+3|<X\\ d\mid 16e+3}}\mathcal E(\psi(e)).
\]
The two exact outputs are
\[
 \boxed{\displaystyle
  [T^0][Y^0]\left(
   Y\sum_{\substack{1\le d<X\\d\ {\rm odd}}}\mu(d) A_d B_d
      \right)
      \left(\sum_{j,i} w_{ji,s}\mathcal E(-E_{b_*+6u_{ji}})\right),
       \qquad s=1,3 .}                                      \tag{3}
\]
Here \([Y^0]\) acts on the full product in the
specified basis. Each point contributes
\(\sum_{d\mid\gcd(x,y)}\mu(d)\), exactly one for
coprime coordinates and zero otherwise. This holds
after reduction to characteristic two, where the
signs of the Möbius values coincide. All possible
contents are odd since \(y\) is odd. Every actual
solution satisfies the strict coordinate bounds.
The [content-preserving map](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearplane.md)
allows either norm for the terminal primitive check.
Multiplicities in the address factor count slots
even when two slots have the same physical label.
The Möbius sum in (3) is a mathematical dissection.
Materializing it would already take order \(X\)
indices before evaluating the unary series.

## One low root gives all higher addresses for a fixed x

Fix an integer \(a\) in (1). Solve
\[
  \psi(e_0)=2^{p-4}-1-\phi(a)\bmod M_0,\qquad 0\le e_0<M_0 .
\]
This is the only possible low root. Set
\[
 e=e_0+M_0 t,\qquad
 h=\frac{1+\phi(a)+\psi(e_0)-2^{p-4}b_*}{M_0},
             \qquad c=48e_0+9 .
\]
The full equation, after division by \(M_0\), is
\[
            h+ct+24M_0 t^2=3u+2^{p-2} b^2 .                \tag{4}
\]
Modulo \(U\), (4) gives one affine permutation
\(t=c^{-1}(3u-h)\bmod U\). Thus all the [address
polynomials](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.md) \(F_j(w,Z)\)
can be carried to these roots by a single substitution
and shift, with both moments using the same permutation:
\[
    Z^{-h/c}\sum_j z^{so_j}F_j(z^s,Z^{3/c})\bmod (Z^U-1).
\]
Fractions in exponents denote multiplication by
\(c^{-1}\bmod U\). This carries only the low class
of \(t\). All signed lifts \(t+U m\), the primitive
condition, and the high equality in (4) still matter.

In fact \(24M_0\) is divisible by \(2^{p-2}\).
Consequently the same affine congruence extends
through the entire middle run in (2):
\[
                  ct-3u=-h\bmod 2^{p-2}.                   \tag{5}
\]
For a supplied \(x\), the two-variable affine lattice
in (5) has covolume \(2^{p-2}\). From \(|y|<X\)
and \(0\le e_0<M_0\) one has \(|t|<2^{2048}\).
Together with \(0\le u<U\) this puts every candidate
inside a ball of radius \(2^{2049}\). A Gauss-reduced
basis with Gram-Schmidt lengths \(h_1,h_2\) satisfies
\(h_1 h_2=2^{p-2}\) and \(h_2\ge\sqrt3 h_1/2\).
In particular \(h_2>2^{2050}\). Rounding the last
coefficient of an affine representative towards the
origin leaves at most one line. A tie gives no
candidate. On this line (4) has at most two solutions:
the conic \(L^2-3y^2=x^2+2\) is nonsingular and
contains no line. Use exact roots and test the box,
the equations and \(\gcd(x,y)=1\). This handles the
entire \(2^{2040}\)-element address space for that
one supplied \(x\) without expanding its signed blocks.
The [three-dimensional line test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearline.md)
needs fewer initial bits of \(x\) for the same purpose.
Neither method chooses a useful initial \(x\).

### Extracting the actual tag

For each surviving \(u\), count its occurrences in
the first \(m\) places of a block by the integer sum
\[
 \sum_{0\le i<m}
 \left(
 \left\lfloor\frac{a_j+c_j i+D-Ru}{D}\right\rfloor-
 \left\lfloor\frac{a_j+c_j i+D-R(u+1)}{D}\right\rfloor
 \right).                                                  \tag{6}
\]
Each difference is precisely the indicator for that
half-open residue interval. For a floor sum
\(F(m,a,c,d)=\sum_{i<m}\lfloor(a+ci)/d\rfloor\)
first remove the integer quotients of \(a,c\) by \(d\).
For \(0\le a,c<d,\ m>0,\ c>0\) put
\(v=\lfloor(a+c(m-1))/d\rfloor\). Counting levels gives
\[
        F(m,a,c,d)=mv-F(v,d-a+c-1,d,c).
\]
The reduced constant or empty cases are immediate.
Thus a prefix count takes \(O(\log D)\) integer
divisions by the Euclidean recurrence. For a block
with \(l\) hits, find all hit indices by monotone
binary search of the prefix counts, using
\(O((1+l\log n_j)\log D)\) divisions. Accumulate
both actual powers \(z^{s(o_j+i)}\) by field
exponentiation. This price includes duplicate slots
and permits a zero stride. The initial coordinate
search is an additional expense.

## Rank before the last high equality

There is a quantitative obstruction to a particular
way of sharing (3) over the unknown \(x\)'s. Retain
the complete \(Y\)-residue equality, the actual
physical interval \([N_{b_*},N_{b_*+6(U-1)}]\), the
residue seven modulo nine, and the exact gcd condition.
Let \(K_s(x,y;T)\) be zero outside these conditions.
More explicitly, inside the interval with \(Q=7\bmod9\)
and \(\gcd(x,y)=1\), put
\[
    K_s(x,y;T)=\sum_{j,i}w_{ji,s}
        [\,Q=N_{b_*+6u_{ji}}\bmod 32M\,]\,
                      T^{(Q-N_{b_*+6u_{ji}})/(32M)} .        \tag{7}
\]
Only matching residues contribute. Every exponent
in (7) is a multiple of nine, since the low modulus
is a power of two and every physical label is seven
modulo nine. The test therefore includes agreement
modulo \(288M=36PU\). The \(T^0\) coefficient of
the sum over all sign-normalized coordinates gives
the same outputs as (3). Specialization \(T=1\)
forgets the remaining high equality.

For **both** \(s=1,3\), with probability at least
\[
           1-6\prod_j\frac{3}{n_j}-\frac{n(n-1)}{2U},      \tag{8}
\]
the matrix in (7) has rank at least
\[
                   \frac{M}{2n}>2^{k-38}                   \tag{9}
\]
over the output field at \(T=1\), and also over
its rational function field in \(T\). The estimate
is for unconditioned independent block seeds. It
applies even when the two moments are requested
together, by projecting onto either one. The error
in (8) is below \(2^{-44}\) for block lengths
\(2^{25},2^{25}-1\), or below \(2^{-1085}\) for
64 blocks of at least 774,009 slots each at the
stated crossing. It involves no prime-density model.

### A large submatrix inside the actual norm interval

Use \(M\) rows and the following columns:
\[
  x=58+72j,\quad 0\le j<M,\qquad
  y=3\bmod16,\quad y=0\bmod3,\quad
          259X/512\le y<265X/512 .
\]
Every cross norm is seven modulo nine. Since
\(x<18X/512\), after scaling by \(512^2/X^2\)
the norms lie between \(3\cdot259^2=201243\)
and \(18^2+3\cdot265^2=210999\). The actual endpoints
on this scale are within one of \(448^2=200704\)
and \(460^2=211600\), respectively, by
\(L_{\min}=7X/8+3P+1\) and
\(L_{\max}=115X/128-3P+1\). Thus the submatrix
already lies inside the physical interval.

The corresponding \(a=7+9j\) permutes all residues
modulo \(M\). By (1) and (2), for each fixed \(y\)
and slot there is exactly one row meeting the
dyadic equality before the gcd. Every column of (7)
therefore has at most \(n\) nonzero entries.

For a fixed row the common \(M_0\)-residue selects
one \(e_0\) as above. With the condition on \(y\)
modulo three these possible columns form one
progression of step \(48M_0\). The interval length
is exactly \((U/2)48M_0\), giving **\(U/2\) columns**
in every row before the gcd. Their \(t\)'s differ
by three, and (4) modulo \(U\) sends them to distinct
addresses \(u\). This is an injection into the actual
2040-bit multiplier space.

### Surviving the exact gcd check

Every odd prime \(l\mid x\) is at least five.
It removes at most a fraction \(1/l+2/U\) of the
progression since its step is \(48M_0\). Thus the
rejected fraction in a row is at most
\[
                 B_x=\sum_{l\mid x,\ l\ {\rm odd\ prime}}1/l
                                   +2k/U .
\]
There are fewer than \(k\) distinct odd prime
divisors. Over the full row list, a given \(l\)
divides at most a fraction \(1/l+1/M\) of the
values \(58+72j\). Hence
\[
 \frac1M\sum_x B_x
 \le\sum_{j\ge2}\frac1{(2j+1)^2}
       +\frac{1+\log(72M)}M+\frac{2k}U
 \le\frac1{25}+\frac1{10}
       +\frac{1+\log(72M)}M+\frac{2k}U<\frac16 .
\]
The second bound integrates the decreasing tail
after its first term. More than \(2M/3\) rows have
\(B_x<1/2\), so for each such row at least \(U/4\)
distinct addresses have a primitive point in the
submatrix. This is an existence bound over columns
of (7). It never assumes that a point has the right
remaining high square.

### The weighted rows are present together

For each good row fix its set of primitive addresses,
of density \(\theta\ge1/4\). Within each block the
slot indicators of this fixed set are pairwise
independent by the [high-bit sampling law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.md).
The count has mean \(n_j\theta\) and variance
\(n_j\theta(1-\theta)\), so the probability of zero
is at most \(3/n_j\) by Chebyshev. Different blocks
are independent. The expected number of unvisited
good rows is at most \(M\prod_j(3/n_j)\). Markov's
inequality bounds the chance of missing at least
\(M/6\) by the first error in (8). There is no
independence assumption between rows.

The probability of any duplicate address is at
most \(n(n-1)/(2U)\), by pairwise independence.
On distinct addresses, (2) ensures a single nonzero
tag per matched entry for either moment. Thus over
\(M/2\) rows have a nonzero entry at \(T=1\).
Any basis of the columns must cover all those rows
in the union of its supports. Each column covers
at most \(n\), proving (9). A nonzero minor at
\(T=1\) is nonzero over the rational function field.
The duplicate event was charged only in this lower
bound. Equations (3) and (6) handle it exactly.

## Cost and remaining test

Any decomposition of (7) as a sum of products
\(f_m(x)g_m(y)\) over the indicated field requires
at least as many terms as the matrix rank. This
includes arbitrary independent linear changes of
the two unary bases if they are invertible. Even
one unit of work per term at (9) exceeds the
whole-year reader budget. Formula (3) packs a product
into an algebra of dimension \(M\) over the high
variable field. Its \([Y^0]\) projection is exactly
where a count of scalar products has to account for
the packed dimension. A fast transform, a
joint arithmetic rule, or taking the final high
coefficient before forming this matrix has a
different cost model. In particular the actual
marker can have empty support on a draw. The proof
does not transfer (9) to its \(T^0\) coefficient.

For a finite control, choose a smaller even \(p\)
and a short power-of-two address range. Compare
all signed coordinates in (1), the exact carries
of (3), direct gcd and the affine lift in (4)
through both terminal weights. Check (6) for
empty, repeated and wrapped addresses. Compare
the number of live rows and maximum column support
at \(T=1\) against the exact \(T^0\) matrix, including
an empty physical support. The next algorithmic
test is to impose the sparse high square in (2)
before selecting the initial coordinate residues.

This paper argument used no arithmetic jobs or
training. It gives no measured production speed
or change to the [conditional acquisition allowance](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.md)
of 19,939,617–20,604,029 T4 seconds for both moments,
including validation, retries and setup overruns.
