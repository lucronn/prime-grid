# Adaptive reflected bit products across the entire prime grid

## Protocol · 2026-12-19

Go beyond the [small per-candidate summaries](prime_selector_correction.md)
by testing a bit that can have full real matrix rank.
On a frozen [dyadic grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md), write each
label after removing its fixed low bits as a moving
word with two pieces, the lower \(l=83048426\) bits
and the next \(l+1\) bits. For any chosen slot take
two prefixes from the low ends of these pieces, of
equal length \(d+1\). Reflect one and count positions
with two ones. Observe the parity of that count.
Also test the next binary digit of their Hamming
distance. Both operations need only a scan and bit
counts. Their masks may cover tens of millions of
coordinates on each side.

Allow adaptive choices of slots and of \(d\), subject
to distinct lengths along the path and
\(l-2^{24}\le d<l\). There is room for one measurement
on **every slot**. Allow adaptive anchor remainders
of combined lcm through \(2^{8000000}\) on the same
path. Try to bound the true prime probability for
six proposals on each individual transcript. Charge
all carries in the shifted labels. Seek a ceiling
below .00016 even with the modular queries and
mixed measurement types. The prime-researcher and
the main session independently proposed the same
largest-antidiagonal orthogonality test.

Exhaust small affine grids using three or more
reflections and two odd wheels. For each nonempty
subset test the sign matrix of the parity product
for exact row orthogonality on each fixed carry
vector after extending to the whole rectangle. Test
the second-distance sign by expanding it into two
separable pieces. Compare all outputs with literal
bit reversal and a direct digit loop. Challenge
the distinct-length premise with two different
shifts at the same length and test unconditioned
carry changes. Check Fourier estimates against
actual small transcript counts and modular queries.
Use synthetic arithmetic with no learning or
production prime labels.

## What the predictor sees

Fix the grid, the coins and all external training data
independently of a fresh uniform anchor
\(a=x+2^l y,\ x<2^l,\ y<2^{l+1}\). Take nonnegative
integer coordinates and \(n=2l+1=166096853\).
For \(S=2^{166096404-2046}\), the [physical labels](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
are \(N_e=c+S(C_e+Wa)\), \(0\le c<S\), with
\(W<2^{1590}\) odd and all \(C_e\) public.
Define the low and high words of the shifted part by
\[
 X_e=(Wx+C_e)\bmod2^l,\qquad
 Y_e=(Wy+K_e(x))\bmod2^{l+1},\qquad
 K_e(x)=\lfloor(Wx+C_e)/2^l\rfloor .
\]
The query uses the low \(d+1\) bits of each of
these words. With \([v]_i\) the bit at position
\(i\) from the low end, set
\[
 T_{d,e}=\sum_{i=0}^{d}[X_e]_i[Y_e]_{d-i},\qquad
 D_{d,e}=\sum_{i=0}^{d}([X_e]_i\mathbin{\rm XOR}[Y_e]_{d-i}).
\]
Ask for \(T_{d,e}\bmod2\) or
\(\lfloor D_{d,e}/2\rfloor\bmod2\). One may change
slot, length and measurement type after every
answer. On each path use each length at most
once. For example \(d=l-1-I(e)\), with the public
24-bit tag \(I(e)\), allows querying every slot.
The same slot can be queried repeatedly at different
lengths. Remainders of \(a\) with total path lcm
\(Q\le2^J\) may be interleaved, also determining
all label remainders at each requested modulus.

The bounds below hold **on every attainable transcript**
of these queries on the all-failure path. Stop at the
first success or take up to six choices, with only
binary proof feedback. The first successful choice
must be present on the all-failure list. No independence
of prime labels or hypothesis about prime density
is used.

| \(J\) | Measurements | Sieve exponent \(z\) | Probability any of six is prime below |
| ---: | --- | ---: | ---: |
| 0 | Product parity | 8,100,000 | .000013462 |
| 0 | Either type | 5,800,000 | .000018801 |
| 8,000,000 | Product parity | 4,100,000 | .000065450 |
| 8,000,000 | Either type | 1,800,000 | .000149081 |

### One leading reflected product

Take the product of the signs \((-1)^{T_{d,e}}\)
over any nonempty subset of the queries on a fixed
path. Freeze the vector of \(K_e\)'s for the moment
and extend the resulting expression to the whole
rectangle in \(x,y\), even outside the interval
where that vector is correct. Let \(d_*\) be the
largest included index and put \(b=d_*+1\). The
extended sign depends only on \(x,y\bmod2^b\).

For odd \(W\), bit \(i\) of \(Wx+C\) is bit \(i\)
of \(x\) XOR a function of the lower bits. Compare
two distinct \(b\)-bit rows \(x,x'\) at their first
differing bit \(i\), starting from the low end.
In the difference of the two exponents modulo
two, all lower row indices cancel. In the unique
term with \(d=d_*\), row index \(i\) leaves
\([y]_{d_*-i}\) plus a function of lower bits.
Higher row indices and smaller \(d\)'s see only
lower column bits. Averaging over this single
column bit proves exact orthogonality of the
two sign rows. This argument also proves the
result for arbitrary shifts of the two words.
An independent prime-researcher obtained the
same leading-term proof.

Thus on \(2^b\) inputs per side the sign matrix
has singular values \(2^{b/2}\). On the full
rectangle repeat the rows and columns. For any
complex functions \(F(x),G(y)\) the correlation
of the extended sign with \(F(x)G(y)\) under
uniform probability is bounded by
\[
                   2^{-b/2}\|F\|_2\|G\|_2 .                \tag{1}
\]
Here the norms are root mean squares. Each
\(K_e(x)\) is monotone with at most \(W\) jumps.
Their joint vector takes at most
\(1+2^{24}W<2^{1615}\) values. Restrict \(F\)
to the intervals of constancy, apply (1), and
sum by Cauchy–Schwarz. This costs less than
\(2^{808}\) and retains the true carries.
The conclusion is uniform over choices made
on the fixed path.

### The second digit of distance

Let \(A,B\) be the popcounts of the chosen low
prefixes. The exact identity \(D=A+B-2T\) gives
\[
 (-1)^{\lfloor D/2\rfloor}
   =(-1)^T(-1)^{\lfloor A/2\rfloor}
           (-1)^{\lfloor B/2\rfloor}(-1)^{(A\bmod2)(B\bmod2)}.
\]
Within each carry interval the middle two factors
are separate functions of \(x\) and \(y\). If a
subset includes \(j\) measurements of this second
type, refine the row partition by the \(j\)
parities of \(A\). The last factors are now
functions of the column alone. Summing (1) over
the refined partition costs at most \(2^{808+j/2}\)
instead of \(2^{808}\). The same reasoning covers
additional private sign multipliers on either
side which are fixed functions of that side and
the carry vector. No separate values of the
popcounts are given to the predictor by this
argument.

### Conditioning on the complete answers

Write \(t\le2^{24}\) for the number of binary
measurements. On a fixed path all query choices
are fixed. Their answers impose \(t\) sign tests
and \(a=c'\bmod Q\). Expanding the \(t\) indicator
functions costs a factor \(2^{-t}\) and a sum over
subsets. In each nonempty term expand the congruence
as an average of \(Q\) additive characters. Any
additional frequency in \(a\) is also a product
phase on \(x,y\), so there is no loss for this
average in (1). Since \(b\ge l-2^{24}+1\),
the absolute contribution of the nonempty terms,
relative to \(2^{-t}/Q\), is bounded by
\[
 B=2^{J+808-(l-2^{24}+1)/2}
   \begin{cases}
       2^t &\text{product queries only},\\
       (1+\sqrt2)^t &\text{both types allowed}.
   \end{cases}                                               \tag{2}
\]
The second expression sums the extra factors by
the binomial theorem. Repeated moduli and any
overlap with the wheel are allowed. The expansion
conditions on the actual answer path, so it also
accounts for adaptive query choices without a
union bound over possible paths.

For the empty term the congruence alone has
relative mass \(1\pm Q/2^n\). At a frequency
\(m h/q\), where \(m=SW,\ (q,mQ)=1,\ (h,q)=1,\ q>1\),
the sum over the progression has modulus at most
\(q\), by canceling complete periods. The conditional
Fourier coefficient of the anchor is therefore at
most
\[
       \frac{B+Qq/2^n}{1-B-Q/2^n}.                         \tag{3}
\]
In particular the transcript probability cannot
become anomalously small under these restrictions.
For \(Q=1\) the same estimates hold with the
empty residue condition.

### From the frequency bound to actual prime incidence

Use the [Ramanujan square](selector_sieve.md)
on all squarefree \(d\le Z=2^z\) coprime to \(mQ\),
with \(G=\sum_d1/\varphi(d)\). The majorant is
one at every prime label and nonnegative. Its
constant is \(1/G\). At modulus \(1<q\le Z^2\)
the coefficient per primitive frequency has
absolute value at most \(3^{\omega(q)}/(G\varphi(q))\).
Consequently its total absolute nonconstant
coefficient mass times \(G\) is at most
\[
 \sum_{\substack{q\le Z^2\\q\ {\rm squarefree}}}
           3^{\omega(q)}
 \le\sum_{uvw\le Z^2}1
 \le Z^2(1+2z\log 2)^2 <2^{2z+48}.
\]
This counts ordered allocations of the distinct
prime divisors among three factors. A selected
slot adds only a phase to (3). Using
\(1+\sqrt2<2^{159/125}\), the [rational check](prime_reflection.py)
verifies in each row that \(B<2^{-2z-48-120}\)
and \(Q Z^2/2^n\) satisfies the same inequality.
Thus each slot has conditional prime probability
at most \((1+2^{-110})/G\).

When \(J=0\) use \(1/G\le12.59690/(z\log 2)\)
by the harmonic sum and the wheel. When
\(J=8000000\), the inverse product through \(2^{24}\)
is [below 30](quadratic_line_radius_strip_square_budget.md).
There are at most \(J/24\) larger prime divisors
of \(Q\), so the full excluded product costs at
most \(30\exp(J/(24\cdot2^{24}))<31\).
This gives the table by a union bound. The
conclusion holds even with free feature extraction,
training, selection and verification. In particular
it does not establish the time for actually issuing
all these observations.

## Reproduction and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_reflection.py
~~~

The [controls](prime_reflection.py) used \(l=5,6\)
with \(W=3,15\), respectively, offsets
\(3+Wj,\ j=0,7,43\), and lengths \(l,l-1,l-2\).
All 30,720 direct digit pairs agreed with
reversal, AND and population counts. The 43
carry patterns gave 301 orthogonal blocks.
Ignoring the change of carries lost orthogonality
in 13 of 14 checks. All 252 transformed products
met the fixed-frequency estimate and 288 exact
transcript sums agreed with Fourier inversion
to absolute error below \(10^{-12}\). These
included moduli 1, 3 and 4 and both measurement
types. The replay took .19 M4 CPU seconds and
.20 wall seconds with 37,240,832 bytes peak RSS.

For a counterexample to arbitrary repetition,
take length \(l\) twice and increase the second
offset by \(W2^{2l-1}\). The low word is unchanged
and the highest bit of the queried high prefix
toggles. The product of the signs depends only
on the lowest low bit. It has rank one on both
test grids. These artificial offsets exhibit
a defect in the unrestricted proof. Whether a
large family of equal lengths on the actual
rounded grid has enough cancellation requires
a different argument.
