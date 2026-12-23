# Predicting affine parity by smoothing the norm count

On **21,767** reduced windows a radial approximation gave **11,053**
correct parities. Always answering even gave **10,928**. Ranking the
screened positions by closeness to one representation selected **6,798**
prime labels, compared with **6,798.178** expected from uniform picks.
The windows overlap. These counts describe exhaustive reduced populations.

At prize size, use the [124 independent windows](grid_order_new_theta36_stride.md)
of width 320,000. Give a predictor the entire screen through \(2^{24}\)
and the radial measurements specified below, with arbitrary joint
processing. On a single query chosen from these observations, its
probability of correctly predicting raw parity exceeds that of always
answering even by **at most \(2^{-1024}\)**. This includes queries pooling
many windows. With 14 individual guesses the probability of finding a
prime is **below 0.004433%**. A 50% chance requires at least **157,909**
guesses under this access model.

The parity statement concerns a query chosen before receiving actual
parity answers. In particular, an exact odd answer changes the information
available for subsequent bisections. The bounds concern fresh starts
and permit any fixed eligible q from the original 512-bit schedule.
[Numerical replay](grid_order_new_theta36_smooth.py)

## A computable approximation

On \(n=13\bmod24\) the [raw bit](grid_order_new_theta36_line.md#which-coefficient-to-read)
is the parity of the number of positive solutions of \(x^2+3y^2=n\).
Each has \(x=\pm1\bmod6,\ y=2\bmod4\), and conversely these residue
conditions give the required class. There are four signed solutions
per positive one. In the plane \((x,\sqrt3 y)\), each of the two
translated lattices has area \(24\sqrt3\) per point. The disk area
per unit of squared radius is \(\pi\). Multiplying by 24 for the spacing
of labels and dividing by four gives mean count \(\pi/(2\sqrt3)\).

Poisson summation adds one radial wave per nonzero dual frequency.
Indeed the Fourier transform of the measure on a circle of radius
\(\sqrt n\), normalized to mass one, is \(J_0(2\pi\sqrt n\,|\xi|)\)
by angular integration. The dual vectors are
\((u/6,v/(4\sqrt3))\). Averaging the translation phases over the
two x residues gives the sign and cosine below. This expansion
describes the radial measure when integrated against smooth test
functions. For prediction use the finite weighted sum
\[
 F(n)=\frac{\pi}{2\sqrt3}
 \left(1+\sum_{0<k\le512}
   (1-k/513)(-1)^v\cos(\pi u/3)
   J_0(\pi\sqrt{kn}/6)\right),
 \qquad k=4u^2+3v^2,\quad (u,v)\in\mathbb Z^2.
\]
The sum runs over integer pairs. Grouping equal k leaves 98 nonzero
shells. Round each score to the nearest \(2^{-20}\), sum over the
raw window and take the nearest integer modulo two. For ranking,
choose the first survivor minimizing \(|F(n)-1|\) after rounding.
Every prime label has exactly one positive representation.

For the reduced population use \(X=2^{27}, S=24q, K=\lceil X/S\rceil\)
and all starts \(K\le A<2K\) at stride one. Position \(0\le i<16\)
has label \(1+12q+S(A+i)\). Screen through 19 for ranking. Direct
enumeration over \(y=2\bmod4\) supplies the true parity and FLINT
tests primality. The replay uses the system Bessel function, checks
each shell at the first label against Arb and reevaluates scores
near a rounding boundary with interval arithmetic.

| q | Starts | Even correct | Radial correct | Prime picks | Uniform expectation |
|---:|---:|---:|---:|---:|---:|
| 757 | 7,388 | 3,832 | 3,780 | 2,360 | 2,314.617 |
| 769 | 7,273 | 3,558 | 3,710 | 2,187 | 2,280.114 |
| 787 | 7,106 | 3,538 | 3,563 | 2,251 | 2,203.447 |

For \(t\ge1\), \(|J_0(t)|\le3/\sqrt t\). In the integral of
\(\exp(it\cos x)\) on \([0,\pi]\) divided by \(\pi\), remove both
end pieces of length \(\delta=t^{-1/2}\). Integration by parts bounds
the remaining integral before division by \(4/(t\sin\delta)\).
Use \(\sin\delta\ge2\delta/\pi\). The smallest nonzero frequency
in F is \(\pi\sqrt3/6>9/16\). Hence even \(2^{83048199}\) individual
dual vectors at weights of absolute value at most one move F from
its mean by less than \(4\cdot2^{83048199}X^{-1/4}\) at the full
\(X=2^{332192810}\). Nearest-integer rounding gives one everywhere.

## Exact signs of rescaled waves

Set \(N=332192810,\ W=9699690,\ S=4Wq,\ K=\lceil 2^N/S\rceil\),
\(Y=2^{24}\), and \(P=\prod_{19<p\le Y}p\) over primes. Given q
the starts are independent uniform integers in \([K,2K)\). The
labels \(n_i=1+2Wq+S(A+iB)\) use any fixed allowed power-of-two
stride B, including one. They satisfy \(X<n_i<3X\).

Supply every \(A\bmod P\). Fix these residues, all independent coins,
and a family of measurements. At each label allow up to
\(M=2^{1000000}\) exact signs, including ties, of functions
\[
 f(u)=b_0+\sum_{j=1}^m b_j J_0(c_j u),\qquad
 u=\sqrt{n_i},\quad m\le M,\quad 0<c_j\le M.
\]
The real coefficients and frequencies may depend on the label
position, q, the strides and the entire residue vector. Quantized
scores can be read by including their thresholds. Decisions may use
all signs jointly, including those on other windows. This models
arbitrary processing of these observations. Reading extra digits
of the hidden starts or exact unquantized score values would give
additional information.

To count changes, merge duplicate frequencies and omit zero coefficients.
On a radius interval of length at most \(1/(M+1)\), each nonzero f
has at most \(2m\) distinct zeros. Write
\[
 L_c f=f''+u^{-1}f'+c^2 f.
\]
Its kernel contains \(J_0(cu)\). There is a positive solution h on
this short interval. In fact \(g=\sqrt u\,h\) solves
\(g''+(c^2+1/(4u^2))g=0\). Start g at one with zero derivative at
the left end. Comparing to the cosine of frequency \(M+1\), the
Wronskian \(g'\cos-g\cos'\) has nonnegative derivative until the
first zero of g. Thus g stays at least as large as this positive
cosine. The identity
\[
 u h L_c f=(u h^2(f/h)')'
\]
and Rolle's theorem lose at most two zeros while eliminating one
frequency. If the constant term is present, it survives all
eliminations. Otherwise stop at one frequency, for which \(f/h\)
is constant or strictly monotone by the same identity. This proves
the zero bound. An identically zero measurement gives a fixed tie.

The radius interval requires at most
\(2^{N/2+2}M\) such pieces. Each zero gives at most two sign changes
on the discrete starts, including the possibility of exact equality.
Summing over measurements and fewer than \(2^{19}\) labels in one
window gives at most \(2^{N/2+3000000+27}\) consecutive cells for
that start, inside its fixed residue class. Conditional on the
residues the starts remain independent, and refining by these local
cells keeps the conditional law a product.

## Prime and mark probabilities within a cell

The [line bounds](grid_order_new_theta36_line.md#numerical-bounds)
give \(K>2^{221243920}\), and the prime bit lengths in P sum to
24,678,239. The probability any window has a cell shorter than
\(2^H,\ H=27000000\), is at most
\[
 \frac{128\cdot 2^{N/2+3000000+27}P\,2^H}{K}<2^{-469000}.
\]
This counts cells for one start with all other residues fixed, then
uses a union bound. On every long cell, each position ranges through
consecutive terms of a progression of step \(T=SP\). Upward rounding
of the product over primes through Y, with a factor \(1+2^{-492}\)
for q, gives \(T/\varphi(T)<29.629416\). A nonreduced progression
contains no prime since \(T<X\). On any reduced progression, apply
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) to an
interval of length equal to its population times its step. The
prime probability is at most \(2(T/\varphi(T))/(H\log 2)\).
On the path where each final guess fails, the observations determine
a list of guesses. The union bound over this list, plus the short
cell probability, gives the reported ceilings when the only feedback
is primality.

For the raw parity, a mark implies \(n_i=p m^2\) for a prime p.
First truncate to \(m\le M\), retaining the actual mark rule on
these labels. For larger m the chance at any of the positions
before conditioning is at most
\[
 124\cdot320000\left(2/M+2^{N/2+1}/K\right),
\]
by counting one residue class of A modulo \(m^2\) when \((m,S)=1\).
Other m cannot divide a label.

For the truncated marks, \(p>Y\). The set of small primes dividing
m therefore equals the observed set \(D_i=\{p\le Y:p\mid n_i\}\).
Write \(G=(m^2,T)=\prod_{p\in D_i}p\), since m is coprime to S.
In a long cell of length L, the possible \(m^2\)-multiples either
are absent or occur every \(m^2/G\) positions. In the second case
their count is at least \(2^{24999999}\) and at most
\((1+2^{-1000})LG/m^2\). Dividing by \(m^2\) leaves step \(T/G\)
with no larger totient ratio. Applying Brun–Titchmarsh again gives
a bound on the probability of this particular mark of
\[
 \frac{2(1+2^{-1000})T}{24999999\,\varphi(T)\log 2}\frac G{m^2}
 < 0.000003423\,\frac G{m^2}.
\]
Summing \(G/m^2\) over m with the prescribed small prime support
costs at most
\[
 (1+2^{-23})\prod_{p\in D_i}\frac p{p^2-1}.
\]
The first factor bounds the sum of reciprocal squares over integers
with no prime divisor through Y. Each nonempty product is at most
\(23/528\). If there are at most 137,000 survivors in the window,
the probability of **any** truncated mark is consequently below
0.497, by summing over all positions.

## Controlling all windows at once

Under uniform residues modulo P, the forbidden index classes at
different primes are independent. First fix the classes through
1,501. Inclusion–exclusion through pairs bounds the remaining
population by
\[
 320000-\sum_p\lfloor320000/p\rfloor
    +\sum_{p<r}\lceil320000/(pr)\rceil=179067,
\]
with both primes above 19 and at most 1,501. For the remaining
independent primes the final conditional mean is below 79,100.
Changing one forbidden class can change the survivor count by at
most \(\lceil320000/p\rceil\). The sum of squares of these bounds
is 9,371,515. The bounded differences inequality bounds the chance
of exceeding 137,000 by
\[
 \exp(-2(137000-79100)^2/9371515)<2^{-1032}.
\]
Returning to K consecutive starts adds at most \(P/K\) per window.

On good cells any query chosen from the observations picks a fixed
subset within each window. Its truncated parity is odd with conditional
probability \(p_j<1/2\) in window j. Conditional independence across
windows makes the pooled odd probability
\((1-\prod_j(1-2p_j))/2\le1/2\). Hence always answering even maximizes
conditional accuracy. Charge the bad cells and any overflow at full
probability, and twice the large-m tail for comparing two predictions.
The total possible advantage is below \(2^{-1024}\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_smooth.py
~~~
