# Constructing the shared Proth polynomial from the grid

Two consecutive Hermite–Padé relations give one starting polynomial
for the [shared test](grid_parallel_pelldiskmiddensejointtest.md).
This construction uses the affine grid and a single power of three.
It needs neither the individual target residues nor a list of primes.
The prime product agreed with FLINT and separate Proth tests on **66**
reduced batches covering **468 distinct labels, including 52 primes**.

For 38 consecutive labels, separate tests ran 18.8 to 46.3 times as
fast as the better of the two shared schedules at each size. The
construction trades the individual odd powers for interpolation.
It still performs \(q-1\) rounds on the product modulus in the
straightforward dense schedule. [Replay](grid_parallel_pelldiskmiddensepade.py)

## Folding the address into the coefficients

Write \(Q=2^q,\ I=1+Q,\ W=30Q,\ N_j=I+Wj\). Take any nonempty
subset of the distinct labels with \(0\le j\le s-3\), where
\(s=(D+1)m,\ D\ge1,\ m\ge2\). Set \(M=\prod_j N_j\). Choose a
prefix length t and let
\[
 r=q-1-t,\qquad a=3^{2^t},\qquad b=a^{30},\qquad
 \lambda_i=b^i,\quad H(x)=\prod_{i=0}^D(x-\lambda_i).
\]
The folded target is \(Y_j=a b^j\). At each prime label p require
\(p>s\), \(p\nmid W\) and distinct nodes modulo p. These hold on
the [dense grid](grid_parallel_pelldiskmiddense.md) for \(D<2^r\)
and the dimensions below. Three is a nonsquare at p, so the order
of b has two-part \(2^r\). A prime label divides no other label
since their index difference is smaller than p.

For \(e=0,1\) use the following polynomials in X with address J.
\[
 A_i(z)=\prod_{\ell\ne i}(\lambda_i+z-\lambda_\ell),\qquad
 F_e(J,X)=\sum_{i=0}^D
 \frac{\lambda_i^e X^i}{a^i}\,[z^{m-1}]
 (1+z/\lambda_i)^{J+e} A_i(z)^{-m}.
\]
At \(J=j,\ X=Y_j\), term i is the residue at \(\lambda_i\) of
\(x^{j+e}/H(x)^m\). The sum is zero by partial fractions because
\(j+e\le s-2\). Both equations use the **same** target. The extra
\(\lambda_i\) in the second one accounts for the shift.

### Why one of the two relations survives

Over a prime label's field suppose both polynomials in X vanish
identically at \(J=j\). All residues of both rational functions
would be zero. Integrate each partial fraction with zero constant
at infinity. The two primitives have the form \(U_e/H^{m-1}\).
The denominators in the integrations are units since \(p>s\).
Differentiation gives
\[
        H U_e'-(m-1)H'U_e=x^{j+e}.
\]
Each numerator has degree below \((D+1)(m-1)\), so its leading
term on the left cannot cancel. Hence \(\deg U_e=j+e-D\le j\),
or the equation is already impossible. A nontrivial linear
combination of the primitives can be chosen to vanish at zero.
Its derivative vanishes there to order at least j. As \(H(0)\ne0\)
and \(j+1<p\), the resulting numerator is divisible by \(x^{j+1}\).
It has degree at most j, contradicting independence of the two
derivatives.

The replay forces the first relation to vanish with \(p=61\),
\(a=2,\ b=-1,\ D=1,\ m=2,\ J=1\) in a separate interpolation check.
It verifies the second relation there and the selection rule below
on a mixed modulus.

## Division-free construction

Put \(J=-I/W\), so \(WJ=Wj\bmod N_j\) after clearing denominators.
Let \(\Delta=\prod_{i<\ell}(\lambda_\ell-\lambda_i)\) and multiply
each relation by the same integer
\[
   C=(m-1)!\,W^{m-1}a^D\lambda_D^{m-1}\Delta^{2m-1}.
\]
At each prime label C is a unit. To construct the two scaled
polynomials set \(A=A_i,\ B=(\lambda_i+z)A\),
\(C_i=-I A-mW(\lambda_i+z)A'\). The series
\(h=(1+z/\lambda_i)^J A^{-m}\) satisfies \(WB h'=C_i h\).
With \(B_\ell=[z^\ell]B,\ c_\ell=[z^\ell]C_i\), define
\(v_n=n!(WB_0)^n A(0)^m[z^n]h\). Then \(v_0=1\) and
\[
 v_n=\sum_{\ell=0}^{\min(D,n-1)}
 (c_\ell-W(n-1-\ell)B_{\ell+1})\,
 (n-1)^{\underline{\ell}} (WB_0)^\ell v_{n-1-\ell}.
\]
The underline denotes the falling factorial. Form
\[
 u_i=a^{D-i}b^{(D-i)(m-1)}
          \left(\frac{\Delta}{A(0)}\right)^{2m-1}.
\]
The quotient here is the signed product of differences omitting
node i, with sign \((-1)^{D-i}\). The two coefficients of \(X^i\)
are respectively
\[
 u_i v_{m-1},\qquad
 u_i\big(\lambda_i v_{m-1}+(m-1)WB_0 v_{m-2}\big).
\]
These follow by multiplying h by \(\lambda_i+z\) for the second
relation. All steps work modulo M even when differences of nodes
are nonunits. Replacing \(-I\) by \(Wj\) preserves every term modulo
\(N_j\), proving both scaled equations even for composites. For
fixed D the loop takes \(O(m)\) modular operations and keeps only
the last \(D+1\) recurrence values per node.

### One readout

Call the two scaled polynomials \(P_0,P_1\). For
\(c=\gcd(M,\operatorname{content}P_0)\) use
\[
                     P=P_0+(M/c)P_1\bmod M.
\]
Each prime label occurs once in M. Where it divides c, the
surviving polynomial is a unit times \(P_1\). Elsewhere it is
\(P_0\). Remove every power of every prime dividing both M and
the content of P by repeated gcd and division. This preserves
all prime labels.

Perform r root squarings modulo the cleaned product and take the
gcd with the final value at minus one. For a prime label,
\(Y_j^{2^r}=3^{(N_j-1)/2}=-1\bmod N_j\). Conversely any prime factor
that survives the readout has an ancestor of order \(2^{r+1}\)
in an extension of degree at most D. The
[order proof](grid_parallel_pelldiskmiddensejointtest.md#a-sufficient-test-from-one-earlier-polynomial)
excludes all proper factors for \(D=4,\ r\ge83066438\) on the dense
grid. The reduced controls instead check
\((2^{r+1-\lfloor\log_2 D\rfloor}-1)^2>\max N_j\).
A complementary factor must have the same sign modulo this power
of two. Thus the gcd is exactly the product of the prime labels.

## Address degree and cost

Both unscaled relations have address degree at most \(m-1\).
Any nonzero real polynomial of X-degree at most D and address degree
at most \(m-1\) can satisfy \(F(j,a b^j)=0\) at **at most**
\((D+1)m-1\) distinct real addresses when \(a>0,\ b>1\).
Divide the exponential sum by its lowest exponential and
differentiate m times. The lowest term disappears and each other
nonzero polynomial multiplier retains its degree. Induction using
Rolle's theorem proves the bound, starting with one polynomial.
The first relation attains it on consecutive addresses in
characteristic zero. Reserving one position for the second relation
guards against simultaneous loss of coefficients modulo p. This
degree argument requires exact equalities over the reals. It leaves
purely modular relations open.

With \(D=4,\ q=332192812,\ H_{\rm size}=2^{27}\) choose
\(m=26843546\) for the full row. At \(t=0\) **each** initial
coefficient of either scaled polynomial before selection has
magnitude bit length at most \(8{,}917{,}316{,}100{,}494{,}501\),
about 20.0002% of \(q H_{\rm size}\). To see this, the absolute
coefficients of h are bounded termwise by
\((1-z)^{-1-Dm}\) since \(-1<J<0\) and the nodes and their
differences have absolute value at least one. Bound the last two
terms by \(2^s\) each, charge a factor \(1+\lambda_D\) for the
shift, then use \(3^{30}<2^{48}\) in C. This only bounds the
starting widths. Five coefficients together can already use about
a full product's width under this allocation.

Using the [conditional sampling budget](grid_parallel_pelldiskmiddensedraw.md)
of 9,156,169 labels, a full product residue needs at least **380.2 TB**.
Writing just one slot of that original width at every one of the
\(q-1\) prefix and suffix rounds would take **12,515 years** at
320 GB/s. With every grid position the figure exceeds 183,461 years.
These are traffic estimates for a fixed dense allocation. Shrinking
the modulus, skipping states or computing only the final decision
would require a separate analysis.

## Measurements

The replay compares 144 individual coefficients with direct binomial
expansions. At each of six exponents it tests the pairs
\((D,m)=(1,10),(2,8),(4,4),(4,8),(4,16)\) on the first \(s-2\)
positions with two schedules. Of the 30 grids, 24 contained primes.
There were 123 prime occurrences in 1,044 label trials before
repeating each grid. Six extra selections retained indices 0, 2
and 3 modulo seven from the 78-position grids. These included 18
primes across 204 labels. Every batch agreed with both references.

Median CPU milliseconds over three runs on one low-priority thread,
with the label list prepared. The shared timings include forming the
product, constructing the relations, cleaning the modulus and reading
the result. Each row uses \(D=4,\ m=8\) and 38 labels. The late
schedule uses the displayed number of initial scalar squarings.
The direct reference computes the entire product of passing labels.

| q | Primes | Late prefix | Separate | Shared from t=0 | Shared late |
|---:|---:|---:|---:|---:|---:|
| 20 | 11 | 1 | 0.013 | 0.245 | 0.259 |
| 24 | 7 | 3 | 0.015 | 0.284 | 0.336 |
| 36 | 6 | 9 | 0.016 | 0.430 | 0.540 |
| 52 | 2 | 17 | 0.019 | 0.880 | 0.937 |
| 84 | 4 | 33 | 0.072 | 1.956 | 1.907 |
| 128 | 0 | 55 | 0.123 | 5.276 | 4.473 |
