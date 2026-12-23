# Computing the full neighboring-address prefix in \(M^{5/8}\) time up to polynomial factors

This calculation evaluates the two [weighted prefix sums](grid_inspector_mersenne_neighborsum.md)
separately, even for an arbitrary periodic table of column weights.
It combines short rational approximations with tables of sorted
residues. The full calculation at \(p=334424399\) still requires more
than \(2^{209015246}\) visits in just one loop. When only the difference
at consecutive endpoints is needed, [moving the weight to the third
coordinate](grid_inspector_mersenne_neighbortriple.md) lowers the
exponent to \(5/9\). [Replay](grid_inspector_mersenne_neighborblocks.py)

## Which portion changes?

Write \(M=2^p-1,\ h=\lceil p/4\rceil,\ K=2^h\), with W periodic modulo K.
For \(X=M,M-1\) the sum is
\[
 \bigoplus_{\substack{ijk\le X\\ i,k\ {\rm odd},\ j=3\bmod4}}
             \mu^2(i)\, W(ij).
\]
The two X values can also be arbitrary positive upper limits up to M.
All coefficients use binary addition. Set
\[
 A=2^{\lceil 3p/8\rceil},\qquad H=2^{\lfloor p/16\rfloor}.
\]
The replay sets the exponent of H from the bit length of X, which gives
the same H at these two endpoints.

For each odd squarefree \(i\le A\), put \(N=\lfloor X/i\rfloor\) and
\[
 w(j)=[j=3\bmod4] W(ij),\qquad
 b(s)=\lceil s/2\rceil\bmod 2=[s\bmod4\in\{1,2\}].
\]
The contribution is the XOR of \(w(j)b(\lfloor N/j\rfloor)\) over j.
The weight w has period K and its prefix has period \(2K\), since
two copies of a complete period cancel. Skip \(i>X\).

Use an integer T equal to the larger of \(\lfloor\sqrt N/H\rfloor\)
and \(2^{\lceil\operatorname{bitlength}(N)/3\rceil}\). In particular
\(T^3\ge N,\ N/T^2\le 4H^2\). Split the j sum as follows.

* For \(j<T\), evaluate the terms directly.
* For each power of two \(D<H^2\), split \(TD\le j<2TD\) into T
  aligned blocks of D consecutive j.
* For \(j\ge TH^2\), loop over odd \(k\le N/(TH^2)\). Two prefix
  lookups give the sum of w from \(TH^2\) through \(\lfloor N/k\rfloor\).
  There are \(O(T)\) such k.

Blocks extending above N have zero weight from the k count there.
For the small controls the code replaces H through four by one and
evaluates blocks shorter than eight directly. Both are bounded changes.
Every block can be evaluated with a polynomial number of operations
in p after the following shared setup.

## A linear approximation and its table

Write \(j=J+r,\ 0\le r<D\) with \(J\ge TD\) a multiple of D.
Take the last continued-fraction convergent \(a/q\) of \(N/J^2\)
with denominator \(q\le D\). Then
\(|a-qN/J^2|\le1/D\), including the case of an exact convergent.
Put \(c=\lfloor qN/J\rfloor\). We have
\[
 \frac{qN}{J+r}-(c-ar)=
   \left\{\frac{qN}J\right\}+
   \left(a-\frac{qN}{J^2}\right)r+
   \frac{qNr^2}{J^2(J+r)}
 \ \in\ (-1,3).
\]
The final term is less than or equal to \(D^3 N/J^3\le1\).
First use the surrogate \(s_r=\lfloor(c-ar)/q\rfloor\). Its bit
\(b(s_r)\) is one precisely for
\[
               (-ar)\bmod 4q \ \in\ [q-c,3q-c)\pmod {4q}.
\]
For fixed \(i\bmod K,\ D,\ a,\ q,\ J\bmod K\), sort the D addresses
by this residue and store prefix XORs of w in sorted order. Two binary
searches and a wrap correction give the answer for every c. Tied
residues stay together.

For each D and q the nonnegative numerator satisfies
\(a\le 4H^2q/D^2+1\). There are \(O(H^2+D)=O(H^2)\) pairs \((a,q)\)
on summing over \(1\le q\le D\). Since \(D\mid K\), only \(K/D\)
aligned start residues occur, each using at most D records.
The total table construction cost over at most K choices of the
multiplier and all dyadic D is \(O(K^2 H^2\operatorname{poly}(p))\).
The replay builds entries on demand and releases one multiplier's
tables before processing the next.

## Exact correction on at most three progressions

Put \(F_r=\lfloor N/(J+r)\rfloor\).
The approximation inequality gives \(F_r-s_r\in\{-1,0,1,2\}\).
The only possible changes occur at
\((c-ar)\bmod q\) equal to 0, \(q-1\), or \(q-2\), omitting negative
values. Since \(a,q\) are coprime, each is one progression
\(r=r_0+q\ell\) in the block, including \(q=1\).
On it set \(y=J+r_0\) and \(s_r=s_0-a\ell\).

The bit b changes exactly on crossing an odd integer. For the downward
correction, test \(F_r<s_r\) and odd \(s_r\). For upward corrections
test \(F_r\ge s_r+d\) and odd \(s_r+d\) for \(d=1,2\). Each strict
lower test is equivalent to
\[
             (y+q\ell)(s_0+d-a\ell)>N.
\]
This concave quadratic gives one interval of integer indices or an
empty set. For \(a=0\) it is a linear test. The replay uses integer
square roots and \(N+1\) for strict comparison. Complementing the
interval handles each upward test. The oddness restriction leaves
progressions with stride q or \(2q\) in the original j coordinate.

For each multiplier and stride through \(2H^2\), store XORs for lengths
\(1,2,4,\ldots\) along that stride starting at each address modulo K.
Doubling a length combines two entries of the preceding length.
Binary decomposition reads an arbitrary required length in \(O(p)\)
lookups. This uses \(O(K^2 H^2\operatorname{poly}(p))\) setup as well.

## Work and checks

The small-i loops are bounded up to polynomial factors by
\[
 \sum_{i\le A} O\left(\frac{\sqrt{M/i}}{H}+(M/i)^{1/3}\right)
     = O\left(\frac{\sqrt{MA}}H+ M^{1/3}A^{2/3}\right).
\]
The terms have exponents \(5/8\) and \(7/12\) in M. For a smaller X
with H set from its own bit length, the first term is
\(O(X^{7/16}\sqrt A)\), still within the bound. The tables have
\(K^2 H^2=O(M^{5/8})\) entries up to polynomial factors.

For \(i>A\), use the [squarefree prefix sweep](grid_inspector_mersenne_neighborsum.py).
The \(O((M/A)\log M)\) pairs \((j,k)\) give queries with
\(u=\lfloor X/(jk)\rfloor>A\). Precomputing the lower endpoints at A
costs \(O(KA)\). In a dyadic slab \(U\le u<2U\) there are
\(O((M/U)\log M)\) queries. With \(B\) of order \(U/\sqrt{M/K}\)
rounded down, testing small square divisors through B on every query
costs \(O(\sqrt{MK}\log M)\). The large-square sweep has at most
\(O(U/(B+1))\) events and K updates per event, also within this bound.
For an arbitrary smaller X the same calculation uses X in place of M,
with the splitting denominator rounded down and bounded below by one.
Together \(M/A,\ KA,\ \sqrt{MK}\) are all \(O(M^{5/8})\).
This gives \(O(M^{5/8}\operatorname{poly}(p))\) for the full response.
At the inspector exponent the loop at \(j=3,\ X=M\) alone visits every
odd k up to \(\lfloor M/(3(A+1))\rfloor\), giving the lower bound above.

The replay checked 1,440 random blocks against 81,760 direct addresses
and 81 complete small-i sums against the separate hyperbola routine.
At every odd exponent 9 through 21, the two-prefix difference matched
the [explicit folded moments](grid_inspector_mersenne_neighbors.md),
FLINT and Lucas–Lehmer. The small controls use the general depth when
needed. At p = 21, both prefix sums including table setup took 27.85 ms.
The entire reduced replay took 0.29 CPU seconds. These timings check
the arithmetic at small sizes. The improvement is asymptotic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_neighborblocks.py
~~~
