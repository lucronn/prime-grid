# Can a power of the Hecke operator at two read the Mersenne parity?

For a prime exponent \(p\ge332192831\), put \(D=p-2\) and \(q=2^D\).
The level-one Eichler–Selberg trace formula at \(q\) includes
\(H(4q-1)=H(2^p-1)\). An even value proves compositeness.
The recurrence for \(T_{2^D}\) makes its trace accessible at small
weights. Isolating the term at trace one is the obstacle.

I found a second **positive integral multiplicity table** by changing
the actual primitive class counts by \(0,\pm D\). The Mersenne parity
flips. Both tables give the same data for all of the following.

* Every level-one trace at \(q\) in even weights \(4\le k\le d+1\),
  exactly, with \(d=2^{81999615}\).
* Every even weight \(k\ge4\) modulo \(2^{2^{81999635}}\).
* The same polynomial sums split simultaneously by trace residues
  modulo every integer through 65,536 and the low 1,048,576 binary
  digits of the trace.

These data alone cannot decode the parity in the multiplicity model.
The alternative table is formal. A method using further identities of
the actual class counts could distinguish it. The result concerns
level-one sums at this particular \(q\), with the indicated polynomial
and residue weights. [Replay](grid_inspector_mersenne_hecke.py) ·
[Class parity](grid_igusa_witt.md#from-class-numbers-to-the-filter) ·
[Related ternary construction](grid_parallel_sqelliptic.md)

## What the trace computes

For even weight \(k\ge4\) use the usual level-one cusp space and write
\(P_0=1,\ P_1=t,\ P_j=tP_{j-1}-qP_{j-2}\). For nonsquare \(q\)
the Eichler–Selberg trace formula gives

\[
 \operatorname{Tr}(T_q) =
 -\tfrac12\sum_{t^2<4q}P_{k-2}(t)H(4q-t^2)
 -\tfrac12\sum_{ab=q}\min(a,b)^{k-1}.
\]

Here \(H\) counts positive binary quadratic form classes, including
imprimitive forms, with weights \(1/2,1/3\) for the classes with
extra automorphisms. For odd \(t\), \(4q-t^2\equiv7\bmod8\), so
the weights are all one. The two signs of \(t=1\) combine to give
\(-P_{k-2}(1)H(2^p-1)\). The parity of this class number equals
\(\tau(2^p-1)/2\bmod2\) by the linked genus calculation.

Given the weight-specific \(T_2\) matrix, the recurrence
\(T_{2^j}=T_2T_{2^{j-1}}-2^{k-1}T_{2^{j-2}}\) permits powering a
block matrix in \(O(\log D)\) matrix multiplications. This computes
an aggregate over traces. The following construction leaves the
aggregate unchanged for the indicated weights and precisions.

## Room in each actual primitive count

Take
\[
 W=2^{1048576}\,(65536!),\qquad N=2^{163999260},\qquad t_i=1+Wi,
 \quad 0\le i<N.
\]
Since \(W\le2^{2097152}\), we have \(t_i<\sqrt q\). Every \(t_i\)
is one modulo each stated modulus. Set \(n=4q-t_i^2>3q\). In the
order of discriminant \(-n\), the element
\(\alpha=(t_i+\sqrt{-n})/2\) has norm \(2^D\). Two splits and is
prime to the conductor. Since the trace is odd, its ideal is the
\(D\)-th power of one prime over two, denoted by \(\mathfrak p\).

The class of \(\mathfrak p\) has **exact order D**. A principal
power with exponent \(0<e<D\) would have a generator of norm
\(2^e\le q/2<n/4\). Every element outside the rational integers
has norm at least \(n/4\), and an integer has equal valuations at
the two primes above two.

There is also a split prime \(\ell\) with an ideal class outside
this cyclic subgroup. In the following table the root is a nonzero
square root of \(1-2^p\equiv-n\bmod\ell\).

| \(p\bmod12\) | \(\ell\) | Root |
|---|---:|---:|
| 1 or 5 | 5 | 2 |
| 7 | 13 | 4 |
| 11 | 7 | 2 |

If its class were a power of the class of \(\mathfrak p\), we could
multiply by a power of \(\mathfrak p\) or its conjugate with exponent
at most \(D/2\) to obtain a principal integral ideal. Its norm
\(\ell\,2^j\le13\sqrt q<n/4\) would have to be a square, impossible.
Hence the primitive class count \(h(-n)\) is a multiple of D and
at least \(2D\). A change by either sign of D keeps it positive and
divisible by D. Leave every imprimitive contribution untouched.

## Equal power sums with a prescribed change at one

Associate to each subset \(S\) of \(\{0,\ldots,N-1\}\) the vector
\(\left(\sum_{i\in S}i^j\right)_{0\le j<d}\), with the zeroth
entry counting elements. There are at most
\(\prod_{j<d}(1+N^{j+1})\le 2^{2d^2\log_2 N}<2^N\)
possible vectors, since \(N/d^2=2^{30}>2\log_2 N\).

Subtract the indicator vectors of two distinct colliding subsets.
Shift indices down by the first nonzero position and choose the sign
so the first entry is \(+1\). Translation preserves vanishing power
sums by the binomial theorem. This produces coefficients
\(c_i\in\{-1,0,1\}\), \(c_0=1\), with
\(\sum_i c_i i^j=0\) for every \(j<d\).

Add \(Dc_i\) to the primitive count at \(t_i\), using the same
count at its negative. Since D is odd, the parity at one flips.
For any integral polynomial \(P\), the change in the positive-trace
sum is
\[
 D\sum_i c_iP(1+Wi)\equiv0\pmod{D W^d d!}.
\]
Indeed degrees below d vanish exactly. In higher degrees the
coefficient of \(i^j\) contains \(W^j\), and
\(\sum_i c_i i^j\) is divisible by \(d!\). Expand each power in
falling factorials with integer Stirling coefficients. Orders below d
vanish and each higher falling factorial is divisible by \(d!\).
The same argument works on negative traces. For the Hecke weights
the signs contribute equally, cancelling the factor \(1/2\).
Finally \(v_2(W^d)\ge2^{20}d\), giving the stated precision.
All changed positions of either sign have the same residue vector
within that sign, so splitting the sums by those residues costs
no precision.

## Small exact checks

The replay counts reduced forms independently at every trace. It
checks the formula against powers of \(T_2\) in the five zero-dimensional
and six one-dimensional cusp spaces of even weights 4 through 22 and
26. In dimension one the normalized eigenform is \(\Delta E_{k-12}\)
with \(E_0=1\). All 33 comparisons agreed.

At small scale the script searches subsets directly. It checks
positivity and divisibility on the actual affected counts, using the
wider interval \(t_i^2<2q\). All 117 comparisons of the two tables
at even weights 4 through 80 agreed modulo \(DW^d d!\).

| p | W | d | Old and new parity | Modulus | First weight with an exact difference |
|---:|---:|---:|---|---:|---:|
| 11 | 28 | 1 | 0 → 1 | 252 | 4 |
| 13 | 20 | 2 | 1 → 0 | 8,800 | 4 |
| 17 | 20 | 4 | 1 → 0 | 57,600,000 | 6 |

At \(p=17\), the positive positions are \(0,4,7,11\) and the negative
ones \(1,2,9,10\). Both sets have power sums \(4,22,186,1738\) in
degrees zero through three.

~~~sh
rtk proxy nice -n 19 python3 -B -u grid_inspector_mersenne_hecke.py
~~~
