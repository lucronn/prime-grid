# Recovering a prime-count bit from shifted horizontal histograms

There is a binary version of the [Pell coordinate filter](grid_sphere_pellfilter.md).
It works on counts reduced modulo two **before** combining them.
At modulus 1,024 the first 40 unit shifts suffice, compared with a period
of 128. A complete calculation at the prize exponent would still be
infeasible by this approach.

I tested two ways to shrink the calculation. At the original precision,
any fixed set of up to 83,048,168 shifts admits different point collections
giving identical exact histograms at every one of those shifts. In the
universal binary model, even allowing extra coordinate bits requires
more than \(2^{83048169}\) shifts. Both statements concern arbitrary
starting phases. The actual set of primitive points has additional
arithmetic structure. [Replay](grid_sphere_pellbinary.py)

## A concrete ambiguity in Prime Grid

Use \(K=2^{14}\), \(H=8192\), \(n_z=2K^2-z^2\). Each row below
is a prime with a single primitive orbit. Start the point
\(z+K\sqrt2\) at the indicated power of \(3+2\sqrt2\). At each shift,
record the horizontal coordinate up to sign, with residue 1 modulo 4.

| Set | z | Prime | Upper grid pixel | Initial power |
|---|---:|---:|---|---:|
| A | 19,457 | 158,296,063 | (17698, 11552) | 1 |
| A | 17,921 | 215,708,671 | (12874, 9800) | 129 |
| B | −22,015 | 52,210,687 | (3528, 14790) | 65 |
| B | −6,143 | 499,134,463 | (21632, 1150) | 65 |

Only the first point has \(z=3073\bmod4096\). The two sets give
identical pairs of horizontal residues at **128 of 1,024 shifts**,
exactly the shifts 0 and 1 modulo 16. The replay checked all four
primes with FLINT and both reflected coordinates with the viewer.
[Prime Grid](<../../../../../../Explore Prime Grid.html>)

## A binary calculation that works at small sizes

Write \(H=2^h,\ P=H/8,\ \epsilon^j=A_j+B_j\sqrt2\) for
\(\epsilon=3+2\sqrt2\), and \(s_j=(-1)^j A_j\). The
[unit parametrization](grid_sphere_pellfilter.md) gives the observed
horizontal residue \(X_i=z s_{t+i}\bmod H\) at shift i, where t is
an unknown starting phase. For a desired class \(c\bmod H/2\),
seek Boolean functions \(f_i\) such that for all \(z=1\bmod4\)
and all t
\[
       \bigoplus_i f_i(X_i)=[z=c\bmod H/2].
\]
Summing over primitive points gives the prime-count parity for that
class on the [strip](grid_translate_family.md). For other classes it
counts prime powers. Multiplying the argument by \(c^{-1}\) reduces
the system to \(c=1\).

The replay eliminates one binary column per shift and horizontal
residue, keeping the weights needed to reconstruct the answer. The
first successful prefix is minimal among consecutive shifts, since
translating the starting phase moves any consecutive block to zero.

| h | Full period P | First successful prefix | Binary rank there | Nonzero weights in the solution |
|---:|---:|---:|---:|---:|
| 6 | 8 | 4 | 48 | 32 |
| 7 | 16 | 8 | 160 | 70 |
| 8 | 32 | 15 | 512 | 210 |
| 9 | 64 | 24 | 1,696 | 834 |
| 10 | 128 | 40 | 5,792 | 2,798 |

The check used every formal pair of phase and z residue, then 948
literal primitive points across 468 sphere labels, with a different
starting rule for each point. All column parities agreed with direct
factor counts. Both strip queries at h of 9 and 10 also agreed with
the Lucas test. Producing the point data is an additional cost.

## Exact histogram collisions after small-prime screening

For the first prize queries \(r=166096393,\ T=2^r,\ K=2^{27}T\),
\(H=8T,\ h=r+3\). Set
\[
 a=83048197,\qquad q=2^a,\qquad Q=H/(8q)=2^{83048196}.
\]
The unit identities give \(v_2(B_j)=1+v_2(j)\) for nonzero j,
and \(A_q=1\bmod H\) since \(v_2(A_q-1)=2a+2=h\).
Also \(2B_q^2=0\bmod H\), so \(A_{qj}=1,\ B_{qj}=jB_q\bmod H\).
Consequently
\[
 \frac{s_{v+qj}}{s_v}=1+8q j u_v\bmod H,\qquad
 u_v=\frac{B_q}{2q}\frac{B_v}{2A_v},\qquad v_2(u_v)=v_2(v).
\]

Given \(\ell\le83048168\) shifts \(i_0,\ldots,i_{\ell-1}\),
choose t avoiding the residues \(-i_j\bmod2^{27}\). This ensures
\(v_2(t+i_j)\le26\). Solve
\[
        u_{t+i_j}d_j=2^{26+j}\pmod Q .
\]
For every subset S of these indices take one point with
\[
  z_S=c\left(1-8q\sum_{j\in S}2^{26+j}\right)\bmod H,\qquad
  t_S=t+q\sum_{j\in S}d_j,
\]
where \(c=1+T\) or \(1+3T\). At shift \(i_j\), toggling j leaves
\(z_S s_{t_S+i_j}\bmod H\) unchanged because \((8q)^2=0\bmod H\).
It switches the parity of the subset size. Thus the even and odd
subsets have equal integer histograms separately at every requested
shift. These observations do not associate a point at one shift
with its partner at the next shift.

All subset sums are distinct and less than \(Q/4\). As \(8qc=8q\bmod H\),
each nonempty S changes c by a positive amount less than \(H/4=2T\)
in the negative direction. Only the empty subset lies on the odd-offset
strip. Its lift can be any chosen target in that class. Every other
residue admits many actual primitive points, as each admissible z gives
the primitive point \(z+K\sqrt2\), which can be translated to any phase.

To count admissible lifts, each progression modulo H in
\((-\sqrt2 K,\sqrt2 K)\) has at least 47,453,131 positions. Avoid one
residue at three and two residues at each \(p=1,7\bmod8\) up through
65,535. These are exactly the relevant odd prime screens, as
\(2K^2=z^2\bmod p\) requires two to be a square. For a length N let
\(L_j(N),U_j(N)\) bound the number left after the first j screens,
uniformly over the forbidden residues and starting point. Start with N.
At a new prime p with b bad residues each deleted progression has
length between \(\lfloor N/p\rfloor\) and \(\lceil N/p\rceil\),
and earlier exclusions retain their sizes since p is invertible at
each earlier prime. Use
\[
 \begin{aligned}
 L_{j+1}(N)&=\max(0,L_j(N)-bU_j(\lceil N/p\rceil)),\\
 U_{j+1}(N)&=U_j(N)-bL_j(\lfloor N/p\rfloor).
 \end{aligned}
\]
For a shorter progression these bounds apply by extending or
restricting at one end. On early termination the lower bound can
be replaced by zero and the upper bound kept from a shorter sieve.
The replay obtained a lower bound of **1,299,338** screened lifts
per residue. This result applies to arbitrary subcollections of
primitive points. The signed-strip search needs the particular sum
over all orbits and uses deeper screening. A separate
[band construction](grid_sphere_bandtransfer.md) preserves the full
759,250,124 cutoff for up to one million arbitrary shifts.

## Why increasing coordinate precision still costs exponentially many binary shifts

Here the model requires the binary identity for every formal input
\(z=1\bmod4\) and phase t. Let the target be one class modulo
\(2^k\), and let the input use an arbitrary finite \(h'\ge k\).
Set \(m=2^{k-2}, n=2^{h'-2}\). The signed units modulo \(2^{h'}\)
form a cyclic group of order n generated by 5. In the binary
power-series ring define
\[
       \chi(u)=(1+X)^{\log_5 u}\qquad(u=1\bmod4).
\]
The exponent is the compatible sequence of discrete logarithms at
powers of two. Reduction modulo \(X^n\) uses just the logarithm
modulo n. For distinct u,v,
\[
        \operatorname{ord}_X(\chi(u)-\chi(v))
             =2^{v_2(u-v)-2}.
\]
Indeed \(v_2(5^j-1)=2+v_2(j)\), and in characteristic two the
first nonconstant term of \((1+X)^j\) has degree \(2^{v_2(j)}\).

Encode a function f as \(\sum_z f(z)\chi(z)^{-1}\bmod X^n\).
A shift of its argument by multiplication by u multiplies this
encoding by \(\chi(u)\). A target cell gives a unit times
\(X^{n-m}\), by summing a geometric series of ratio \((1+X)^m\).

### Separating an arbitrary collection of shifts

Take \(\ell\ge1\) distinct shifts and put
\[
 L=\ell+\sum_{b\ge1}2^{b-1}\lfloor\ell/2^b\rfloor .
\]
Choose t so that for \(v_i=t+i\), summed over the chosen shifts,
\(\sum_i 2^{v_2(v_i)}\le L\). At each successive binary digit choose
the less populated child of the class \(v_i=0\) at the preceding
precision. At most \(\lfloor\ell/2^b\rfloor\) values then have
\(2^b\mid v_i\), giving the bound.

Let q be a power of two with \(q>2L\). Test the identity at phases
\(t+qj\) for \(0\le j\le\ell\). Normalize each column by its first
entry to get
\[
 U_{ji}=\chi(s_{v_i+qj}/s_{v_i})=\lambda_i^j E_{ji},\quad
 \lambda_i=\chi(1+2c_{v_i}c_q),\quad c_v=B_v/A_v,
\]
\[
 E_{ji}=\chi\left(s_{qj}\frac{1+2c_{v_i}c_{qj}}
                                  {(1+2c_{v_i}c_q)^j}\right).
\]
Since \(c_u-c_v=B_{u-v}/(A_u A_v)\), the nodes \(\lambda_i\) are
distinct and the orders of \(\lambda_i-\lambda_p\) and
\(\lambda_i-1\) are \(2q\,2^{v_2(i-p)}\) and \(2q\,2^{v_2(v_i)}\)
respectively.

### Controlling arbitrarily close nodes

Write \(q=2^a\). The error \(E_{ji}-1\) has order at least \(q^2\),
and \(E_{ji}-E_{jp}\) has order at least
\(q\,\operatorname{ord}_X(\lambda_i-\lambda_p)\).
To see this, addition of the units gives
\(c_{qj}=j c_q\bmod 2^{3a+4}\) by induction using
\(c_{u+v}=(c_u+c_v)/(1+2c_uc_v)\). Also
\(s_{qj}=1\bmod2^{2a+2}\). Write \(D=2c_{v_i}c_q\) and
\(w=c_{qj}/c_q\). Then \(2^{a+3}\mid D\),
\(w=j\bmod2^{2a+3}\), and
\[
 \frac{1+wD}{(1+D)^j}-1=(w-j)D+O(D^2)
\]
as a series with 2-adic integer coefficients. Subtracting evaluations
at D and \(D'\) introduces \(D-D'\) and at least \(a+3\) additional
powers of two. The character order formula yields both assertions.

Replace the columns, in order, by their Newton divided differences
on the first one, two, through \(\ell\) nodes. These new columns
are integral power series and agree with those of the monomial
matrix \((\lambda_i^j)\) modulo \(X^{q^2}\). In detail, on a subset
with minimum pairwise difference order d, an order-e divided
difference of the error, \(1\le e<\ell\), has order at least
\((q-e)d\). Put a pair attaining d at the endpoints in its recursion.
Each smaller subset has minimum at least d, proving the claim by
induction from the pairwise bound. Since \(d\ge2q\) and
\(q>2\ell\), this exceeds \(q^2\). At order zero use the first
error bound. The divided-difference product rule with the monomial
of degree j preserves the bound. This change is performed on the
exact series before reduction. Each old column is an integral
combination of the new columns by Newton interpolation.

The first \(\ell\) rows of the new monomial columns have determinant
one. Appending an all-ones column and using all \(\ell+1\) rows
gives determinant \(\prod_i(1-\lambda_i)\) by Vandermonde
cancellation. Its order is
\[
          S=2q\sum_i2^{v_2(v_i)}\le2qL<q^2 .
\]
Therefore the new U columns with the same appended column give
exactly that order as well. If the target were a combination of the
original columns modulo \(X^n\), appending the target column instead
would give zero determinant modulo \(X^n\). Its actual order is
\(n-m+S\). This is impossible when \(2qL<m\).

For \(k=166096395\), take \(q=2^{83048197}\),
\(\ell\le2^w,\ w=83048169\). Then
\(2qL\le(w+2)2^{83048197+w}<2^{166096393}=m<q^2\).
The replay independently expanded 65 pairs of determinants, including
shifts separated by multiples of \(2^{87}\), and checked both the
unscaled Vandermonde order and the predicted difference S.

This excludes a universal short list of binary horizontal projections.
It does not bound calculations using the fixed arithmetic support,
paired coordinates, or a way to evaluate many shifts implicitly.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_pellbinary.py
~~~
