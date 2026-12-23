# Full-width binary readout and a rank bound for one requested coefficient

I computed the last linear map for the [40-bit coefficient](proth_diffusion_pascalcubic.md)
on all 67,108,864 input coordinates. Its packed kernel occupies 8 MiB.
Every coordinate affects at least one output bit. Applying the map to
the known partial numerator took **0.03014 CPU seconds** and reproduced
the 40-bit field sum. Finding the full numerator or contracting its
contribution directly remains open.

When the map is pushed all the way back to the triangular seed,
even a single bit of the requested answer has weight-array rank
at least \(2^{83048206}\). This bound applies to a linear representation
of the weights for arbitrary input. A method using the exact triangular
locations could avoid those weights.

[Readout replay](proth_diffusion_pascaldual.py) · [Rank controls](proth_diffusion_pascalcubic.py)
· [Earlier 52-bit window](proth_eta.md)

## Computing the last map

Use \(E(z)=\prod_{j>0}(1+z^j)\) over the binary field,
\(P=1/E\) and \(S_2 A=\sum_{i\ge0} A_{4i+2}z^i\). The
[coefficient row](proth_eta.md) is \(H=S_2^r F\) for
\(F=E(z^6)^3/E(z)\), \(r=166096402\). Its numerator satisfies
\[
 P_0=E(z^6)^3=\sum_{j\ge0}z^{3j(j+1)},\qquad
 P_{s+1}=S_2(E^3 P_s),\qquad P_r=E H.
\]
Indeed \(E^4=E(z^4)\) passes through a section. Define
\(T=2^{26}\), \(J=1+z^{19}+z^{20}+z^{21}+z^{40}\) and
\[
 K=\frac1{EJ}\bmod z^T,\qquad V=K P_r\bmod z^T .
\]
Writing \(G=H\bmod z^T\), we have \(JV=G+z^T R\).
If \(W\) holds the last 40 bits of \(V\) with its earliest bit low,
then \(R=\lfloor JW/z^{40}\rfloor\). Thus the normalized answer is
\(G(\alpha)=\alpha^T R(\alpha)\) for the root of \(J\).
The overflow map is invertible since \(J\) is monic. Evaluation
at \(\alpha\) preserves dimension since \(J\) is irreducible.

To build \(P\), use Jacobi's identity and Frobenius,
\[
          P(z)=E(z)^3 P(z^4)=\sum_{i\ge0}z^{i(i+1)/2}P(z^4).
\]
Group by the triangular exponent modulo four. A shift by \(4a+b\)
XORs the previous packed prefix shifted by \(a\) into stream \(b\).
Interleave the four streams after all additions. This avoids spreading
the source bits during every shift. Compute \(K\) by multiplying
\(P\) by the 26 sparse polynomials \(J(z^{2^i})\) for \(0\le i<26\).
Their product is \(J^{T-1}=1/J\bmod z^T\).

| Output precision | Ones of \(P\) | CPU seconds for last extension |
|---:|---:|---:|
| 262,144 | 130,777 | 0.000589 |
| 1,048,576 | 523,881 | 0.006600 |
| 4,194,304 | 2,096,678 | 0.029384 |
| 16,777,216 | 8,391,405 | 0.166772 |
| 67,108,864 | 33,552,599 | 1.298214 |

At full width \(K\) has **33,553,097** ones. Division and the
check \(JK=P\bmod z^T\) took 0.08536 CPU seconds. A separate
multiplication by all 13,377 generalized pentagonal terms verified
\(EP=1\bmod z^T\) across the entire length in 8.63 CPU seconds
after generating \(P\). The routine replay also checks 65,536
initial coefficients using FLINT and 1,024 high equations.

With the numerator bits reversed, each requested bit of \(V\)
costs one shifted bitwise intersection and a population count
modulo two. The union of the supports of \(z^i K\bmod z^T\)
for \(0\le i<40\) contains all \(T\) positions. This rules out
saving input positions by zeros in this final map alone.

## Partial input at the actual exponent

Let \(H_*\) consist of the 2,504 odd labels from the certified
[high levels and rational rows](proth_diffusion_pascalcubic.md).
Multiplying them by the sparse pentagonal series gives a partial
\(P_r\) with 13,089,710 set bits, in 0.20839 CPU seconds. The
window was 0x22626048cb and the field result 0x0e73dc541a.
Direct summation of the label tags agreed. At lengths 256 and
4,096, dense polynomial division independently reproduced the
kernel, reversed input and complete window, including a forced
hit at the last position.

The time allowance for the 40-bit route averages **0.06762 seconds**
per principal step if spread equally. The final packed calculation
is paid once. Pushing it backward one more step multiplies the
required input length by approximately four. Explicitly materializing
the backward arrays has exponential cost in the number of merged
steps. A linear compression across index bits encounters the following
obstruction even for one fixed output bit.

## Independent rows of the partition series

Let \(L=2^d\), \(d\ge1\), and write \(Q_i(y)=\sum_{h\ge0}
[z^{i+Lh}]P(z)\,y^h\) for \(0\le i<L\).
For any polynomials \(R_i\) over the algebraic closure of the binary
field of degrees at most \(a\), not all zero,
\[
       \operatorname{ord}_y\sum_i R_i(y)Q_i(y)
                         <(a+1)(1+16L^3).                    \tag{1}
\]

Use the [theta field](proth_eta_field.md) of level \(d+2\) over
\(k(W)\) with \(W=\sum_{j>0,3\nmid j}q^{j^2}\),
\(U=W+W^4=qE(q^{24})\). Its degree over \(k(W)\) is \(L\).
The projection \(J_i\) of \(U^{L-1}\) to the residue
\(L-1+24i\bmod 8L\) satisfies
\[
           J_i=q^{L-1+24i}(E Q_i)(q^{24L})
\]
by \(E^{L-1}=E(z^L)P(z)\). Each projected term belongs to the
field by expanding \(U^{L-1}=\prod_{b=0}^{d-1}U^{2^b}\).
The simultaneous action on both theta towers multiplies the
residues by all odd squares. The residue \(L-1\) is odd, so this
action is transitive on the displayed \(L\) residues. At least
one component is nonzero and hence all are nonzero.

For the factor \(U^{2^b}\), a projection modulo \(8L\) requires
theta level \(d+2-b\) before powering. It has no finite poles
and pole order at most \(2^b4^{d+2-b}\) when \(W\) has pole order
one, by the [pole computation](proth_diffusion_cusps.md).
Summing these bounds gives less than \(32L^2\), so the common
pole divisor has degree at most \(32L^3\).

Now use
\[
             A(X)=\sum_{i<L}X^{L-1-i}R_i(X^L)J_i .
\]
It is nonzero by the distinct exponent residues and has degree
\(b<(a+1)L\). At \(X=q^{24}\) it equals
\(q^{25(L-1)}E(q^{24L})\sum_i R_i(q^{24L})Q_i(q^{24L})\).
The [finite multiplicity inequality (2)](proth_diffusion_pascalrank.md)
bounds its order by \(24b+12b\cdot32L^3\) at positive degree,
and by \(32L^3\) at degree zero. Dividing by \(24L\) proves (1).
In particular the rows and their one-column delays are independent
within the first \(2+32L^3\) columns.

## A single output weight vector

Return to the numerator recurrence. Merge its last \(b\ge1\)
steps, put \(D=4^b,\ e=2(D-1)/3\), and take any nonzero binary
linear functional of the field answer. For the normalized answer
let \(c_t\) be the functional applied to \(\alpha^t\). The map
between the raw coefficient and the normalized one is binary linear
and invertible. Since any \(2k\) consecutive tag powers are a basis,
the last selected \(t_*\) satisfies \(t_*\ge T-2k\).
The weight at arbitrary input position \(j\) of the earlier
numerator \(P_{r-b}\) is
\[
 w_j=\sum_t c_t p(Dt+e-j),\qquad p(u)=[z^u]P(z),\quad p(u)=0\ (u<0).
\]
This follows by applying the sections to \(P_{r-b}/E\). At
\(N=Dt_*+e\), the weight \(w_j\) is coefficient \(N-j\) of
\[
          P(z)\sum_{t\le t_*} c_t z^{D(t_*-t)}.
\]
Choose \(L=2^d\mid D\). The second factor is a series in \(z^L\)
with constant one. Divide \(N=Lh_0+s,\ 0\le s<L\). In the matrix
of \(w_{i+Lh}\) read columns from \(h=h_0\) backward and pad
\(j>N\) by zero. For \(i\le s\) the resulting row is section
\(s-i\) of \(P\), and for \(i>s\) it is section \(L+s-i\)
delayed one column. All are multiplied by the same unit in the
column variable. This preserves orders. By (1) their rank is \(L\)
as soon as \(2L+32L^4\le N+1\).

For all four code widths, \(d=\min(2b,\lfloor(2b+20)/4\rfloor)\)
works since \(32L^4\le D2^{25}\), \(2L\le 2D\), and
\(t_*\ge2^{26}-52\). At \(b=166096402\) this gives
**\(d=83048206\)**. Even for an arbitrary nonempty choice of
labels with \(t_*=0\) as the worst case, \(d=83048199\) works
at full depth. Thus a table or linear algorithm that factors
these weights through a vector separating the low and high index
bits needs dimension at least \(2^d\). The earlier [support bound](proth_eta.md) concerns
listing nonzero weights. This bound also addresses linear compression.

## What the rank proof leaves open

At full depth only seed positions \(j=3a(a+1)\) enter the actual
sum. Every even residue modulo \(L\) occurs, since \(1+4j/3\)
is one modulo eight for even \(j\), hence has a 2-adic square
root. Restricting only by this congruence retains \(L/2\)
independent rows. Requiring exact triangular positions is stronger.
Above \(j=L^2\), successive positions are separated by \(6(a+1)>L\).
There is at most one such entry per column. Rank there counts the
residues having at least one nonzero weighted position. The proof
of (1) gives no such count for this restriction.

I tested the restriction itself at \(T=64,\ r=4,\ldots,9\).
For every triangular position the replay combines its partition
parities with the 40-bit tags, then XORs all positions. Each of
the six sums matched an independent square sweep. Of 4,644 positions,
4,608 had nonzero field weights. Set \(L=2^{r-3}\) and keep only
positions at or above \(L^2\). In **all 63 even residue classes**
across the six panels the remaining words span the full 40-dimensional
binary space. Thus for every nonzero binary output functional at
least one weight in each even row survives. As the rows have
disjoint column supports, every one of these projections has
rank exactly \(L/2\) on that part. This establishes the result
only at the tested sizes.

The finite replay checked the actual triangular inner product against
direct square counts for all 40 coordinate projections at \(r=4,T=256\).
For \(L=16,32,64,128\) the latest first full ranks across these
projections occurred after 16, 35, 66 and 132 columns respectively.
For the partition series with a one-column shift the corresponding
counts were 33, 66, 128 and 256.

## Combining exact triangular positions before taking sections

There is also a formula for the sum of the weights in an entire
residue class. Let \(2\le L\mid D\) be a power of two,
\(0\le a<L/2,\ j_a=3a(a+1)\) and \(e-j_a=L b_a+i_a\) with
\(0\le i_a<L\). Define
\[
 \Theta_{L,a}(y)=\sum_{u\in\mathbb Z}y^{3u(Lu+2a+1)}.
\]
The contribution to the normalized field answer from the class of
\(j_a\bmod L\) is
\[
 W_{L,a}=\sum_{t<T}\alpha^t
      [y^{(D/L)t+b_a}]Q_{i_a}(y)\Theta_{L,a}(y).
\]
Indeed \(3n(n+1)=j_a\bmod L\) means that one of \(n-a,n+a+1\)
is divisible by \(L\) because their parities differ. The reflection
\(n\mapsto -1-n\) preserves the triangular position. Allowing signed
\(n=a+Lu\) counts each original nonnegative solution exactly once.
Subtracting \(j_a\) and dividing by \(L\) gives the theta exponent.
The two children at width \(2L\) have representatives \(a,L-1-a\).

The replay formed each product by multiplying the packed partition
section by the bilateral theta shifts, then compared it to the sum of
the individual weights. At \(L=2^r,\ T=64,\ r=4,\ldots,9\) all
**504 class sums** agreed. Within each grid the sums were all nonzero
and distinct. Their binary ranks were 8, 16, 32, 40, 40 and 40.
These examples give no savings by deleting zero or duplicate sums.

For any depth the XOR of all class sums is \(S\). Consequently, if
\(S\ne0\), viewing \(W_{L,a}\) as a multilinear polynomial in the
\(d-1\) binary digits of \(a\) requires degree \(d-1\). The coefficient
of the product of all the digits is precisely that XOR. This excludes
an exact low-degree fit at any depth with a nonzero signal. The
next question is whether a joint recurrence evaluates the reflected
pair directly, exploiting the linked changes in both \(Q_{i_a}\)
and \(\Theta_{L,a}\) without tabulating the separate children.

## Replay

The packed readout with the initial controls took 1.94207 Python CPU
seconds and 2.50 seconds elapsed on one low-priority M4 thread.
The replay including the six triangular grids and bilateral sums took
2.03912 Python CPU seconds and 2.51 seconds elapsed with 167,182,336
bytes peak Python memory. Applying the partial readout took 0.02796
seconds on this run.
The separate full
Euler multiplication is the second command. No GPU or cloud use.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascaldual.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -c 'from proth_diffusion_pascaldual import COUNT, euler_terms, multiply, partition_prefix
p = partition_prefix(COUNT)
assert multiply(p, map(int, euler_terms(COUNT)), COUNT) == 1'
~~~
