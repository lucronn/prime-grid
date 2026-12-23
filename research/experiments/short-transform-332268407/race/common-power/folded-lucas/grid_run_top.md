# The high end of the theta transfer

The highest **262,144 groups of eight** contain **129,184 active groups**.
The longest run of inactive groups there is 27. Reproducing the first
6,291,455 individual coefficients from that end by a homogeneous
linear recurrence over a field of characteristic two requires order
at least **3,145,728**. A different identity evaluates two sparse sums
over the entire range from the known factorization of \(L\).

These sums weight specific tap positions. Obtaining the
[theta moments](grid_run_theta.md) requires the corresponding
inverse-series inputs as weights. [Replay](grid_run_top.py)

## Obtain a high-end window

Use \(H=L^2,\ M=(H-1)/24\) at the actual cutoff \(N=50\,331\,647\).
Work over \(\mathbf F_2\), with the [groups of eight](grid_run_octets.md)
\[
 W(q)=\sum_{s>0,\ 3\nmid s}q^{s^2},\quad D=W+W^4,\quad
 b_j(H)=[q^H]D W^{24j},\quad
 d_k=[q^H](1+W^3)W^k .
\]
Take \(b_j=0\) above \(M\). The singleton is \(d_1=b_0=1\).
At the high end, \(d_{H-i}\) vanishes unless \(3\mid i\), and
\(d_{H-3u}=b_{M-\lfloor u/8\rfloor}\).

Write \(E(t)=\prod_{i\ge1}(1-t^i)\) and \(G(t)=E(t^3)^9/E(t)^3\).
Then \(D=qE(q^{24})\), \(W^{24}=q^{24}G(q^{24})\). For a window
of length \(n\), a power of two, put \(a=E G^{M\bmod n}, b=1/G\)
at precision \(n\). As \(G^n=1\bmod t^n\),
\[
 x_i=b_{M-i}(H)=[t^i]a(t)b(t)^i,\qquad 0\le i<n,\quad i\le M .
\]
Only the lowest 18 bits of \(M\), equal to 212,195, are needed for
the measured window.

For \(S_j f=\sum_{i\ge0}f_{2i+j}t^i\), the even and odd subsequences
have the same formula with pairs \((S_0a,b)\) and \((S_1(ab),b)\).
This follows from \(b(t)^{2i}=b(t^2)^i\). Halve the precision on
each branch. The two children share one multiplication at the
parent. For multiplication cost \(\mathcal M(n)\) with
\(\mathcal M(n)/n\) nondecreasing, this costs
\(O(\mathcal M(n)\log n)\) including the initial powering.

## Finite recurrence bound

Put \(r=131072\). Define \(P_s=(x_{i+j+s})_{0\le i,j<r}\) for
\(s=0,1\). The replay certifies that **all three** matrices
\(P_0,P_1,P_0+P_1\) are nonsingular.

For the test, pack a length-\(2r-1\) sequence into
\(A(X)=\sum_i a_iX^i\) with low indices first. Polynomial Euclid on
\(X^{2r-1},A\) reaches a remainder \(R\) of degree \(r-1\) in each
case. Write \(R=U A+V X^{2r-1}\), where \(U,V\) are coprime by the
unimodular Euclidean steps and \(\deg U\le r-1\). The latter follows
because the degree of \(U\) is \(2r-1\) minus the preceding remainder
degree. A kernel vector of the Hankel matrix would give, by reversing
its entries, a polynomial \(C\) of degree below \(r\) with
\(Q=C A+J X^{2r-1}\) of degree below \(r-1\). Then \(CR=UQ\)
by reduction modulo \(X^{2r-1}\) and the degree bounds. Hence
\(CV=UJ\), so \(U\mid C\) and \(Q=(C/U)R\). This forces \(C=0\).

Now take the \(8r\)-square Hankel matrices of the repeated sequence
\(x_{\lfloor i/8\rfloor}\), starting at index \(s=0,1\). Grouping
indices by residue modulo eight gives block \((u,v)\) equal to
\(P_{\lfloor(u+v+s)/8\rfloor}\). Subtract consecutive block rows,
starting from the bottom. Seven rows now have a single
\(P_0+P_1\) each, in distinct columns. The remaining pivot is \(P_s\).
Thus both matrices are nonsingular. In the \(24r\)-square Hankel
matrix of \(d_{H-i}\), grouping by residue modulo three gives a block
permutation of the first matrix once and the second twice. This
proves full rank. A shorter fixed-coefficient recurrence would make
its columns dependent. This covers the literal tap stream over that
finite window. The divide-and-conquer computation above uses two
different updates.

## Four groups at a time

For any \(h\equiv1\bmod24\) and \(k=2^i\), set
\[
 A_i(h)=b_k(h)+b_{2k}(h)+b_{3k}(h)+b_{4k}(h).
\]
Since \(D=W(1+W^3)\), expanding \(D^{1+24k}\) gives these four terms
upon extraction of \(q^h\). Also \(D^3=\sum_{y>0,\ y\ {\rm odd}}q^{3y^2}\)
by Jacobi's identity. Hence \(A_i(h)\) is the parity of
\[
 h=x^2+24\cdot2^i y^2,\qquad x,y>0,\quad (x,6)=1,\quad y\ {\rm odd}.
\]
Even \(i\) correspond to \(h=x^2+6z^2\) with \(i=2v_2(z)-2\);
odd \(i\) correspond to \(h=x^2+3z^2\) with \(i=2v_2(z)-3\).
These account for all positive representations. The congruence of
\(h\) modulo eight forces \(x\) odd and \(2\mid z\) or \(4\mid z\),
respectively, and reduction modulo three forces \(3\nmid x\).

### A distant high-end check

For \(J=2^a\lfloor M/2^a\rfloor,\ h=24(M-J)+1\), Frobenius gives
\(b_{J+j}(H)=b_j(h)\) for every \(j\ge0\), since
\(W^{24J}=q^{24J}(1+O(q^{24\cdot 2^a}))\).
At \(a=762\), the actual \(h\) is a 766-bit prime verified by FLINT
and \(M-J\ge2^{761}\). Cornacchia's algorithm supplies a representation
for each of \(x^2+6z^2\) and \(x^2+3z^2\). In both cases \(z=8\bmod16\).
The representations are unique among positive pairs. In each
quadratic order there are just two ideals of norm this split prime,
and the only units are \(\pm1\).

Thus \(A_3(h)=A_4(h)=1\) and every other \(A_i(h)\) vanishes. At least
two groups in the interval \(J+4,\ldots,J+128\) are active. A lone
group satisfying both odd sums would be at \(J+16\) or \(J+32\),
violating the zero sum for \(i=2\) or \(i=5\), respectively.

### Two sums over all scales

For \(h=H\), write \(e_p=v_p(L)\). In the orders
\(\mathbf Z[\sqrt{-d}]\), \(d=6,3\), the class numbers are two
and one, respectively. The reduced primitive forms at discriminant
\(-24\) are \((1,0,6),(2,0,3)\), and at \(-12\) just \((1,0,3)\).
All primes of \(L\) avoid the discriminant. Each inert prime gives
one ideal factor of norm \(p^{2e_p}\), each split prime \(2e_p+1\)
choices. All these ideals are principal because the two split prime
classes are inverse, have order at most two and occur to exponents
with even sum. Each ideal has two generators differing by sign.
Removing the two signed axis solutions and dividing by four signs
gives the positive count
\[
 \frac{\prod_{p\mid L,\ (-d/p)=1}(2e_p+1)-1}{2}.
\]
Its parity is the number of split primes having odd \(e_p\), modulo two.
For parity \(u=0,1\) the sum \(\sum_{i\equiv u\bmod2} A_i(H)\)
telescopes to \(b_{2^u}+\sum_{i\equiv u\bmod2}(b_{2^{i+1}}+b_{3\cdot2^i})\)
over nonnegative \(i\), with out-of-range terms zero.

| \(d\) | \(u\) | Distinct groups in XOR | Split primes with odd valuation | XOR |
|---:|---:|---:|---:|---:|
| 6 | 0 | 145,228,637 | 1,509,343 | 1 |
| 3 | 1 | 145,228,635 | 1,509,350 | 0 |

For \(d=6\) the split prime classes modulo 24 are 1, 5, 7, 11.
For \(d=3\) they are 1 modulo three. The replay toggles each exponent
parity once per prime power through \(N\). Direct powers and enumeration
checked 4,853 groups including singletons and 229 four-term sums at
small indices. One low-priority replay took 5.35 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_top.py
~~~
