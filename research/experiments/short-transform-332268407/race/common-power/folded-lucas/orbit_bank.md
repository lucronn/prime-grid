# What a bank of small modular Lucas calculations can distinguish

The [common Lucas product](proof.md) produces a gcd \(G\) whose
residue modulo \(2{,}000{,}000{,}579\) is a proposed fingerprint.
Even its residue modulo four gives the parity of the hit count.
There is a collision for a strategy that tries to extract either
answer by combining small modular observations of the same orbit.
On eight explicit inputs the fingerprint changes from **234210120 to 1**
and parity changes from **odd to even**, with identical observations
in eight fields including the fingerprint field.

For the target index \(e_*=332192806\), a uniform decoder that can
distinguish the hit from every later position using only matrices
\(B_i^{2^e}\) over prime fields of at most 31 bits needs at least one
matrix of dimension **\(2^{332192776}\)** or larger. This is conditional
on the requested output differing from the empty answer. The number
of matrices and the complexity of combining their entries are unrestricted.

The decoder in this argument sees the index only through the specified
observations. An algorithm using the exact bit length, intermediate
states outside this model, or a derivation specialized to one fixed
index needs separate analysis. The collision across progressions
uses a much larger second exponent. The prime count at the target
exponent remains unknown.

## A change on the actual Lucas orbit

Keep the candidate product \(P\) fixed. Put \(Q=2^m\),
\(n_j=Qk_j-1\), \(k_j=2^{30}+1+6j\), and use the same trace
polynomials \(C_a(z+z^{-1})=z^a+z^{-a}\) and
\(F(x)=\prod_j C_{k_j}(x)\) as in the common product. Define
\[
 H_e=\gcd(P,F(C_{2^e}(4))),\qquad e_*=m-2.
\]
At \(e_*\), \(H_{e_*}=G\) is the product of the selected prime inputs.
Since each is \(3\bmod4\), \(G\equiv(-1)^{\#\text{hits}}\bmod4\).

**For every \(e>e_*\), \(H_e=1\).** Indeed a prime \(r\mid H_e\)
would divide some \(n_i\) and annihilate a trace at an odd multiplier.
Then \(\alpha=2+\sqrt3\) in the quadratic extension modulo \(r\)
satisfies \(\alpha^{2^{e+1}k_j}=-1\). Its order has 2-part
\(2^{e+2}\), and divides \(r-1\) or \(r+1\) by Frobenius.
In particular \(r\equiv\pm1\bmod Q\). A nontrivial cofactor of
\(n_i\) would have the opposite residue, impossible since
\(n_i<(Q-1)^2\). Yet \(r=n_i\) would have \(v_2(r-1)=1\) and
\(v_2(r+1)=m<e+2\).

For a direct observation modulo an odd auxiliary prime \(p>3\),
the order of \(\alpha\) divides \(p-(3/p)\) by the same argument.
Once its 2-part is killed, squaring permutes the remaining odd-order
group. Therefore the trace sequence is periodic from \(e_*\) if
\(v_2(p-(3/p))\le e_*\). Lifting to powers of an odd prime adds
only odd order, as the kernel of reduction is a \(p\)-group.
Direct traces in characteristics two and three are constant from
\(e=1\). To avoid repetition using only such field traces, some
prime would need to be at least \(2^{m-1}-1\).

## Finite matrices and arbitrary combinations

Allow finitely many fixed matrices \(B_i\) of dimensions \(d_i\)
over \(\mathbb F_{p_i}\), \(p_i<2^{31}\). A decoder may inspect
all entries of their powers. This includes the Lucas trace via
\[
 C_{2^e}(4)=\operatorname{tr}
 \begin{pmatrix}4&-1\\1&0\end{pmatrix}^{2^e}.
\]
It may also inspect \(e\) modulo any fixed finite collection of
integers. Once all observations are periodic, taking a common
positive multiple of their periods repeats the entire input to
the decoder. This defeats arbitrary products, noncommuting matrix
operations, number-theoretic transforms, determinants and CRT
reconstruction applied to those observations. A finite adaptive
query transcript repeats by taking the periods along that transcript.

For ordinary powers \(B^e\), the nilpotent part vanishes by \(e=d\)
and the invertible part is periodic. Thus separating \(e_*\) from
all later indices by these powers requires some \(d\ge m-1=332192807\).

For \(B^{2^e}\), the nilpotent part vanishes by
\(e=\lceil\log_2 d\rceil\). On an invertible Jordan block of size
at most \(d\), the unipotent part has order a power of the field
characteristic \(p\), at most \(2^{\lceil\log_2 d\rceil}\) when
\(p=2\). A nonzero eigenvalue belongs to a field of size \(p^f\)
with \(f\le d\), and its order divides \(p^f-1\). For odd \(p\),
factoring differences of squares gives
\[
 v_2(p^f-1)=
 \begin{cases}
 v_2(p-1),&f\text{ odd},\\
 v_2(p-1)+v_2(p+1)+v_2(f)-1,&f\text{ even}.
 \end{cases}
\]
One of \(p-1,p+1\) has valuation one and the other at most 31.
Consequently every dyadic sequence is periodic from
\(31+\lfloor\log_2 d\rfloor\) onward. The invertible part now has
odd order, and raising to the second power permutes its cyclic subgroup.
A matrix able to escape this bound at \(e_*\) must satisfy
\[
 31+\lfloor\log_2 d\rfloor>332192806,\qquad
 d\ge2^{332192776}.
\]
In a mixed collection at least one of the two dimension requirements
must hold for its respective kind of power.

The dyadic tail bound is sharp for powers of two \(d=2^a\), \(a\ge1\).
Take \(p=2^{31}-1\) and \(B\) multiplication by \(X\) modulo
\(X^d-X^{d/2}-1\). Then \(Z=B^{d/2}\) satisfies \(Z^2-Z-1=0\).
The discriminant 5 is nonsquare, so the two roots in
\(\mathbb F_{p^2}\) are conjugate with norm \(-1\).
Thus \(Z^{p+1}=-I\), giving \(B^{2^{30+a}}=-I\) and
\(B^{2^{31+a}}=I\). Sharpness here concerns the start of periodicity.

## Repeating the candidate progression too

One can change \(m\) and move the candidate progression along with
the observation index. Suppose the observations are already periodic
at \(e_*=m-2\). Allow also the residues of \(m\) at any fixed moduli,
and of \(2^m\), all candidates and their product in any finite list of
prime fields. Include every trial sieve prime in the list. Choose a
positive even \(T\) divisible by the common observation periods and
by \(\varphi(P_{\rm all})\), where \(P_{\rm all}\) is the product of
the entire original block. For odd fields include each \(p-1\) in
the periods. The powers of two are zero in characteristic two.

Then \(m'=m+T\) gives exactly the same modular inputs and sieve decisions.
But \(2^T\equiv1\bmod P_{\rm all}\), so
\[
 n'_j=k_j2^{m'}-1\equiv0\bmod n_j,\qquad n'_j>n_j.
\]
Every new candidate is composite. This is an existence argument for
a collision, with no requirement to compute a large totient in the
search.

## Explicit collision and replay

Take \(m=36\), the original \(k_0=1073741825\) and eight successive
multipliers. The only prime is \(n_0=73786976363557683199\).
Use fields of orders \(2,3,5,7,998244353,1004535809,2013265921\)
and \(2000000579\). For each \(p\) put \(E_p=p(p^2-1)\) and let
\(u_p\) be its odd part. In the construction above use
\[
 T=\operatorname{lcm}\big(\varphi(P_{\rm all}),
                 \{E_p,\varphi(u_p):p\text{ in the list}\}\big).
\]
For every two-by-two matrix over that field the invertible part has
order dividing \(E_p\). Ordinary powers at \(e_*\) and \(e_*+T\)
therefore agree. Also \(v_2(E_p)\le34=e_*\), so the dyadic exponents
agree modulo \(E_p\). The nilpotent parts have already vanished.
The [record](orbit_bank.json) contains the exact 261-digit \(m'\),
shared residues and both answers. For example the two Lucas trace
products modulo \(2000000579\) both give 338903954.

The [replay](orbit_bank.py) verified the first prime product by a Lucas
gcd and independent primality checks. It checked the second block by
modular divisibility at each position, and the fixed-block later gcd
at all 21 distinct original prime factors. It also found the first
periodic state directly for both sequences on 3,635 matrices across
five small fields and dimensions, and checked the sharpness examples
through dimension 32. The first run took 0.065 seconds on a low-priority
CPU thread.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B orbit_bank.py
