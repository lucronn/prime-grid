# Exact joint cancellations in the first scalar tree

The first [doubled-grid query](grid_scalar_double.md) is
\(a_h(n)\) with \(h=166096401,\ n=6989131\). One replacement takes
498,289,196 of its correction inputs down to 166,096,450. A disjoint
family of replacements saves more than \(2^{246270193}\) inputs.
The full count starts at \(5\cdot3^{h-2}>2^{263256566}\). Even the
entire family described here can remove only a tiny fraction. The
value of this first query remains open.

## A sparse relation between the two sections

Work over the binary field with \(C=C_1=\sum_j c_jx^j\). Put
\(E=\sum_j c_{2j}x^j,\ O=\sum_j c_{2j+1}x^j\). Then
\[
 O=\rho E,\qquad
 \rho=\sum_{a\ge1}x^{2^a-2}+\sum_{a\ge0}x^{3\cdot2^a-2}.
\]
Indeed the [depth-one correction](grid_read_cube.md) obeys
\(C(w^3)^8=G(w)^{1/3}(1+w^3)^{-5}\). Substituting the
[level-three identities](grid_read_modular.md) gives
\[
 G(w)=(1+w^3)^7F(w^{24}),\quad C(x)^3=F(x)/(1+x),
 \quad xC'/C=S/(1+x),
\]
where \(S^2+S=x(1+x)^3,\ S(0)=0\). Since \(C=E^2+xO^2\),
\[
 (O/E)^2=\frac{S}{x(1+x+S)}
   =\left(\frac{S+x+x^2}{x^2}\right)^2 .
\]
The second equality follows by replacing \(S^2\) in the cross product.
Thus \(y=x^2 O/E=S+x+x^2\) has constant zero and satisfies
\(y^2+y=x^2+x^3\). Summing successive squares gives the stated shifts.

## Which inputs enter the query

Let \(T=4^h,\ L=Tn+(T-1)/3\), so \(L\equiv n+h\equiv1\bmod3\).
Write \(H_h\) for the integers with at most \(h\) base-four digits,
each in \(\{0,1,2\}\). With \(f=1+x+x^2\), the
[scalar recurrence](grid_scalar_weight.md) gives
\[
 a_h(n)=[x^{2L}]f(x)\left(\sum_{k\in H_h}x^{2k}\right) C(x^3).
\]
An odd input \(c_{2i+1}\) occurs exactly when \(L-3i-2\in H_h\).
An even input \(c_{2j}\) occurs when exactly one of \(L-3j,L-3j-1\)
lies in \(H_h\). This set consists of triples starting at \(4Y\) for
\(Y\in H_{h-1}\), so the even criterion is
\[
                L-3j=4Y\ \text{or}\ 4Y+3,\quad Y\in H_{h-1}.
\]
In either digit set the low digit distributes residues equally modulo
three. This gives \(3^{h-1}\) odd and \(2\cdot3^{h-2}\) even inputs.

## One explicit cancellation

Take \(i=(L-10)/3\). The odd input occurs because \(8\in H_h\).
Replace it by the even inputs \(c_{2(i-d)}\) over the shifts \(d\le i\)
of \(\rho\). There are \(4h+41\) shifts, since
\[
 2^{21}T<i+2<2^{22}T,\qquad
 3\cdot2^{19}T<i+2<3\cdot2^{20}T .
\]
An existing even input cancels if \(10+3d\) passes the even criterion.
The three shifts \(d=0,1,4\) all fail modulo four. Every other shift
has \(10+3d=4(1+v4^t)\) for \(v\in\{3,6,9,18\}\) and \(t\ge0\).

| Position | Values of \(v\) with \(1+v4^t\in H_{h-1}\) |
|---|---|
| \(t=0\) | 3, 9 |
| \(1\le t\le h-4\) | 6, 9, 18 |
| \(t=h-3\) | 6, 9 |
| \(t>h-3\) | None |

This follows from the four base-four strings \(3,12,21,102\). Thus
\(3h-8\) already required evens disappear and \(h+49\) new ones enter.
Including the odd input, the net reduction is \(2h-56=332192746\).

## Simultaneous cancellations

Use every \(Y\in H_{h-1}\) with low digit zero and the remaining
\(m=h-2\) digits having counts
\[
       (k_0,k_1,k_2)=(85050325,45265586,35780488).
\]
These counts ensure \(Y\equiv1\bmod3\). Set \(i_Y=(L-4Y-6)/3\).
The odd input occurs since \(4(Y+1)\in H_h\). The same shift count
applies since \((i_Y+2)/T\) is between \((n-1)/3\) and \((n+1)/3\).
After the three exceptional shifts, the even offset is now
\(4(Y+v4^t)\). For \(1\le t\le h-4\) the entire addition fits in
three digit slots. The largest three-digit value allowed before adding
is \(42\), and \(42+18<64\).

For a word \(w=(a,b,c)\) of low-to-high digits, let \(s(w)\) count
the choices of \(v\) with \(a+4b+16c+v\in H_3\). In a uniform
permutation of the specified digits each window has mean
\[
 \mu=\frac{\sum_{a,b,c=0}^2
 k_a(k_b-[a=b])(k_c-[a=c]-[b=c])s(a,b,c)}
 {m(m-1)(m-2)}
 =\frac{4582271308034253446195771}{2291134829230919306650197}.
\]
Counting only these interior hits, the mean number saved per row
is at least \(g=1+2(h-4)\mu-(4h+41)>183\).

Keep a single residue class of \(Y\bmod3^{21}\). Within this class,
all replacement supports are disjoint. For ordinary shifts, a collision
would imply \(v4^t\equiv v'4^{t'}\bmod3^{21}\). The valuation at 3
and the remaining unit modulo 3 identify \(v\). After dividing by
the common factor of 3 or 9, the order of 4 is at least \(3^{18}\)
by \(v_3(4^r-1)=1+v_3(r)\) for \(r>0\). All exponents satisfy
\(0\le t\le h+9<3^{18}\), so \(t=t'\) and the original collision
forces \(Y=Y'\). The exceptional offsets are \(4Y+6,4Y+9,4Y+18\).
They differ from ordinary offsets modulo four. Equality between the
first and third would require two \(Y\)'s differing by three.

There are \(M=m!/\prod k_a!\) rows in at most \(3^{20}\) classes,
since \(Y\equiv1\bmod3\). Some class therefore saves at least
\(Mg/3^{20}>2^{246270193}\) inputs. Rows with negative gains can be
omitted. This is an existence bound. Even allowing all \(M<2^{246270218}\)
rows to save the full \(4h+42\) inputs each gives fewer than
\(2^{246270248}\) saved. This particular family cannot yield a
substantial speedup.

## Replay

The [single-thread check](grid_joint_tree.py) built \(C\) independently
from the nested cubic products and checked 131,072 odd coefficients.
It expanded three trees directly and checked the parity after every
profitable residue class, including a two-row batch. The best individual
class in each tree contained one row.

| \(h\) | \(n\) | Before | After | Bit |
|---:|---:|---:|---:|---:|
| 8 | 1 | 3,645 | 3,638 | 0 |
| 8 | 2 | 3,645 | 3,641 | 1 |
| 9 | 1 | 10,935 | 10,927 | 0 |

The replay also counted all shifts at the actual multiplier for
\(h=6,9,\ldots,60\), checked the window average by enumerating all
permutations of a smaller multiset, and bounded the full-scale
logarithms with 160-bit ball arithmetic. One run took 2.04 seconds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_joint_tree.py
~~~
