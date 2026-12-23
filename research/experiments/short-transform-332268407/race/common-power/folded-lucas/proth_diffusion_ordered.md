# Keeping both factors through an exact transfer

A sign identity gives five substitutions for changing the determinant
by a factor of four. It preserves the exact gap and needs no table
of residues. One large group of terminal states can be evaluated
by one square test per starting triple. A second construction uses
one Gaussian polynomial per group of slopes across the entire
progression. Even with these reductions an explicit search through
the groups costs far more than a direct Proth test.

[Ordered transfer](proth_diffusion_ordered.py) ·
[Shared polynomial](proth_diffusion_slope.py)

## Which coefficient is needed?

Put \(L=d4^r,\ n=1+4L\) with nonsquare \(d=4+6t\) from the
[current progression](proth_diffusion_walk.md). Write
\[
 \Delta=\sum_{t>0\ {\rm odd}}q^{t^2},\qquad
 K(z,v)=\sum_{a,c>0\ {\rm odd}}
             (z^av^c+z^{-a}v^{-c})q^{ac}.
\]
At \(m=4^j,\ j\ge1\), extracting \(z^1 q^N\) from
\(\Delta K(z,z^{-m})\) counts signed odd \(a,c\) of the same
sign with \(a-mc=1,\ ac+b^2=N\) and \(b>0\) odd. Equivalently
\(N=b^2+mc^2+c\) with signed odd \(c\). For \(N=d4^{r-j}\)
the corresponding circle point is
\[
            X=2a-1,\qquad Y=2^{j+1}b,\qquad X^2+Y^2=n .
\]
The sign of \(X\) is fixed by \(X=1\bmod4\). At these layers
\(\nu_2(Y)=j+1\). Pooling all layers is simpler. Take
\(a=(X+1)/2,\ c=(X-1)/2,\ b=Y/2\), so \(a\) is odd, \(c\)
even and \(ac+b^2=L\). Since \(4\mid L\), also \(b\) is even
and \(4\mid c\). No zero coordinate can occur since \(n=2\bmod3\)
and \(L\) is nonsquare. Odd parity of the total is necessary for
primality. Counting only points with \(\gcd(X,Y)=1\) makes the
test exact on this family, by [Gaussian factorization](proth_diffusion_cycles.md).
The transfer below evaluates the raw count modulo two. The
polynomial method below can recover and check the points themselves.

## Splitting the sign at an intermediate value

For a positive nonsquare \(D\), take the finite signed sum of
triples \(ac+b^2=D,\ ac>0,\ a,b,c\in\mathbb Z\). Give each
triple weight
\[
       \omega(a,c)=[a>0]-[-c>0].
\]
This automatically gives zero for the other triples on the same
quadratic surface. Starting from every nonzero-weight triple
\((A,B,C)\) at \(D\), the following children at \(4D\) inherit
its weight. Add coefficients of equal triples, including negative
weights.

| Condition | Children |
|---|---|
| Always | \((2A,2B,2C)\) |
| \(A\) odd | \((A,2B,4C)\), \((A,2B-A,4C+4B-A)\) |
| \(C\) odd | \((4A,2B,C)\), \((4A-4B-C,2B+C,C)\) |

When \(b\) is even, the parity of the leads selects exactly one
of the first, second-row direct or third-row direct lifts. When
\(b\) is odd, \(ac=3\bmod4\) and \(S=(a+2b-c)/4\) is an integer.
The two possible parents are
\[
  (a,(a+b)/2,-S),\qquad (S,(b-c)/2,c).
\]
Their weights telescope to \([a>0]-[S>0]+[S>0]-[-c>0]\).
A parent outside the finite sum contributes zero. All displayed
transformations preserve the required determinant ratio. This
proves the rule with signs, including cancellation of the unwanted
children.

### Pulling the exact gap back to the smaller determinant

Define \(V_D(p,q,s)\) as the signed sum at \(D\) restricted to
\(pa+2qb-sc=1\). Changing the sign of \(b\) gives evenness in
\(q\). Sending \((a,c)\) to \((-c,-a)\) negates the weight, so
swapping \(p,s\) negates \(V\). For odd \(p\) and even \(s\),
write \(P=p-2q+s\). The five substitutions reduce to three
\[
\begin{split}
 V_{4D}(p,q,s)={}&V_D(p,2q,4s)\\
    &+V_D(P,2|q-s|,4s)-V_D(P,2|q-p|,4p).
\end{split} \tag{1}
\]
The remaining two substitutions have even linear forms and
cannot contribute. Every child in (1) has \(p's'-q'^2=4(ps-q^2)\).

For an individual layer retain just the last two terms starting
at \((1,0,m)\). Since \(b\) is odd, \(b\) and \(-b\) then pair
up. The difference divided by two gives the signed count with one
middle sign. Modulo two this gives the requested layer parity.
For all layers the first step down from \(L\) uses the even
middle and odd lead, giving \(V_{L/4}(1,0,4)\).
Both signs of the middle still occur. Thus its value **modulo four**
is twice the wanted parity. Keeping only its parity would lose
the answer.

### The apparent three-state shortcut

Set \(D_m=(1,0,4m)\), \(P_m=(1+m,2m,4m)\) and \(R_m=(1+m,2,4)\).
After expanding to determinant \(d\), exactly these three states
have odd multipliers, with \(m=4^{r-1}\) for \(r\ge2\).
Indeed (1) applied to \(D_m\) gives
\(D_{4m}+P_{4m}-R_{4m}\). Under the same expansion the difference
\(P_m-R_m\) becomes
\[
        2(1+m,4m,16m)-2(1+m,4,16)
\]
in formal state notation. This proves the assertion by induction.
At \(d=58,\ r\ge6\) none of those three odd-multiplier states has
a hit. For \(D_m,R_m\) the large coefficient dominates since
\(1\le |A|,|C|\le58,\ |B|<8\). For \(P_m\) the equation gives
\(A=1\bmod m\), hence \(A=1\) and then \(1+4B-4C=0\), impossible.
The information that survives is in states with multiplier two.
At \(r=12\) one point survives at a prime, while \(r=11\) gives
two points and the parity cancels.

| \(r\) | Distinct nonzero states modulo four | Points | Result modulo four |
|---:|---:|---:|---:|
| 3 | 5 | 0 | 0 |
| 4 | 11 | 1 | 2 |
| 5 | 25 | 2 | 0 |
| 7 | 135 | 2 | 0 |
| 11 | 3,431 | 2 | 0 |
| 12 | 7,491 | 1 | 2 |
| 14 | 35,007 | 0 | 0 |

### Skipping an exponential group of states

The subfamily with last entry \(s=4^r\) is explicit. Only the
first two children in (1) can occur along such a path. At the
last use of the third child the valuation of \(s\) resets to two
since \(p\) is odd. Subsequent steps cannot restore the missing
powers of two. For the first two children the ratio \(q/s\)
moves to either half its value or half its complement. With
\(J=2^r\) the resulting states are
\[
 (1+4h^2,\ 2Jh,\ J^2),\qquad 0\le h\le J/4 .
\]
Both endpoints occur once and each interior state twice, by
induction on this two-branch map. Thus an explicit table of the
unpruned mod-four states has at least \(2^{r-2}+1\) entries.

For any fixed seed triple \((A,B,C)\) the equation becomes
\[
           (2Ah+JB)^2=dJ^2-A(A-1).
\]
Test the single square, then test at most two possible values of
\(h\) for integrality and range. For the actual \(d=58\) input,
\(dJ^2-\lfloor J\sqrt d\rfloor^2\) has 166,096,405 bits, while
\(0\le A(A-1)\le3422\). The whole group of
\(2^{166096400}+1\) terminal states contributes zero. This
uses the [full-size remainder](proth_diffusion_cycles.md).
The replay checked the group explicitly at 13 scales and also at
\(d=70,r=7\), where its contribution is two modulo four.
This removes one group of states, with the other branches still
open. No candidate is excluded by this observation.

## Sharing a polynomial across the candidate list

Put \(W=2^e,\ e=332192807,\ H=2^{28},\ n=1+Wh,\ 1\le h<H\).
This interval contains every actual multiplier \(h=2+3t\).
For a circle point let \(Z=X+iY\) and select \(X=1\bmod4\).
Take a prefix modulus \(B=2^b,\ 3\le b<e\). The slope
\(\sigma=(Y/2)((X+1)/2)^{-1}\bmod(B/2)\) is even and determines
\[
    Z_0=\frac{1-\sigma^2+2i\sigma}{1+\sigma^2}\pmod B .
\]
Indeed, writing \(A=(X+1)/2\) gives
\(A(A-1)+(Y/2)^2=(n-1)/4\), hence
\(A(1+\sigma^2)=1\bmod(B/2)\).
Conjugation identifies \(\sigma\) and \(-\sigma\), leaving
\(B/8+1\) representatives. Center both coordinates of \(Z_0\).
One choice of the sign of \(Y\) now gives
\(Z=Z_0+BT\) with \(T\in\mathbb Z[i]\) and
\[
  |T|\le\sqrt{WH}/B+1/\sqrt2\le2^u,\qquad
  u=\max(1,\lceil(e+28)/2\rceil-b+1).
\]
For the small runs replace 28 by the chosen label bit count.

### The root condition

Seek a nonzero Gaussian-integer polynomial \(P(T,h)\), of degree
at most \(m=2k\) in \(T\) and \(D\) in \(h\), vanishing to total
order at least \(k\) at the fixed rational point
\((-Z_0/B,-1/W)\). Require the absolute coefficient sum weighted
by \(2^{ui}H^j\) on monomials \(T^i h^j\) to be less than
\(W^{k/2}\). At a genuine
representation the two offsets from the rational point are
\(Z/B\) and \(Z\bar Z/W\). Every Taylor term is divisible by
\(Z^k\) after clearing powers of two, which are coprime to the
odd norm. Thus \(Z^k\mid P(T,h)\) in \(\mathbb Z[i]\). Its
magnitude is less than \(W^{k/2}<|Z|^k\), forcing exact zero.

If specialization at \(h_0\) gives the zero polynomial, divide
out all factors \(h-h_0\). This preserves the order condition
since \(h_0\ne-1/W\), and preserves the bound by the reverse
triangle inequality
\(\|(h-h_0)Q\|\ge(H-|h_0|)\|Q\|\).
The replay uses the first nonzero Taylor coefficient at \(h_0\).

Clear denominators in \(P((Z-Z_0)/B,h_0)\) and multiply by its
coefficientwise conjugate. Factor the resulting integer polynomial.
Every desired point gives a monic irreducible quadratic
\(Z^2-2XZ+n\) since \(Y\ne0\). Test its integer coordinates,
slope and norm directly. This returns all the points for that
prefix and label. The loop over labels is explicit.

### A finite bit bound for the lattice

There are \(V=(m+1)(D+1)\) Gaussian coefficients and
\(C=k(k+1)/2\) complex Taylor conditions. For order \((a,c)\),
\(a+c<k\), clear the Taylor coefficient by \(B^{m-a}W^{D-c}\).
The entry at \((i,j)\) for \(i\ge a,\ j\ge c\) is
\[
 \binom ia\binom jc(-Z_0)^{i-a}(-1)^{j-c} B^{m-i}W^{D-j}.
\]
Use real and imaginary coordinates for each row and column. Give
each coefficient two diagonal entries \(2^{ui+28j}\) and append
the cleared Taylor conditions multiplied by \(2^\lambda\),
\(\lambda=\lceil ek/2\rceil\). A row-lattice vector shorter than
\(W^{k/2}\) has zero in the appended coordinates.

For a bound on covolume, factor the diagonal out of the rows.
If the remaining basis is \([I\mid R]\), its squared covolume
is \(\det(I+R^\mathsf T R)\). Each column of the augmented
matrix \([I;R]\) here has length at most \(2^A\) for
\[
 A=\lambda+bm+eD+m+D+\operatorname{bitlength}(2V)+1,
\]
since \(|Z_0|\le B\) and the two binomial factors are bounded
by \(2^{m+D}\). Hadamard's inequality bounds the geometric
mean of the Gram–Schmidt lengths by \(2^{uk+14D+CA/V}\).
The usual \(\delta=3/4\), size-reduced LLL first-vector bound
in rank \(2V\), followed by Cauchy–Schwarz on the weighted
coefficients, therefore suffices when
\[
 uk+14D+\lceil CA/V\rceil+
 \lceil(2V-1)/4\rceil+\operatorname{bitlength}(V)
 <\lfloor ek/2\rfloor .
\]
The replay computes the following strict margins with integer
arithmetic. The full-size lattices are theoretical. The small
runs verified the norm and every Taylor condition directly.

| Prefix bits \(b\) | Order \(k\) | \(D\) | Real rank | Margin in bits |
|---:|---:|---:|---:|---:|
| 86,000,000 | 20 | 2,048 | 168,018 | 2,381,021 |
| 83,520,000 | 256 | 131,072 | 134,480,898 | 2,317,515 |

The smaller prefix gives **\(2^{83519997}+1\)** distinct groups,
each sharing one polynomial. This is a reduction from scanning
coordinates of size roughly \(2^{166096405}\). Constructing one
lattice at the smaller prefix would already exceed the available
memory with the dense implementation.

### Can one polynomial cover many more prefixes?

At both parameter choices the same polynomial in the same
\(T,h\) coordinates can satisfy the above conditions for at most
two distinct centered residues \(Z_0\). Divide out the maximal
power \((1+Wh)^a\), leaving \(Q\) whose specialization at
\(-1/W\) is nonzero. Division is integral by primitivity.
If \(a\ge k\) the weighted norm is at least \((WH-1)^k\),
too large. Otherwise three distinct points would force
\(\deg_T Q\ge3(k-a)\) by their multiplicities in that specialization.
The norm of \(P\) is then at least
\((WH-1)^a 2^{3u(k-a)}>W^{k/2}\), since \(6u>e\).
This confines the specific Taylor and norm certificate. Different
coordinates, joint cancellation or a different root criterion
would need their own analysis.

## Controls and cost

The ordered transfer agreed with circle enumeration and separate
signed sums for 60 settings at \(d=2,6,10,14,58\), \(j=1,2,3\),
and \(N=d4^k,\ k=2,\ldots,5\). The \(r=5\) cancellation
recovered \((487,20),(295,388)\) up to the canonical real sign.

The [earlier collision](proth_diffusion_weighted.md) has different
exact \(j=1\) coefficients. For \(r=45\), the base-3 Proth test
and FLINT certify the prime and Cornacchia gives
\((525975762176665,102720916647412)\).
For \(r=1359129\), the inert prime 3,527 divides the integer
exactly once, excluding every circle point. These independent
arguments establish the coefficients. The explicit recurrence
was tested at the smaller scales in the table.

For the lattice test, every one of 4,097 slopes at \(e=29,b=15\)
gave an order-one certificate with degrees \(2,1\) over the
labels 1 through 7. The counts were \(0,24,0,0,0,1,0\).
The sets agreed exactly with direct enumeration. The shared
calculation took 1.251 CPU seconds against 0.0088 seconds directly.
A separate prefix at \(e=43,b=21,\sigma=0\) recovered the five
points \((1,i2^{22})\) at \(h=2i^2,\ 1\le i\le5\).

At the following primes the replay supplied just the slope of
a known point, then built a polynomial for all 31 labels and
recovered that point at label 29. These tests measure recovery
after selecting one prefix. They omit the cost of finding it.

| Exponent | Supplied prefix bits | Order | CPU seconds |
|---:|---:|---:|---:|
| 93 | 39 | 1 | 0.00188 |
| 143 | 50 | 2 | 0.09835 |
| 245 | 85 | 2 | 0.25559 |
| 391 | 136 | 1 | 0.01178 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_ordered.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_slope.py
~~~

One low-priority M4 thread used 0.896 CPU seconds inside the
ordered replay, 1.14 seconds elapsed and 48,529,408 bytes peak
RSS. The slope replay used 1.633 CPU seconds, 1.94 seconds elapsed
and 41,533,440 bytes peak RSS. No Colab or GPU time.
