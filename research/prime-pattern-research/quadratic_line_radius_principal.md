# One primitive multiplicative trace on the radius

## Protocol · 2026-12-18

Use the [dyadic rectangles](quadratic_line_radius_boxes.md)
on \(X=2^a,\ A=X-1,\ N_t=A^2-X(Lut)^2\).
Put \(Q=3^b\) at the first power above \(X^2\),
\(h=Q/3,\ d=h/3\). Check by ball logarithms that
\(b=209590343=3\bmod4\). Normalize units up to
sign in base four. Test one common product polynomial
at a primitive \(h\)-th root before any draw.

* In characteristic two use the [trailing-bit
  selector](quadratic_line_radius_orientation.md) and
  require equal factors modulo eight. Predict that
  one shifted primitive trace gives every divisor
  bit. Derive the two relative traces with the
  32-bit decoder tags. Test dropping a conjugate
  and squaring the tags. Check a smaller common
  field literally at order nine.
* In characteristic four take all odd first factors
  with the character of minus two and require equal
  residues modulo four. Try two evaluation shifts,
  then one exact division by two. Test cancellation
  of every complete period of bulk shells by
  reflection. Include the exceptional endpoints.
* Drop one ternary level and increase the product
  precision to five binary digits. Require the same
  weighted outputs after accounting for the sign
  quotient. Bound how many entries of a central
  prefix survive in a primitive field basis. Charge
  input generation, the extension, the final
  trace and the proof paths.
* On \(k=2,3,\ a=2k+1,\ L=1,7\) and odd
  \(u\le11\), test every nonempty list of odd
  slopes. Compare the actual weighted outputs
  with factor pairs and independent ideal counts,
  applying the content sign to each miniature
  label. At \(b=2,\ldots,7\) test all virtual
  unit addresses \(1\bmod8\) below \(Q\) for
  aliasing and require a failure at even \(b\).
  For the shorter period use all units \(1\bmod32\)
  below \(Q\) at \(b=7\). For the reflection
  use \(b=2,3,4\) and a complete period of
  paired shells at each conductor. One low-priority
  local thread, tiny inputs, no training, accelerator,
  cloud or target-size powers.

## A common polynomial on the principal units

Let \(a=166096417\). Write \(N=N_t\), where \(t\)
is any of the 8,192 positive odd slopes of the
[complete radius](quadratic_line_radius.md).
All labels are positive nonsquares below \(X^2\),
and \(N=1\bmod32\). Since \(X=-1\bmod3\),
\(N=1+(Lu t)^2\bmod3\) is a unit. Write
\(\delta=\pm1\) for this residue. Put
\[
 Q=3^b>X^2,\qquad h=3^{b-1},\qquad d=3^{b-2}
\]
with the minimal \(b\). The logarithm comparison gives
\(b=209590343=3\bmod4\). In particular \(Q=3\bmod4\).

Every unit \(v\) modulo \(Q\) has a unique expression
\(v=\pm4^{\ell(v)}\bmod Q\) with exponent modulo
\(h\). Indeed
\[
       4^{3^i}=1+3^{i+1}\bmod 3^{i+2}
\]
by cubing successively from \(i=0\).
This proves the order and gives \(4^d=1+h\bmod Q\).
The order of two modulo \(h\) is \(2d\), using
the order of four and reduction modulo three.
Thus the primitive \(h\)-th roots form one orbit
over the binary field. These facts use only the
fixed powers of three.

Take the [rectangle domain](quadratic_line_radius_boxes.md)
\[
 \mathcal B=\{(v,w):v,w>0\text{ odd},\quad
       3\nmid vw,\quad
       \lfloor\log_2 v\rfloor+\lfloor\log_2 w\rfloor<2a\}.
\]
It contains every factorization needed at the
labels. Every product is less than \(2X^2<2Q\).
Using the [selector](quadratic_line_radius_orientation.md)
\(D=\{2^\lambda(4j+1)\pm1:\lambda\ge2,\ j\ge0\}\),
form over the binary field
\[
 R(z)=\sum_{\substack{(v,w)\in\mathcal B,\ v\in D\\v=w\bmod8}}
                 z^{\ell(v)+\ell(w)}\pmod{z^h-1}.
\]
For each shell \(2^j\le v<2^{j+1}\), separate the
four odd residues modulo eight, multiplying the
shell sum by the corresponding prefix \(w<2^{2a-j}\).
For an odd integer \(v\), \(v^{-1}=v\bmod8\),
so the filter selects exactly \(vw=1\bmod8\).
Every desired factor pair contributes once.

## Recovering one bit with no lower conductors

Among positive odd products below \(2Q\) in the
class \(\pm N\bmod Q\), the two possibilities are
\(N\) and \(2Q-N\). The second is \(5\bmod8\).
At the neighboring class \(\pm(N+2h)\bmod Q\),
the odd possibilities \(N+2h\) and \(4h-N\)
are both \(3\bmod4\). Thus
\[
 [z^{\ell(N)}]R=\tau(N)/2\bmod2,\qquad
 [z^{\ell(N+2h)}]R=0.
\]
The exponents differ by \(2\delta d\bmod h\)
since \((N+2h)/N=1+2\delta h\bmod Q\).
This uses \(h^2=0\bmod Q\).

Let \(\xi\) have order \(h\) and
\(F=\mathbb F_{2^{2d}}\). For any integer \(i\),
\[
    \operatorname{Tr}_{F/\mathbb F_2}(\xi^i)
          =[i=d\text{ or }2d\bmod h] .
\]
Indeed the primitive sum is the complete sum
at order \(h\) minus the one at order \(d\).
As both orders are odd the two cancel when
\(h\mid i\). Consequently the binary answer is
\[
 \boxed{\quad c_t=\operatorname{Tr}_{F/\mathbb F_2}
            \left(\xi^{e_t}R(\xi)\right),\qquad
           e_t=-\ell(N_t)-\delta_t d .\quad}
\]
The two retained positions are precisely the label
and the known zero above. This is an exact
contraction to a single primitive orbit over
\(\mathbb F_2\) for every slope and batch.

### Keeping the 32-bit weights

Let \(K=\mathbb F_{2^{32}}\),
\(E=\mathbb F_{2^{32d}}\), \(Z=R(\xi)\) and
\(\beta_t=\alpha^{t^2}\) with
[the decoder phase](quadratic_line_radius_code.md).
For the ordinary divisor word take \(a_t=\beta_t\).
To match the odd-coordinate marker, take
\(a_t=\beta_t[\gcd(A,Lu t)=1\bmod4]\) by the
[content sign](quadratic_line_fourth.md). At
the target the gcd is common to the batch.
Every label in a batch with nonunit gcd is composite.

The intersection of \(F\) and \(K\) is \(\mathbb F_4\).
On \(F\) the relative trace \(E/K\) agrees with
\(F/\mathbb F_4\), since the \(2^{32}\)-power
map runs through the \(d\) powers of the fourth-power
map in a different order. There are two orbits over
\(K\), represented by \(\xi\) and \(\xi^2\). The exact
weighted answer is therefore
\[
    \boxed{\quad
    \operatorname{Tr}_{E/K}\left(
       Z\sum_t a_t\xi^{e_t}
             + Z^2\sum_t a_t\xi^{2e_t}\right).
    \quad}
\]
Both terms use the same \(a_t\). Squaring a weighted
sum would also square its tags. For a basis check,
put \(\omega=\xi^d\). The polynomial \(z^d-\omega\)
has \(\xi\) as a root and its degree equals the
orbit size over \(K\), proving irreducibility there.
The relative trace on a monomial is zero unless
\(d\mid j\), when it is \(\omega^{j/d}\). Once \(Z\)
is supplied, only the three coefficients of \(R\)
in the selected residue modulo \(d\), or their
two reduced basis coefficients, enter each label.

### One ternary level lower

At \(Q'=Q/3,\ h'=Q/9,\ d'=Q/27\) use the same
selector and impose \(vw=1\bmod32\) by choosing
the cofactor residue inverse to that of \(v\).
Call the resulting polynomial \(R'\) in the
smaller sign quotient. The number of residue
classes increases from four to sixteen.

For a potentially contributing product \(m\)
we must have \(m=\pm N\bmod h'\). In the
positive case \(m-N\) is a multiple of \(32h'\),
whose magnitude exceeds \(2X^2\) unless zero.
In the negative case \(m+N=rh'\) with \(0<r<27\).
Since \(h'=3\bmod16\) and \(m+N=2\bmod32\),
the only possibility is \(r=22\). This extra
product lies in the sign class of \(N-h'\)
modulo \(Q'\). Its log is
\(\ell'(N)-\delta d'\). Hence the shorter trace
uses the shift
\[
                    e'_t=-\ell'(N_t)+\delta_t d'.
\]
It retains the desired address and discards the
only possible extra one. The basis is a third
as long. A further decrease in period requires
another check of the omitted lifts.

## A second construction with a four-valued coefficient

Work in the unramified ring
\((\mathbb Z/4)[z]/(1+z^d+z^{2d})\) with the same
notation \(\xi\) for the class of \(z\). The
cyclotomic polynomial is irreducible modulo two by
the order calculation. Its roots lift uniquely since
\(h\) is odd. Frobenius acts by \(\xi\mapsto\xi^2\)
on the root and fixes the base ring. For a general
ring element apply this automorphism to its monomials.

Use every pair in \(\mathcal B\) with \(v=w\bmod4\),
including \(v=1\), and weight it by
\[
   \rho(v)=(-2/v)=
     \begin{cases}1&v=1,3\bmod8,\\-1&v=5,7\bmod8.\end{cases}
\]
Write \(U(z)\) for the weighted polynomial in the
same log exponents as \(R\). Interchanging the
factors preserves the rectangle domain. At a product
of class one modulo eight the two weights agree
and sum to two modulo four for a distinct pair.
At class five they are opposite, and there is no
diagonal square there. Products of class three or
seven are absent. The full coefficient at \(\ell(N)\)
is therefore \(2c_t\bmod4\), and the one at
\(\ell(N+2h)\) is zero.

Let \(\mathop{\rm Tr}_4\) sum the \(2d\) primitive
conjugates over the base ring. For each monomial the
trace equals \(h[h\mid i]-d[d\mid i]\) at exponent
\(i\). This is the difference of the two root sums,
valid over the ring since each nontrivial odd-order
root has unit difference from one. Consequently
\[
  2c_t=
     h^{-1}\mathop{\rm Tr}_4\!\left(
       (\xi^{-\ell(N_t)}-\xi^{-\ell(N_t+2h)})U(\xi)\right)
                            \pmod4 .
\]
The lower-conductor term cancels in the difference
because the two indices agree modulo \(d\). The
factor \(h\) is odd. Convert the even base-ring
answer to a bit by the map \(0\mapsto0,\ 2\mapsto1\),
then apply the original tags.

### Complete periods of shells

For \(\epsilon=\pm1\), write \(P_j^\epsilon\)
for the sum of \(\xi^{\ell(v)}\) at positive
\(v<2^j,\ v=\epsilon\bmod4,\ 3\nmid v\).
Write \(W_j^\epsilon\) for the corresponding
sum with weight \(\rho(v)\).
The identity \(2^h=-1\bmod Q\) follows from the
order of two. Reflecting about the endpoints
whose sum is \(2^{j+h}+2^j\) gives
\[
 \begin{array}{ll}
 P_{j+h}^\epsilon=-P_j^{-\epsilon},&j\ge2,\\
 W_{j+h}^\epsilon=\phantom{-}W_j^{-\epsilon},&j\ge3 .
 \end{array}
\]
Indeed the full interval is a multiple of \(4Q\)
or \(8Q\), respectively. The first complete sum is
twice a complete geometric sum at \(\xi\). In the
second, translation by \(4Q\) changes the weight's
sign. Both complete sums vanish. The reflected tail
has the same normalized log, the opposite residue
modulo four and, in the weighted case, the opposite
weight. This proves both relations including their
different lower endpoints.

For \(s=2a\), put
\[
    S_j=\sum_{\epsilon=\pm1}
       (W_{j+1}^\epsilon-W_j^\epsilon)P_{s-j}^\epsilon .
\]
Thus \(U(\xi)=\sum_{0\le j<s}S_j\) and
\(S_{j+h}=-S_j\) whenever \(j\ge3\) and
\(s-j-h\ge2\). Any complete block of \(2h\)
shells in \(3\le j\le s-2\) disappears.
The identity is available at every nontrivial
conductor with its own \(h\). At the one required
primitive conductor \(h>2a\), so **no full
block fits**. At the trivial character the
complete geometric sum does not vanish. The
two-shift trace already removes this character.

## Surviving work

There are \(2a-1\) candidate shells for the binary
selector, with up to four residue products each.
The second method has \(2a\) shells and two
products per shell. The masks for the final
traces use 8,192 addresses and their tags per
batch. The input polynomials can be shared
across all 1,024 batches. This description still
requires construction of the principal-unit
prefix sums and their products.

In the central shell \([X/2,X)\), take just the
integers \(v=3\bmod16,\ 3\nmid v\). All belong
to \(D\), and there are at least \(X/48-1>X/64\)
of them. Take the matching cofactor prefix
\(w<2X,\ w=3\bmod8,\ 3\nmid w\). Its length
also exceeds \(X/64\). In either of these inputs,
and even in the entire residue channel containing
it, no two distinct positive integers have equal
logs modulo \(d\). Such equality would give
congruence up to sign modulo \(h\), impossible
since their sum is below \(4X<h\).

Reduction modulo \(1+z^d+z^{2d}\) therefore
retains at least one independent basis position
per term. Reduction in \(E\) by \(z^d-\omega\)
has the same property over \(K\). Each central
input is nonzero, and so is this individual
product. The assertion concerns the separate
inputs, before sums of products and final traces.

The degree over the binary field is
\[
                 2d=2Q/9>2^{332192831}.
\]
Even an explicit sparse list for the indicated
central input would have more than
\(2^{166096411}\) occupied positions. At 320
decimal GB/s, reading a single bit per position
would take more than \(2^{166096344}\) years.
These counts leave implicit evaluations open.
The relative trace only needs two basis
coefficients per requested residue. The next
test would have to acquire those coefficients of
the **product** directly, including cancellation
between different residue channels. Full-cycle
reflection and the shorter period still leave
that cost unpaid.

The [complete-radius model](quadratic_line_radius.md)
allows 17,950–20,120 seconds per batch after
the preparation, decoding, reserve and two proof
paths. Its .50539735 floor remains conditional
on the proposed batch mean. Direct testing in
this family is projected at 455,418–683,154
T4-years for half odds. No speedup is credited.

## Replay

The [one-core check](quadratic_line_radius_principal.py)
gave \(2a\log 2/\log3=209590342.893824068\)
to the displayed precision. On the virtual
addresses it verified 207 clean lifts at odd
levels and found 69 mirror aliases at even
levels. All 46 shorter-period checks passed.
It also tested the relative trace on every
order-nine monomial in the small extension.

The two actual product tables used 29,842
unit pairs. All 18 labels across ten miniature
batches agreed by the binary trace, the
characteristic-four difference and factor
enumeration. The sign-corrected words matched
the independent ideal calculation. The shorter
rule applied at five labels. Omitting either
conjugate or squaring the tags of the second
term changed eight of ten words in each test.

All 342 valid prefix identities passed. All 39
shell pairs were individually nonzero and
cancelled on addition. Starting the reflection
one level too early failed in six checks. The
M4 used .41 CPU seconds, .48 wall seconds
and 60,260,352 bytes peak RSS. Independent
target-scale evaluation remains open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_principal.py
~~~
