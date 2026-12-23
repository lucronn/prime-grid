# Separated parity masks and the cost of repeated zero replies

## Protocol · December 21, 2026

The [compact one-sided bit](gfn_single_tag.md#a-finite-mask-for-each-trial)
has a short seed. Test whether the **mask coefficients**
can be separated into functions of a low and a high
block of k for \(q=1+2^{24}k\). First test the binary
matrix over the full progression. Also impose a fixed
small-prime wheel and the candidate-specific quadratic
sign. The domain here permits composite q. An identity
restricted to actual progression primes could have a
different rank. Even rank one leaves the question of
summing the unknown strike indicators.

An independent prime-researcher supplied a hyperplane
minor for the reciprocal mask and a wheel construction.
Check the predicted exact rank \(2^{126}\) for a
nonzero direction and \(x\notin\{0,1\}\). Verify
the physical bounds and a smaller exhaustive control.
Then replace the mask by a product of independent
binary masks on the two blocks. Predict conditional
rejection at least \(((1-\epsilon)/2)^2\) for any
nonempty support of at most 7,572,564 positions.
Check the small panel and reprice the annual threshold.
Give the product implementation 78 consecutive zero
tests per tag and 30,000 calls of slack above 4M.

Test a converse for every sequence of separated masks,
including randomization and adaptivity on prior replies.
Allow a nonempty support of four positions forming a
rectangle. Predict that t rank-one masks miss at least
one rectangle with probability close to \((3/4)^t\),
and that for ranks \(r_i\) the bound becomes
\(\prod_i(1+2^{-r_i})/2\) with a small correction for
repeated indices. Reject on any failed exact matrix
or repeated-mask check. This is a demand on a filter
robust over all sparse supports. Arithmetic of actual
prime divisors can restrict which supports occur.

## A third choice before the comparison

Both the prime-researcher and the parent proposed
additive exponents to separate all bit cuts. Freeze
the following variant before measuring. Use
\(p=2^{107}-1\) and the binary field of degree 193
with modulus \(Z^{193}+Z^{15}+1\). The preliminary
FLINT checks confirmed both moduli. Choose t uniform
modulo p and z uniform in the binary field, and use
a uniform linear functional L. The proposed mask is
\[
 e(k)=\sum_{j=0}^{d-1} k_j(t^j\bmod p),\qquad
 w(k)=L(z^{e(k)}),\qquad d=166596419.
\]
Here d is a generous bound on the number of bits in k,
and the final sum is an integer. For any nonempty
support, try to isolate one of its positions rather
than preventing every possible collision. Predict an
exception probability below \(2^{-55}\), retaining
the previous 32-trial cap with binary rank at most
193 across **every partition**. Require a positive
control where reducing e modulo p at the end breaks
the multiplicative separation. Use a small-field test
checking all parameters on short inputs and the same
reduced panel, in ascending order, with independent
Random seeds 20261222062 (product) and 20261222063
(exponent). Use the low four bits of k for the first
block on the reduced inputs. The cost comparison
must include membership in the rejection set.

## Exact rank of the first mask

Use the [reciprocal construction](gfn_single_tag.md#a-finite-mask-for-each-trial).
Write \(P_q(x)\) for evaluation of the binary expansion
of q at x. For \(x\ne0,1\), its powers from 0 to 126
are a basis since 127 is prime and x is outside the
binary subfield. Thus two disjoint blocks of 127 free
bits each, with other bits fixed, turn \(y+P_q(x)\)
into \(u+v\) after separate permutations of rows
and columns. Write \(f(z)=L(1/z)\) with \(f(0)=0\)
and L a nonzero binary linear functional.

Over the binary field the matrix \(A_{u,v}=f(u+v)\)
satisfies \(A^2=0\). Off the diagonal the summands
cancel in pairs. On the diagonal the weight of f is
\(2^{126}\), even. Thus rank is at most \(2^{126}\).
For the other direction the prime-researcher supplied
a half-size invertible minor. Choose a with \(L(a)=1\)
and let H be the hyperplane \(\operatorname{Tr}(az)=0\).
Its root polynomial is proportional to
\(\sum_{j=0}^{126}(aZ)^{2^j}\), which splits with
distinct roots. Divide by Z. The ratio of the linear
and constant coefficients gives
\[
            \sum_{z\in H,\ z\ne0}1/z=a^2/a=a.
\]
Consequently f has odd weight on H. With indices
restricted to H the same matrix square is the identity.
The full rank is exactly \(2^{126}\).

### Wheel and sign restrictions

This minor fits across the cut at bit 83,000,000 of k,
even imposing the [shift-four sign](gfn_sign_prefix.md#conditional-law-and-variance)
and a small-prime wheel. The 17,983 odd primes through
200,000 multiplied by the odd part of D have product
\(W<2^{287880}\) by the [upper endpoint](gfn_shift_four.md#inventory-and-the-shared-calculation).
Let \(e=300000,\ s=600000\). Take \(C=W\) if
\(P_W(x)\ne0\), and otherwise \(C=W(2^e-1)\).
The latter has high block \(W-1\) and low block
the e-bit complement of \(W-1\). Since W is odd,
\(P_{W-1}(x)=1\) in the exceptional case. Hence
\[
 P_C(x)=(1+x^e)(1+1/(1+x))\ne0.
\]
Here \(\gcd(s,2^{127}-1)=1\), so neither \(x^e\)
nor \(x^s\) equals one, and \(x^s\) also has degree 127.

Use independent \(U,V=\sum_{j=0}^{126} b_j 2^{sj}\)
with binary digits and set
\[
 k=2CU+2^{83000000}(CV+W2^{127s}).
\]
All copies of C occupy disjoint blocks since \(C<2^s\).
The low part stays below the cut. Each side maps
bijectively onto the field by the basis argument.
The resulting \(q=1+2^{24}k\) are above \(2^{44}\),
below \(2^{159500025}<\sqrt N\), and one modulo W.
They pass the wheel, and k is even so the sign matches.
The rank calculation is on these formal positions.
Primality of the positions and the actual strike pattern
can impose additional restrictions.

## A product of two masks

For a fixed split, regard the rejection set as a binary
matrix B. Draw independent reciprocal masks a and b on
its row and column indices. Use the parity \(a^\top B b\).
For any nonzero column of B the first projection is
nonzero there with probability at least
\(\alpha=(1-\epsilon)/2\), with the same size and
degree bounds as before. Whenever the projected row is
nonzero, the independently sampled b gives a one with
probability at least \(\alpha\). Thus a rank-one mask
rejects a nonempty set with probability at least
\(\alpha^2\). Index zero is allowed. With ideal uniform
binary vectors the exact probability is
\((1-2^{-\operatorname{rank}B})/2\), by the size of
the kernel of B.

### A converse even for adaptive masks

Consider a filter needing t zero answers for acceptance.
Fix its coins and follow the all-zero path, padding
earlier acceptance with empty masks. For a prime the
answers are always zero. Let the mask at step i have
binary rank at most \(r_i\). Factor its coefficients
as dot products of row and column labels of length
\(r_i\). A four-position rectangle on two rows and
two columns has zero parity at that step when the
two label differences are orthogonal.

Draw row indices and column indices independently
with replacement. Given the column pair, let a count
the steps at which the column labels differ. The
row pair needs to agree on a binary vector of length
a, formed by taking the dot products with the selected
column differences. Its collision probability is at
least \(2^{-a}\) by Cauchy–Schwarz. Average over the
columns. Since
\[
 2^{-a}=\prod_i(1+[\text{column labels equal at i}])/2,
\]
expand the product. For each subset of steps the
collision probability on the concatenated labels is
at least \(2^{-\sum r_i}\) over that subset. Therefore
the average miss probability is at least
\(P=\prod_i((1+2^{-r_i})/2)\).
This allows any dependencies between the masks.

For a square of side n the probability of a repeated
row or column is \(u=1-(1-1/n)^2\). These cases always
miss. Remove them, then average over the coins.
Some genuine four-cell support has miss probability
at least \((P-u)/(1-u)\). For \(n=2^{127}\) and
77 rank-one masks this is above \(2.39727\cdot10^{-10}\).
The previous 32-bit per-row allowance is below
\(2.329\cdot10^{-10}\). Thus 77 cannot meet the
uniform requirement. The two-mask construction with
78 calls achieves it. The argument includes the
wheel-compatible rectangle of positions, with no
claim that a physical candidate realizes that support.

## Short seed with low rank across all cuts

For any nonempty fixed rejection set choose one anchor
\(k_*\) in the proof. For each other k the difference
of the two binary polynomials is nonzero modulo p and
has degree at most \(d-1\). Equality of their **integer**
exponents e implies equality modulo p, so the chance
of an anchor collision is at most \((S-1)(d-1)/p\)
where \(S=7572564\). The remaining exponents may collide
arbitrarily. The anchor monomial still appears exactly
once in the binary-field polynomial
\[
                 G(Z)=\sum_{k\text{ struck}}Z^{e(k)} .
\]
It is nonzero and has degree at most \(d(p-1)\).
Use \(0^0=1\) including at t or z zero. Random z and
a fresh linear projection give a bad-seed bound
\[
 \epsilon'=\frac{(S-1)(d-1)}{p}+\frac{d(p-1)}{2^{193}}
 <9.929\cdot10^{-18}<2^{-56}.
\]
The chance of a zero reply is at most \((1+\epsilon')/2\).
The parameters use 107 bits for t (resample the single
excluded word) and 193 each for z and L, or 493 stored bits.

For **any** partition of the address bits write
\(e=e_1+e_2\) by splitting the integer sum. With
\(u=z^{e_1},v=z^{e_2}\) the mask is \(L(uv)\),
a binary bilinear form on two 193-dimensional vectors.
Its rank is at most 193. The same parameters work
across all such cuts. The full sum over all bit strings,
with arbitrary bits fixed, is particularly simple.
Multiply the fixed one-bit weights and one factor
\(1+z^{t^j\bmod p}\) per free bit. The desired sum also
contains the unknown rejection indicator at each
position. That additional weight prevents direct use
of this product identity.

## Charges and comparison

Use the same [one-job prices and occupancy](gfn_single_tag.md#annual-sensitivity-for-one-deterministic-proof).
With \(M=3271642\), rejection lower bound a, t consecutive
zero replies and cap \(A+t\), deduct \(M(1-a)^t\) and
\(\exp(-2(Aa-M)^2/A)\) in addition to the annual loss
allowance. The product arm uses \(A=4M+30000\) and
the exponent arm \(A=2M+20000\).

| Mask | Cap | False tag upper | Cap risk upper | Stressed net lower | Slower s/call |
| --- | ---: | ---: | ---: | ---: | ---: |
| Product | 13,116,646 | .000588227 | .000188401 | .528392680 | 1.987288 |
| Exponent | 6,563,316 | .000761739 | .000000000000059 | .528407569 | 3.971553 |

The corresponding historical ceilings are 2.008430 and
4.013805 seconds including all data acquisition. The
two nominal probability bounds exceed the stressed ones.
These figures require an evaluator within the given cap.

Both masks kept all 16 primes and rejected 21 composites
in the same small panel. The product arm took 1,335 calls
and 129,024 modular checks. The exponent arm took 548 and
52,290. Ordinary screening used 2,224 checks. Reusing
the full vector would cost 3,782 checks before mask work.
The new factorization of coefficients supplies no
demonstrated way to avoid that calculation. The next
test should address the joint weighted sum, including
how a proposed computation recognizes prime positions
and nonzero indicators.

## Reproduction

The [driver](gfn_tag_rank.py) checked 240 translation
matrices, 50,625 pairs of rank-one masks, all 511
nonempty three-by-three supports and 20,480 exponent
splits. A final modular reduction broke 1,878 product
identities. The prime-researcher independently checked
1,944 wheel cases including 42 fallback multipliers,
972 hyperplane minors, 696 small supports, 3,854
isolated-anchor tests, 1,018 collisions and 57,344
product checks. A Lucas–Lehmer check of p agreed
with FLINT. The initial pricing assertion applied
the exact fair threshold to a bit with a positive
collision allowance. Comparing against the earlier
compact bit's actual allowance corrected it.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_tag_rank.py
~~~

The final run used .85 CPU / .87 wall seconds. Including
the preliminary check, first run and replay of the
original bit after sharing its fee calculation used
2.49 M4 CPU / 2.74 wall seconds, peak 74,678,272 bytes.
Independent controls .86 CPU / .89 wall, peak 17,842,176
bytes. No accelerator or cloud allocation.
