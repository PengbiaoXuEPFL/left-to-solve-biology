# Minimum support, rigidity and a sharp cutoff for uniform stable noncliques with a derangement

**Catalog answer.** The interval $[1,1]$ answers [part (b)](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample) only. A counterexample **exists** at $(\varepsilon,\delta)=(1/4,1/2)$. [PR 54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) already gave a nine-vertex witness. [PR 222](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/222) and [PR 138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138) report the corresponding minimum. The general conjecture was refuted by [Geneson](https://arxiv.org/abs/2607.21396).

**Additional theorem.** Impose two conditions on a stable nonclique support.

1. Its positive coordinates are all equal.
2. Its induced digraph has a derangement, meaning an automorphism moving every vertex. Its cycles may have different lengths.

The sharp minimum support size in this class is **24** for every legal pair with $3\le t=1+\delta/\varepsilon<T$, including the standard pair. **At and above $T$ every such support has at least 25 vertices.** Here

$$
f(X)=X^7-2X^6+8X^5-10X^4+14X^3-9X^2+5X-1,\qquad
T=\frac1{\max_{f(z)=0}\Re z}.
$$

In particular $3.30472728467803835588<T<3.30472728467803835589$. Section 8 certifies an enclosure of width $10^{-45}$. At the cutoff, strict stability is lost.

There is also **spectral rigidity**. At any legal $t\ge33/10$, if such a support has 24 vertices, every fixed-point-free automorphism consists of eight cycles of length three. Its missing adjacency $N$ has row sum six, no reciprocal pair, and necessarily $\det(XI+N)=(X+6)X^2 f(X)^3$. These conclusions allow arbitrary orbit lengths and arbitrary degrees of the irreducible factors. They do not assert graph isomorphism or give a 25-vertex example beyond the cutoff.


The number 24 is specific to the two conditions above. The minimum with uniformity alone is left open here. This is a finite mathematical result under the strict stability and support conditions of the question.

**Prior work.** [woud420's PR 343](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/343) gives a 21-vertex uniform example with trivial automorphism group, a different 22-vertex example M22 with an order-three symmetry fixing a vertex, and sharp results under degree or equitable-partition restrictions. We use its M22 data, auxiliary polynomial table and several polynomial bounds, with the earlier sources credited there. The checker recomputes every bound it uses. The derangement argument combines a rational decomposition by orders of roots of unity, two Fourier estimates, determinant parity and a separate enumeration over the Eisenstein integers.

## 1. Spectral reduction and a 24-vertex witness

Restrict to the active support. A clique support cannot have an outside target, since the outside input there would equal $\varepsilon$ times the common positive activity. Thus a counterexample must have a missing arc in the support. Set $\theta=1$ by scaling and write

$$
s=1/\varepsilon-1,\qquad t=1+\delta/\varepsilon,\qquad
I-W=\varepsilon(I+tN+sJ).
$$

Here $N_{ij}$ is 1 for a missing arc $j\to i$ with $i\ne j$, and 0 otherwise. The matrix $J$ is all ones. Uniformity forces a common row sum $d\ge1$ of $N$, and the activity on all $n$ vertices is $(1+s)/(1+td+sn)$. The uniform line contributes a positive eigenvalue of $I-W$. On the quotient by this line, $J$ acts as zero. Strict stability is therefore equivalent to $\Re z<1/t$ for every root of

$$
C(X)=\det(XI+N)/(X+d).
$$

For the upper bound, take the seven triples of M22 and replace its single fixed vertex by three vertices. Denote positions by $(i,a)$ with $0\le i<7$ and $a$ modulo 3, and the last three by $u_a$. The array BASE gives missing sources in the seven triples. A set bit $b$ of entry $(i,j)$ means that $(i,a)$ reads the missing source $(j,a+b)$. In addition, $(4,a)$ has missing source $u_a$. Each $u_a$ has as missing sources all six vertices of types 0 and 5. Thus simultaneous increment of $a$ is a derangement. The row sum is six. The code prints masks in the order $7a+i$, followed by $21+a$ for the last three vertices.

At the standard weights all coordinates are $4/91$. There are no inactive inequalities. The program checks the full fixed-point equations and all 24 Hurwitz determinants of the characteristic polynomial of $4(-I+W)$. It also checks

$$
\det(XI+N)=(X+6)X^2 f(X)^3,\qquad
f=X^7-2X^6+8X^5-10X^4+14X^3-9X^2+5X-1.
$$

The leading Hurwitz determinants of $33^7 f((X+10)/33)$ are positive. This proves the required upper bound up to $t=33/10$ by the root test above. At the standard weights the scaled matrix $I+3N+3J$ is the identity modulo three, so every principal determinant and every principal determinant with one column replaced by ones is nonzero as well. The real parameter extension only uses the support conditions in the question.

## 2. Rational factors from a permutation

Assume a counterexample satisfying both restrictions has $n\le23$ and $t\ge3$. A single cycle of the automorphism would make $N$ circulant. A nonzero loopless circulant has a nonconstant Fourier eigenvalue with real part at most $-1/2$. Indeed the symmetric part has Rayleigh quotient at most $-1/2$ on a difference of unit vectors across an arc. Its eigenvalues on the orthogonal complement of the constants are the real parts of the nonconstant Fourier eigenvalues. This contradicts stability.

Let $\ell_1,\ldots,\ell_k\ge2$ be the cycle lengths, with $k\ge2$. The matrix $N$ commutes with the permutation. Each primitive $r$-th root of unity has an eigenspace of dimension $k_r=\#\{j:r\mid\ell_j\}$ for the permutation. The direct sum over roots of exact order $r$ is rational, being the kernel of its cyclotomic polynomial evaluated at the permutation. For $r=1$ also remove the uniform line. These spaces give monic rational factors of $C$, hence integer factors by Gauss's lemma, of degrees

$$
h_r=\varphi(r) k_r-\mathbf{1}_{r=1}.
$$

Only orders occurring in the permutation spectrum are used. For a factor $P$ of degree $h$, write its roots as $z=x+iy$ and put

$$
a=\sum x,\qquad L=\sum(y^2-x^2)=2c_2-a^2,\qquad
P(X)=X^h-aX^{h-1}+c_2X^{h-2}+\cdots .
$$

Take $c_2=0$ at degree one. Both $a,L$ are integers, $L\equiv a\bmod 2$, and $h>3a$. Row regularity gives $|z|\le d$. The zero diagonal and the trace of $N^2$ give

$$
\sum_r a_r=d,\qquad
\sum_r L_r=d^2-\operatorname{tr}(N^2)\le d^2 .
$$

In particular $d\le7$. Each reciprocal pair in $N$ costs two units of the last budget.

## 3. Bounds on the cost of a factor

### Auxiliary potential

We recheck the auxiliary data from PR 343. Use the polynomials and integer weights in AUX, and define

$$
H(x+iy)=y^2-x^2-10^{-6}\sum_f w_f\log|f(x+iy)|.
$$

For a factor with zero roots deleted, no auxiliary polynomial can share a root with it. Each is irreducible by reduction modulo the indicated prime and exhaustive testing of monic divisors through half its degree. Each except $X$ has a root with real part at least $1/3$ by the shifted Routh test. The product of $f$ over the remaining roots is a nonzero integer resultant. Consequently $L\ge\sum H$ on the nonzero roots.

Use the coordinate $u=1-3x$. The table gives strict lower bounds on $1000H$ on the entire indicated vertical lines.

| $u$ | 0 | 2 | 3 | 4 | 7 | 8 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| bound | 1402 | −180 | −1400 | −2930 | −8190 | −10210 | −14740 |

Linear interpolation is valid. Subtract the interpolating affine function from the harmonic potential on each strip. At its logarithmic singularities the difference tends to positive infinity. It also tends uniformly to positive infinity as $|y|$ grows. The minimum principle on a tall rectangle with small disks removed around singularities gives the result. The program checks the successive slopes are decreasing.

For $Y=y^2\ge64$ the absolute coefficient sums of the auxiliary polynomials give $|f|\le64(2Y)^{\deg f/2}$. The scaled weight and scaled degree-weight sums are at most three and six respectively. Hence $H\ge Y-9-3\log64-3\log(2Y)>2$, increasing in this lower bound. For $0\le Y\le64$ the code computes $9^{\deg f}|f|^2$ as an integer polynomial in $Y$. On each closed interval it uses interval Horner evaluation for an upper bound on each squared modulus and the lower endpoint for $Y$. Intervals that fail the test are bisected. For logarithms of positive rationals it extracts powers of two and uses the expansion $2\sum_{j\text{ odd}} v^j/j$ for $\log b$ where $1\le b\le2$ and $v=(b-1)/(b+1)$. The omitted tail starting at 21 is bounded by $18/(8\cdot21\cdot3^{21})<10^{-10}$. Ten downward roundings and the tail cost at most eleven units of $10^{-10}$. The sign of the extracted exponent determines which endpoint of the bracket for $\log 2$ to use.

### Summing the bounds

If $m$ nonzero roots remain, their $u$ values sum to $m-3a$. For a cap $u\le b$ the minimum sum of the concave interpolant is attained by filling as many entries with $b$ as possible, one with the remainder if needed, and the others with zero. This follows by moving mass between any two interior entries until one hits the boundary. The code rounds interpolated values down, uses strict inequality and integer parity, and minimizes over all possible $m$. An all-zero factor is allowed at trace zero.

For $d\le3$ apply this to $C$ with cap $1+3d$. The lower bounds on $L$ are respectively 5, 10 and 11, each exceeding $d^2$. For $d=4$, with at most 20 nonzero roots their total deficit is at most eight, and even cap ten gives $L\ge18$. With 21 or 22 nonzero roots, every Fourier factor has degree at most 20, checked for all the partitions below. There are therefore at least two or three factors with nonzero roots, respectively. For 22 nonzero roots we must have $n=23$. If the only permutation eigenvalue orders were $1$ and $r$, every cycle would have length $r$, since all cycle lengths exceed one and each length is itself an order. Moreover $r$ would be prime since all its divisors occur. This would partition 23 into two or more equal parts of size at least two, which is impossible. Thus there are at least three factors, each containing a nonzero root. Each nonempty group of nonzero roots has strictly positive integral deficit. Thus each individual deficit is at most eight. Again $L\ge18$.

### Additional integer polynomial bounds

For $5\le d\le7$ the total deficit $n-1-3d\le7$, so the table applies to every factor. We supplement it with the following lower bounds.

| trace $a$ | maximum degree | lower bound for $L$ |
|---:|---:|---:|
| 1 | 7 | 7 |
| 2 | 10 | 12 |
| 3 | 10 | 17 |
| 4 | 16 | 20 |

For the first three rows the program excludes every integer polynomial at the maximum degree with $c_2\le3,7,12$ respectively. For the fourth it excludes degree 13 with $c_2\le17$. Multiplication by powers of $X$ covers smaller degrees. For 14 to 16 nonzero roots at trace four, the interpolant gives $L>18$, hence $L\ge20$ by parity.

Here is the enumeration in integer_factors. For a degree $h$ monic polynomial put $Q(X)=3^hP((X+1)/3)$, with descending coefficients $q_j$. Then

$$
q_k=3^kc_k+\sum_{j<k}\binom{h-j}{k-j}3^jc_j .
$$

A real strictly Hurwitz polynomial with positive leading coefficient has positive coefficients by real factorization. This supplies a lower bound at each step. The upper bound at step two is given. At step three $q_3<q_1q_2$ by the second Hurwitz determinant. For subsequent steps the even and odd lists are coefficients of polynomials with only negative real zeros by the Hermite–Biehler theorem, or by the argument in Section 6 applied to $i^{-h}Q(iY)$. Newton's inequalities for the relevant list give

$$
q_k\le \frac{(b-j+1)(j-1)q_{k-2}^2}{(b-j+2)j q_{k-4}},
\qquad j=\lfloor k/2\rfloor,\quad b=\lfloor(h-(k\bmod 2))/2\rfloor .
$$

For a prefix ending at $k$, the derivative of order $h-k$ of $Q$ divided by $(h-k)!$ is already known. Its strict stability is necessary by Gauss–Lucas. Exact Routh elimination tests it, including the entire polynomial at the last step. All row rescalings are positive.

## 4. The finite orbit search

The program enumerates the 1,232 nondecreasing partitions of orders through 23 with all parts at least two and at least two parts. Each factor has positive integral deficit $h_r-3a_r$, and their sum is at most seven when $d\ge5$. A trace below $-1$ would consume at least seven units by itself, impossible with another factor. We therefore test all integers from $-1$ to $\lfloor(h_r-1)/3\rfloor$. Precisely 206 trace vectors pass the dimension and total trace tests, and 31 pass the cost bound. For each define its budget as $d^2$ minus the sum of the proved lower bounds on its costs.

If the only even orbits have length two, the trace $a_2$ is the number of such orbits having an internal missing arc, since their alternating lines pick up $-1$ apiece in $N$. Each costs a reciprocal pair, forcing $2a_2$ to fit the budget.

For an odd prime $p$ such that every orbit divisible by $p$ has length $p$, let $k$ be the number of those orbits. At $p$-th roots $\xi\ne1$ the trace of the $N$ block is a sum of monomials $\xi^b$ for the internal offsets $b$ of the $k$ orbits. There are exactly $a_p$ offsets in total, by summing over $\xi\ne1$. When $k=1$ and $a_p>0$, the circulant argument in Section 2 excludes the block. Otherwise set $h_b$ to the combined multiplicity of offsets $b,-b$ for $1\le b\le(p-1)/2$. Put $v(\xi)=k/3+\sum_b h_b\Re(\xi^b)$. Strict stability requires $v(\xi)>0$ for all $\xi\ne1$. Fourier orthogonality gives

$$
p\left(k^2/9+\tfrac12\sum_b h_b^2\right)-(k/3+a_p)^2
=\sum_{\xi\ne1} v(\xi)^2
\le\left((p-1)k/3-a_p\right)^2 .
$$

The smallest sum of integer squares for fixed total occurs at entries differing by at most one. Even with that relaxation, the only remaining cases are

| cycles | $d$ | $(r,a_r)$ | budget |
|---|---:|---|---:|
| $11,11$ | 5 | $(1,0),(11,5)$ | 2 |
| $2,3,3,3,3,3,3,3$ | 6 | $(1,2),(2,0),(3,4)$ | 4 |

## 5. Two cycles of length eleven

The inequality in Section 4 forces all five $h_b$ equal to one, since any imbalance gives sum of squares at least seven. Write the two-by-two Fourier matrix of $N$ as $\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)$, with entries sums of their offsets as monomials in $X$ modulo $X^{11}-1$. Set $F=(A-D)^2+4BC$.

At $X=1$ the block eigenvalues are 5 and 0, so $F(1)=25$. At nontrivial eleventh roots $\xi$, the real part of the trace is $-1/2$. Both real parts must exceed $-1/3$, hence writing $\sqrt{F(\xi)}=u+iv$ gives $|u|<1/6$ and

$$
(\Im F(\xi))^2=4u^2v^2 \le (1/36-\Re F(\xi))/9 .
$$

The constant coefficient of $(A-D)^2$ modulo $X^{11}-1$ is zero because the diagonal blocks have no zero offset and no pair of opposite offsets occurs. That of $4BC$ is nonnegative. Thus the sum of $\Re F$ on nontrivial roots is at least $-25$. The sum of squared imaginary parts is at most $(25+10/36)/9<11/2$.

For integer coefficients $f_j$ of $F$ modulo $X^{11}-1$, Parseval gives this same sum as $(11/4)\sum_j(f_j-f_{-j})^2$. Any asymmetry costs at least $11/2$, so $F$ is symmetric. But modulo two, $F=(A+D)^2$. Squaring doubles all offsets, permuting the five opposite pairs. With one occurrence in each pair this cannot be symmetric.

## 6. One pair and seven triples

The alternating line of the pair has zero trace. Thus $N$ has no internal arc on that pair, so both directions are present in the original graph. Rows from another orbit read either both members of the pair or neither because 2 and 3 are coprime. The two rows within the pair are identical. In the order-one quotient $B$ on eight orbit values, the pair column is even and all row sums are six. Modulo two the corresponding unit vector and the all-ones vector are independent kernel vectors. Thus $4\mid\det B$, also seen by adding the other columns to any column distinct from the pair column, leaving two even columns.

Write $\det(XI+B)=(X+6)P(X)$ with $P$ monic integral of degree seven and trace two. The pair factor costs zero. The triple factor costs at least 20, so $12\le L(P)\le16$ and $8\le c_2(P)\le10$. The checker enumerates 53 possible $P$, of which 2, 18 and 33 have $c_2=8,9,10$ respectively. Both at 8 have odd constant term, impossible since $4\mid6P(0)$.

Every reciprocal pair involving a triple has orbit size at least three. With budget four there is no such pair. Thus $\operatorname{tr}N^2=0$, and the triple factor has cost $36-L(P)$, either 20 or 22.

Let $\omega=(-1+i\sqrt3)/2$. On the $\omega$ eigenspace of the permutation, the $N$ block is a seven-by-seven matrix $T$ over $\mathbb Z[\omega]$, since entries are sums of powers of $\omega$. Put $R(X)=\det(XI+T)$. The other Fourier factor is its complex conjugate. The coefficient $c_1$ of $R$ is a sum of four terms from $\{\omega,\overline\omega\}$ since $a_3=4$. Thus $c_1=-2+ih\sqrt3$ where, up to conjugation, $h=0,1,2$. For coefficients $c_j=(A_j+i\sqrt3 B_j)/2$ with $A_j,B_j$ integers of equal parity, the cost $\ell$ of both conjugate blocks satisfies

$$
\ell=2\Re(2c_2-c_1^2),\qquad A_2=4-3h^2+\ell/2.
$$

Each root $z=x+iy$ of $R$ has $0<x<1/3$ since the real parts sum to two. Hence $\sum |z|^2=\ell/2+2\sum x^2\le37/3$. Maclaurin's inequalities on the absolute root values, followed by the quadratic mean bound, yield

$$
|A_j|, |B_j|\le2|c_j|\le 2\binom7j(37/21)^{j/2}.
$$

The code tests these integer ranges with a derivative filter. Write

$$
2\,3^7 i^{-7} R((1+i\sqrt3 Y)/3)=\sqrt3\,E(Y)-i\,O(Y).
$$

The polynomials $E,O$ have real integer coefficients, degrees 7 and 6 and leading coefficient 54. The left side has all roots in the upper half-plane. For a polynomial of degree $k$ with real positive leading coefficient and roots strictly in the upper half-plane, the continuous argument on the real axis increases strictly from $-k\pi$ to zero. Indeed each root contributes $\Im z/|Y-z|^2$ to the derivative. The real and imaginary parts therefore have simple strictly alternating roots, with a root of the real part first and last. The same applies to all derivatives by Gauss–Lucas. In Section 3 the parity of the real and imaginary parts of $i^{-h}Q(iY)$ gives opposite pairs of real roots and a possible zero, so the associated coefficient lists have only negative roots after the change of variable $-Y^2$.

At step $j$, the derivatives of order $7-j$ of $E,O$ divided by $(7-j)!$ are known through their constant terms once $A_j,B_j$ are chosen. The routine interlace checks strict alternation using signed Euclidean remainders. For positive leading coefficients and interlacing polynomials $p,q$ of consecutive degrees, $-\operatorname{rem}(p,q)$ has positive leading coefficient, degree one less than $q$ and roots strictly between the roots of $q$, by evaluation at those roots. This necessary condition iterates. We also check each polynomial against its own derivative by Rolle's theorem. All multipliers clearing denominators are positive. The surviving prefix counts are

| $\ell$ | $j=2$ | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 3 | 92 | 757 | 885 | 96 | 0 |
| 22 | 4 | 83 | 500 | 413 | 27 | 0 |

Neither block can occur. This rules out the last partition and proves the lower bound.

## 7. Which supports can still have order 24?

Now fix $n=24$ and $t\ge33/10$. Continue to use the missing matrix, the spectral reduction and the integer polynomial notation of Sections 1 to 4. The single-orbit case is still impossible. We have $10h>33a$ for every nonconstant rational block of degree $h$ and trace $a$, so $d\le6$.

### Sharper cost test

The bound of Section 3 with at most 23 nonzero roots still excludes $d\le3$. Write $J(u)$ for the concave piecewise-linear interpolation in the table of *integer* lower bounds on $1000H$, with $u=1-3x$. Every root now satisfies $u>1/11$. If there are $m$ nonzero roots of trace $a$ in the block, they satisfy $10m>33a$, and their $u$ sum is $m-3a$. As in Section 3, the lower bound obtained by pushing to the extremes is

$$
 1000 L > (m-1) J(1/11) + J\bigl(m-3a-(m-1)/11\bigr).
$$

This holds whenever the last argument is at most 10. Indeed, start all entries at $1/11$ and allocate the remaining sum to a single one. Concavity makes the sum of the interpolations minimal there. For $d=4$ on the whole quotient we have $14\le m\le23$ and the last argument is at most 9. The lower bound on $L$ after parity rounding is at least 18, excluding $d=4$. For $d=5,6$ the **total** deficit, even including zero roots, is $23-3d\le8$, so the interpolation is valid in every individual factor.

The routine loss33 rounds each tabulated interpolation down, takes the minimum over all possible numbers of nonzero roots, and includes the all-zero option only at trace zero. We keep the Section 3 improvements for traces one and two. Two additional checks use the very same derivative enumeration at $t=3$.

* For trace three and degree up to 11 the cost is at least 17. At degree 11 the list through $c_2=12$ is empty.
* For trace three and degree up to 10 the cost is at least 19 at $t\ge33/10$. At degree 10 only three polynomials survive through $c_2=13$ at $t=3$. For all three the shift to $t=33/10$ fails strict Hurwitz stability.

Multiplying by a power of $X$ preserves both the trace and the cost, as well as the strict half-plane bound.

### Orbits

For every partition into at least two cycles of length at least two, use the same Fourier blocks as before. The total deficit bound implies $a_r\ge-2$ because $h_r\ge1$. We enumerate these integral traces up to $\lfloor(10h_r-1)/33\rfloor$, keeping sums at least five and applying the budget and the two Section 4 filters. Budget here means $d^2$ minus the sum of the lower costs, before subtracting forced reciprocal pairs.

| Orbit lengths, using exponents for multiplicities | $d$ | $(r,a_r)$ | Budget |
|---|---:|---|---:|
| $2^{10},4$ | 6 | $(1,3),(2,3),(4,0)$ | 0 |
| $2^4,4^4$ | 6 | $(1,2),(2,2),(4,2)$ | 0 |
| $2,11,11$ | 5 | $(1,0),(2,0),(11,5)$ | 2 |
| $3^8$ | 6 | $(1,2),(3,4)$ | 4 |

The first two rows have no room for any reciprocal pair in $N$. Hence a length-two orbit has no internal missing arc. A length-four orbit cannot use offset 2, and can use at most one of offsets 1 and 3. Only diagonal orbit blocks contribute to a trace. On the alternating line of the length-four orbit each allowed odd offset contributes one to the trace of $-N$. This makes $a_2\le1$ in the first row. On the two primitive fourth-root lines the sum for either odd offset is zero. This makes $a_4=0$ in the second row. Both are contradictions.

In the third row, each vertex in the length-two orbit reads all or none of each length-eleven orbit, since the square of the permutation fixes that vertex and acts transitively on each of those orbits. Its row sum cannot be five.

Thus the automorphism must have **eight length-three orbits**, and $d=6$. Any reciprocal pair belongs to a family of three such pairs, which would consume six units of budget. There are no reciprocal pairs and $\operatorname{tr}(N^2)=0$. For the orbit-constant block write the characteristic polynomial of $-N$ as $(X+6)P(X)$. Its quotient $P$ has degree seven and trace two. Because the degree-sixteen block costs at least 20, $L(P)\le16$ and $c_2(P)\le10$. Among the 53 polynomials from Section 3 only **$f$** passes the shift at $33/10$. Hence $L(P)=12$ and the remaining cost is 24. Already this forces $t<T$.

## 8. The full characteristic polynomial and the cutoff

On a primitive cubic Fourier space the characteristic polynomial of $-N$ is a monic eighth-degree polynomial $R$ over $\mathbb Z[\omega]$. The conjugate space has polynomial $\overline R$. Write $c_j=(A_j+i\sqrt3 B_j)/2$ for the coefficients of $R$ in descending order. Each pair $A_j,B_j$ consists of integers of the same parity. The total internal offset count is four by $a_3=4$, giving $c_1=-2+i\sqrt3 h$ with $h=0,1,2$ after conjugation if needed. The cost identity $2\Re(2c_2-c_1^2)=24$ gives $A_2=16-3h^2$.

Reduction modulo $1-\omega$ specializes each offset to one. Thus the reduced Fourier matrix is the orbit-constant matrix, over $\mathbb F_3$. We have
$$
 R(X)\equiv(X+6)f(X)\equiv Xf(X)\pmod{1-\omega}.
$$
Since $i\sqrt3=1+2\omega$ vanishes in this quotient, $A_j$ must be twice the corresponding coefficient of $Xf$ modulo three.

For the eight roots of $R$, the real parts sum to two and are each at most $10/33$. Consequently each is at least $-4/33$, and the sum of their squares is at most $(7\cdot100+16)/1089$. This follows by putting all the deficit in one entry. Therefore

$$
 \sum_R |z|^2=12+2\sum_R x^2\le12+2\cdot716/1089 < 40/3.
$$

By Maclaurin and the quadratic mean inequality, both $|A_j|$ and $|B_j|$ are bounded by $2\binom8j(5/3)^{j/2}$. We use the integer floor of this expression. Apply the Section 6 interlacing tests to
$$
 2\,33^8 R((10+i\sqrt3 Y)/33)=E(Y)-i\sqrt3 O(Y).
$$
Here $E,O$ have degrees eight and seven. Their leading coefficients are 162 and 756 respectively. The transformed roots lie in the open upper half-plane. At stage $j$, use the derivatives of order $8-j$ normalized by $(8-j)!$. As before we test both real-rootedness conditions by interlacing with the derivative, then strict alternation of the pair. Multiplication of $O$ by a positive constant does not change these tests.

| Opposite conjugate choices identified | $j=2$ | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Surviving prefixes over the three choices of $h$ | 5 | 85 | 575 | 1,367 | 389 | 12 | 1 |

The only remaining polynomial is $R=Xf$. Thus the full characteristic polynomial of $-N$ is $(X+6)X^2 f^3$. This is the same polynomial as in Section 1. The argument started with an arbitrary derangement, so it constrains every derangement of the induced graph.

Finally, $f$ has positive trace two. The largest real part of its roots is positive. For rational $t=a/b>0$, the condition $t<T$ is exactly the strict Hurwitz condition on $a^7f((X+b)/a)$. Integer Routh tests give
$$
 L/10^{45} < T \le (L+1)/10^{45},\qquad
 L=3304727284678038355885812834461068784962503863.
$$
At $t=T$ a root has real part exactly $1/t$ and strict stability fails. The explicit witness works for every legal $3\le t<T$. Sections 2 to 6 exclude smaller supports for all $t\ge3$, and Section 7 excludes order 24 as well for $t\ge T$.


## Reproduction and arithmetic

Run the single file with Python 3.12 in isolated mode using the standard library. It reads no files or network data. All final checks use integers, with explicit rational enclosures for the logarithms. Bit masks, polynomial tests, modular divisibility checks and Hurwitz minors incur no rounding. The positive witness alone proves the exact catalog interval. The lower bound for the restricted class additionally uses the arguments above and the finite checks in the program.
