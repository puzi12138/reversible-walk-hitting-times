# Infinite divisibility of hitting times for reversible random walks

English · [简体中文](README.zh-CN.md) · [Research catalog](https://github.com/puzi12138/math-research)

Assign a positive conductance $`c_{uv}=c_{vu}`$ to each edge of a finite connected simple graph $`G=(V,E)`$ and a positive mass $`m_u`$ to each vertex. The continuous-time walk jumps from $`u`$ to a neighbor $`v`$ at rate $`q_{uv}=c_{uv}/m_u`$. The masses satisfy detailed balance, $`m_uq_{uv}=c_{uv}=m_vq_{vu}`$. Write $`\tau_y`$ for the first time the walk visits $`y`$. A probability law on $`[0,\infty)`$ is *infinitely divisible* if, for every integer $`n\ge1`$, it is the $`n`$-fold convolution of a probability law on $`[0,\infty)`$.

**Theorem.** The following conditions are equivalent.

1. For every choice of positive conductances and masses and every ordered pair of distinct vertices $`x,y`$, the law of $`\tau_y`$ under $`\mathbb{P}_x`$ is infinitely divisible.
2. Every simple cycle of $`G`$ has at most four edges.

The one-vertex graph satisfies both conditions vacuously. Whenever the second condition fails, unit vertex masses and positive rational conductances suffice to disprove the first. On a five-cycle, an explicit weighting gives a hitting-time transform with zeros at $`1\pm5i`$.

## 1. A path expansion for the hitting-time transform

Set $`c_{uv}=0`$ for distinct nonadjacent vertices. Let $`L`$ be the conductance Laplacian, with entries $`L_{uv}=-c_{uv}`$ for $`u\ne v`$ and $`L_{uu}=\sum_{v\ne u}c_{uv}`$. Write $`M=\operatorname{diag}(m_u)`$. For every nonempty proper subset $`U`$ of $`V`$, put

```math
A_U(s)=L_{UU}+sM_{UU},\qquad G_U(s)=A_U(s)^{-1}.
```

Principal submatrices retain the original diagonal entries. If $`\tilde f`$ extends a vector $`f`$ on $`U`$ by zero off $`U`$, then $`f^{\top}L_{UU}f=\sum_{uv\in E}c_{uv}(\tilde f_u-\tilde f_v)^2`$. By connectedness this is positive for every nonzero $`f`$. Thus $`A_U(s)`$ is positive definite for $`s\ge0`$. We take the empty determinant to be $`1`$.

Fix a target $`y`$, let $`D=V\setminus\lbrace y\rbrace`$, and write $`c_{Uy}`$ for the column with entries $`c_{uy}`$, $`u\in U`$. Put $`H_{yy}(s)=1`$. Conditioning on the first jump gives $`A_D(s)H_{Dy}(s)=c_{Dy}`$ for the column of hitting transforms on $`D`$. Thus, for $`x\in D`$,

```math
H_{xy}(s)=\mathbb{E}_x[e^{-s\tau_y}]=e_x^{\top}G_D(s)c_{Dy}.
```

The walk hits $`y`$ almost surely, so $`H_{xy}(0)=1`$. For nonempty $`U\subseteq D`$, put $`h_U=G_Uc_{Uy}`$. Fix $`u\in U`$ and let $`U'=U\setminus\lbrace u\rbrace`$. Eliminating the coordinates in $`U'`$ gives

```math
h_U(u)=[G_U]_{uu}\left(c_{uy}+\sum_{v\in U'}c_{uv}h_{U'}(v)\right),
```

where the sum is empty for $`U'=\varnothing`$. Each recursive step deletes the current vertex. The resulting terms correspond to the simple paths $`\gamma=(v_0=x,v_1,\ldots,v_k=y)`$. With $`D_0=D`$ and $`D_j=D\setminus\lbrace v_0,\ldots,v_{j-1}\rbrace`$ for $`j\ge1`$, the expansion is

```math
H_{xy}(s)=\sum_{\gamma:x\to y}\prod_{j=0}^{k-1}
 c_{v_jv_{j+1}}[G_{D_j}(s)]_{v_jv_j}. \qquad (1)
```

Every term contains the starting factor $`[G_D]_{xx}`$. Moreover, Cramer's rule gives $`[G_U]_{uu}=\det A_{U'}/\det A_U`$. Thus the product of Green factors along any one path is $`\det A_{V\setminus V(\gamma)}/\det A_D`$.

**Corollary for a unique simple path.** Suppose $`\gamma`$ is the only simple path from $`x`$ to $`y`$. Let $`W=V\setminus V(\gamma)`$ and, for each nonempty $`U`$, write $`S_U=M_{UU}^{-1/2}L_{UU}M_{UU}^{-1/2}`$. Denote the eigenvalues of $`S_D`$ by $`\lambda_1\le\cdots\le\lambda_N`$ and those of $`S_W`$ by $`\mu_1\le\cdots\le\mu_r`$, with multiplicities. The second list is empty when $`W`$ is empty. The hitting time is infinitely divisible, with Lévy density

```math
\frac{1}{t}\left(\sum_{i=1}^{N}e^{-\lambda_i t}
                     -\sum_{i=1}^{r}e^{-\mu_i t}\right),\qquad t>0. \qquad (2)
```

Indeed, (1) is a single determinant ratio multiplied by the product of the path conductances. Normalizing at $`s=0`$ yields

```math
H_{xy}(s)=
\frac{\prod_{i=1}^{r}(1+s/\mu_i)}
     {\prod_{i=1}^{N}(1+s/\lambda_i)}.
```

The matrix $`S_W`$ is a principal submatrix of $`S_D`$. Interlacing gives $`\lambda_i\le\mu_i`$ for $`1\le i\le r`$, so (2) is nonnegative. The identity $`\log(1+s/a)=\int_0^\infty(1-e^{-st})e^{-at}\,dt/t`$ gives the Lévy representation of $`-\log H_{xy}(s)`$ with density (2). This density is $`O(1/t)`$ at zero and decays exponentially at infinity. The formula applies to every ordered pair on a tree and also allows cycles in branches off a unique path. When the graph is the path itself and $`x,y`$ are its endpoints, the numerator is $`1`$ and the hitting time is a sum of independent exponentials with rates $`\lambda_i`$.

## 2. Pairs joined only by short simple paths

For $`\alpha=1,2`$, let $`\mathcal{S}_\alpha`$ be the class of generalized Stieltjes functions of order $`\alpha`$. Its members have the form

```math
f(s)=b+\int_{[0,\infty)}(s+t)^{-\alpha}\,\rho(dt),\qquad s>0,
```

where $`b\ge0`$ and $`\rho`$ is a positive measure for which the integral is finite at every $`s>0`$. By the Steutel–Kristiansen theorem in the formulation of Berg, Koumandos and Pedersen, every nonzero $`f\in\mathcal{S}_2`$ is logarithmically completely monotone. This means that $`g=-(\log f)'`$ satisfies $`(-1)^kg^{(k)}\ge0`$ for every $`k\ge0`$. The theorem includes functions with a positive constant term. If $`0<f(0)<\infty`$, where $`f(0)`$ denotes the right limit, then $`-\log(f(s)/f(0))`$ is a Bernstein function vanishing at zero. Its Lévy representation implies that $`(f(s)/f(0))^{1/n}`$ is a probability Laplace transform for each $`n\ge1`$. [Kristiansen, *A Proof of Steutel's Conjecture*](https://api.crossref.org/works/10.1214/aop/1176988867) · [Berg, Koumandos and Pedersen, Theorem 2.1](https://arxiv.org/pdf/1905.04131#page=5)

Three elementary facts will be used. First, for real symmetric positive definite matrices $`C,P`$ and a real vector $`z`$,

```math
z^{\top}(C+sP)^{-1}z=\sum_j\frac{r_j}{s+\lambda_j}\in\mathcal{S}_1.
```

Diagonalizing $`P^{-1/2}CP^{-1/2}`$ gives $`\lambda_j>0`$ and nonnegative residues $`r_j`$, the squares of coordinates of $`P^{-1/2}z`$. Second, $`\mathcal{S}_1\subseteq\mathcal{S}_2`$ since $`(s+a)^{-1}=\int_a^\infty(s+t)^{-2}\,dt`$. Third, the product of any two members of $`\mathcal{S}_1`$ belongs to $`\mathcal{S}_2`$. This follows by expanding the constant terms and integrating

```math
\frac{1}{(s+a)(s+b)}
=\int_0^1\frac{d\theta}{(s+\theta a+(1-\theta)b)^2}.
```

Each $`\mathcal{S}_\alpha`$ is closed under finite nonnegative linear combinations.

**Short-path lemma.** If every simple path from $`x`$ to $`y`$ has at most three edges, then the law of $`\tau_y`$ under $`\mathbb{P}_x`$ is infinitely divisible.

To see this, factor $`[G_D]_{xx}\in\mathcal{S}_1`$ out of (1). Each remaining term is a positive constant times a product of at most two diagonal Green factors. The remaining sum therefore belongs to $`\mathcal{S}_2`$. Both factors are finite and strictly positive at zero. Normalizing each at zero expresses $`H_{xy}`$ as a product of two infinitely divisible probability transforms, which represents the convolution of their laws.

## 3. The blocks of a graph with no long cycle

We use *block* for a maximal two-vertex-connected subgraph and also regard each bridge as a two-vertex block. Every simple cycle lies in one block. Each component outside a block attaches to it at just one vertex. Indeed, two distinct attachment vertices would give a path between them with interior outside the block. Adding that path to a two-connected block preserves two-connectivity, contradicting maximality. For a bridge, the extra path would put the bridge on a cycle. In particular, every simple path between vertices of one block stays in that block.

**Block structure.** A block in which every simple cycle has at most four edges either has at most four vertices or is a complete bipartite graph $`K_{2,n}`$, $`n\ge3`$, possibly with one additional edge joining the two vertices on the side of size two. Call these two vertices the *centers* and the other $`n`$ vertices the *outer vertices*.

For the proof, let $`B`$ be a two-connected block with at least five vertices. Let $`J`$ be a connected subgraph on at least three vertices that does not yet span $`B`$. Each component of $`B-V(J)`$ has at least two distinct neighbors in $`J`$, since a unique neighbor would be a cut vertex of $`B`$. The component therefore gives a simple path between two distinct vertices of $`J`$ whose interior lies in that component. Such a path, called an ear, has at least two edges.

Start with a cycle in $`B`$. If it is a triangle, an ear and the two-edge arc between its endpoints give a cycle of length at least four, hence exactly four. Starting from a four-cycle, an ear between adjacent vertices would close with the three-edge arc to give a cycle of length at least five. An ear between opposite vertices has length at most two. Thus the first ear adds one common neighbor of two opposite vertices and gives a copy of $`K_{2,3}`$. In $`K_{2,k}`$ with $`k\ge3`$, a center and an outer vertex are already joined by a three-edge simple path, and any two outer vertices by a four-edge simple path through a third outer vertex. Every further ear must therefore join the same two centers. As a two-edge path already joins them, each new ear has exactly two edges. Iteration gives a spanning $`K_{2,n}`$. An extra edge between two outer vertices would close a five-cycle, leaving only the possible edge between the centers. Conversely, a simple cycle in any listed block has at most four edges.

For a pair in a block of at most four vertices, the short-path lemma applies in the whole graph. The same is true in a $`K_{2,n}`$ block as soon as at least one endpoint is a center. Two outer vertices require a further argument because a simple path between them can have four edges.

## 4. Passage between two outer vertices

Fix two outer vertices $`x,y`$ in a $`K_{2,n}`$ block, allowing the optional center edge. All other parts of the graph remain present. Put $`I=V\setminus\lbrace x,y\rbrace`$. The first elimination in (1) gives

```math
H_{xy}(s)=[G_D]_{xx}\left(c_{xy}+c_{xI}G_Ic_{Iy}\right). \qquad (3)
```

Here $`c_{xy}=0`$. Write $`J=\lbrace u_1,u_2\rbrace`$ for the two centers and $`O=I\setminus J`$. Let $`a_i=c_{xu_i}`$ and $`b_i=c_{u_i y}`$ and regard $`a,b`$ as column vectors. Branches attached only at $`x`$ or only at $`y`$ become separate components upon deleting $`x,y`$. Each such component meets the support of at most one of $`c_{Ix},c_{Iy}`$, so its contribution to the cross term in (3) is zero. Taking the Schur complement in $`A=A_I(s)`$ gives

```math
\begin{aligned}
K&=A_{JJ}-A_{JO}A_{OO}^{-1}A_{OJ}
=\begin{pmatrix} U&-B\\ -B&V_0\end{pmatrix},\\
K^{-1}&=(G_I)_{JJ},\qquad c_{xI}G_Ic_{Iy}=a^{\top}K^{-1}b.
\end{aligned}
```

With $`O`$ empty the elimination term is zero. Each remaining outer vertex $`j`$ and its branches form one component of $`O`$. Both centers meet this component only at $`j`$. A branch at a center meets only that center. It follows that

```math
B(s)=c_{u_1u_2}+\sum_{j}c_{u_1j}c_{ju_2}[G_O(s)]_{jj}\in\mathcal{S}_1, \qquad (4)
```

where the sum runs over the remaining outer vertices and the first term is zero if the center edge is absent.

The two-center calculation rests on the identity

```math
a^{\top}K^{-1}b=\frac{h}{\det K}\left(1+\delta\,\frac{B}{h}\right), \qquad (5)
```

where

```math
\begin{aligned}
w&=(\sqrt{a_2b_2},-\sqrt{a_1b_1})^{\top},\\
v&=(\sqrt{a_1b_1},\sqrt{a_2b_2})^{\top},\\
h&=w^{\top}Kw,\qquad \delta=(\sqrt{a_1b_2}-\sqrt{a_2b_1})^2 .
\end{aligned}
```

Indeed, the numerator $`a^{\top}\operatorname{adj}(K)b`$ equals $`a_1b_1V_0+a_2b_2U+(a_1b_2+a_2b_1)B=h+\delta B`$. Two quadratic forms determine the function classes of both factors in (5).

- The formula for the inverse of a two-by-two matrix gives $`h/\det K=v^{\top}K^{-1}v`$. Extending $`v`$ by zero on $`O`$ writes this as a quadratic form in $`G_I`$. It belongs to $`\mathcal{S}_1`$.
- Define the injective map $`T(t,z)=(tw,z)`$ in the coordinate order $`J,O`$. Both $`T^{\top}L_{II}T`$ and $`T^{\top}M_{II}T`$ are positive definite. Eliminating $`z`$ from $`T^{\top}A_I(s)T`$ gives the scalar $`h`$. The first diagonal entry of the inverse of this compressed matrix is therefore $`1/h`$, so $`1/h\in\mathcal{S}_1`$.

By (4), the product $`B/h`$ belongs to $`\mathcal{S}_2`$. Hence $`1+\delta B/h`$ belongs to $`\mathcal{S}_2`$, including when $`\delta=0`$. Equations (3) and (5) now write $`H_{xy}`$ as a product of two members of $`\mathcal{S}_1`$ and one of $`\mathcal{S}_2`$. Each factor is strictly positive and finite at zero. Normalization and convolution prove infinite divisibility for the two outer vertices.

## 5. Passage across cut vertices

For a graph with at least two vertices, the incidence graph of its blocks and vertices is a tree. It is the usual block–cut tree with each vertex that belongs to just one block added as a leaf. In that tree the unique path from $`x`$ to $`y`$ has the form

```math
x=z_0,\ B_1,\ z_1,\ B_2,\ \ldots,\ B_\ell,\ z_\ell=y.
```

Each intermediate $`z_i`$ separates $`x`$ from $`y`$. The walk must first reach these vertices in the displayed order. By the strong Markov property at their successive hitting times, the differences of those times are independent and

```math
H_{xy}(s)=\prod_{i=1}^{\ell}H_{z_{i-1},z_i}(s). \qquad (6)
```

Each factor is a hitting-time transform on the **whole graph**. It includes time spent returning to blocks visited earlier. Its endpoints share a block, and all components outside that block attach at single vertices. Sections 2–4 prove infinite divisibility for every factor whenever the graph has no simple cycle of length at least five. This proves sufficiency.

## 6. A long cycle produces a zero in the right half-plane

The Laplace transform $`F`$ of an infinitely divisible law on $`[0,\infty)`$ has no zeros in $`\operatorname{Re}s>0`$. Indeed, for every $`n\ge1`$, the transform $`F_n`$ of an $`n`$th convolution root is holomorphic there, and $`F=F_n^n`$ by the identity theorem. A zero of finite order $`k`$ would force $`n`$ to divide $`k`$ for every $`n`$. The function $`F`$ is strictly positive on the positive real axis.

Take a cycle of length $`d+2`$, with adjacent vertices $`x,y`$. Give the edge $`xy`$ conductance $`a>0`$, all edges on the other path $`x,v_1,\ldots,v_d,y`$ conductance $`1`$, and every vertex mass $`1`$. Put

```math
T_d=\operatorname{tridiag}(-1,2,-1),\qquad
p_d(s)=\det(sI_d+T_d).
```

The matrix $`T_d`$ has size $`d`$. The two simple paths in (1) give

```math
H_{xy}(s)=\frac{1+a\,p_d(s)}{\det A_D(s)}
=\frac{1+a\,p_d(s)}{(s+1+a)p_d(s)-p_{d-1}(s)}. \qquad (7)
```

Indeed, deleting the direct path leaves the $`d`$ internal vertices, while deleting the long path leaves the empty matrix. Expansion of the denominator in the row of $`x`$ gives the second expression. Also $`p_0=1`$, $`p_1=s+2`$ and $`p_d=(s+2)p_{d-1}-p_{d-2}`$. All denominator zeros are negative real numbers.

**An exact five-cycle.** For $`d=3`$ take $`a=1/204`$. Then

```math
p_3(s)+204=(s+2)^3-2(s+2)+204=(s+8)\big((s-1)^2+25\big).
```

The numerator vanishes at $`1+5i`$ and $`1-5i`$, so the hitting time fails to be infinitely divisible. The side of the imaginary axis matters. On a four-cycle with $`a=1/2`$, the numerator is proportional to $`(s+2)^2+1`$. Its complex zeros $`-2\pm i`$ belong to the analytic continuation of an infinitely divisible hitting-time transform, by the short-path lemma.

**Every cycle of length at least five.** For any $`d\ge3`$, take $`a=R^{-d}`$. Since $`p_d`$ is monic of degree $`d`$, the polynomial $`1+R^{-d}p_d(Rz)`$ converges uniformly on compact sets to $`1+z^d`$ as $`R\to\infty`$. The limiting polynomial has a simple root at $`e^{i\pi/d}`$, strictly inside the right half-plane. Choose a closed disk about this root lying in that half-plane and containing no other root. Rouché's theorem gives one simple root in the disk for all sufficiently large $`R`$. Rescaling gives a zero of (7) in the open right half-plane.

There is also an explicit rational choice for each cycle length. Let $`c_j`$ be the coefficient of $`s^j`$ in $`p_d(s)`$. All $`c_j`$ are positive integers because $`T_d`$ is a positive definite integer matrix. Take $`a=1/(c_1c_2)`$. A real polynomial $`Q(s)=\sum_j q_js^j`$ with $`q_0>0`$ and all roots in the closed left half-plane satisfies $`q_1q_2\ge q_0q_3`$. To check this, factor $`Q/q_0`$ over the reals as a product of factors $`1+u_js+v_js^2`$ with $`u_j,v_j\ge0`$, putting $`v_j=0`$ for a linear factor. Every monomial in the cubic coefficient occurs in the product of the linear and quadratic coefficients, with at least the same multiplicity. For $`Q=p_d+c_1c_2`$, however,

```math
q_1q_2=c_1c_2<(c_0+c_1c_2)c_3=q_0q_3,
```

since $`c_0>0`$ and $`c_3\ge1`$. Hence $`Q`$ has a zero in the open right half-plane.

**A cycle inside an arbitrary graph.** Fix the preceding conductances on a simple cycle and give every other edge, including each chord, conductance $`\varepsilon>0`$. Keep all masses equal to $`1`$. At $`\varepsilon=0`$ the vertices off the cycle are isolated. Even then $`sI_D+L_{DD}`$ is invertible for $`\operatorname{Re}s>0`$, since $`L_{DD}`$ is positive semidefinite. On a small closed disk about the chosen cycle zero, contained in that half-plane with no zero on its boundary, continuity of matrix inversion gives uniform convergence of $`e_x^{\top}G_D(s)c_{Dy}`$ to the cycle transform as $`\varepsilon\downarrow0`$. Rouché's theorem preserves the number of zeros in the disk, counted with multiplicity. Choosing a sufficiently small positive rational $`\varepsilon`$ therefore gives a failure of infinite divisibility on the original graph. This proves necessity and completes the classification.

## Relation to earlier results

H. D. Miller proved infinite divisibility of first-passage times for general continuous-time Markov chains on two, three or four states and gave counterexamples with more states. The short-path lemma allows arbitrarily many states in a reversible chain and imposes its length bound only on simple paths between the specified endpoints. [Miller, *Infinite Divisibility in Stochastic Processes*, Ann. Probab. 7 (1979), 406–417](https://api.crossref.org/works/10.1214/aop/1176995042)

The endpoint law for a birth-and-death chain is the classical sum of independent exponentials reproved by Fill. Miclo's continuous-time theorem represents absorption times as mixtures of sums of independent exponentials, with rates from the Dirichlet spectrum and weights depending on the initial law. His theorem assumes irreducibility and reversibility off the absorbing state. When deleting the target disconnects the graph, a walk started at a fixed vertex stays in its own component until absorption. Deciding infinite divisibility from such a mixture requires control of its weights or further structure. Here the Stieltjes factorizations supply that structure. [Fill, Theorem 1.1](https://arxiv.org/pdf/0707.4042#page=2) · [Miclo, *On Absorption Times and Dirichlet Eigenvalues*, Theorem 1.2](https://www.numdam.org/article/PS_2010__14__117_0.pdf#page=4)

Successive diagonal Green factors also appear in Lawler's formula for the weight of a loop-erased path. Conditional on the loop-erased path, the associated loop segments are independent. In the transfer-function setting, Herman, Martinec and Šebek give the numerator as a sum of path weights times the principal determinants left after deleting those paths. Equation (1) derives the continuous-time hitting formula directly from the Dirichlet equations. [Lawler, Proposition 3.2](https://arxiv.org/pdf/1709.07531#page=13) · [Lawler, Proposition 4.6](https://arxiv.org/pdf/1709.07531#page=20) · [Herman, Martinec and Šebek, Theorem 9, equation (43)](https://arxiv.org/pdf/1512.05222#page=7)

Abad Torres and Roy studied transmission zeros created by a weak short path and a stronger long alternative. Abad Torres's dissertation gives conditions for zeros in the closed right half-plane for a directed weak edge and an alternative path. The connection with hitting times follows from the full resolvent $`R(s)=(L+sM)^{-1}`$. Restricting $`(L+sM)R(s)e_y=e_y`$ to $`D`$ gives $`R_{xy}(s)=H_{xy}(s)R_{yy}(s)`$. The spectral expansion of $`R_{yy}`$ has nonnegative residues and strictly positive real part for $`\operatorname{Re}s>0`$. Thus $`R_{xy}`$ and $`H_{xy}`$ have exactly the same zeros there. Section 6 realizes this mechanism with symmetric jump rates and a zero strictly in the open right half-plane. [Abad Torres and Roy, *Automatica* 61 (2015), 73–79](https://api.crossref.org/works/10.1016/j.automatica.2015.07.034) · [Journal abstract](https://www.bu.edu/anderssonlab/files/2009/10/journalUpdates_201509.pdf#page=12) · [Abad Torres, doctoral dissertation, Chapter 5, Theorem 17, pp. 140–141](https://rex.libraries.wsu.edu/esploro/outputs/doctoral/Controlling-Complex-Network-Dynamics-using-Sparse/99900581733601842)
