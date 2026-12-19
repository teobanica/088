# Semicircular systems with prescribed quantum symmetries

**Banica and ChatGPT** (December 2026)

[Read the paper](088.pdf) (42 pages) or [download the LaTeX source](088.tex). Theorems A-F are on [pages 2-3](088.pdf#page=2).

## Can every plane look free?

Take 3 self-adjoint variables $x_1,x_2,x_3$. For every orthonormal pair $\xi,\eta$ in $\mathbb R^3$, suppose that $\xi\cdot x$ and $\eta\cdot x$ are free standard semicircular variables. Can we still have $E(x_1x_2x_3)\ne 0$?

Yes. For any sufficiently small nonzero real $\lambda$, we construct a triple satisfying

$$
E((\xi\cdot x)(\eta\cdot x)(\zeta\cdot x))=\lambda i\det(\xi,\eta,\zeta).
$$

The determinant vanishes on every plane. In 3 dimensions it records the orientation, and the quantum symmetry group of the triple is exactly $SO_3$.

There is a way to measure $\lambda$ with a single matrix pencil. Take the 3 Pauli matrices $A_j$ and put $Y=\sum_j A_j\otimes x_j$. With the normalized matrix trace, the third moment of $Y$ is $-6\lambda$. For a free semicircular triple it is zero. See [the construction on page 8](088.pdf#page=8) and [the calculation on page 37](088.pdf#page=37).

## Which symmetries can we prescribe?

For every compact quantum subgroup $G\subset O_N^+$ with $N\geq 2$, we construct nonfree generators of the semicircular algebra with quantum symmetry group exactly $G$. Every real unit linear combination is standard semicircular. For classical $G$ we can require every hyperplane to give a free semicircular family. This works even for the trivial group.

## Guide to the paper

| Sections | Main questions and results |
| --- | --- |
| [1-2](088.pdf#page=4) | Free transport turns prescribed cumulants into generators. The volume tensor gives the example with symmetry $SO_N$. |
| [3-4](088.pdf#page=10) | Which invariant tensors vanish on every frame of a given size? When do we need only one higher cumulant? |
| [5](088.pdf#page=17) | We compute the largest frame size for all 7 free easy orthogonal quantum groups. |
| [6-8](088.pdf#page=21) | Closed walks on trees give relations for group duals and the higher hyperoctahedral series. [Question 7.7](088.pdf#page=30) concerns the remaining intermediate levels. |
| [9](088.pdf#page=33) | Scalar laws of self-adjoint pencils of size $n$ determine joint moments through degree $2n$. This bound is sharp exactly when $N\geq 2n+1$. |
| [10](088.pdf#page=38) | For subspaces of noncommutative $L^p$, the least matrix size testing complete isometry is $[m/2]+1$ for $p=2m$. No finite size suffices for other positive exponents. |

## Reproducing the calculations

The [companion programs](anc/README.md) include 11 Python checks and a C++17 computation. From the repository root, use Python 3.10 or later with NumPy and run

~~~sh
python3 anc/run.py
~~~

Compare the output with [results.txt](anc/results.txt). To include the degree-18 computation, run the following command with a C++17 compiler available.

~~~sh
python3 anc/run.py --full
~~~

For 5 edge colors, the 2,321,105,525 returns of length 18 fall into 564,258 orbits. The computation eliminates them all in 7 passes. Compare [the output](anc/returns.txt) with [the table on page 24](088.pdf#page=24). The first degree of dependence for 5 vectors lies between 20 and 28.

The [LaTeX source](088.tex) contains all the diagrams and compiles independently of the programs.

