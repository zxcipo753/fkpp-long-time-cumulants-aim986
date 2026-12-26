# Long-Time Cumulants of the Stochastic Logistic Fisher–KPP Front

Peiwei Wu and Qian Peng  
December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [MIT license](LICENSE)

## Result

The equation on the real line has diffusivity one, logistic reaction
$u(1-u)$ and Itô–Walsh noise $N^{-1/2}\sqrt{u(1-u)}$ of Lebesgue
space-time white-noise intensity. The initial condition is the left
step. The position $X(t)$ is the integral over the whole line of the
solution minus that step.

For every sufficiently large fixed real $N$, all cumulant rates
$b_j(N)=\lim_{t\to\infty}\kappa_j(X(t))/t$ exist and are finite.
For each fixed integer $j\ge2$,

$$
\lim_{N\to\infty}(\log N)^3 b_j(N)=2\pi^2 j!\,\zeta(j).
$$

The scaled variance per unit time is $2\pi^4/3$. In the convention
$\operatorname{Var} X(t)\sim 2D_Nt$, the corresponding scaled
diffusion coefficient is $\pi^4/3$. One threshold for $N$ works for
existence at every order. The weak-noise estimates are for fixed orders.

Corollary 1 concerns the almost-sure speed of the right support edge
starting from a linear ramp of width one. With $N=\epsilon^{-2}$ and
$\ell=\log(\epsilon^{-2})$ it gives

$$
v_\epsilon=2-\frac{\pi^2}{\ell^2}
+\frac{6\pi^2\log\ell}{\ell^3}+O(\ell^{-3}).
$$

## Reading guide

The [earlier bounded-window paper](https://doi.org/10.5281/zenodo.25656322)
studies a bounded number of scaled time units. Here physical time tends
to infinity first. The introduction gives a covariance example showing
why the two questions differ.

| Sections | Role in the argument |
| --- | --- |
| 1–3 | Construct ordered solutions, control the support at deterministic times, and prepare a profile of possibly growing width. |
| 4–6 | Recover the position from a sine projection and compare two translated profiles at regular observation times. |
| 7 | Bound the absolute conditional moment error averaged over starting times in (27). |
| 8–9 | Couple the profiles, prove mixing in (31), and obtain the stationary conditional estimate (32). |
| 10 | Sum over all relative lags in (35), transfer the rates to the step at real times, and identify the edge speed for the ramp. |

## Reproduction

Use Python 3.8 or later with assertions enabled. The script uses the
standard library and needs no data files or network connection. From
this directory run

~~~sh
OMP_NUM_THREADS=1 python3 verify.py
~~~

The final line is `PASS (finite checks only)`. The program uses rational
arithmetic to check sampled covariance sums and mixed-lag counts, a
two-state example, the logistic covariance and reaction identities,
the branching Laplace flow, selected numerical margins, finite Euler
products and moment–cumulant identities through order eight. It checks
lag counts at orders two through six and spans one through four.
The stochastic estimates, absolute summability, limiting constants and
edge-speed argument are proved in the paper. These calculations do
not simulate the equation or formally verify the analytic proof.

To rebuild the PDF with a current TeX Live installation, run the following
commands in this directory. References are included in the source.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~
