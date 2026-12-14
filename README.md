# Method of characteristics in slab geometry

Consider the Reed cell. A particle leaving an absorbing region enters a void, crosses it without attenuation and reaches a scattering region. A formula involving division by the total cross section is undefined in the void. The characteristic solution has a finite limit there. This observation permits the use of the same sweep for all regions, even if the number of cells in the void changes.

## Reproducing a calculation

From the root in MATLAB or GNU Octave, run

```matlab
cd examples/reed
make_input
r = solution(false);
disp(r.balance)
```

Call `solution()` to plot the fluxes. Change the region widths, number of cells or material tables in `make_input.m`, then rerun it to write `mesh.mat` and `input.mat`. The solver itself has no file or graphics dependencies. The original programs are under `legacy/`. Use only the current `solver/` on the search path.

## Characteristic equation

Let $x\in(0,X)$, $g\in\{1,\ldots,G\}$, and let $\mu$ be the direction cosine along the slab normal. Assume time independence, isotropic emission and scattering, and piecewise constant material properties and sources. Scale angular flux by $4\pi$ and normalize angular weights to unity over all directions. The scalar flux is the angular mean in this convention. In cell $i$ let

$$
\mu\,\partial_x\psi_g+\Sigma_{t,ig}\psi_g=Q_{ig},
\qquad
Q_{ig}=q_{ig}+\sum_{h=1}^G\Sigma_{s,i,h\to g}\phi_{ih}.
$$

In a fixed-source problem $q$ is prescribed. In an eigenvalue calculation,

$$
q_{ig}=\frac{\chi_{ig}}{k}\sum_{h=1}^G\nu\Sigma_{f,ih}\phi_{ih}.
$$

Here $\chi$ is the emission spectrum, $\nu\Sigma_f$ is the production cross section and $k$ is the multiplication factor. `p.scatter(m,h,g)` denotes transfer **from** $h$ **to** $g$ in material $m$. In `slab_mesh.m` the material of cell $i$ is `mesh.material(i)`. The flux array has one row per cell and one column per group.

Measure distance $s$ along the trajectory from the incoming face. The path length is $L=\Delta x_i/|\mu|$. Multiplying $d\psi/ds+\Sigma_t\psi=Q$ by $\exp(\Sigma_t s)$ and integrating from $0$ to $L$ gives the outgoing value. A second integration over the segment gives the mean. With $\tau=\Sigma_t L$,

$$
b=\frac{1-e^{-\tau}}{\tau},\qquad c=\frac{1-b}{\tau},\qquad
\psi_{\rm out}=e^{-\tau}\psi_{\rm in}+LbQ,\qquad
\bar\psi=b\psi_{\rm in}+LcQ.
$$

The series of the exponential yields $b(0)=1$ and $c(0)=1/2$. `slab_coefficients.m` uses these series near zero. For example, if $\Delta x=0.5$, $|\mu|=0.5$, $\Sigma_t=0$, $Q=2$ and $\psi_{\rm in}=3$, the solution is $3+2s$ on $[0,1]$. The outgoing value is 5 and the cell mean is 4. With zero source the entire segment retains the incident value.

## Angular integration and boundaries

The original product quadrature has 128 azimuths and three distinct positive polar factors. In slab geometry, directions with equal signed normal cosine are equivalent. `slab_angles.m` combines their weights and stores positive magnitudes. `transport_sweep.m` visits cells in both orders. A vacuum face sets incident flux to zero, leaving outgoing leakage in the balance. A mirror returns the outgoing flux at equal $|\mu|$ on the next sweep. Reflected inflow must converge along with the interior flux.

## Iteration and checks

For a fixed external source, successive sweeps update the scattering source until every group and boundary passes its change test. For the eigenvalue problem, `p.singleSweep=true` updates scattering and fission once per outer step. With `false` the inner iteration holds fission fixed and converges the coupled scattering source first. All groups use the same previous iterate.

Let $P(\phi)=\sum_i\Delta x_i\sum_g\nu\Sigma_{f,ig}\phi_{ig}$. Divide the total production of the trial field by that of the old field. Multiply $k$ by this ratio and divide the trial field and retained inflow by it. Linearity then gives the same production before and after the update. For group totals $(1,2)$ and $(2,3)$ the ratio is $5/3$. MATLAB right division of these two row vectors would give $8/5$.

The absolute change in each field must be at most `p.absTol + p.tol*max(abs(field(:)))`. The eigenvalue passes a separate scalar test. `p.verbose` prints the eigenvalue history and `p.trace` prints the first cell along each sweep. On exhaustion of either limit the solver returns `converged=false`. `result.balance` is production or imposed source less removal and net leakage, integrated per unit transverse area.

Run `addpath('tests'); run_tests` from the root. The reflected homogeneous test uses the independent system $A=\operatorname{diag}(\Sigma_t)-\Sigma_s^T$. Since $A\phi=\chi(\nu\Sigma_f)^T\phi/k$, a nonzero production rate implies $k=(\nu\Sigma_f)^TA^{-1}\chi$. The test permutes group labels, checks the void solution and forces a failed inner solve.

## Numerical results

Each row corresponds to a folder in `examples/`. The following observations use GNU Octave 9.4, relative tolerance $10^{-8}$ and absolute tolerance $10^{-10}$. The residual column is the magnitude of the integrated balance defect. It depends on the chosen normalization.

| Example | Original problem | Sweeps | $k$ | Balance defect |
|---|---|---:|---:|---:|
| `reed` | Reed cell, fixed source | 66 | — | 3.72e-8 |
| `two_region` | Two regions, vacuum | 26 | 0.926506627 | 5.77e-9 |
| `seven_region` | Seven regions, base case | 77 | 1.173556055 | 4.87e-8 |
| `absorber_5` | Absorber in region 5 | 136 | 0.942612533 | 2.20e-8 |
| `absorber_6` | Absorber in region 6 | 78 | 1.022595612 | 4.72e-9 |
| `problem63_b` | Problem 63, variant b | 10304 | 0.999971408 | 2.27e-7 |
| `problem63_c` | Problem 63, variant c | 1482 | 1.000001158 | 2.07e-7 |
| `urr_3` | URR-3-0-IN | 58 | 1.599999970 | 4.48e-8 |
| `urr_6` | URR-6-0-IN | 58 | 1.599999970 | 8.97e-8 |

The two homogeneous cases provide a further check. The six-group table contains two copies of the three-group system with reversed ordering and half the emission probability in each copy. The eigenvalue must therefore be invariant. Their benchmark source is A. Sood, R. A. Forster and D. K. Parsons, *Analytical Benchmark Test Set for Criticality Code Verification*.
