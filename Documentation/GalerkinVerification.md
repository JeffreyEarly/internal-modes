# Verifying a shared vertical space

## Direct construction from stratification

**Start with degrees `[136 20]` for this column.** A 10 m surface profile has a relative shear error of $$2.46\times10^{-6}$$ at these degrees. Increasing the degrees to `[176 24]` reduces it to $$1.34\times10^{-8}$$. Doubling the quadrature leaves both values unchanged to three significant figures. The default `[1536 512]` points are conservative here. Even `[384 128]` sufficed for this smooth example.

Run [the direct example](../ExamplesV2/directGalerkinModes.m) and [the tests](../UnitTestsV2/IMDirectGalerkinWorkflowTests.m) with InternalModes v2 and its declared dependencies. From the source root with dependencies on the MATLAB path, run `addpath(pwd,"ExamplesV2","UnitTestsV2")`. The full study runs separately from the focused tests.

```matlab
r = directGalerkinModes();
r.diagnostics
results = IMDirectGalerkinWorkflowTests.measureConvergence();
results.byDegree
results.byQuadrature
results.byMap
```

The 1,000 m free-surface column at 33° N has $$N^2=f_0^2[1/4+12(z/D)^2]$$. The [factory](GalerkinSpace.md#build-a-space-from-stratification) finds the crossing at −250 m. The example solves for PV once and reuses the space for waves and the unit surface response at $$\kappa=10^{-5},10^{-4},10^{-3}\,\mathrm{m}^{-1}$$. The tables use the middle wavenumber. The tests also compare the automatically detected split with `interfaces=-250` and all other settings supplied explicitly.

### Vary the degree on a fixed grid

Project $$F=e^{z/L}$$ with $$L=10\,\mathrm{m}$$ on the raw bandwidth grid with `[1536 512]` points. Compare the reconstructed field, shear and bottom primitive with $$F$$, $$F/L$$ and $$G=L(F-e^{-D/L})/D$$. Errors are relative depth RMS on independent Gauss–Legendre rules in physical depth with 321 points below the interface and 161 above.

| Degrees | Dimension | Field | Shear | Primitive | Flux coefficients | Weak residual |
|---|---:|---:|---:|---:|---:|---:|
| 68, 10 | 79 | 9.52e-3 | 4.15e-2 | 6.69e-3 | 6.85e-15 | 3.25e-16 |
| 120, 16 | 137 | 2.85e-5 | 2.40e-4 | 1.38e-5 | 1.42e-14 | 3.25e-16 |
| 128, 18 | 147 | 2.75e-6 | 2.67e-5 | 1.20e-6 | 1.70e-14 | 2.49e-16 |
| 136, 20 | 157 | 2.23e-7 | 2.46e-6 | 8.88e-8 | 1.91e-14 | 5.00e-16 |
| 144, 22 | 167 | 1.52e-8 | 1.90e-7 | 5.59e-9 | 2.13e-14 | 4.77e-16 |
| 176, 24 | 201 | 8.89e-10 | 1.34e-8 | 3.02e-10 | 2.34e-14 | 8.06e-16 |

**Why is the flux accurate even in the first row?** The example prescribes $$J=e^{z/L}$$ directly on the quadrature grid. The flux column compares the weak divergence coefficients with the independently integrated projections of $$J_z$$ in relative Euclidean norm. The constant test recovers $$J_s-J_b$$ after multiplication by $$D$$ to within $$5\times10^{-16}$$. Computing a flux from the shear of a reconstructed field would also incur the shear error.

The weak residual is the largest relative residual of the wave, PV and unit-response solves. It measures the equations tested in the chosen finite space. It cannot detect structure outside that space. The first row solves those equations to roundoff while missing 4.15% of the shear in relative RMS.

### Vary the quadrature and map independently

The table reports relative shear error. The first four rows hold the raw map fixed. The last three change the map at the default point counts.

| Map | Points | Degrees 136, 20 | Degrees 176, 24 |
|---|---|---:|---:|
| Raw bandwidth | 384, 128 | 2.46e-6 | 1.34e-8 |
| Raw bandwidth | 768, 256 | 2.46e-6 | 1.34e-8 |
| Raw bandwidth | 1536, 512 | 2.46e-6 | 1.34e-8 |
| Raw bandwidth | 3072, 1024 | 2.46e-6 | 1.34e-8 |
| Bandwidth, 50 m smoothing | 1536, 512 | 2.49e-6 | 1.36e-8 |
| Physical depth | 1536, 512 | 2.22e-6 | 1.20e-8 |
| WKB | 1536, 512 | 3.64e-5 | 8.99e-8 |

Raw and smoothed bandwidth give similar errors here. Physical depth performs slightly better on this analytic profile. Keep the raw map as a starting choice and test the actual stratification and shortest vertical scales of interest before reducing the quadrature or choosing a smoothing length.

### Check the branch energies separately

Project the same $$(F,G)$$ onto the wave columns in the wave-energy inner product using the independent quadrature. Divide the squared amplitudes by the energy of the prescribed pair. This keeps any missing energy visible. The following fractions describe this prescribed profile alone.

| Degrees | Total captured | Surface | Internal | Subinertial | Uncertain sign |
|---|---:|---:|---:|---:|---:|
| 68, 10 | 0.999909391 | 0.020066598 | 0.023846126 | 0.955996666 | 0 |
| 136, 20 | 1.000000000 | 0.020066598 | 0.023844476 | 0.956088926 | 0 |
| 176, 24 | 1.000000000 | 0.020066598 | 0.023844470 | 0.956088929 | 2.83e-9 |

At the default resolution, 2048 quadrature rows integrate the products of 157 independent directions. The wave solve returns one surface, 135 internal and 21 subinertial columns. At dimension 201, three equivalent depths have signs sensitive to roundoff in this run. Their energy is included in the total and reported separately using `diagnostics.depthSignResolved`. A converged total alone cannot establish an accurate partition or certify every individual mode.

For a known partition, combine the first internal and first subinertial modes of an independent spectral solution with amplitudes $$\sqrt{0.3}$$ and $$\sqrt{0.7}$$. The default calculation recovers each energy fraction within $$2\times10^{-13}$$. At $$\kappa=10^{-16}\,\mathrm{m}^{-1}$$ all computed frequencies round to $$|f_0|$$. The test still recovers the 30% and 70% shares within $$10^{-8}$$ by using signed equivalent depths.

### Check the physical solutions

- **Waves.** Match the surface wave, first two internal waves and first subinertial wave by overlap within each branch. At the default resolution the largest relative errors against a 769-point physical-depth spectral solve were 2.23e-12 in equivalent depth and 2.58e-10 in the joint $$(F,\kappa D G)$$ norm. Changing the reference from 641 to 769 points changed the profiles by at most 1.72e-11. Use `IMSolverSpectral` and check convergence of the requested modes when individual eigenfunctions are the target.
- **PV.** The [prescribed inversion below](#independent-checks) uses two surface anomalies. At the default resolution the relative streamfunction error was 3.64e-13 and the interior displacement RMS error was 3.79e-11 for $$g_0=-g$$. Repeating with $$g_0=\infty,-g/2$$ changed these fields by at most 6.09e-13 and 4.00e-12 in the same norms. Each wavenumber also satisfies the column balance $$\int_{-D}^0(q+\kappa^2\varphi)\,dz=-f_0^2(\varphi_s+B_s)/g$$ to within $$10^{-7}$$ after scaling by $$g/f_0^2$$. Check the physical boundary values with `G` separately from the displacement computed from shear with `GInterior`. In the automatic and explicit constructions the latter differed by up to 4.37e-8 near the bottom, even though their depth RMS difference was below 1e-9 and their boundary values agreed within 1e-10.
- **Unit surface response.** The independent initial-value integration described below gives relative errors of 3.10e-15 in $$F$$ and 4.88e-11 in interior $$G$$ on the split Gauss rules at the default resolution.

## Supplied profiles on a single grid

**Refining the grid resolved the surface shear. Enlarging the trial space improved the PV inversion.** The two tests answer different questions. With 15 profiles on the 513-point smoothed bandwidth grid, changing the PV surface weight changed the reconstructed streamfunction by less than $$2\times10^{-13}$$ in relative depth RMS. The error against the exact streamfunction was $$7.93\times10^{-5}$$.

Run [the example](../ExamplesV2/galerkinModesOnSharedGrid.m) and [the workflow tests](../UnitTestsV2/IMGalerkinWorkflowTests.m) with InternalModes v2 and its declared dependencies. From a source checkout, add the root, ExamplesV2 and UnitTestsV2 to the MATLAB path. To reproduce the tables directly, use

```matlab
[byGrid,bySpace,referenceErrors,r] = IMGalerkinWorkflowTests.measureConvergence();
r.diagnostics
```

The example uses a 1,000 m free-surface column at 33° N, $$\kappa=10^{-4}\,\mathrm{m}^{-1}$$ and $$N^2=f^2[1/4+12(z/D)^2]$$. The turning depth is 250 m. This example’s [supplied profiles](GalerkinSpace.md#supply-a-constant-and-five-wave-profiles) include a constant, one surface wave, five internal waves, two subinertial waves and six [surface impulse profiles](SurfaceImpulseModes.md). The seed solver, differentiation, bottom integration, both weak eigenproblems and the unit surface response all use the supplied grid. Independent reference calculations use their own quadrature.

### Refine the grid at fixed trial dimension

All 18 runs retained 15 independent directions. The reduced wave eigenproblem returned one surface, eight internal and six subinertial columns in each case. The table gives the largest relative surface shear error of the six impulse profiles, followed by the relative error in the weak flux coefficients.

| Map | Shear, 129 points | Shear, 257 | Shear, 513 | Flux, 129 points | Flux, 257 | Flux, 513 |
|---|---:|---:|---:|---:|---:|---:|
| Physical depth | 6.82% | 1.82% | 0.462% | 1.19e-13 | 8.56e-14 | 9.60e-14 |
| WKB | 21.2% | 6.33% | 1.68% | 1.73e-5 | 2.21e-7 | 2.05e-9 |
| Raw bandwidth | 8.96% | 2.43% | 0.621% | 1.55e-7 | 1.52e-9 | 1.28e-11 |
| Default bandwidth | 8.95% | 2.43% | 0.621% | 1.55e-7 | 1.52e-9 | 1.27e-11 |
| Bandwidth, 50 m smoothing | 8.93% | 2.42% | 0.619% | 1.53e-7 | 1.51e-9 | 1.25e-11 |
| Custom | 4.67% | 1.22% | 0.309% | 4.15e-8 | 3.68e-10 | 2.94e-12 |

The example defaults to 513 points because the default bandwidth map then meets the 1% impulse sampling tolerance. The WKB map still underresolves the sixth profile at 513 points. A separate check of the same six profiles at 769 WKB points gave 0.755% maximum shear error. These resolution choices depend on the profiles and map. The default smoothing length is $$2.5D/(n-1)$$ for $$n$$ nodes. The custom metric is $$1+x^2$$ with $$x=(z+D)/D$$.

For $$J=1+x^2$$, the independent flux calculation integrates the trial interpolants against $$J_z=2x/D$$ in physical depth. Changing the Gauss–Legendre rule from $$2n$$ to $$3n$$ points changed the coefficient vector by at most $$3.3\times10^{-14}$$ in relative norm. Testing with the constant gave the net boundary flux divided by depth, $$1/D$$, to within $$7\times10^{-16}$$ relative error on every grid.

| Maximum across maps | 129 points | 257 points | 513 points |
|---|---:|---:|---:|
| Relative weak residual | 3.80e-16 | 7.20e-16 | 8.19e-16 |
| Wave profile error, four matched modes | 5.14e-7 | 2.29e-8 | 1.41e-8 |
| Relative equivalent-depth error, same modes | 7.10e-8 | 8.79e-8 | 7.80e-8 |
| Interior displacement RMS error | 7.50e-4 | 7.53e-4 | 7.55e-4 |

The depth-mean Gram errors, reconstruction errors, bottom primitive and nodal $$F=D G_z$$ checks stayed below $$6\times10^{-15}$$. The weak residual measures the finite equations. It can be tiny even when the surface shear error exceeds 20%.

### Enlarge the trial space on the same 513-point grid

Each row includes the constant and one free surface wave. The seed and output pairs give internal and subinertial counts, respectively. All runs use the default bandwidth grid. The 15-direction row comes from the grid study.

| Dimension | Seed pair | Impulse profiles | Output pair | Relative streamfunction error | Interior displacement RMS error | Relative unit-response displacement error |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 2, 1 | 2 | 4, 2 | 1.27e-2 | 2.00e-2 | 5.74e-2 |
| 13 | 5, 2 | 4 | 8, 4 | 5.75e-4 | 5.94e-3 | 1.59e-2 |
| 15 | 5, 2 | 6 | 8, 6 | 7.93e-5 | 7.54e-4 | 2.08e-3 |
| 19 | 8, 3 | 6 | 11, 7 | 4.24e-5 | 7.27e-4 | 1.98e-3 |
| 28 | 14, 6 | 6 | 17, 10 | 1.55e-5 | 4.37e-4 | 1.19e-3 |

The 13- and 15-direction cases use the same wave seeds. Adding two impulse profiles reduced the interior displacement error by a factor of 7.9. The extra reduced wave columns are independent combinations of the trial profiles. Their individual accuracy requires a separate reference comparison.

### Independent checks

**PV inversion.** Prescribe $$G=x^2$$ and surface anomaly $$B_s=0$$ or $$1$$. The exact streamfunction and PV are

$$
\varphi(z)=1-B_s+\frac{1}{g}\int_z^0 N^2(s)G(s)\,ds,\qquad q=-\kappa^2\varphi-\frac{2f^2x}{gD}.
$$

The example evaluates the polynomial integral analytically. The tests check it by adaptive quadrature. The $$B_s=1$$ case removes the large constant term, making the relative error sensitive to vertical structure. Each case is inverted with $$g_0=\infty,-g,-g/2$$ and $$g_d=\infty$$. The tests subtract the PV contribution to the prescribed surface anomaly and check the reconstructed endpoint values independently. The tables report the worst error across both anomalies and all three weights, using depth-mean quadrature and the interior displacement at every volume node.

**Unit response.** Integrate $$F_z=-N^2G/g$$ and $$G_z=-g\kappa^2F/f^2$$ from bottom values $$(1,0)$$ with MATLAB's ode45. Divide both profiles by $$G_s-F_s$$. Compare the Galerkin response on a separate 321-point physical-depth Gauss–Legendre rule. This tests the response with zero interior PV independently of the modal inversion.

**Waves.** Compare the surface wave, the first two internal waves and the first subinertial wave with a separate 769-point physical-depth spectral solve. A 641-point solve changed these reference depths by at most $$1.4\times10^{-13}$$ relatively and the profiles by $$1.8\times10^{-11}$$ in the wave-energy norm. Match by largest normalized overlap within each branch on the 321-point rule, require distinct matches, align phases and measure the joint error in $$(F,\kappa D G)$$. Those four waves are already present among the seeds. Equivalent-depth errors need not decrease monotonically at this precision.

**Supported grids.** Supply an increasing mapped Chebyshev–Lobatto grid on $$[-1000,0]$$ with positive physical weights and the [mapped calculus](VerticalGrids.md#mapped-lobatto-calculus). Points and weights alone cannot provide spectral derivatives or primitives. WKB requires a positive metric. These reduced solves require positive stratification and support one surface response at a positive wavenumber. The example uses only vertical equations and a prescribed flux.
