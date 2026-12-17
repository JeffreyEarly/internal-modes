# Verifying a shared vertical space

**Refining the grid resolved the surface shear. Enlarging the trial space improved the PV inversion.** The two tests answer different questions. With 15 profiles on the default grid, changing the PV surface weight changed the reconstructed streamfunction by less than $$2\times10^{-13}$$ in relative depth RMS. The error against the exact streamfunction was $$7.93\times10^{-5}$$.

Run [the example](../ExamplesV2/galerkinModesOnSharedGrid.m) and [the workflow tests](../UnitTestsV2/IMGalerkinWorkflowTests.m) with InternalModes v2 and its declared dependencies. From a source checkout, add the root, ExamplesV2 and UnitTestsV2 to the MATLAB path. To reproduce the tables directly, use

```matlab
[byGrid,bySpace,referenceErrors,r] = IMGalerkinWorkflowTests.measureConvergence();
r.diagnostics
```

The example uses a 1,000 m free-surface column at 33° N, $$\kappa=10^{-4}\,\mathrm{m}^{-1}$$ and $$N^2=f^2[1/4+12(z/D)^2]$$. The turning depth is 250 m. The default [Galerkin space](GalerkinSpace.md) contains a constant, one surface wave, five internal waves, two subinertial waves and six [surface impulse profiles](SurfaceImpulseModes.md). The seed solver, differentiation, bottom integration, both weak eigenproblems and the unit surface response all use the supplied grid. Independent reference calculations use their own quadrature.

## Refine the grid at fixed trial dimension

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

## Enlarge the trial space on the same 513-point grid

Each row includes the constant and one free surface wave. The seed and output pairs give internal and subinertial counts, respectively. All runs use the default bandwidth grid. The 15-direction row comes from the grid study.

| Dimension | Seed pair | Impulse profiles | Output pair | Relative streamfunction error | Interior displacement RMS error | Relative unit-response displacement error |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 2, 1 | 2 | 4, 2 | 1.27e-2 | 2.00e-2 | 5.74e-2 |
| 13 | 5, 2 | 4 | 8, 4 | 5.75e-4 | 5.94e-3 | 1.59e-2 |
| 15 | 5, 2 | 6 | 8, 6 | 7.93e-5 | 7.54e-4 | 2.08e-3 |
| 19 | 8, 3 | 6 | 11, 7 | 4.24e-5 | 7.27e-4 | 1.98e-3 |
| 28 | 14, 6 | 6 | 17, 10 | 1.55e-5 | 4.37e-4 | 1.19e-3 |

The 13- and 15-direction cases use the same wave seeds. Adding two impulse profiles reduced the interior displacement error by a factor of 7.9. The extra reduced wave columns are independent combinations of the trial profiles. Their individual accuracy requires a separate reference comparison.

## Independent checks

**PV inversion.** Prescribe $$G=x^2$$ and surface anomaly $$B_s=0$$ or $$1$$. The exact streamfunction and PV are

$$
\varphi(z)=1-B_s+\frac{1}{g}\int_z^0 N^2(s)G(s)\,ds,\qquad q=-\kappa^2\varphi-\frac{2f^2x}{gD}.
$$

The example evaluates the polynomial integral analytically. The tests check it by adaptive quadrature. The $$B_s=1$$ case removes the large constant term, making the relative error sensitive to vertical structure. Each case is inverted with $$g_0=\infty,-g,-g/2$$ and $$g_d=\infty$$. The tests subtract the PV contribution to the prescribed surface anomaly and check the reconstructed endpoint values independently. The tables report the worst error across both anomalies and all three weights, using depth-mean quadrature and the interior displacement at every volume node.

**Unit response.** Integrate $$F_z=-N^2G/g$$ and $$G_z=-g\kappa^2F/f^2$$ from bottom values $$(1,0)$$ with MATLAB's ode45. Divide both profiles by $$G_s-F_s$$. Compare the Galerkin response on a separate 321-point physical-depth Gauss–Legendre rule. This tests the response with zero interior PV independently of the modal inversion.

**Waves.** Compare the surface wave, the first two internal waves and the first subinertial wave with a separate 769-point physical-depth spectral solve. A 641-point solve changed these reference depths by at most $$1.4\times10^{-13}$$ relatively and the profiles by $$1.8\times10^{-11}$$ in the wave-energy norm. Match by largest normalized overlap within each branch on the 321-point rule, require distinct matches, align phases and measure the joint error in $$(F,\kappa D G)$$. Those four waves are already present among the seeds. Equivalent-depth errors need not decrease monotonically at this precision.

**Supported grids.** Supply an increasing mapped Chebyshev–Lobatto grid on $$[-1000,0]$$ with positive physical weights and the [mapped calculus](VerticalGrids.md#mapped-lobatto-calculus). Points and weights alone cannot provide spectral derivatives or primitives. WKB requires a positive metric. These reduced solves require positive stratification and support one surface response at a positive wavenumber. The example uses only vertical equations and a prescribed flux.
