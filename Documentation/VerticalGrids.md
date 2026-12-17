# Vertical sampling grids in V2

For a common vertical space for dynamics, start with [`space = IMGalerkinSpace.piecewiseChebyshev(background)`](GalerkinSpace.md#build-a-space-from-stratification). Inspect `space.grid.interfaces` and `space.diagnostics.quadraturePoints`. The factory detects crossings of $$N^2-f_0^2$$ and uses raw bandwidth by default. Pass `smoothingLength` in meters to filter the map. The [refinement study](GalerkinVerification.md) compares raw and smoothed bandwidth, physical depth and WKB at fixed degrees and quadrature counts.

`IMVerticalGrid` holds a common set of depths and physical quadrature weights. Pass a mapped Chebyshev–Lobatto grid to `IMSolverSpectral` to use the same nodes and coordinate for the eigenproblem and subsequent vertical calculations.

```matlab
background = IMBackground(N2=@(z) 1e-6+5e-5*exp(z/300),zDomain=[-4000 0],latitude=33,surfaceCondition="freeSurface");
grid = IMVerticalGrid.bandwidth(background,65);
solver = IMSolverSpectral(grid=grid);
evp = IMInternalModes.waveModesAtWavenumber(background,k=1e-4);
basis = solver.solveEVP(evp,nModes=6);
F = basis.F(grid.z);
Fz = grid.calculus.differentiate(F);
mass = F' * (grid.weights .* F);
```

The grid supplies the resolution and map. It must have at least four points and the same endpoints as the problem. The physical coefficients, including `N2`, always come from the problem. Public grid rows run from bottom to surface. The solver reverses the rows for its internal surface-first ordering. Evaluate modes directly on `grid.z` as above. The solver's independent quadrature for continuous normalization is unchanged.

To solve at a different resolution, use the existing `IMSolverSpectral(nEVP=129,coordinateKind="wkb")` and evaluate the modes on `grid.z` afterwards. Choose either `grid` or the independent solver options.

## Grid rules

| Constructor | Points | Weights |
| --- | --- | --- |
| `bandwidth(background,nPoints)` | Smoothed bandwidth by default, raw bandwidth for `smoothingLength=0` | Mapped Clenshaw–Curtis weights, scaled so a constant integrates exactly |
| `smoothedBandwidth(background,nPoints)` | Original interface for default or positive smoothing lengths | Same as `bandwidth` at the same positive length |
| `wkb(background,nPoints)` | Clenshaw–Curtis points in the classical WKB coordinate for strictly positive stratification | Mapped Clenshaw–Curtis weights, scaled so a constant integrates exactly |
| `fromMetric(metric,nPoints)` | Lobatto points mapped by a real, strictly positive Chebfun column $$q=dx/dz$$ | Mapped Clenshaw–Curtis weights, scaled so a constant integrates exactly |
| `physicalDepth(zDomain,nPoints)` | Clenshaw–Curtis points in depth | Clenshaw–Curtis |
| `modeRoots(basisSet,nPoints)` | Endpoints and roots of a generating mode (Early, Lelong and Smith 2020) | Nonnegative full-depth fit to the leading modes; can be zero where every fitted mode vanishes |
| `IMVerticalGrid(z=...,weights=...)` | Supplied | Supplied |

Every grid records its rule in `grid.kind` and its parameters and diagnostics in `grid.design`.

## Mapped Lobatto calculus

Each real or complex input column has one value per increasing depth. The grid and solver differentiate the global Chebyshev interpolant in the native coordinate $$x$$. For $$q=dx/dz$$ the physical operators are

$$D_z=qD_x,\qquad D_{zz}=q^2D_{xx}+q_zD_x.$$

Squaring $$D_z$$ would reinterpolate the first derivative, which can change its highest degrees on a stretched grid. Use `secondDerivativeMatrix()` for the second derivative. The solver and this matrix require a well-defined metric derivative at every node. A piecewise metric with a kink at a node fails this check.

```matlab
calc = grid.calculus;
[q,qz] = calc.metricAtDepth(grid.z);
Fzz = calc.secondDerivativeMatrix() * F;
zQuery = [-500; -200; 0];
Fquery = calc.interpolationMatrix(zQuery) * F;
primitive = calc.integrateFromBottom(F);
atNodes = primitive.values;
atQuery = primitive.evaluate(zQuery);
recovered = primitive.differentiate();   % F to roundoff
```

**For a column integral**, use `grid.integrate(F)`. The mapped factories divide the native Clenshaw–Curtis weights by $$q$$ and multiply them by a common factor so their sum is the column depth. Full-column native solver quadrature uses those exact stored weights.

**For a primitive**, `integrateFromBottom` interpolates $$F/q$$ in $$x$$ and integrates that polynomial from the bottom without rescaling. With $$N$$ nodes the integrand has degree at most $$N-1$$, so the primitive can have degree $$N$$. Its $$N+1$$ coefficients are stored in `primitive.coefficients` in increasing degree order. Differentiating `primitive.values` alone loses the distinction between $$T_N$$ and $$T_{N-2}$$. The surface value can differ from `grid.integrate(F)` when the weight normalization is appreciable.

The existing `calc.integrateFromSurface(F,zQuery)` integrates the interpolant of $$F$$ divided by the metric from each query depth to the surface using split Gauss–Legendre quadrature. `calc.quadratureRule(nPoints)` maps an interior Gauss–Legendre rule through the same coordinate. `calc.lobattoRule(nPoints)` resamples that coordinate with both endpoints and keeps the original map and smoothing length. Weak integration-by-parts accuracy depends on the resolved fields and the quadrature rule.

`IMVerticalGrid.fromSnapshot(grid.snapshot())` reconstructs the map and operators from numerical data independently of a profile or mode solve. Mode-root grids and grids created from points and weights alone lack the map needed by `IMSolverSpectral(grid=grid)`. A custom grid can supply an explicit `IMLobattoCalculus` on the exact same nodes.

## One value and two slopes at an interface

Use `IMCompositeVerticalGrid` when the field is continuous but its slope can change abruptly. Each element has its own Chebyshev polynomial and endpoint weights. The following field crosses zero at a depth of 50 m. Its slope changes from 1 below the interface to 3 above it.

```matlab
lower = IMVerticalGrid.physicalDepth([-1000 -50],65);
upper = IMVerticalGrid.physicalDepth([-50 0],17);
grid = IMCompositeVerticalGrid([lower upper]);
t = grid.zUnique + 50;
values = t + 2*max(t,0);
F = values(grid.valueIndex,:);
Fz = grid.calculus.differentiate(F);
below = grid.calculus.differentiateAt(F,-50,side="lower");
above = grid.calculus.differentiateAt(F,-50,side="upper");
shearIntegral = grid.integrate(Fz.^2);  % 950 + 9*50
```

There are 81 distinct depths and 82 quadrature rows. Rows 65 and 66 share the same value of `F`. Each contributes its own derivative and weight to the integral. Use `grid.elementRows{e}` to select all rows of element `e`. When a query lands on an interface, both `interpolationMatrix` and `differentiateAt` require a side. A bottom primitive is continuous, so `primitive.evaluate(-50)` needs no side. Each element starts with the accumulated integral from below, and `primitive.differentiate()` uses the full series on each element.

For a stretched grid, supply one point count per element in bottom-to-surface order. You can also join grids created by `IMVerticalGrid.fromMetric` directly.

```matlab
grid = IMCompositeVerticalGrid.bandwidth(background,interfaces=-50,nPoints=[1536 512],smoothingLength=0);
primitive = grid.calculus.integrateFromBottom(background.N2(grid.z));
```

Use `interfaces` to split the polynomial approximation and `breakpoints` to help represent a nonsmooth stratification. A breakpoint alone leaves the number of elements unchanged. The default filter length uses the full depth and the number of distinct depths. The filter acts once across the column, with Neumann conditions only at the physical bottom and surface. Each element then uses the restriction of this common metric. Setting `smoothingLength=0` selects raw bandwidth. The composite grid supplies piecewise calculus. The single-polynomial solver `IMSolverSpectral` continues to take an `IMVerticalGrid`.

## The smoothed-bandwidth default

Calling `IMVerticalGrid.bandwidth` or `IMCompositeVerticalGrid.bandwidth` directly selects smoothing by default. Use `smoothingLength=0` to reproduce the raw map used by the Galerkin factory. Supplying a grid to `IMGalerkinSpace.piecewiseChebyshev(grid,degree=...)` preserves its map and point counts.

The stretching uses the local squared-frequency bandwidth

$$B=\sqrt{(N^2+\tilde f^2-f_0^2)^2+4f_0^2\tilde f^2},\qquad \tilde f=2\Omega\cos\phi,$$

which stays positive in neutral layers when the column rotates. It is smoothed with a Helmholtz filter, $$Q-L_s^2Q_{zz}=B$$, with $$Q_z=0$$ at both endpoints. Points are Clenshaw–Curtis nodes in $$x=\int\sqrt Q\,dz$$, mapped back to depth. Smoothing changes only where the points go; the physical problem keeps its own stratification and rotation.

The default smoothing length is

$$L_s = 2.5\,\frac{D}{N_z-1}.$$

This is provisional. It comes from the joint modal-recovery study in the `wave-vortex-model-coordinate-grid` note. The counts below hold only under that study's conditions: a 1000 m column with a 200 m neutral surface layer, latitude 45°, a 10 km wavelength, `g0 = 0` and `gd = -0.01`, data containing only the retained modes, and the study's joint overlap correction applied after the direct projectors, with fixed energy, enstrophy, boundary and noise tolerances. Under those conditions, at 65 points, the default recovers 151 physical plus 2 neutral-label amplitudes, against 127 on a piecewise grid split at the neutral-layer joins. Smoothing lengths below about 1.2 grid spacings fail to resolve the mandatory boundary modes. The counts depend on that recovery procedure in addition to the sampling rule.

The original neutral-label counts used the historical generalized-energy-dependent endpoint policy: `g0=0` selected a Neumann surface for the neutral cap. The current manuscript and provider instead fix both interval endpoint labels (DD sine modes). The [DD requalification](NeutralLabelGridRequalification.md) independently confirms 151 physical plus two neutral amplitudes at the exact 65-point default, `Ls=39.0625 m`, with the same acceptance budgets and study joint correction. The original archive contained neighboring smoothing lengths rather than that exact default; its previously quoted default count is now directly measured.

Retained-band recovery is a separate question from contamination by omitted modes. Near the maximum retained counts, unresolved modes produce large false retained amplitudes on every tested grid. The DD requalification confirms that retaining about 10% fewer physical modes per family sharply reduces this amplification on the exact default, from 151 to 134 physical amplitudes with both labels retained. Substantial physical-tail contamination remains, and reducing physical counts leaves unresolved neutral-label contamination unchanged. A count margin is not an aliasing guarantee; see the separate identical-source and adjacent-tail controls in the [requalification report](NeutralLabelGridRequalification.md).

At 33 points, among the tested candidates and with the study's degree-five local reconstruction, the smallest boundary errors occur for smoothing lengths near 2.4–3.4 grid spacings, while a fixed length in metres does markedly worse. On that evidence the length is scaled with the grid spacing. The DD requalification directly measures 3.92325% boundary-shape error at the exact default of 78.125 m, which fails the 1% criterion along with every other tested 33-point grid. The error is not monotone in smoothing length and the exact default is not the best 33-point candidate. Other stratifications, boundary choices and wavenumbers are still being validated.

Supply `breakpoints` at depths where `N2` is not smooth, for example the ends of a neutral layer, so the bandwidth is represented accurately. A positive `smoothingLength` is in meters. `IMVerticalGrid.bandwidth(background,nPoints,smoothingLength=0)` skips the filter and uses $$Q=B$$, which must be strictly positive throughout the column.

## Limits of a fixed grid

A fixed number of points resolves only part of each family, and the boundary-buoyancy (zero-APV) responses thin as the horizontal wavenumber grows. In the 33-point comparison for the 1000 m column with a neutral surface layer, none of the tested grids (global smoothing lengths from 18 m to 2.4 km, physical depth, raw bandwidth and the piecewise benchmark) resolved the surface zero-APV response to the 1% shape tolerance under the study's degree-five reconstruction; the best reached 1.3% (piecewise) and 2.7% (smoothed). That finite sweep does not show that every 33-point grid or reconstruction must fail. More points are the natural next step in such a case, and the achieved boundary-mode accuracy should be reported rather than assumed.
