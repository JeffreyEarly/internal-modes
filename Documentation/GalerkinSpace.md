# A vertical Galerkin space

`IMGalerkinSpace(grid,profiles)` represents the span of the columns you supply. It uses the [grid's mapped Lobatto calculus](VerticalGrids.md#mapped-lobatto-calculus) and strictly positive physical weights. Each real or complex column has one sample per depth, from bottom to surface.

## Start with a constant and five wave profiles

```matlab
background = IMBackground(N2=@(z) 1e-5+5e-5*exp(z/300),zDomain=[-1000 0],surfaceCondition="freeSurface");
grid = IMVerticalGrid.bandwidth(background,65);
solver = IMSolverSpectral(grid=grid);
evp = IMInternalModes.waveModesAtWavenumber(background,k=1e-4);
waves = solver.solveEVP(evp,branch="internal",nModes=5);
profiles = [ones(grid.nPoints,1) waves.F(grid.z)];
space = IMGalerkinSpace(grid,profiles);

values = [exp(grid.z/60) 1i*exp(grid.z/200)];
a = space.project(values);
approximation = space.reconstruct(a);
```

Here `space.nModes` is six. The first basis function is the constant with zero shear. The remaining five have zero weighted mean. The constructor preserves the order of the supplied directions. It only includes a constant when the supplied span contains one.

## Coordinates and vertical calculus

With $$M=\operatorname{diag}(w)/D$$, the sampled basis satisfies $$P^*MP=I$$. Projection applies the physical quadrature pairing $$P^* M v$$ and reconstruction returns $$P a$$. The coefficients in `a` belong to the orthonormal basis. To convert coefficients from the original profiles, multiply them by `space.changeOfBasis`, the upper triangular matrix $$T$$ satisfying $$X=P T$$ for the supplied matrix $$X$$.

The constructor scales each input to unit depth RMS, factors the weighted columns by thin QR and obtains the numerical rank from the singular values of the triangular factor. `space.diagnostics` reports the input RMS values, scaled singular values, rank, condition number and orthogonality error. A singular value at or below `rankTolerance` times the largest (default `1e-12`) triggers `IMGalerkinSpace:RankDeficient`. Remove redundant columns or increase the grid resolution before trying again.

The grid differentiates the orthonormalized profiles to obtain `space.Pz`. It also integrates them from the bottom to form $$Q(z)=D^{-1}\int_{z_b}^z P(s)\,ds$$. Rows `[1 end]` of `space.P`, `space.Pz` and `space.Q` give the bottom and surface traces. Use `space.primitive.evaluate(zQuery)` between nodes and `grid.D*space.primitive.differentiate()` to recover $$P$$ with the extra polynomial degree intact. `space.diagnostics.surfaceTraceError` measures the largest difference between `space.Q(end,:)` and `grid.integrate(space.P)/grid.D`. The primitive uses the original Jacobian, while the quadrature weights are scaled to integrate constants exactly.

## Project a vertical flux divergence

For a flux $$J$$ positive in the direction of increasing depth coordinate $$z$$, integration by parts gives

$$
b = \frac{P(z_s)^* J_s - P(z_b)^* J_b}{D} - P_z^* M J.
$$

Supply the surface and bottom fluxes independently of the sampled interior profile. Each can be a scalar shared by all fields or a row with one entry per field. The volume quadrature uses every row of $$J$$, including the two endpoint samples.

```matlab
K = 0.01*exp(grid.z/100);
J = K.*(space.Pz*a);
b = space.projectFluxDivergence(J,surfaceFlux=0,bottomFlux=0);
power = real(diag(a'*b));
```

For these closed boundaries and nonnegative $$K$$, each column satisfies $$\operatorname{Re}(a^* b)=-\sum_i w_i K_i |(P_z a)_i|^2/D\leq 0$$. With the constant first, `b(1,:)` gives $$(J_s-J_b)/D$$ for any interior flux. The caller chooses the flux law and the imposed boundary values.

## Quadrature error in integration by parts

Directly projecting a known derivative and integrating by parts can give different results at finite resolution. In `IMGalerkinSpaceTests.integrationByPartsConvergesWithQuadrature`, the test function is one and $$J=J_z=e^z$$ on $$[-4,0]$$ with metric $$dx/dz=e^z$$. The weak coefficient follows directly from the endpoint values, $$(1-e^{-4})/4$$. The absolute difference from `space.project(exp(grid.z))` decreased from $$2.78\times10^{-3}$$ at 7 nodes to $$1.47\times10^{-7}$$ at 33 and $$1.11\times10^{-16}$$ at 129 in a double-precision check. The constant flux budget held to roundoff throughout. For a general test profile, differentiation and the resolution of the product in the volume integral also matter.

## Solve for waves, PV and boundary buoyancy

Continue with the six-dimensional space above. Each eigenproblem selects its own combinations of the same six profiles. The boundary-buoyancy solution is a forced response in that same space. It adds no independent direction. To include surface shear in both eigenproblems, add [surface impulse profiles](SurfaceImpulseModes.md) to the columns before constructing the space.

```matlab
k = evp.parameters.k;
waveModes = space.solveEVP(evp);
pvEVP = IMInternalModes.geostrophicAPVModes(background,g0=-background.g,gd=Inf);
pv = space.solveEVP(pvEVP);
problem = IMGeostrophicZeroAPVModes.atWavenumber(background,k,endpoints="surface");
bb = space.solveGeostrophicZeroAPVModes(problem);

% A unit constant streamfunction has q = -k^2 and surface anomaly B = -1.
q = -k^2*ones(size(grid.z));
B = -1;
mu = pv.inversionFactors(k);
A = -(pv.coefficients'*space.project(q))./mu.';
Abb = B-pv.boundaryTraces.B(2,:)*A;
phi = pv.F(grid.z)*A+bb.F(grid.z)*Abb;
```

The result is $$\varphi=1$$. Change $$g_0$$ to $$\infty$$ and repeat the PV solve and reconstruction. The modal amplitudes and boundary correction change, while the same prescribed PV and surface anomaly recover the same flow. Keep all PV columns for this identity. A subset can span a different space for each surface weight.

These solvers require a free surface, a nonzero Coriolis parameter, positive stratification and the grid's physical domain. Supply one positive wavenumber for waves, the boundary response and PV inversion. The PV eigenproblem accepts signed nonzero $$g_0$$ or positive infinity, with $$g_d=\infty$$. The zero-APV solve accepts the surface endpoint only. The existing paired geostrophic solvers support neutral layers.

### Waves

The columns of `waveModes.coefficients` form the matrix $$C$$ in $$F=PC$$ and $$G=QC$$. If $$Q_s$$ is the surface row of $$Q$$, the Hermitian problem for each column $$c$$ is

$$
\left[\frac{D^2}{g}Q^* M\,\operatorname{diag}(N^2-f^2)Q+D Q_s^*Q_s\right]c=h\left[I+(kD)^2Q^* M Q\right]c.
$$

The positive matrix on the right defines the `waveEnergy` normalization. On the grid $$F=D G_z$$. Between nodes, `Gz(z)` differentiates the full mapped primitive. On a nonlinear map, interpolating $$F$$ and interpolating $$F$$ divided by the map metric can give different off-grid values after applying the chain rule.

The sign of $$h$$ distinguishes the internal branches even when the frequency rounds to $$|f|$$. Following the v2 ordering, `modeInfo.branch` labels the largest positive depth as `surface` when the space has a resolved surface primitive trace. Other positive depths are `internal`, negative depths are `subinertial` and exact zeros are `zeroDepth`. Include a constant or a free surface wave when interpreting the surface branch. A space containing only internal waves can still have a nonzero surface trace. Check `diagnostics.depthSignResolved` for signs sensitive to roundoff in the reduced problem.

### PV and the unit surface response

With $$s=P(z_s)$$ and $$r=1/h$$, the PV problem is

$$
\left[P_z^* M\,\operatorname{diag}(g/N^2)P_z+\frac{1+g/g_0}{D}s^*s\right]c=r c.
$$

The `rmsF` normalization gives $$C^*C=I$$. For $$g_0=-g$$ a constant in the supplied span has $$r=0$$, $$h=\infty$$ and a regular inversion factor $$\mu=k^2$$. A negative $$r$$ can instead give $$\mu=k^2+f^2r/g=0$$. `pv.inversionFactors(k)` checks the separation $$|\mu|/(k^2+|f^2r/g|)$$ against `muTolerance` (default `sqrt(eps)`) before the caller divides by it.

Use `GInterior(grid.z)` for the volume expression $$-gF_z/N^2$$ at every quadrature node. Use `G(grid.z)` for profiles with the physical endpoint values $$G_b=0$$ and $$G_s=F_s+B_s$$. `boundaryTraces` stores bottom and surface rows in that order. For PV modes $$B_s=(g/g_0)F_s$$. When the space contains a constant, the constant test also gives $$G_s=D r (1,F)$$. If this form amplifies less roundoff, the solver uses it to compute $$B_s=G_s-F_s$$ and records the columns in `diagnostics.usedColumnBalance`.

The zero-APV response has $$B_s=1$$ and carries no interior PV. Its coefficients satisfy

$$
\left[k^2I+P_z^* M\,\operatorname{diag}(f^2/N^2)P_z+\frac{f^2}{gD}s^*s\right]c_{\mathrm{bb}}=-\frac{f^2}{gD}s^*.
$$

This physical operator is independent of $$g_0$$. The same response works for every admissible PV basis on this space at the given wavenumber.

## Why Galerkin modes need separate result classes

**A Galerkin mode can satisfy its weak eigenvalue problem to machine precision while having substantial pointwise errors.** The weak residual measures how well the equations hold when tested against the functions in the chosen space. A thin layer of strong shear can be invisible to those tests.

For example, take a space containing only the constant $$F=1$$. For a free surface with $$g_0=g_d=\infty$$, the weak potential vorticity problem gives $$h=D$$. The interior displacement $$G=-g F_z/N^2$$ vanishes everywhere, yet the free-surface condition gives $$G(z_s)=F(z_s)=1$$. The weak equation balances exactly because it includes the surface value separately. Refining the grid alone cannot give a constant profile any shear.

For this reason, `IMGalerkinWaveModes` and `IMGalerkinGeostrophicModes` share `IMGalerkinModes` as their base class. Inheriting from `IMInternalModesBasis` would bring in methods that use pointwise identities from the continuous equations, such as $$G_z=F/h$$ for hydrostatic modes. In this example that formula would return $$1/D$$ even though the interior derivative is zero.

Inspect `diagnostics.weakResidual` and `diagnostics.weakResidualAbsolute` for the relative backward error and absolute residual norm of each column. Large shear in one mode can set the scale of the whole matrix. To check whether a mode resolves the continuous solution, enlarge the trial space and refine the grid independently, then compare the profiles, shear and boundary values.
