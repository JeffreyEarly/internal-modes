# Surface impulse modes

`IMSurfaceImpulseModes` selects current profiles that capture the largest time-integrated kinetic energy after a unit impulse of kinematic stress at the surface. The reference column has constant positive diffusivity and stress-free boundaries after the impulse. Its depth mean never decays, so the ranking covers the decaying response only. The constant is available separately.

## Combine profiles on one grid

Choose a [mapped Lobatto grid](VerticalGrids.md) and a count of decaying profiles. This example combines four impulse profiles with five internal waves and a single constant.

```matlab
background = IMBackground(N2=@(z) 1e-5+5e-5*exp(z/300),zDomain=[-1000 0],surfaceCondition="freeSurface");
grid = IMVerticalGrid.bandwidth(background,513);
impulse = IMSurfaceImpulseModes(grid,nModes=4);
disp(impulse.capturedFraction)
disp(impulse.diagnostics.sampling)

solver = IMSolverSpectral(grid=grid);
evp = IMInternalModes.waveModesAtWavenumber(background,k=1e-4);
waves = solver.solveEVP(evp,branch="internal",nModes=5);
profiles = [impulse.constant waves.F(grid.z) impulse.F(grid.z)];
space = IMGalerkinSpace(grid,profiles);
```

Any independent sampled columns can take the place of `waves.F(grid.z)`. Include `impulse.constant` only if the other columns do not already span the constant. `nModes=0` gives zero decaying columns and still provides the constant.

`impulse.F(z)` evaluates the continuous profiles at physical depths. `impulse.sampledProfiles` holds the same values as `impulse.F(grid.z)`. Each column has unit continuous depth RMS, zero continuous depth mean and a positive surface value. [`IMGalerkinSpace`](GalerkinSpace.md) orthonormalizes the combined samples with the supplied grid weights. Use `space.Pz` for the discrete shear of this combined basis.

## What the eigenvalues measure

Write $$x=(z_s-z)/D$$ for fractional distance below the surface. The stress-free diffusion modes are $$\phi_n=\sqrt{2}\cos(n\pi x)$$ with rates $$r_n=K(n\pi/D)^2$$ for positive integers $$n$$. Integrating the product of two impulse amplitudes $$\phi_n(0)e^{-r_n t}/D$$ over time and multiplying by depth gives

$$
C_{mn}=\frac{2}{D(r_m+r_n)}=\frac{2D}{K\pi^2(m^2+n^2)}.
$$

The class diagonalizes the dimensionless matrix $$KC/D$$. Its eigenvectors and the shapes in fractional depth are independent of $$K$$ and $$D$$. For a given physical diffusivity $$K$$, multiply `responseEigenvalues` by $$D/K$$ to recover the dimensional eigenvalues $$\lambda_j$$. Each measures the depth-integrated squared response captured over time. Multiplying by $$\rho_0/2$$ gives time-integrated kinetic energy per unit area for the unit impulse. The decay rates belong to the original cosines.

The exact dimensionless trace is $$\sum_{n\ge1}1/(\pi n)^2=1/6$$. Thus `capturedFraction(j)` is six times the sum of the first $$j$$ dimensionless eigenvalues. Eight profiles capture 99.8829% of this reference response and sixteen capture 99.9968%. The fraction of work from a particular wind history requires a separate calculation.

## Surface shear

Each finite cosine sum has zero surface slope. To recover the interior limit, the class sums over one cosine index analytically before taking the derivative. For an expansion index $$n$$ it uses

$$
\sum_{m=1}^{\infty}\frac{\cos(m\pi x)}{m^2+n^2}
=\frac{\pi}{2n}\frac{e^{-n\pi x}+e^{-n\pi(2-x)}}{1-e^{-2n\pi}}-\frac{1}{2n^2}.
$$

The continuous response satisfies $$K\lambda_j F'_j(z_s^-)=F_j(z_s)$$ and $$F'_j(z_b)=0$$. The lengths `shearLengths` are $$K\lambda_j$$ in meters. `impulse.F(z,derivativeOrder=1)` differentiates the summed representation directly. Its surface slope provides a reference for checking the grid.

## Two resolution checks

**Diffusion expansion.** The first 32 positive indices are exact. Each successive block of integers from $$N+1$$ to $$2N$$ uses Gaussian quadrature for the discrete sum. `diagnostics.spectrum` compares 20 nodes per block through $$2^{33}$$ against 24 nodes per block through $$2^{45}$$. The latter supplies the returned profiles. The two leading subspaces are compared on a common depth quadrature clustered toward the surface. Relative eigenvalue changes, the subspace difference, continuous mean and Gram errors, and relative surface condition errors must each be at most $$10^{-6}$$. Unresolved requests raise `IMSurfaceImpulseModes:UnresolvedSpectrum`. `traceDeficit` records the omitted fraction of the full trace of the compressed expansion before selecting the requested count.

**Sampling grid.** `diagnostics.sampling` reports the weighted column means, the spectral norm of $$F^*MF-I$$ with $$M=\operatorname{diag}(w)/D$$, and the relative surface shear errors $$|K\lambda_j(D_z F_j)(z_s)/F_j(z_s)-1|$$. The default `samplingTolerance=0.01` applies to each of these tests. `status="underresolved"` also indicates when there are too few points for the requested columns plus the constant. Profiles remain available at the requested count, without a discrete correction. Refine the grid or retain fewer profiles if these errors matter for your application.

For example, for four profiles on a physical-depth grid, increasing the node count from 33 to 513 reduced the maximum surface shear error from 18.8% to 0.092%. A small orthogonality error after constructing the combined Galerkin space alone cannot establish that the grid resolves the original shear.
