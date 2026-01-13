# Adding phonon–magnon scattering matrices

This note explains how the phonon scattering matrix is assembled in Phoebe and how the new phonon–magnon pathway integrates with the existing infrastructure.

## How the phonon scattering matrix is built

The phonon block is assembled in `addPhPhScattering` (`src/bte/ph_scattering.cpp`). The helper iterates over the q-point pairs produced by `getIteratorWavevectorPairs`, batches q₁ values to reuse Fourier transforms inside `Interaction3Ph::getCouplingsSquared`, symmetrizes the couplings, and then branches into three execution modes:

- **fullMatrix**: fills the dense scattering matrix together with linewidths, applying symmetry rotations whenever `context.getUseSymmetries()` is enabled.
- **matrixVectorProduct**: applies the matrix to input populations without storing it, rotating the incoming populations from irreducible to reducible points on the fly.
- **linewidthOnly**: accumulates diagonal rates and, when requested, separates Umklapp and normal contributions.

Energy conservation and smearing are handled uniformly through `DeltaFunction::smearingFactory`, so Gaussian, adaptive, and tetrahedral options are shared across channels. Bose factors are cached via `precomputeOccupations`, which reads the current `StatisticsSweep` and the band structure’s `stateToBte` mapping.

## What changes for phonon–magnon scattering

- **Magnon inputs**: Provide a `BaseBandStructure` for magnons (energies, eigenvectors, and `stateToBte` mappings) and an `InteractionPhMag` instance. The interaction wrapper holds user-supplied functors that return |g|² tensors for absorption (`k+q`) and emission (`k−q`) processes.
- **Registering the channel**: Call `PhScatteringMatrix::setPhononMagnonCoupling` with the magnon band structure and interaction before invoking `builder`. The builder will pre-compute magnon Bose factors and automatically call the new kernel.
- **Kernel logic**: `addPhMagScattering` walks the phonon BTE states, identifies compatible magnon partners by folding `k±q` with `Points::bzToWs`, evaluates the coupling tensors, and enforces energy conservation with the same `DeltaFunction` machinery as other channels. Rates update the phonon linewidth vector and, when building the full matrix, the diagonal block so transport solvers and JSON outputs see the additional contribution.

## Output and reductions

All MPI reductions and degenerate-state averaging already present in `PhScatteringMatrix::builder` remain unchanged. When phonon–magnon scattering is registered, its linewidths are summed with other channels, and the diagonal matrix elements are reduced and exported alongside the existing phonon and phonon–electron contributions.
