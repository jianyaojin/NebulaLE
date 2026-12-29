# Known Issues

This is a list of known issues that are still in the Nebula or cstool code.

## Nebula

- Energy deposition mode double counts SE energies, meaning that if you sum up the energy of all energy deposition events dE you get a number that is
higher than the number of primaries $\times$ the primary landing energy. This has not yet been fixed in the official version as depending on your application
the way you define energy deposition will differ.

- Incorrectly sampled q values for inelastic scattering cause a very small number of scattering angle costheta values to be larger than 1. This is
likely due to an interpolation error near 0 of the icdf table. Number of incorrectly sampled angles is negligible (Around 300 per 100,000 scattering events)

- Setting the minimum simulation energy to a negative number in order to lower the simulation cutoff threshold energy results in an unexpectedly large
number of 0 energy loss edep events

## cstool

- Eletron kinetic energy is fed into model equations, with the kinetic energy defined as $E_k = 0$ for the bottom of the valence band (Here bottom of the valence band refers 
to the $k=0$ point on the free electron gas dispersion relation $E_k = \hbar^2 k^2 / 2m$). This is not necessarily the case for insulators and semiconductors.

## General Physics

- All materials are seen as isotropic "jellium" free electron gasses. Directional speed of sound or deformation potential is simply averaged across different directions.