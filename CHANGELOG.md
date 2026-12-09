# Release 3.0.0

## Features

- `additiveFoam` limits the temperature to the boiling point `Tvap` of the
  material with `limitTemperature yes` in `PIMPLE`, and logs the removed
  power.
- Added the `meltedFraction` function object, which writes `alpha.melted`,
  the volume fraction of metal that has been liquid, in both solvers.
- Added the `Fresnel` absorption model for the surface flux of
  `additiveVoFFoam`, with `optical` refractive indices in the material files.
  The log reports the absorbed and reflected power of each beam.
- `additiveVoFFoam` traces the rays of a beam through their reflections off
  the metal surface with `maxReflections` in the `absorption` dictionary of
  a `constant` or `Fresnel` source (`raysPerCell`, default 3, sets the rays
  per cell width). With `Fresnel` each ray carries the s and p polarizations
  of an unpolarized beam. The result does not depend on the decomposition.
- `additiveVoFFoam` cools the free surface by evaporation and radiation
  (`emissivity`, `Tambient`).
- `additiveVoFFoam` compresses isothermally the gas that solid locked by the
  drag seals from every fixed-pressure boundary, about the absolute pressure
  `p + pRef`, with `pRef` in `constant/pRef`. Gas enclosed by liquid stays
  incompressible.
- Surface tension, Marangoni stress and recoil pressure are evaluated on the
  liquid side of the interface.
- `additiveVoFFoam` evaluates the surface tension, the Marangoni stress, the
  recoil pressure and the surface cooling at the temperature of the metal
  surface, which the `surfaceTemperature` class extrapolates from the metal
  centroid of the interface cells.
- `additiveVoFFoam` computes the interface curvature from height functions
  with `curvature heightFunction;` in `transportProperties` (default
  `smoothed`).
- The surface tension `sigma` is a `Function1` of temperature, for example
  `polynomial (a b)` for a + b T or a `table` of measured values; the
  `dSigmadT` entry is removed. The `marangoni` boundary condition takes its
  slope from `sigma` unless `dSigmadT` is given on the patch.
- `additiveFoam` solves the energy equation in conservative enthalpy form, as
  `additiveVoFFoam` does, including across mesh changes.
- Both solvers share the `phaseChangeSolver` and `solidLiquidThermo` classes.
- Both solvers use the Carman-Kozeny mushy-zone drag with the optional
  constant `Cu`.
- Added `additiveVoFFoam`, a transient heat transfer and fluid flow solver
  with a volume of fluid metal-gas free surface for resolved powder-bed and
  melt-pool simulations. It includes surface tension with Marangoni stress,
  recoil pressure, mushy-zone drag, thermal buoyancy, and a conservative
  enthalpy formulation of melting and solidification on the material
  `thermoPath`.
- Moving heat sources can be absorbed as a surface flux at the first metal
  surface reached by the beam, using the planar profile of any heat-source
  model and the scan-path subcycling of the volumetric sources.
- Added `smoothSetFields`, which initializes volume fractions of spheres and
  boxes with sub-cell resolution from a `setFieldsDict`.
- Added `createPowderBed`, which packs spherical particles of a given size
  distribution on a plate under a recoater and writes their centers and radii.
  The `spheresToCell` region of `smoothSetFields` reads the list.
- `additiveFoam` solves the phase change with the optimum approach: a Newton
  linearization of the solid fraction followed by projection of each cell onto
  the `thermoPath` at its enthalpy. It converges in fewer iterations and
  tolerates larger temperature changes per step.
- `thermoPath` accepts isothermal steps, such as a eutectic plateau.
- Added `sigma` and optional `vaporization` entries to the material
  configuration files.
- Added bare-plate and powder-bed `additiveVoFFoam` tutorials with the
  tabulated heat source.

## Fixes

- The time step dilates by up to 1% to hit the end of a scan-path vector, as
  intended. It no longer leaves a remainder step of a few nanoseconds, after
  which the step had to grow back by a factor of 1.2 per step.

## Upgrade notes

- `maxAlphaCo` of `additiveFoam` is renamed `maxPhaseChangeCo`.
- The temperature limit of `additiveFoam` is enabled with `limitTemperature`;
  `Tmax` is optional and defaults to `Tvap`.
- The `DAS` entry is removed; the mushy-zone drag uses `Cu` (default 1e10).
- Powder properties apply below the solidus only.
- The `marangoni` and `mixedTemperature` boundary conditions moved to
  `src/derivedFvPatchFields` (`libadditiveFoamFvPatchFields`) and are
  available in both solvers.
- The moving heat source, function object and utility libraries moved from
  `applications/solvers/additiveFoam` to `src`. Library names are unchanged.
  `ADDITIVEFOAM_SRC` points to the new location.
- The tutorials are grouped by solver in `tutorials/additiveFoam` and
  `tutorials/additiveVoFFoam`.

# Release 2.0.0

## Features

- Ported AdditiveFOAM to OpenFOAM-14.
- Added dynamic refinement models and reusable material and heat-source
  configuration files.
- Added a general projected heat source with super-Gaussian, nLight AFX, and
  tabulated planar profiles and an exponential axial projection.
- Added conversion of PRIMES beam measurements with `primesToAdditiveFoam`.
- Added general planar-profile moment metrics, tabulated-profile inspection,
  and automatic `D4Sigma` calculation.
- Added rotated elliptical analytic profiles, `e2` and `secondMoment` radius
  definitions, and selectable area-equivalent, major, or minor `D4Sigma`
  reference widths.
- Added model-specific heat-source bounds that retain at least
  `1-tolerance` of the analytical source power.
- Added support-based heat-source quadrature.
- Added an adaptive Bayesian workflow with deterministic posterior quadrature
  for calibrating the projected heat-source axial closure.
- Expanded the AMB2018, multi-beam, multi-layer, nLight AFX, and tabulated
  tutorials.

## Bug fixes

- Made all heat sources one-sided, consistent with their analytic
  normalization.
- Synchronized heat-source depth, shape parameters, normalization, and bounds
  once before beam subcycling.
- Preserved the active-power fraction when a solver time step crosses the end
  of a scan path.
- Restricted isotherm source-depth measurements to the planar source support
  below the beam plane and removed a modified super-Gaussian endpoint
  singularity.
- Added calculation-ROI reconstruction, coordinate-preserving support cropping,
  and beam-statistics reporting to `primesToAdditiveFoam`.
- Preserved an explicitly configured Kelly `aspectRatioSwitch` value and
  applied `etaMin` as a lower bound on the Kelly absorption curve.

## Upgrade notes

- AdditiveFOAM 2.0 requires OpenFOAM-14. Source the OpenFOAM-14 environment
  before sourcing `etc/bashrc` and rebuild AdditiveFOAM with `./Allwmake`.
- Sources now use nested `absorption`, `heatSource`, `profile`, `projection`,
  and `refinement` dictionaries with a `model` entry instead of `*Coeffs`
  dictionaries.
- The former projected Gaussian, nLight AFX, and tabulated heat-source models
  are profiles selected by the `projected` model. Their shared axial model is
  selected in the `projection` dictionary.
- `superGaussian` remains a volumetric model and is also a planar profile.
  `radius` is two-dimensional and `depth` is a separate scalar.
- The tabulated profile derives its D4Sigma metrics from the beam-profile
  table. No user-supplied lateral dimensions are required.
- Profile metrics expose `D4Sigma` as `(major minor)`. Reference dimensions
  select the scalar width and constant or isotherm depth used by aspect-ratio
  closures.
- Aspect-ratio closures use a `D4Sigma` width reference, with selectable
  `areaEquivalent`, `major`, or `minor` component, and a `constant` or
  `isotherm` depth reference.
- The `A` and `B` projected-depth coefficients are named `nSlope` and
  `nIntercept` in the `projection` dictionary.
- Python 3.10 through 3.12 and the packages in `requirements.txt` are required
  only for the calibration and plotting utilities.

## Full Changelog

For a complete list of changes, see the [full changelog](https://github.com/ORNL/AdditiveFOAM/compare/1.2.0...2.0.0).


# Release 1.2.0

## Features

- Added the projected Gaussian heat-source model.
- Added melt-pool-dimension and solidification-data function objects.
- Added optional implicit temperature limiting through the PIMPLE dictionary.
- Added multi-layer scan-path support and updated the ExaCA tutorials.
- Added the top-level build script for solvers and utilities.

## Bug Fixes

- Corrected thermophysical file handling for cases launched with `-case`.

## Full Changelog

For a complete list of changes, see the [full changelog](https://github.com/ORNL/AdditiveFOAM/compare/1.1.0...1.2.0).


# Release 1.1

## Features
- **CI setup** [\#4](https://github.com/ORNL/AdditiveFOAM/pull/4)
- **Time-parallel event-based interpolation functionality for ExaCA** [\#14](https://github.com/ORNL/AdditiveFOAM/pull/14)
- **Adaptive heat source integration using Riemann sum** [\#15](https://github.com/ORNL/AdditiveFOAM/pull/15)
- **Utility for creating scan paths** [\#42](https://github.com/ORNL/AdditiveFOAM/pull/42)
- **Function object for ExaCA with improved tutorials** [\#39](https://github.com/ORNL/AdditiveFOAM/pull/39)

## Improvements
- **Added SPACK installation details in README** [\#13](https://github.com/ORNL/AdditiveFOAM/pull/13)
- **Version and build info for tracking** [\#50](https://github.com/ORNL/AdditiveFOAM/pull/50) [\#54](https://github.com/ORNL/AdditiveFOAM/pull/54)

## Bug Fixes
- **Corrected Marangoni patch evaluation to a slip condition and added tutorial** [\#11](https://github.com/ORNL/AdditiveFOAM/pull/11)
- **Resolved explicit energy solve to only use forward Euler method** [\#37](https://github.com/ORNL/AdditiveFOAM/pull/37)
- **Corrected the normalization factor V0 in the modifiedSuperGaussian heat source model** [\#20](https://github.com/ORNL/AdditiveFOAM/pull/20)

## Full Changelog
For a complete list of changes, see the [full changelog](https://github.com/ORNL/AdditiveFOAM/compare/1.0.0...1.1.0).


# Release 1.0

Initial Release
