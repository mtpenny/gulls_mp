# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unversioned] - 2026-12-18

### Added
- Added capability to read in tabulated ephemerides in either JPL Horizons format or t,x,y,z format (latter not tested). To use, in place of an orbit code for an observatory give a filename which is a list of ephemeris files to read. A filename with '-' appended as the last character (not part of the actual filename) indicates an inverted relative ephemeris. E.g., to add an Earth satellite, the first file should be the ephemeris of earth, then the second should be the ephemeris of the center of the Earth as seen from the satellite (with a '-' appended to the listed filename).
- Added columns to lightcurve output for the projected positions of observers as seen by the microlensing event

### Changed
- Renamed parallax_shift_x, ..y, ..z columns to barycentric_x_au, ..y, ..z in lightcurve output

### Fixed
- `smoke_test/astrometry_sanity.py` reads the observer position from `barycentric_x_au`/`y_au`/`z_au` and still accepts `parallax_shift_x`/`y`/`z` from older outputs. `documentation/source/astrometry.rst` documents the renamed columns and the new `projected_N_shift_au` and `projected_E_shift_au`.


## [Unreleased]



### Added
- ctest `output_reproducibility_*` for `gulls_std.x`, `gulls_croin.x`, `gulls_general.x` and `gullsFish.x`: one event is run twice with the same seed in differently named output directories, and every output file must be byte-identical.

### Changed
- Updated the vendored VBMicrolensing library to upstream v5.6.1 (from a v5.3.5-era base with partial v5.4/v5.5 backports). This adds the 5.6 `cmplx_roots_multigen` restructuring, safer nopoly failure handling, the MultiMag retry/`flagbad` logic, the BinaryMag2 large-source fix, and `t0_from_t0_par`. The new public functions (`TripleLightCurveOrbital`, `TripleAstroLightCurveOrbital`, `t0_from_t0_par`) get the same opt-in timeout wrappers as the existing entry points. The gulls customizations (timeouts and ErrorPolicy, RAII ownership, `VBcomplex` rename, `max_num_images`) are kept. See `documentation/development/VBM_upgrade.md` for the procedure for future upgrades.
- **Fixed the Nopoly error estimate in `OrderMultipleImages` ([VBMicrolensing #88](https://github.com/valboz/VBMicrolensing/issues/88)).** Both parabolic-correction error terms were missing the `cmp2 * 0.1` term that `OrderImages` has, so for three or more lenses the error could be underestimated and the contour integration stopped early. Upstream 5.5 and 5.6.1 have the same omission; whether it shows up depends on the geometry and its orientation. In RMDC26 event 1267 (a planetary system with a stellar companion about 5,660 θE away), Nopoly at `Tol=1e-4` was off by up to 4.98e-3 in magnification at 42 of 441 epochs; with the fix it is within 1.3e-6 of a `Tol=1e-7` reference at every rotation tested.

### Fixed
- **The single-lens fit no longer depends on uninitialised memory, so χ² and detections are reproducible.** The finite-source fitter (`lightcurveFitter_FS`, used by every executable when |u0| < 10ρ) wrote its ρ step into the t_E slot and never set the ρ slot, so the ρ step was whatever bytes were on the heap. The t_E step is now |t_E|/100 again (as in the point-source fitter) and the ρ step is |ρ|/100, so finite-source fit results change for every event that uses it. `ObsGroup_*_chi2`, `best_single_lens_fit` and the detection flag then changed between runs of the same seed, for example when only the output directory name changed. In a 121-event `gulls_general` run, 18 events changed, some between detected and not detected. Both fitters also ignored a failed `gsl_multimin_fminimizer_set` (a non-finite starting χ², e.g. from NaN data), then iterated on an uninitialised simplex and reported an uninitialised χ²; they now skip the fit, report χ² as NaN and set the detection error flag, so the event is discarded and logged ("Failed detection criteria") instead of silently counted as not detected.
- **The parallax single-lens fits now recompute the parallax track when only π_E,E changes.** Both fitters' χ² functions tested `piEN` twice and never `piEE`, so a trial point that moved only π_E,E (for example one corner of the starting simplex) was evaluated on the previous point's track. Parallax fit results change for affected events.
- **Wide-orbit binary events no longer produce silent all-NaN lightcurves.** When VBM's own calculation failed (not a timeout), for example `BinaryMagSafe` giving up for a wide planet (s ≳ 30) whose limb-darkened source covers the host star, `BinaryMag2` returned NaN without setting `LastError`, so Gulls wrote all-NaN lightcurves and gullsFish NaN Fisher errors instead of discarding the event. The fork's RAII refactor made `BinaryMag` drop its image list on upstream's internal `return -1`, and the callers read the missing list as a timeout. These failures are now recorded as VBM errors (`Unknown` category, `LCGEN_VBM_ERR`), so the event is discarded and logged like a timeout, or ends the run under `EXIT_ON_VBM_ERROR=1`.
- **gullsFish now handles VBM errors in the Fisher derivatives.** `fisher.cpp` did not check `LastError` after `BinaryMag2`, so a timeout or failed calculation gave NaN derivatives: away from the peak they were silently replaced by neighbouring epochs, and near the peak they gave NaN Fisher errors. The derivative loop now checks for a VBM error after every call. By default the event stays a detection (only detected events reach the Fisher step, so discarding it would bias detection counts): its Fisher errors in the `.out` and its `dF_*` columns in the `.lc` are NaN, and the `.log` records the VBM error. `EXIT_ON_VBM_ERROR=1` now also ends the run on these errors.
- **New `.prm` setting `VBM_FISHER_ERROR_MODE` (gullsFish) chooses what a VBM failure in the Fisher derivatives does.** `0` discards the event (for lightcurve-only runs where detection statistics don't matter), `1` keeps the detection with NaN Fisher errors (the default, as above), `2` drops each failed epoch from the Fisher sum, and `3` fills failed derivatives from neighbouring epochs with the existing interpolation, dropping them within 0.2 tE of t0 or where no neighbour is usable. The derivative loop now continues past failures and records every failed epoch: the `.out` gains `FisherFailedEpochs` and `FisherDroppedEpochs` columns, and the `.log` lists each failed epoch with its time and whether it was dropped or filled. There is no threshold: modes 2 and 3 apply to every event however many epochs fail, so cut on `FisherFailedEpochs` if needed. `EXIT_ON_VBM_ERROR=1` still stops the run first.
- **The `.out` header now matches its rows when the first event is discarded.** The header was written at event 0 whatever happened to it, so a discarded event 0 (which never reaches the detection stage) gave a header without the detection-stage columns, such as the Fisher errors, and every column after them was misaligned. The header is now written from the first event that goes into the `.out`, in every executable.
- **gullsFish `.lc` files of non-detected events no longer repeat the previous detected event's derivatives.** The `ObsGroup_*_dF_*` columns are now NaN for any event whose Fisher derivatives were not computed.
- VBM timeouts no longer crash gulls. A timeout inside `BinaryMag2` or `MultiMag2` (gulls' per-epoch magnification calls) could segfault: the limb-darkening annulus list was freed through an uninitialized `next` pointer, and `MultiMag2` dereferenced the null image list that `MultiMag0` returns after a timeout. Annuli are now value-initialized, and both functions return NaN with `LastError` set.
- Under `ErrorPolicy::ReturnNaN`, a timeout inside a nested VBM call could be swallowed and its `LastError` cleared by the next inner call, so the outer call returned a value with no error set. Only the outermost call now applies the policy, so a timeout aborts the whole call and `LastError.api` names the function that was called.
- Multipoly `MultiMag` could free its theta list twice. When the first contour point found no images ten times, it returned -1, and the gulls RAII owner then destroyed a list whose `first` pointer upstream leaves dangling after removing the only element. `_thetas` now initializes `first`/`last` and keeps them valid in `remove`. In a fuzz of 60,000 realistic triple-lens geometries per method, this branch now has no crashes in Nopoly or Multipoly. Before this fix, Multipoly crashed in 4 of 20,000.
- VBM no longer leaks memory when a timeout fires in `PlotCrit`, `BinaryMag0` or `MultiMag0`; `PlotCrit` also no longer leaks a sample curve on every successful call. `BinaryMag0_shear` now has its own timeout wrapper: under `ReturnNaN` it previously returned a magnification computed from incomplete roots, and now returns NaN with `LastError` set.

## [3.1.0] - 2026-01-25

### Added
- Reintroduced astrometry output for VBM-based simulations.
- Added cartesian ecliptic observer position columns (`x`, `y`, `z`) to the lightcurve output.
- Added `lens_parallax_x_mas` and `lens_parallax_y_mas` columns to the lightcurve output.

### Changed
- VBM coordinates are now interpreted in the ecliptic frame.
- VBM astrometry is now reported relative to the lens.
- Updated FWHM handling used by photometry output.
## [3.0.0] - 2026-01-15 Gulls General

> A new lightcurve generator has been developed to handle multi-lens and multi-source lightcurves with orbital motion - this is called general

### Limitations

- Can only handle up to binary stars as source or lens hosts, if higher multiples are provided then the behaviour is undefined (segfaults are likely)
- Can handle multiplanet systems or single-planet, multiple-moon systems in single or binary star systems. Can only put planets around one of the stars. No planets in source star systems
- Secondary sources can be dark

### Conventions
- A single star from the binary (source or lens) is chosen as the main lens (need not be the most massive or most bright). This is the host for wide-binary lenses. All relative quantities (e.g.,mass ratio) microlensing parameters (thetaE, rE, etc.) are relative to this object
- Orbits are defined by the vector addition of Keplerian ellipses, with objects internal to the currently considered object experiencing reflex orbital motion. It is the user's responsibility to ensure stability of the system in postprocessing
- Semimajor axis refers to the combined semimajor axis
- Input periods may be modified by the presence of additional masses

### Input formats

Binary stars are included via SynthPop's conventions for binary stars; either the primary or secondary star is drawn from the catalog, and its companion brought along with it. Physical parameters of the binary orbit are provided in the SynthPop catalog (period, eccentricity), others are free to be generated in gulls (currently eccentricity defaults to zero). Planets are supplied through planets files that list the following parameters:
```
Mass SemimajorAxis Eccentricity Inclination LongitudePerihelion LongitudeAscNode OrbitType
```
with angles in degrees. If inclination has a value >900, its inclination will be referenced to the binary star orbit's as `I = I_binary + (I-1000.0)`; if the star is not a binary, the inclination will be `I-1000`. OrbitType is an integer code, with a value of 1 or 2 indicating a planet, and 3 indicating a moon. Use multiple sets of these parameters for multiple planets/moons.


## [2.1.0] - 2025-12-27

### Added
- Basic astrometry support for microlensing simulations
- Six new output columns for centroid positions and uncertainties (true and observed)
- `ASTROMETRY_ON` parameter to enable/disable astrometric computations (default: 0)
- `ASTROMETRIC_SYS_FLOOR` parameter for systematic uncertainty floor in mas (default: 0.1)
- Comprehensive astrometry documentation (`documentation/source/astrometry.rst`)
- Centroid calculation using VBMicrolensing low-level functions (`BinaryMag2`, `MultiMag2`)
- Noise model implementation based on Gould & Yee (2014)
- Flux-weighted blending for centroids with lens and ambient stars
- Support for single and binary source configurations in astrometry

### Changed
- Variable naming: renamed `Asrc1`/`Asrc2` to `musrc1`/`musrc2` for consistency with magnification nomenclature
- Enhanced photometry module to compute astrometric uncertainties from photometric precision
- Updated lightcurve generators to compute and store true centroid positions

### Fixed
- Potential division by zero when θ_E (Einstein radius) is very small
- Added validation check with warning for events with θ_E < 1e-10 mas
- Spelling errors in comments: "oposite" → "opposite", "shif" → "shift", "abient" → "ambient"
- Buffer overflow in `snprintf` call (missing buffer size argument)
- Unbalanced parenthesis in documentation formula
- Trailing whitespace in parameter reading code
- Step numbering in astrometry documentation
- Pinned Sphinx version; `sphinx` and `sphinx-rtd-theme` became incompatable at version 7.

### Security
- Added validation to prevent division by zero in astrometric calculations
- Fixed buffer overflow vulnerability in string formatting


## [2.0.0] - 2025-10-20 Significant Quality of Life Updates

### Added
- Comprehensive documentation expansion with Sphinx/Read the Docs
- Input file format specifications and parameter reference
- Validation system for input catalogs and configuration files
- CI/CD pipeline with GitHub Actions
- Smoke test suite for automated testing
- CMake build system alongside traditional Makefile (includes `gulls_std`, `gulls_croin`, and `gullsFish`)
- Contributing guidelines and development workflow
- Example configurations and troubleshooting guides
- Missing docs build requirements in the `environment.yml`
- Smoke test output figures in Release Notes
- PSF generation utilities (`generateMoffat`, `precompute_psf`, `generateMoffatPSF`) to CMake build
- On-demand PSF file generation for smoke tests (no more 68MB files in git)
- Smart PSF caching system that reuses existing files when available

### Changed
- Improved error handling and user feedback
- Enhanced input validation with detailed error messages
- Streamlined installation process with better dependency management
- Updated documentation from legacy format to modern RST
- Simplified release workflow: patch > edit changelog > release
- PSF generation now uses proper subpixel sampling (9×9 = 81 variations)
- Smoke tests generate PSF files on-demand instead of requiring pre-committed files

### Fixed
- Buffer overflow issues in path handling
- Infinite loop bugs in random number generation
- Uninitialized memory issues in binary source calculations
- Off-by-one errors in catalog parsing
- Failure to build docs in the release workflow on GitHub
- PSF generation in CI environments (removed hardcoded local machine paths)
- PSF file size issues (now generates proper 68MB files with subpixel sampling)
- Simulation crashes due to missing or malformed PSF files

### Security
- Fixed potential buffer overflows in file path construction
- Improved input validation to prevent malformed data crashes


## [1.0.0] - 2013-2025 Historic Untracked Releases

### Added
- Core microlensing simulation framework
- Support for single and binary sources/lenses
- Realistic observing conditions and detector effects
- Multiple observatory and filter system support
- Photometric signal generation
- Lens orbital motion
- Support for low-level VBMicrolensing functions
- Detection statistics and survey planning tools
- Fisher uncertainty estimation
- Many other features, executables, and documentation evolutions

### Original Development
- Initial implementation by Matthew Penny and collaborators
- Published in Penny et al. (2013, 2014, 2019)
- Core algorithms for gravitational microlensing event simulation
