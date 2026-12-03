# Changelog

All notable changes to this project are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/).

## [0.0.12] - 2026-12-03

### Released

- Publish the current source, including the changes documented under 0.0.11.
  The historical v0.0.11 Git tag is preserved; its source was never uploaded
  to PyPI.
- Remove the seven Knitro numerical tests associated with the deleted chapter;
  keep general solver-interface tests and all remaining model checks.

## [0.0.11]

### Added

- **SD (slack-based directional distance function) models:**
  `DEA.sddf` implements the Färe & Grosskopf (2010) SD measure and accepts
  optional undesirable outputs as input-like quantities under strong
  disposability. It returns `objective_value` (sum of slacks) and `slack_*`
  columns, using the common SBM/SD engine.

### Changed

- **Unified factory-function API.** Static efficiency models are now created
  through module-level factory functions (`DEA.ccr`, `DEA.bcc`, `DEA.ddf`,
  `DEA.sbm`, `DEA.sddf`, `DEAweak.ddf`, `DEAmb.MB`, ...) that
  return an unsolved model; call `.optimize(email, solver)` to solve. The legacy
  directly-instantiated estimator classes (`DEA.DEA`, `DEA.DDF`, `MQDEA`,
  `DEAweak.DDFweak2`, ...) have been removed.
- **Panel support via `PANEL.Panel`.** A single method-agnostic wrapper
  drives every static efficiency factory over panel data under contemporary /
  sequential / window / global reference technologies.

### Fixed

- Require Pyomo >= 6.9.3, which provides HiGHS quadratic-objective support
  for the CNLS models.
- Select HiGHS 1.10.0 in solver extras for reproducible LP and convex-QP
  execution; newer releases exposed CNLS solve errors or Windows native
  failures during release validation. Solver defaults and models are unchanged.

- `DEA.sbm` and `DEA.sddf` accept optional undesirable outputs under strong
  disposability. Documentation now points to these public interfaces.
- NDDF documentation distinguishes efficiency components from weighted contributions:
  `EB = 1 - beta_b`, `EO = 1 / (1 + beta_y)`, and `EBO = EB * EO`.
- Global radial Malmquist results consistently use `MQ`, `EC`, and `BPC`.
- Packaged data lookup, cross-period distance bounds, missing-period pairing,
  window validation, duplicate-index checks, and solver failure handling.
- CNLSSD frontier offset and iterative constraint generation for CNLS G models.
- RD scale output keeps `SECH` and adds the compatible `SCALECH_RD` alias.
- Panel/Malmquist cache isolation and explicit recomputation with `force=True`.
