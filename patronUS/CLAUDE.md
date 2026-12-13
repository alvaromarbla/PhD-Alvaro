# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

PATRONUS (Performance Analysis, Trajectory Routing and Optimized Navigation for Unmanned Systems) is a MATLAB tool for performance optimization of a tilt-rotor VTOL UAV, developed as part of a PhD at the University of Seville. The git root is the parent `scripting/` folder; active code lives in `patronUS/`. `../legacy/` holds the pre-refactor scripts (fmincon-based, plus a vendored OptimTraj) and is kept only for reference.

## Running

There is no build, lint or test suite. Everything runs inside MATLAB:

- Requires CasADi for MATLAB on the path (`import casadi.*`, IPOPT solver). Nothing in the repo calls `addpath`, so `patronUS/` and all its subfolders must be added to the MATLAB path manually (e.g. `addpath(genpath('patronUS'))`).
- Entry points (scripts, not functions): the trajectory segments `main_solvers/main_vtolto_optimizer.m` (VTOL take-off), `main_transition_optimizer.m` (hover-to-cruise transition) and `main_cruise_optimizer.m` (cruise), plus the legacy single-point trim `main_cruise_steady.m`. The `versions` struct at the top of each selects aircraft, model variants, dynamics, constraint set, objective, initial guess and transcription.
- Multiphase mission: `main_solvers/main_mission_optimizer.m` (S1 take-off → S2 hover hold → S3 transition → S4 max-range cruise to SOC_f), with mission parameters in `config/mission_config.m`.
- `main_solvers/main_cruise.m` is an older fmincon/SQP version that no longer matches the current `cruise_config` signature.

## Architecture

### Trajectory segments (take-off, transition, cruise)

All three share one pipeline, so they can later be chained into a multiphase problem: same 3-DOF dynamics (`vtolto_dynamics_3GDL`), path constraints (`vtolto_path_constraints_3GDL`) and actuators; they differ only in their config (`vtol_config` → `transition_config` / `cruise_segment_config`, each building on `vtol_config`, with an optional `link` struct for the hand-over conditions) and objective. Flow: `select_initial_guess` (+ `check_ocp_guess`) → per transcription stage `define_ocp_variables` → `build_continuous_model` → `transcribe_ocp` → IPOPT → `unpack_ocp_solution`, warm-starting the next stage. Each field of `bounds.states` / `bounds.controls` defines a row of the state/control matrix (`x0`, `xf`, `dx0`, `dxf`, `periodic`, `init`, `rate_max`). Post-processing goes through `flight_history` → `plot_trajectory_results`, `plot_model_maps`, `plot_battery_results`, `plot_constraint_activity`, `plotConvergenceMetrics`.

The cruise is a max-range trimmed level flight at h0 (Fx = Fh = M = 0 at every node, `cruise_path_constraints_3GDL`, so vh = 0 and vx is one constant, free speed) until SOC_f (Shepherd) or an energy budget (ideal battery), tf free; its initial guess is the level-flight trim at V0 (`trim_level_flight_3GDL`) held constant (`cruise_trim_guess_3GDL`).

### Multiphase mission

`main_mission_optimizer` chains the segments without merging their formulations: each phase keeps its own config, dynamics, path constraints (e.g. the cruise trim only in S4), bounds and objective from the registry. The configs accept a `link` struct for the hand-over values (`vtol_config`: `h_to`; `transition_config`: `h0, SOC0, x0, E0, V_f, theta_f`; `cruise_segment_config`: `h0, V0, theta0, SOC0, SOC_f, x0, E0`), so x and E are mission-cumulative. Two steps, both through `run_ocp_segment` / `build_ocp_phase` (the same in-segment pipeline as a function):
1. Chain: S1 (ends with du/dt = d²u/dt² = 0) → S2 simulated (`hover_hold_3GDL`, controls held, RK4) → S4 standalone for the max-range speed V* → S3 to V* → S4 from the end of S3.
2. Joint NLP: S1, S3, S4 as phases of one Opti, S2 as the RK4 map between them, `link_phases` at the junctions (states, controls, du/dt, d²u/dt² via `control_end_derivatives`), J = Σ w_k J_k, warm-started from the chain. A linked phase uses `transcribe_ocp(..., struct('skip_path_start', true))` and drops its x0/dx0 conditions, since the previous phase already imposes them at the shared node (duplicates are degenerate).
`cruise_time_dependent` (top of the script) picks the S4 model: `true` = time-dependent cruise OCP with the Shepherd battery (slow, ~40 min run); `false` = trimmed cruise with an ideal battery of the same pack (`cruise_segment_config` with `link.time_dependent = false`, N = 1, used for V*). In the mission the trimmed end of S3 is then the cruise operating point, held in closed form until (SOC − SOC_f)·E_batt is drawn (`trim_cruise_duration` / `trim_cruise_results`), with the cruise objective evaluated on it (~12 min run); a Shepherd discharge check of that range is printed.
Post-processing: per-segment pages (`mission_S*`), `concat_flight_history` → `plot_mission_results` for the whole mission and for S1–S3, and the S1–S3 animation.

### Steady single-point trim (legacy)

`main_cruise_steady.m` is a single-point (steady cruise) NLP built with CasADi `Opti` and solved with IPOPT. Its flow:

1. **`versions` struct** chooses `AC_version` (`"1Wing"` / `"2Wings"`), per-coefficient model variants (`CL/CD/CM/CT/CP/CH_version`: `'analytical'`, `'dummy'`, `'bspline'`, `'zeros'` depending on the model), `constraints` and `objective`.
2. **`config/cruise_config.m`** returns `params` (mass, geometry, propeller data, atmosphere), `bounds.vars` and `models`. Each field of `bounds.vars` is `struct('min','max','init')` and **defines a decision variable**: the main script builds the `X` vector dynamically from `fieldnames(bounds.vars)`, so adding/removing/commenting a variable there changes the problem. Variables are accessed by name via `X_struct.<name>` in objectives/constraints.
3. **`main_solvers/models_config.m`** builds `models`, a struct of CasADi `Function`/`interpolant` objects (`models.CL_wing_lookup(alpha)`, `models.CT_lookup(J, phi)`, …) from the factories in `vehicle/aero/` and `vehicle/prop/`. Each factory switches on its version string. Propeller coefficients take advance ratio `J = V/(n·D)` and inflow angle `phi = alpha + epsilon`. Models must stay CasADi-symbolic (use smooth approximations like `sqrt(x^2+1e-6)` instead of `abs`).
4. **`config/patronus_registry.m`** maps the `versions.constraints` / `versions.objective` keys to function handles in `segment/cruise/`. New formulations are registered there, not in the main script. `validate_config.m` checks the keys exist.
   - Constraint functions: `[c, ceq, dbg] = f(X_struct, models, params, bounds)`, with `c <= 0` and `ceq == 0`. `dbg` is an optional struct of intermediate expressions used for post-processing.
   - Objective functions: `obj = f(X_struct, models, params)`, minimized and non-dimensionalized.
5. **Post-processing**: for `2Wings`, `segment/cruise/cruise_postp_2Wings_dbg.m` evaluates the `dbg` struct at the solution and `generate_results_page_2Wings.m` plots it. For `1Wing`, `main_solvers/cruise_postp_1Wing.m` → `utilities/generate_results_page_1Wing.m`.
6. **IPOPT diagnostics**: `IterHistory` (handle class) records `X` and `g` through `opti.callback`. Then `computeConstraintViolation`, `computeBoundSlack`, and `utilities/plotIpoptconvergence`, `plotVariableEvolution` and `plotConvergenceMetrics` plot convergence. On a failed solve the script falls back to `opti.debug.value` and skips the results page, but still runs the diagnostics.

### Aircraft variants

- **`1Wing`**: 2-DOF point-mass force balance (`cruise_constraints_2GDL`, or `cruise_constraints_nacelle` for `1Wing_Nacelle`). Variables are `V, gamma, alpha, epsilon, n`, with a single CL/CD model for the whole aircraft.
- **`2Wings`**: 3-DOF longitudinal trim (`cruise_constraints_3GDL`). Wing, fuselage and tail aero are modelled separately, with tail downwash from `downwash_calc`. It has two tilting propeller groups (`epsilon1/2`, `n1/2`), elevator `deltae` and a nacelle drag model that solves the induced-velocity quartic by fixed Newton iterations. It also includes pitching-moment balance using `params.geo` arm lengths. Variables use `theta` (with `alpha = theta - gamma`) rather than `alpha`.

## Gotchas

- The main script always calls the constraint function with three outputs (`[c, ceq, dbg]`). The 1-Wing constraint functions currently return only `[c, ceq]`, so they need a `dbg` output to run through the current main script.
- `utilities/plotforcesangles_imag.m` loads `fuselage_sideview.png` and `nacelle_sideview.png`, which are not in the repo; they must be on the MATLAB path.
- Figure exports write vector PDFs to `patronUS/Images/` (gitignored), resolved relative to the source file via `mfilename('fullpath')`. Keep paths machine-independent: the project is worked on from several machines.
- Comments and some names mix English and Spanish, and "GDL" means DOF (grados de libertad).
