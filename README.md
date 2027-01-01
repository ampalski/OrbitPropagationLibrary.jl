# OrbitPropagationLibrary

[![Build Status](https://github.com/ampalski/OrbitPropagationLibrary.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/ampalski/OrbitPropagationLibrary.jl/actions/workflows/CI.yml?query=branch%3Amain)

## Overview

`OrbitPropagationLibrary.jl` is an Earth-centered orbit propagation package written in Julia, built for realistic force modeling, ergonomic interfaces, high performance, and flexibility across mission analysis and mission planning workflows.

### Current Capabilities
- **Propagators:** Analytic universal-variable two-body propagation (`universalkepler`) and high-accuracy adaptive numerical propagation via `OrdinaryDiffEq` (defaulting to `Vern8()`, with configurable solvers such as `Vern7()`, `Vern8()`, `Vern9()`, and `Tsit5()`, plus customizable tolerances).
- **Force Models:**
  - **Non-spherical Earth gravity:** Normalized **EGM2008** spherical harmonics, configurable up to degree and order 200 × 200.
  - **Atmospheric drag:** Empirical upper-atmosphere density via `OrbitPropagationLibraryNRLMSIS.jl` with a co-rotating Earth atmosphere.
  - **Third-body perturbations:** Sun and Moon gravitational perturbations.
  - **Solar radiation pressure (SRP):** Conical umbra/penumbra shadow modeling.
- **Time & Reference Frames:** Powered by `OrbitPropagationLibrarySOFA.jl` with two-part Julian Dates and coordinate transformations across `:J2000`, `:MOD`, `:TOD`, `:TEME`, `:PEF`, and `:ITRF`. To maintain compatibility with USSF standards, reference frames and reductions focus on IAU-76/FK5 models paired with EGM2008.
- **Outputs & Automatic Differentiation:** Returns `DataFrame` outputs supporting Cartesian states/components, classical orbital elements, and 6×6 State Transition Matrices (`:stm` in `:J2000`). Both two-body and numerical propagators are `ForwardDiff.jl`-compatible for exact sensitivity and Jacobian computations.

## Usage Example

```julia
using OrbitPropagationLibrarySOFA
using OrbitPropagationLibrary

jd0, _ = datevec2jdate([2020.0, 1, 10, 19, 0, 0])
jdf, _ = datevec2jdate([2020.0, 1, 11, 19, 0, 0])

# Low Earth orbit initial state in J2000 (km, km/s)
state0 = build_cartesian_state(
    [6800.0, 1000.0, 500.0, -1.0, 7.5, 1.2],
    jd0,
    :J2000,
)

# Output final Cartesian state, semi-major axis, and 6×6 STM at jdf (Δt = -1.0)
output_config = build_base_output(-1.0, [:state, :sma, :stm], :J2000, jdf)

# Analytic two-body propagation
input_tb = build_twobody_input(state0, output_config)
out_tb = propagate(input_tb)

# High-fidelity numerical propagation with EGM2008, 3rd-body Sun/Moon, SRP, and drag
options = build_numerical_options(
    use_non_spherical = true,
    use_third_body_sun = true,
    use_third_body_moon = true,
    use_solar_radiation_pressure = true,
    use_drag = true,
    area = 10.0,                  # m²
    mass = 500.0,                 # kg
    coefficient_of_radiation = 1.0,
    coefficient_of_drag = 2.2,
    degree = 20,
    order = 20,
    solver = Vern8(),
    reltol = 1e-12,
    abstol = 1e-12,
)
input_num = build_numerical_input(state0, options, output_config)
out_num = propagate(input_num)

# Access propagated state (SVector{6}), semi-major axis (km), and STM (SMatrix{6,6})
final_state = out_num.state[1]
final_sma = out_num.sma[1]
stm = out_num.stm[1]
```

## Future Plans

Planned milestones include:

- **Core Foundations & Performance:** Singularity-free classical and equinoctial orbital elements, strongly typed `OplResult` and reusable `OplWorkspace` types, impulsive/finite-burn maneuvers with mass propagation, and event/callback triggers.
- **Draper Semianalytic Satellite Theory (DSST):** Incremental mean-element propagator (zonal/resonant gravity, third-body, Gauss-Legendre drag and eclipsed SRP, and short-periodic recovery) for fast multi-year propagation.
- **Space Weather Forecasting (`OrbitPropagationLibraryNRLMSIS.jl`):** Pluggable long-term space weather models including historical solar-cycle replay and operational forecast tables.
- **Autonomous Station-Keeping & Mission Analysis (`OrbitPropagationLibraryMission.jl`):** Rule-based LEO and GEO station-keeping controllers, propellant budgets, and multi-year lifetime and disposal campaigns.
- **Transfer & Trajectory Optimization (`OrbitPropagationLibraryTransfers.jl`):** Multi-revolution Lambert solvers (Izzo), perturbed shooting/differential correctors, and Lawden primer vector N-burn trajectory optimization.
- **Longer-Term Extensions:** Impulsive-to-finite-burn continuation, JPL DE/SPK ephemerides with cislunar/multi-body support, and parallel Monte Carlo ensembles.

