# LION

**Lunar Injection Optimization Navigator**

A MATLAB-based simulation and optimization tool for Trans-Lunar Injection (TLI) maneuvers and Earth-Moon flyby trajectory analysis. LION numerically integrates spacecraft trajectories under the gravitational influence of both the Earth and the Moon, optimizes TLI velocity scaling for minimum propellant consumption, and generates analytical and 3D trajectory visualizations.

## Features

* **TLI Fuel Optimization:** Computes the minimum propellant mass required for Trans-Lunar Injection using the Tsiolkovsky rocket equation and bounded scalar optimization (`fminbnd`).
* **Earth-Moon 3-Body Numerical Integration:** Propagates the spacecraft state vector with the high-order `ode113` solver (`RelTol = 1e-10`, `AbsTol = 1e-10`), modeling central Earth gravity plus direct and indirect lunar perturbations.
* **Vectorized Lunar Ephemeris:** Evaluates approximate Moon position and velocity vectors in the Earth-Centered Inertial (ECI) frame for any Julian Date using a 7-term harmonic series.
* **Reference Frame Transformations:** Converts trajectories from the ECI frame to a Moon-fixed rotating frame using orthonormal Direction Cosine Matrices (DCM).
* **Analytical & 3D Visualizations:** Produces TLI optimization curves, osculating inclination plots, cumulative burn fuel usage, velocity profiles, animated 3D ECI trajectories, and Moon-fixed rotating-frame plots.
* **Automated Verification Suite:** Includes a `matlab.unittest` test suite covering astrodynamics, edge cases, propulsion, end-to-end flyby metrics, headless plotting, and zero Code Analyzer (`checkcode`) warnings.

## Technology Stack

* **MATLAB** (tested with R2024a)
* Core built-in functions only (`ode113`, `fminbnd`, `matlab.unittest`); no external toolboxes required.

## Repository Structure

```text
LION/
├── .gitignore
├── LION.m                                      # Top-level entry script (auto-adds src/ to path)
├── README.md
├── docs/
│   └── lunar-transfer-for-flyby-missions.pdf   # Reference mission document
├── src/
│   ├── config/
│   │   └── missionConfig.m                     # Centralized constants, epochs, and solver settings
│   ├── astrodynamics/
│   │   ├── julianDay.m                         # Gregorian calendar date + UT -> Julian Date
│   │   ├── launchConditionsToRV.m              # Spherical departure state -> ECI state vector
│   │   ├── raAndDecFromR.m                     # ECI position -> Right Ascension & Declination
│   │   ├── simpsonsLunarEphemeris.m            # Vectorized harmonic Moon ephemeris (ECI)
│   │   └── threeBodyRates.m                    # Earth-Moon 3-body ODE state derivative
│   ├── propulsion/
│   │   ├── computeFuelUsed.m                   # Tsiolkovsky rocket equation propellant mass
│   │   ├── computeTotalDeltaVAndFuel.m         # TLI delta-V and fuel calculation from LEO
│   │   └── fuelUsedForFactor.m                 # Objective function wrapper for fminbnd
│   ├── simulation/
│   │   └── runLunarTransferSimulation.m        # Headless optimization, propagation, and analysis
│   └── visualization/
│       ├── plotAnimatedEciTrajectory.m         # 3D animated spacecraft/Moon ECI trajectory
│       ├── plotFuelVsTime.m                    # Cumulative fuel consumption vs elapsed time
│       ├── plotInclinationVsMoonDistance.m     # Osculating inclination vs lunar distance
│       ├── plotMoonFixedTrajectory.m           # Static 3D trajectory in Moon-fixed frame
│       ├── plotOptimizationCurve.m             # Fuel usage vs escape-velocity factor
│       └── plotVelocityVsTime.m                # Spacecraft inertial speed vs elapsed time
└── tests/
    └── testLION.m                              # Automated unit, integration, and lint tests
```

## Installation & Usage

1. **Clone the repository:**
   ```bash
   git clone https://github.com/BFG508/LION.git
   cd LION
   ```
2. **Open MATLAB** in the `LION` directory.
3. **Run the simulation:** Execute `LION` in the Command Window (or open and run `LION.m`). The script automatically adds `src/` and its subfolders to the MATLAB path, prints the mission summary report, and opens all analytical and 3D plots.
   ```matlab
   LION
   ```
4. **Run the test suite:**
   ```matlab
   results = runtests('tests');
   assert(all([results.Passed]));
   ```

## Acknowledgments

This project was inspired by the concepts presented by **[Noha Fathy](https://www.linkedin.com/in/noha-fathy-62b8a2245/)** in her [Lunar transfer for flyby missions MATLAB activity](https://www.linkedin.com/posts/noha-fathy-62b8a2245_lunar-transfer-for-flyby-missions-matlab-activity-7357818263679963136-QFm6?utm_source=share&utm_medium=member_desktop&rcm=ACoAAEZXb0gBVgwvusmcKAUrMSABo0qEB3kFVoM) and the reference document in [docs/lunar-transfer-for-flyby-missions.pdf](docs/lunar-transfer-for-flyby-missions.pdf).
