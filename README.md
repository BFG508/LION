<p><img src=".github/assets/social-preview.png" alt="LION, Lunar Injection Optimization Navigator: an Earth-Moon flyby simulator in MATLAB. The path leaves the Earth, passes the Moon at an altitude of 955 km and returns" width="100%"></p>

# LION

**L**unar **I**njection **O**ptimization **N**avigator

LION simulates a flight that leaves low Earth orbit, passes the Moon and returns to the Earth without another burn. It integrates the motion of the spacecraft under the gravity of both bodies, computes the propellant of the translunar injection (TLI), and plots the result in six figures.

It is an educational tool, written in MATLAB without toolboxes. The repository was tested with R2024a.

## Quick start

```bash
git clone https://github.com/BFG508/LION.git
cd LION
```

Open MATLAB in that folder and run:

```matlab
LION
```

The script adds `src/` to the path, prints the mission report and opens the figures.

## What it does

| Area | Contents |
|:---|:---|
| Trajectory | Earth gravity plus the direct and indirect pull of the Moon, integrated with `ode113` at tolerances of 1e-10 |
| Moon | Approximate position and velocity from a harmonic series with seven terms per axis |
| Propellant | Tsiolkovsky rocket equation for a burn that starts in a circular orbit |
| Optimization | Search of the lowest injection speed, and so the least propellant, that passes the Moon and returns at a shallow reentry angle |
| Frames | Earth-centered inertial (ECI), and a rotating frame that keeps the Moon on the x axis |
| Figures | Fuel against injection speed, fuel against time, speed, orbital inclination, an animated 3D trajectory in ECI, and the trajectory in the rotating frame |

## Results

The default mission departs from an altitude of 320 km at 99.237071 % of escape speed, and aims at the Moon of 4 May 2020, 12:00 UTC. The flight ends when the spacecraft comes back down to 120 km, at the top of the atmosphere. The tests check these values:

| Quantity | Value |
|:---|---:|
| TLI delta-V | 3.112 km/s |
| Propellant, of 28,801 kg at departure | 18,419.7 kg |
| Time from TLI to perilune | 69.2 h |
| Altitude at perilune | 955 km |
| Speed relative to the Moon at perilune | 2.20 km/s |
| Time from TLI to atmospheric entry | 5.60 days |
| Speed at entry | 11.0 km/s |
| Flight-path angle at entry | -6.3° |
| Perigee altitude of the return | 40 km |

**Optimization.** Propellant always grows with injection speed, so the optimum is the lowest speed that gives a free return. A free return passes between 100 and 10,000 km above the Moon and comes back with a perigee between 30 and 50 km. LION simulates 31 speeds to find the ones that reach the atmosphere, and then finds the ends of the free-return window by bisection.

The window runs from 0.99237062 to 0.99237080 of escape speed, which is 2 mm/s wide. The nominal speed is near its center, and the optimum is its lower end. They differ by 3 grams of propellant.

## Limitations

- The optimizer only changes the injection speed. The departure point, the flight-path angle and the dates stay fixed.
- The report and the figures of the trajectory use the nominal speed, not the optimum.
- A real mission would need corrections in flight. An error of 1 mm/s in the injection speed moves the return perigee by 10 km, and no engine is that precise.
- The flight ends at atmospheric entry. LION does not simulate the reentry.
- The TLI is an instant change of speed. The burn of 1800 s only shapes the figure of fuel against time.
- The delta-V is the difference between two speeds. It leaves out the cost of turning from the circular orbit to the flight-path angle of 40°.
- The model leaves out the Sun, the oblateness of the Earth and the atmosphere.

## Configuration

`src/config/missionConfig.m` holds the constants, the spacecraft, the departure, the arrival date, the limits of a free return and the solver tolerances. To change a value without editing the file:

```matlab
addpath(genpath('src'));
cfg = missionConfig();
cfg.departure.facNominal = 0.9924;  % fraction of escape speed
results = runLunarTransferSimulation(cfg);
results.perilune.altitude           % km
```

## Tests

```matlab
results = runtests('tests');
assertSuccess(results);
```

The tests cover dates, coordinates, the Moon ephemeris, propulsion, the optimizer, the full simulation and every figure. They also require zero Code Analyzer warnings.

The GitHub Actions workflow runs the tests and the `LION` script on MATLAB R2024a, for each pull request and each push to `main`.

## Repository structure

```text
LION/
├── LION.m                 Entry point
├── brand/                 Logo and design proposals
├── docs/                  Reference document
├── src/
│   ├── astrodynamics/     Dates, coordinates, Moon ephemeris and equations of motion
│   ├── config/            Mission settings
│   ├── propulsion/        Delta-V and propellant
│   ├── simulation/        Optimization, integration and results
│   └── visualization/     Figures
└── tests/                 Unit and integration tests
```

## Credits

LION is based on [Lunar transfer for flyby missions](https://www.linkedin.com/posts/noha-fathy-62b8a2245_lunar-transfer-for-flyby-missions-matlab-activity-7357818263679963136-QFm6), a MATLAB project by [Noha Fathy](https://www.linkedin.com/in/noha-fathy-62b8a2245/). Their report, [Optimized Trajectory Design for Lunar Flyby Mission](docs/Optimized%20Trajectory%20Design%20for%20Lunar%20Flyby%20Mission.pdf), describes the method.

## License

LION uses the [MIT License](LICENSE). The license does not cover the report in `docs/`, which belongs to its author.
