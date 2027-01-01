% LION Lunar Injection Optimization Navigator
% This script adds src/ to the path, runs the TLI optimization and the
% Earth-Moon three-body simulation, prints the mission report and plots the
% results.

clear; close all; clc;

projectRoot = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(projectRoot, 'src')));

%% Run the simulation
cfg = missionConfig();
results = runLunarTransferSimulation(cfg);

%% Print the mission report
fprintf('\n=== Nominal injection ===\n');
fprintf('fac (nominal)                   = %.8f\n', results.nominal.fac);
fprintf('Delta-V used (km/s)             = %.4f\n', results.nominal.deltaV);
fprintf('Fuel used (kg)                  = %.4f\n', results.nominal.fuelUsed);
fprintf('Propellant mass fraction (%%)    = %.2f %%\n', results.nominal.efficiencyPct);
fprintf('Altitude at perilune (km)       = %.1f\n', results.nominal.flyby.periluneAltitude);
fprintf('Return perigee altitude (km)    = %.1f\n', results.nominal.flyby.returnPerigeeAltitude);

fprintf('\n=== Cheapest free return ===\n');
fprintf('Optimal fac                     = %.8f\n', results.optimization.facOpt);
fprintf('Delta-V (km/s)                  = %.4f\n', results.optimization.deltaVOpt);
fprintf('Fuel used (kg)                  = %.4f\n', results.optimization.minFuelUsed);
fprintf('Propellant mass fraction (%%)    = %.2f %%\n', results.optimization.efficiencyPct);
fprintf('Altitude at perilune (km)       = %.1f\n', results.optimization.flyby.periluneAltitude);
fprintf('Return perigee altitude (km)    = %.1f\n', results.optimization.flyby.returnPerigeeAltitude);
fprintf('Free-return window of fac       = [%.8f, %.8f]\n', results.optimization.facWindow);
fprintf('Fuel saved from nominal (kg)    = %.4f\n', results.optimization.fuelSaved);

fprintf('\n=== Target lunar arrival epoch ===\n');
fprintf('Date (UTC)                      = %02d/%02d/%04d %02d:%02d:%02d\n', ...
    cfg.arrival.month, cfg.arrival.day, cfg.arrival.year, ...
    cfg.arrival.hour, cfg.arrival.minute, cfg.arrival.second);
fprintf('Julian date                     = %.4f\n', results.moonArrival.jd0);
fprintf('Distance                        = %.3f km\n', results.moonArrival.distance);
fprintf('Right ascension                 = %.3f deg\n', results.moonArrival.ra);
fprintf('Declination                     = %.3f deg\n', results.moonArrival.dec);
fprintf('Moon inclination                = %.3f deg\n', results.moonArrival.inclination);
fprintf('Position vector                 = [%.2f, %.2f, %.2f] km\n', results.moonArrival.rm0);
fprintf('Velocity vector                 = [%.4f, %.4f, %.4f] km/s\n', results.moonArrival.vm0);

fprintf('\n=== Spacecraft at Earth departure (t = %g s) ===\n', cfg.mission.t0);
fprintf('Altitude                        = %.1f km\n', cfg.departure.alt0Km);
fprintf('Right ascension                 = %.1f deg\n', cfg.departure.alpha0Deg);
fprintf('Declination                     = %.1f deg\n', cfg.departure.dec0Deg);
fprintf('Flight-path angle               = %.1f deg\n', cfg.departure.gamma0Deg);
fprintf('Speed (TLI)                     = %.4f km/s\n', results.nominal.speedTLI);
fprintf('Escape speed                    = %.4f km/s\n', results.nominal.vEscape);
fprintf('v / v_esc                       = %.5f\n', results.nominal.speedTLI / results.nominal.vEscape);
fprintf('Inclination of translunar orbit = %.3f deg\n', results.departure.inclination);

fprintf('\n=== Moon position at TLI ===\n');
fprintf('Distance                        = %.3f km\n', results.moonAtTLI.distance);
fprintf('Right ascension                 = %.3f deg\n', results.moonAtTLI.ra);
fprintf('Declination                     = %.3f deg\n', results.moonAtTLI.dec);

fprintf('\n=== Moon position at perilune ===\n');
fprintf('Distance                        = %.3f km\n', results.perilune.moonDistance);
fprintf('Speed                           = %.4f km/s\n', results.perilune.moonSpeed);
fprintf('Right ascension                 = %.3f deg\n', results.perilune.moonRA);
fprintf('Declination                     = %.3f deg\n', results.perilune.moonDec);
fprintf('Target error                    = %.3f km\n', results.perilune.targetError);

fprintf('\n=== Spacecraft at perilune ===\n');
fprintf('Altitude above Moon             = %.4f km\n', results.perilune.altitude);
fprintf('Within Moon SOI                 = %s (SOI = %.2f km)\n', ...
    string(results.perilune.withinMoonSoi), cfg.constants.moonSoiRadius);
fprintf('Absolute speed                  = %.4f km/s\n', results.perilune.probeSpeed);
fprintf('Relative speed to Moon          = %.4f km/s\n', results.perilune.relativeSpeed);
fprintf('Osculating plane inclination    = %.4f deg\n', results.perilune.osculatingInclination);
fprintf('Time from TLI to perilune       = %.4f hours (%.4f days)\n', ...
    results.perilune.timeHours, results.perilune.timeDays);
fprintf('Total time of flight            = %.4f days\n', results.final.timeDays);
fprintf('Time to target point            = %.4f days\n', ...
    cfg.mission.timeToTarget / cfg.constants.secondsPerDay);
fprintf('Reached atmospheric entry       = %s\n', string(results.final.reachedEntry));
fprintf('Final Earth altitude            = %.4f km\n', results.final.earthAltitude);
fprintf('Final speed                     = %.4f km/s\n', results.final.speed);
fprintf('Final flight-path angle         = %.3f deg\n', results.final.flightPathAngle);
fprintf('Final right ascension           = %.4f deg\n', results.final.ra);
fprintf('Final declination               = %.4f deg\n', results.final.dec);

%% Plot the results
plotOptimizationCurve( ...
    results.optimization.facValues, ...
    results.optimization.fuelValues, ...
    results.nominal.fac, ...
    results.nominal.fuelUsed, ...
    results.optimization.facOpt, ...
    results.optimization.minFuelUsed, ...
    results.optimization.facWindow);

plotInclinationVsMoonDistance( ...
    results.trajectory.moonDistanceHistory, ...
    results.trajectory.inclinationHistory);

plotFuelVsTime( ...
    results.trajectory.t, ...
    cfg.spacecraft.initialMass, ...
    results.nominal.deltaV, ...
    cfg.spacecraft.burnDuration, ...
    cfg.spacecraft.Isp, ...
    cfg.constants.g0);

plotVelocityVsTime(results.trajectory.t, results.trajectory.speed);

plotAnimatedEciTrajectory( ...
    results.trajectory.X, ...
    results.trajectory.Y, ...
    results.trajectory.Z, ...
    results.trajectory.Xm, ...
    results.trajectory.Ym, ...
    results.trajectory.Zm, ...
    results.perilune.index, ...
    cfg.constants.Re, ...
    cfg.constants.Rm);

plotMoonFixedTrajectory( ...
    results.trajectory.xMf, ...
    results.trajectory.yMf, ...
    results.trajectory.zMf, ...
    results.trajectory.xmMf, ...
    results.trajectory.ymMf, ...
    results.trajectory.zmMf, ...
    results.perilune.index, ...
    cfg.constants.Re, ...
    cfg.constants.Rm);
