function [t, stateEci, departure] = propagateSpacecraft(cfg, fac)
%PROPAGATESPACECRAFT Integrates the flight for a given injection speed.
%
%   [t, stateEci, departure] = propagateSpacecraft(cfg, fac)
%
%   Inputs:
%       cfg       - Configuration struct from missionConfig
%       fac       - Fraction of local escape velocity used for TLI
%
%   Outputs:
%       t         - Time since TLI at each solver step [Nx1] (s)
%       stateEci  - Spacecraft ECI states [Nx6] (km, km/s)
%       departure - Struct with the initial state (r0, v0, y0) and the unit
%                   vector normal to the translunar plane (w0Hat)
%
%   The flight ends when the spacecraft descends to cfg.mission.entryAltitude,
%   or at cfg.mission.finalTime if it does not.

    arguments
        cfg (1, 1) struct
        fac (1, 1) double {mustBePositive, mustBeFinite}
    end

    c = cfg.constants;
    dep = cfg.departure;
    mis = cfg.mission;
    arr = cfg.arrival;

    jd0 = julianDay(arr.year, arr.month, arr.day, arr.UT);
    [rm0, ~] = simpsonsLunarEphemeris(jd0);
    speedTLI = fac * sqrt(2 * c.muEarth / (c.Re + dep.alt0Km));

    [departure.r0, departure.v0, departure.y0, departure.w0Hat] = launchConditionsToRV( ...
        c.Re, dep.dec0Deg, dep.alt0Km, dep.alpha0Deg, dep.gamma0Deg, speedTLI, rm0);

    odeOptions = odeset( ...
        'RelTol', cfg.solver.relTol, ...
        'AbsTol', cfg.solver.absTol, ...
        'Events', @(t, state) atmosphericEntry(t, state, c.Re + mis.entryAltitude), ...
        'Stats', 'off');
    odeFunc = @(t, state) threeBodyRates( ...
        t, state, jd0, mis.timeToTarget, c.secondsPerDay, c.muMoon, c.muEarth);
    [t, stateEci] = ode113(odeFunc, [mis.t0, mis.finalTime], departure.y0, odeOptions);
end

function [value, isTerminal, direction] = atmosphericEntry(~, state, entryRadius)
% ODE event that stops the integration at the entry radius, only when descending.
    value = norm(state(1:3)) - entryRadius;
    isTerminal = 1;
    direction = -1;
end
