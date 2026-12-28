function cfg = missionConfig()
%MISSIONCONFIG Returns the centralized configuration for the LION simulation.
%
%   cfg = missionConfig() returns a struct containing physical constants,
%   spacecraft propulsion properties, departure conditions, lunar arrival
%   epoch, optimization bounds, and ODE solver settings.

    % Physical and planetary constants (SI/km-s units as noted)
    cfg.constants.secondsPerDay = 86400;                     % IAU Julian day (s)
    cfg.constants.g0 = 9.80665;                              % Standard gravity (m/s^2)
    cfg.constants.Re = 6378.137;                             % Earth equatorial radius (km)
    cfg.constants.Rm = 1737.1;                               % Moon mean radius (km)
    cfg.constants.massEarth = 5.972168e24;                   % Earth mass (kg)
    cfg.constants.massMoon = 7.346e22;                       % Moon mass (kg)
    cfg.constants.muEarth = 398600.4418;                     % Earth gravitational parameter (km^3/s^2)
    cfg.constants.muMoon = 4902.800118;                      % Moon gravitational parameter (km^3/s^2)
    cfg.constants.meanEarthMoonDistance = 384784;            % Mean Earth-Moon distance (km)
    cfg.constants.moonSoiRadius = cfg.constants.meanEarthMoonDistance ...
        * (cfg.constants.massMoon / cfg.constants.massEarth)^(2 / 5); % Moon SOI radius (km)

    % Spacecraft propulsion properties
    cfg.spacecraft.initialMass = 28801;                      % Initial mass at LEO (kg)
    cfg.spacecraft.Isp = 311;                                % Specific impulse (s)
    cfg.spacecraft.burnDuration = 1800;                      % TLI burn duration for plotting (s)

    % Initial departure conditions at Trans-Lunar Injection (TLI)
    cfg.departure.alpha0Deg = 90;                            % Right ascension (deg)
    cfg.departure.dec0Deg = 15;                              % Declination (deg)
    cfg.departure.gamma0Deg = 40;                            % Flight-path angle (deg)
    cfg.departure.alt0Km = 320;                              % Initial altitude above Earth (km)
    cfg.departure.facNominal = 0.9924;                       % Nominal fraction of escape speed

    % TLI escape-velocity factor optimization bounds
    cfg.optimization.facMin = 0.97;
    cfg.optimization.facMax = 1.01;
    cfg.optimization.curvePoints = 200;
    cfg.optimization.curveMaxFac = 1.02;

    % Mission timeline (s)
    cfg.mission.t0 = 0;                                      % Departure time (s)
    cfg.mission.timeToTarget = 3 * cfg.constants.secondsPerDay; % Target flight time to perilune (s)
    cfg.mission.finalTime = (3 + 2.667) * cfg.constants.secondsPerDay; % Total propagation duration (s)

    % Target lunar arrival epoch (UTC)
    cfg.arrival.year = 2020;
    cfg.arrival.month = 5;
    cfg.arrival.day = 4;
    cfg.arrival.hour = 12;
    cfg.arrival.minute = 0;
    cfg.arrival.second = 0;
    cfg.arrival.UT = cfg.arrival.hour ...
        + cfg.arrival.minute / 60 ...
        + cfg.arrival.second / 3600;                         % Universal Time (hours)

    % Numerical integration tolerances
    cfg.solver.relTol = 1e-10;
    cfg.solver.absTol = 1e-10;
end
