function [pos, vel] = simpsonsLunarEphemeris(jd)
%SIMPSONSLUNAREPHEMERIS Computes the approximate Moon ECI state at a Julian Date.
%
%   [pos, vel] = simpsonsLunarEphemeris(jd)
%
%   Input:
%       jd  - Julian Date (days)
%
%   Outputs:
%       pos - Lunar position vector in ECI frame [x; y; z] (km)
%       vel - Lunar velocity vector in ECI frame [vx; vy; vz] (km/s)
%
%   Reference:
%       Harmonic series with seven terms per axis and time measured from
%       J2000.0 (JD 2451545.0).

    arguments
        jd (1, 1) double {mustBeFinite}
    end

    % Seconds in one Julian century (36525 days * 86400 s/day)
    secondsPerCentury = 36525 * 86400;

    % Julian centuries since J2000.0
    t = (jd - 2451545.0) / 36525;

    % Harmonic amplitudes (km), 3 components x 7 terms
    a = [383.0, 31.5, 10.6, 6.2, 3.2, 2.3, 0.8; ...
         351.0, 28.9, 13.7, 9.7, 5.7, 2.9, 2.1; ...
         153.2, 31.5, 12.5, 4.2, 2.5, 3.0, 1.8] * 1e3;

    % Angular frequencies (rad/century)
    b = [8399.685, 70.990, 16728.377, 1185.622, 7143.070, 15613.745, 8467.263; ...
         8399.687, 70.997, 8433.466, 16728.380, 1185.667, 7143.058, 15613.755; ...
         8399.672, 8433.464, 70.996, 16728.364, 1185.645, 104.881, 8399.116];

    % Phase angles (rad)
    c = [5.381, 6.169, 1.453, 0.481, 5.017, 0.857, 1.010; ...
         3.811, 4.596, 4.766, 6.165, 5.164, 0.300, 5.565; ...
         3.807, 1.629, 4.595, 6.162, 5.167, 2.555, 6.248];

    angles = b * t + c;
    pos = sum(a .* sin(angles), 2);
    vel = sum(a .* b .* cos(angles), 2) / secondsPerCentury;
end
