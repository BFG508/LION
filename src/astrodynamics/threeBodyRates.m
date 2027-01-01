function dydt = threeBodyRates(t, state, jd0, ttt, secondsPerDay, muMoon, muEarth)
%THREEBODYRATES Computes the state derivative of Earth-Moon three-body motion in ECI.
%
%   dydt = threeBodyRates(t, state, jd0, ttt, secondsPerDay, muMoon, muEarth)
%
%   Inputs:
%       t             - Elapsed simulation time since TLI (s)
%       state         - Spacecraft ECI state vector [x; y; z; vx; vy; vz]
%       jd0           - Julian Date of target lunar arrival (at t = ttt)
%       ttt           - Target time of flight from TLI to lunar arrival (s)
%       secondsPerDay - Number of seconds per day (s/day)
%       muMoon        - Moon gravitational parameter (km^3/s^2)
%       muEarth       - Earth gravitational parameter (km^3/s^2)
%
%   Output:
%       dydt          - State derivative [vx; vy; vz; ax; ay; az]

    arguments
        t (1, 1) double {mustBeFinite}
        state (6, 1) double {mustBeFinite}
        jd0 (1, 1) double {mustBeFinite}
        ttt (1, 1) double {mustBeFinite}
        secondsPerDay (1, 1) double {mustBePositive, mustBeFinite}
        muMoon (1, 1) double {mustBePositive, mustBeFinite}
        muEarth (1, 1) double {mustBePositive, mustBeFinite}
    end

    jd = jd0 - (ttt - t) / secondsPerDay;

    r = state(1:3);
    v = state(4:6);
    rMag = norm(r);

    [rm, ~] = simpsonsLunarEphemeris(jd);
    rmMag = norm(rm);

    % Vector from spacecraft to Moon
    rms = rm - r;
    rmsMag = norm(rms);

    if rMag == 0 || rmsMag == 0 || rmMag == 0
        error('LION:SingularGravityDistance', ...
            'Encountered zero distance to Earth or Moon during integration.');
    end

    % Central Earth gravity plus direct and indirect Moon perturbations
    aEarth = -muEarth * r / rMag^3;
    aMoon = muMoon * (rms / rmsMag^3 - rm / rmMag^3);
    aTotal = aEarth + aMoon;

    dydt = [v; aTotal];
end
