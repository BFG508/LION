function [r0, v0, y0, w0Hat] = launchConditionsToRV(Re, dec0, alt0, alpha0, gamma0, v0Mag, rm0)
%LAUNCHCONDITIONSTORV Converts TLI departure conditions into ECI state vectors.
%
%   [r0, v0, y0, w0Hat] = launchConditionsToRV(Re, dec0, alt0, alpha0, gamma0, v0Mag, rm0)
%
%   Inputs:
%       Re     - Earth equatorial radius (km)
%       dec0   - Departure declination angle (deg)
%       alt0   - Departure altitude above Earth's surface (km)
%       alpha0 - Departure right ascension angle (deg)
%       gamma0 - Departure flight-path angle (deg)
%       v0Mag  - Departure speed magnitude at TLI (km/s)
%       rm0    - Moon ECI position vector at the target arrival epoch jd0 (km)
%
%   Outputs:
%       r0     - Initial spacecraft ECI position vector [3x1] (km)
%       v0     - Initial spacecraft ECI velocity vector [3x1] (km/s)
%       y0     - Initial spacecraft ECI state vector [r0; v0] [6x1] (km, km/s)
%       w0Hat  - Unit normal vector to the initial translunar plane [3x1]

    arguments
        Re (1, 1) double {mustBePositive, mustBeFinite}
        dec0 (1, 1) double {mustBeFinite}
        alt0 (1, 1) double {mustBeNonnegative, mustBeFinite}
        alpha0 (1, 1) double {mustBeFinite}
        gamma0 (1, 1) double {mustBeFinite}
        v0Mag (1, 1) double {mustBeNonnegative, mustBeFinite}
        rm0 (3, 1) double {mustBeFinite}
    end

    decRad = deg2rad(dec0);
    alphaRad = deg2rad(alpha0);
    gammaRad = deg2rad(gamma0);

    r0Mag = Re + alt0;

    % Assemble ECI initial position as a 3x1 column vector
    r0 = r0Mag * [ ...
        cos(decRad) * cos(alphaRad); ...
        cos(decRad) * sin(alphaRad); ...
        sin(decRad)];

    % Compute local radial, plane-normal, and transverse unit vectors
    urHat = r0 / r0Mag;
    rm0Norm = norm(rm0);
    planeNormal = cross(r0, rm0);
    planeNormalNorm = norm(planeNormal);
    if rm0Norm == 0 || planeNormalNorm <= 1e-12 * r0Mag * rm0Norm
        error('LION:CollinearVectors', ...
            'Departure position r0 and target Moon position rm0 must be non-zero and not collinear.');
    end
    w0Hat = planeNormal / planeNormalNorm;
    utHat = cross(w0Hat, urHat);

    % Assemble initial velocity and 6-element state vector
    v0 = v0Mag * (sin(gammaRad) * urHat + cos(gammaRad) * utHat);
    y0 = [r0; v0];
end
