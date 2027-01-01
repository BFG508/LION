function [ra, dec] = raAndDecFromR(r)
%RAANDDECFROMR Computes right ascension and declination from an ECI vector.
%
%   [ra, dec] = raAndDecFromR(r)
%
%   Input:
%       r   - Position vector in ECI coordinates [x; y; z] (km)
%
%   Outputs:
%       ra  - Right ascension in degrees in [0, 360)
%       dec - Declination in degrees in [-90, 90]

    arguments
        r (3, 1) double {mustBeFinite}
    end

    rNorm = norm(r);
    if rNorm == 0
        error('LION:InvalidPositionVector', ...
            'Position vector must have a non-zero magnitude.');
    end

    % Clamp to [-1, 1], because rounding error could make asind return a complex number
    sinDec = max(-1, min(1, r(3) / rNorm));
    dec = asind(sinDec);

    % atan2d avoids division by zero at the celestial poles (dec = +/-90 deg)
    ra = mod(atan2d(r(2), r(1)), 360);
    if ra == 360
        ra = 0;
    end
end
