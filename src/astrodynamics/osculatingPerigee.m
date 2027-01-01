function rPerigee = osculatingPerigee(r, v, mu)
%OSCULATINGPERIGEE Computes the perigee radius of the osculating orbit.
%
%   rPerigee = osculatingPerigee(r, v, mu)
%
%   Inputs:
%       r        - ECI position vector [3x1] (km)
%       v        - ECI velocity vector [3x1] (km/s)
%       mu       - Gravitational parameter of the central body (km^3/s^2)
%
%   Output:
%       rPerigee - Perigee radius (km), or Inf when the orbit is not bound

    arguments
        r (3, 1) double {mustBeFinite}
        v (3, 1) double {mustBeFinite}
        mu (1, 1) double {mustBePositive, mustBeFinite}
    end

    rMag = norm(r);
    if rMag == 0
        error('LION:InvalidPositionVector', ...
            'Position vector must have a non-zero magnitude.');
    end

    energy = dot(v, v) / 2 - mu / rMag;
    if energy >= 0
        rPerigee = Inf;
        return;
    end

    h = cross(r, v);
    eccentricity = norm(cross(v, h) / mu - r / rMag);
    rPerigee = dot(h, h) / mu / (1 + eccentricity);
end
