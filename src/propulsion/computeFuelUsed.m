function fuel = computeFuelUsed(deltaV, Isp, g0, m0)
%COMPUTEFUELUSED Calculates propellant mass via the Tsiolkovsky rocket equation.
%
%   fuel = computeFuelUsed(deltaV, Isp, g0, m0)
%
%   Inputs:
%       deltaV - Required velocity change (km/s)
%       Isp    - Specific impulse of the propulsion system (s)
%       g0     - Standard gravitational acceleration (m/s^2)
%       m0     - Initial spacecraft mass before the burn (kg)
%
%   Output:
%       fuel   - Propellant mass consumed (kg); returns 0 when deltaV <= 0

    arguments
        deltaV (1, 1) double {mustBeFinite}
        Isp (1, 1) double {mustBePositive, mustBeFinite}
        g0 (1, 1) double {mustBePositive, mustBeFinite}
        m0 (1, 1) double {mustBeNonnegative, mustBeFinite}
    end

    if deltaV <= 0
        fuel = 0;
        return;
    end

    deltaVMps = deltaV * 1000;
    fuel = -m0 * expm1(-deltaVMps / (Isp * g0));
end
