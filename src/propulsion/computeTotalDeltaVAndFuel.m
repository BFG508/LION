function [deltaV, fuelUsed] = computeTotalDeltaVAndFuel(alt0, muEarth, fac, Re, Isp, m0, g0)
%COMPUTETOTALDELTAVANDFUEL Computes TLI delta-V and propellant mass from LEO.
%
%   [deltaV, fuelUsed] = computeTotalDeltaVAndFuel(alt0, muEarth, fac, Re, Isp, m0, g0)
%
%   Inputs:
%       alt0    - Initial circular orbit altitude above Earth (km)
%       muEarth - Earth gravitational parameter (km^3/s^2)
%       fac     - Fraction of local escape velocity used for TLI
%       Re      - Earth equatorial radius (km)
%       Isp     - Specific impulse of the propulsion system (s)
%       m0      - Initial spacecraft mass before the burn (kg)
%       g0      - Standard gravitational acceleration (m/s^2)
%
%   Outputs:
%       deltaV   - Required TLI delta-V (km/s)
%       fuelUsed - Propellant mass consumed (kg)

    arguments
        alt0 (1, 1) double {mustBeNonnegative, mustBeFinite}
        muEarth (1, 1) double {mustBePositive, mustBeFinite}
        fac (1, 1) double {mustBeNonnegative, mustBeFinite}
        Re (1, 1) double {mustBePositive, mustBeFinite}
        Isp (1, 1) double {mustBePositive, mustBeFinite}
        m0 (1, 1) double {mustBeNonnegative, mustBeFinite}
        g0 (1, 1) double {mustBePositive, mustBeFinite}
    end

    r0 = Re + alt0;
    vCircular = sqrt(muEarth / r0);
    vEscape = sqrt(2 * muEarth / r0);
    vTLI = fac * vEscape;

    deltaV = vTLI - vCircular;
    fuelUsed = computeFuelUsed(deltaV, Isp, g0, m0);
end
