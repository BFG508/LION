function fuel = fuelUsedForFactor(fac, alt0, muEarth, Re, Isp, m0, g0)
%FUELUSEDFORFACTOR Objective function returning TLI fuel mass for a given fac.
%
%   fuel = fuelUsedForFactor(fac, alt0, muEarth, Re, Isp, m0, g0)
%
%   Inputs:
%       fac     - Fraction of local escape velocity used for TLI
%       alt0    - Initial circular orbit altitude above Earth (km)
%       muEarth - Earth gravitational parameter (km^3/s^2)
%       Re      - Earth equatorial radius (km)
%       Isp     - Specific impulse of the propulsion system (s)
%       m0      - Initial spacecraft mass before the burn (kg)
%       g0      - Standard gravitational acceleration (m/s^2)
%
%   Output:
%       fuel    - Propellant mass consumed (kg)

    [~, fuel] = computeTotalDeltaVAndFuel(alt0, muEarth, fac, Re, Isp, m0, g0);
end
