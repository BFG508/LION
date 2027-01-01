function flyby = evaluateFlyby(cfg, fac)
%EVALUATEFLYBY Checks whether an injection speed gives a free return.
%
%   flyby = evaluateFlyby(cfg, fac)
%
%   Inputs:
%       cfg   - Configuration struct from missionConfig
%       fac   - Fraction of local escape velocity used for TLI
%
%   Output:
%       flyby - Struct with these fields:
%           periluneAltitude      - Lowest altitude above the Moon (km)
%           returnPerigeeAltitude - Perigee altitude of the osculating orbit
%                                   at the end of the flight (km). Below 0,
%                                   the path meets the surface of the Earth.
%                                   Inf means that the orbit is not bound.
%           reachesAtmosphere     - True when the perilune meets its limits and
%                                   the perigee is not above its upper limit
%           isFreeReturn          - True when the perigee also meets its lower
%                                   limit. The limits are in cfg.optimization.

    arguments
        cfg (1, 1) struct
        fac (1, 1) double {mustBePositive, mustBeFinite}
    end

    c = cfg.constants;
    opt = cfg.optimization;
    arr = cfg.arrival;

    [t, stateEci, ~] = propagateSpacecraft(cfg, fac);
    jd0 = julianDay(arr.year, arr.month, arr.day, arr.UT);

    moonDistance = zeros(numel(t), 1);
    for i = 1:numel(t)
        jd = jd0 - (cfg.mission.timeToTarget - t(i)) / c.secondsPerDay;
        [rm, ~] = simpsonsLunarEphemeris(jd);
        moonDistance(i) = norm(stateEci(i, 1:3)' - rm);
    end

    flyby.periluneAltitude = min(moonDistance) - c.Rm;
    flyby.returnPerigeeAltitude = osculatingPerigee( ...
        stateEci(end, 1:3)', stateEci(end, 4:6)', c.muEarth) - c.Re;
    flyby.reachesAtmosphere = flyby.periluneAltitude >= opt.minPeriluneAltitude ...
        && flyby.periluneAltitude <= opt.maxPeriluneAltitude ...
        && flyby.returnPerigeeAltitude <= opt.maxReturnPerigeeAltitude;
    flyby.isFreeReturn = flyby.reachesAtmosphere ...
        && flyby.returnPerigeeAltitude >= opt.minReturnPerigeeAltitude;
end
