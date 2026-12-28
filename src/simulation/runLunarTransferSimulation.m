function results = runLunarTransferSimulation(cfg)
%RUNLUNARTRANSFERSIMULATION Runs TLI optimization and Earth-Moon 3-body simulation.
%
%   results = runLunarTransferSimulation() uses the default missionConfig().
%   results = runLunarTransferSimulation(cfg) uses the provided config struct.
%
%   Output:
%       results - Struct containing optimization summaries, departure state,
%                 lunar arrival state, ECI and Moon-fixed trajectories,
%                 perilune metrics, end-of-flight state, and inclination history.

    arguments
        cfg (1, 1) struct = missionConfig()
    end

    c = cfg.constants;
    sc = cfg.spacecraft;
    dep = cfg.departure;
    opt = cfg.optimization;
    mis = cfg.mission;
    arr = cfg.arrival;

    %% === Nominal TLI Calculations ===
    r0Mag = c.Re + dep.alt0Km;
    vCircular = sqrt(c.muEarth / r0Mag);
    vEscape = sqrt(2 * c.muEarth / r0Mag);
    speedTLI = dep.facNominal * vEscape;

    [deltaVNominal, fuelNominal] = computeTotalDeltaVAndFuel( ...
        dep.alt0Km, c.muEarth, dep.facNominal, c.Re, sc.Isp, sc.initialMass, c.g0);
    efficiencyNominal = (fuelNominal / sc.initialMass) * 100;

    %% === Bounded TLI Fuel Optimization ===
    objective = @(f) fuelUsedForFactor( ...
        f, dep.alt0Km, c.muEarth, c.Re, sc.Isp, sc.initialMass, c.g0);
    [facOpt, fuelOpt] = fminbnd(objective, opt.facMin, opt.facMax);
    [deltaVOpt, ~] = computeTotalDeltaVAndFuel( ...
        dep.alt0Km, c.muEarth, facOpt, c.Re, sc.Isp, sc.initialMass, c.g0);
    efficiencyOpt = (fuelOpt / sc.initialMass) * 100;
    fuelSaved = fuelNominal - fuelOpt;

    facValues = linspace(opt.facMin, opt.curveMaxFac, opt.curvePoints);
    fuelValues = arrayfun( ...
        @(f) computeFuelUsed(f * vEscape - vCircular, sc.Isp, c.g0, sc.initialMass), ...
        facValues);

    %% === Target Lunar Arrival State ===
    jd0 = julianDay(arr.year, arr.month, arr.day, arr.UT);
    [rm0, vm0] = simpsonsLunarEphemeris(jd0);
    [raMoonArrival, decMoonArrival] = raAndDecFromR(rm0);
    moonDistanceArrival = norm(rm0);
    hMoon = cross(rm0, vm0);
    inclinationMoon = acosd(max(-1, min(1, hMoon(3) / norm(hMoon))));

    %% === Initial Spacecraft State at TLI (Nominal Flyby Trajectory) ===
    [r0, v0, y0, w0Hat] = launchConditionsToRV( ...
        c.Re, dep.dec0Deg, dep.alt0Km, dep.alpha0Deg, dep.gamma0Deg, speedTLI, rm0);
    inclinationTLI = acosd(max(-1, min(1, w0Hat(3))));

    %% === Numerical Integration (Earth-Moon 3-Body Dynamics) ===
    odeOptions = odeset( ...
        'RelTol', cfg.solver.relTol, ...
        'AbsTol', cfg.solver.absTol, ...
        'Stats', 'off');
    odeFunc = @(t, state) threeBodyRates( ...
        t, state, jd0, mis.timeToTarget, c.secondsPerDay, c.muMoon, c.muEarth);
    [t, stateEci] = ode113(odeFunc, [mis.t0, mis.finalTime], y0, odeOptions);

    X = stateEci(:, 1);
    Y = stateEci(:, 2);
    Z = stateEci(:, 3);
    vX = stateEci(:, 4);
    vY = stateEci(:, 5);
    vZ = stateEci(:, 6);
    speed = sqrt(vX.^2 + vY.^2 + vZ.^2);

    %% === Trajectory Post-Processing & Moon-Fixed Frame Transformation ===
    numSteps = numel(t);
    xMf = zeros(numSteps, 1);
    yMf = zeros(numSteps, 1);
    zMf = zeros(numSteps, 1);
    Xm = zeros(numSteps, 1);
    Ym = zeros(numSteps, 1);
    Zm = zeros(numSteps, 1);
    vXm = zeros(numSteps, 1);
    vYm = zeros(numSteps, 1);
    vZm = zeros(numSteps, 1);
    xmMf = zeros(numSteps, 1);
    ymMf = zeros(numSteps, 1);
    zmMf = zeros(numSteps, 1);

    distMin = inf;
    imin = 1;

    for i = 1:numSteps
        rProbe = [X(i); Y(i); Z(i)];
        jd = jd0 - (mis.timeToTarget - t(i)) / c.secondsPerDay;
        [rm, vm] = simpsonsLunarEphemeris(jd);

        Xm(i) = rm(1);
        Ym(i) = rm(2);
        Zm(i) = rm(3);
        vXm(i) = vm(1);
        vYm(i) = vm(2);
        vZm(i) = vm(3);

        % Orthonormal basis for Moon-fixed rotating frame
        xAxis = rm;
        zAxis = cross(rm, vm);
        yAxis = cross(zAxis, xAxis);
        Q = [ ...
            (xAxis / norm(xAxis))'; ...
            (yAxis / norm(yAxis))'; ...
            (zAxis / norm(zAxis))'];

        rProbeMf = Q * rProbe;
        xMf(i) = rProbeMf(1);
        yMf(i) = rProbeMf(2);
        zMf(i) = rProbeMf(3);

        rmFixed = Q * rm;
        xmMf(i) = rmFixed(1);
        ymMf(i) = rmFixed(2);
        zmMf(i) = rmFixed(3);

        currentDistance = norm(rProbe - rm);
        if currentDistance < distMin
            distMin = currentDistance;
            imin = i;
        end
    end

    %% === Key Mission States (TLI, Perilune, Final) ===
    rmTLI = [Xm(1); Ym(1); Zm(1)];
    [raTLIMoon, decTLIMoon] = raAndDecFromR(rmTLI);

    rmPerilune = [Xm(imin); Ym(imin); Zm(imin)];
    vmPerilune = [vXm(imin); vYm(imin); vZm(imin)];
    vAtPerilune = [vX(imin); vY(imin); vZ(imin)];
    [raPeriluneMoon, decPeriluneMoon] = raAndDecFromR(rmPerilune);

    targetError = norm(rmPerilune - rm0);
    relSpeedPerilune = norm(vAtPerilune - vmPerilune);
    periluneAltitude = distMin - c.Rm;
    withinMoonSoi = distMin < c.moonSoiRadius;

    rEnd = [X(end); Y(end); Z(end)];
    altEnd = norm(rEnd) - c.Re;
    [raEnd, decEnd] = raAndDecFromR(rEnd);

    %% === Osculating Orbital Plane Inclination (TLI to Perilune) ===
    inclinationHistory = zeros(imin, 1);
    moonDistanceHistory = zeros(imin, 1);
    for i = 1:imin
        rVec = [X(i); Y(i); Z(i)];
        vVec = [vX(i); vY(i); vZ(i)];
        rmVec = [Xm(i); Ym(i); Zm(i)];

        aEarth = -c.muEarth * rVec / norm(rVec)^3;
        rmsVec = rmVec - rVec;
        aMoon = c.muMoon * (rmsVec / norm(rmsVec)^3 - rmVec / norm(rmVec)^3);
        aTotal = aEarth + aMoon;

        binormalVec = cross(vVec, aTotal);
        binormalNorm = norm(binormalVec);
        if binormalNorm > 0
            binormalHat = binormalVec / binormalNorm;
            inclinationHistory(i) = acosd(max(-1, min(1, binormalHat(3))));
        else
            inclinationHistory(i) = NaN;
        end
        moonDistanceHistory(i) = norm(rVec - rmVec);
    end

    %% === Assemble Results Struct ===
    results.config = cfg;

    results.nominal.fac = dep.facNominal;
    results.nominal.vCircular = vCircular;
    results.nominal.vEscape = vEscape;
    results.nominal.speedTLI = speedTLI;
    results.nominal.deltaV = deltaVNominal;
    results.nominal.fuelUsed = fuelNominal;
    results.nominal.efficiencyPct = efficiencyNominal;

    results.optimization.facOpt = facOpt;
    results.optimization.deltaVOpt = deltaVOpt;
    results.optimization.minFuelUsed = fuelOpt;
    results.optimization.efficiencyPct = efficiencyOpt;
    results.optimization.fuelSaved = fuelSaved;
    results.optimization.facValues = facValues;
    results.optimization.fuelValues = fuelValues;

    results.moonArrival.jd0 = jd0;
    results.moonArrival.rm0 = rm0;
    results.moonArrival.vm0 = vm0;
    results.moonArrival.distance = moonDistanceArrival;
    results.moonArrival.ra = raMoonArrival;
    results.moonArrival.dec = decMoonArrival;
    results.moonArrival.inclination = inclinationMoon;

    results.departure.r0 = r0;
    results.departure.v0 = v0;
    results.departure.y0 = y0;
    results.departure.w0Hat = w0Hat;
    results.departure.inclination = inclinationTLI;

    results.moonAtTLI.position = rmTLI;
    results.moonAtTLI.distance = norm(rmTLI);
    results.moonAtTLI.ra = raTLIMoon;
    results.moonAtTLI.dec = decTLIMoon;

    results.perilune.index = imin;
    results.perilune.distance = distMin;
    results.perilune.altitude = periluneAltitude;
    results.perilune.withinMoonSoi = withinMoonSoi;
    results.perilune.timeSeconds = t(imin);
    results.perilune.timeHours = t(imin) / 3600;
    results.perilune.timeDays = t(imin) / c.secondsPerDay;
    results.perilune.probeSpeed = norm(vAtPerilune);
    results.perilune.relativeSpeed = relSpeedPerilune;
    results.perilune.osculatingInclination = inclinationHistory(imin);
    results.perilune.moonPosition = rmPerilune;
    results.perilune.moonVelocity = vmPerilune;
    results.perilune.moonDistance = norm(rmPerilune);
    results.perilune.moonSpeed = norm(vmPerilune);
    results.perilune.moonRA = raPeriluneMoon;
    results.perilune.moonDec = decPeriluneMoon;
    results.perilune.targetError = targetError;

    results.final.timeDays = t(end) / c.secondsPerDay;
    results.final.earthAltitude = altEnd;
    results.final.ra = raEnd;
    results.final.dec = decEnd;

    results.trajectory.t = t;
    results.trajectory.X = X;
    results.trajectory.Y = Y;
    results.trajectory.Z = Z;
    results.trajectory.vX = vX;
    results.trajectory.vY = vY;
    results.trajectory.vZ = vZ;
    results.trajectory.speed = speed;
    results.trajectory.Xm = Xm;
    results.trajectory.Ym = Ym;
    results.trajectory.Zm = Zm;
    results.trajectory.vXm = vXm;
    results.trajectory.vYm = vYm;
    results.trajectory.vZm = vZm;
    results.trajectory.xMf = xMf;
    results.trajectory.yMf = yMf;
    results.trajectory.zMf = zMf;
    results.trajectory.xmMf = xmMf;
    results.trajectory.ymMf = ymMf;
    results.trajectory.zmMf = zmMf;
    results.trajectory.inclinationHistory = inclinationHistory;
    results.trajectory.moonDistanceHistory = moonDistanceHistory;
end
