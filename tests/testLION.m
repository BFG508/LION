classdef testLION < matlab.unittest.TestCase
%TESTLION Unit and integration test suite for the LION repository.

    properties (Access = private)
        ProjectRoot (1, 1) string
    end

    methods (TestClassSetup)
        function addProjectPaths(testCase)
            testDir = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = string(fileparts(testDir));
            addpath(genpath(fullfile(testCase.ProjectRoot, 'src')));
            addpath(testCase.ProjectRoot);
        end
    end

    methods (Test)
        function testJulianDay(testCase)
            % J2000.0 epoch check
            testCase.verifyEqual(julianDay(2000, 1, 1, 12), 2451545.0, 'AbsTol', 1e-12);

            % Default lunar arrival epoch (2020-05-04 12:00 UT)
            testCase.verifyEqual(julianDay(2020, 5, 4, 12), 2458974.0, 'AbsTol', 1e-12);

            % Gregorian century leap-year rules
            testCase.verifyEqual( ...
                julianDay(1900, 3, 1, 0) - julianDay(1900, 2, 28, 0), 1, 'AbsTol', 1e-12);
            testCase.verifyEqual( ...
                julianDay(2000, 3, 1, 0) - julianDay(2000, 2, 28, 0), 2, 'AbsTol', 1e-12);
        end

        function testRaAndDecFromR(testCase)
            % +X axis must return RA = 0 deg (not 360 deg)
            [ra, dec] = raAndDecFromR([1000; 0; 0]);
            testCase.verifyEqual(ra, 0, 'AbsTol', 1e-12);
            testCase.verifyEqual(dec, 0, 'AbsTol', 1e-12);

            % Four quadrants
            [ra1, ~] = raAndDecFromR([1; 1; 0]);
            [ra2, ~] = raAndDecFromR([-1; 1; 0]);
            [ra3, ~] = raAndDecFromR([-1; -1; 0]);
            [ra4, ~] = raAndDecFromR([1; -1; 0]);
            testCase.verifyEqual([ra1, ra2, ra3, ra4], [45, 135, 225, 315], 'AbsTol', 1e-12);

            % Celestial poles must return finite declination without NaN
            [raN, decN] = raAndDecFromR([0; 0; 1]);
            [raS, decS] = raAndDecFromR([0; 0; -1]);
            testCase.verifyTrue(isfinite(raN) && isfinite(raS));
            testCase.verifyEqual(decN, 90, 'AbsTol', 1e-12);
            testCase.verifyEqual(decS, -90, 'AbsTol', 1e-12);

            % Zero vector must throw
            testCase.verifyError(@() raAndDecFromR([0; 0; 0]), 'LION:InvalidPositionVector');
        end

        function testSimpsonsLunarEphemeris(testCase)
            jd0 = julianDay(2020, 5, 4, 12);
            [pos, vel] = simpsonsLunarEphemeris(jd0);
            testCase.verifySize(pos, [3, 1]);
            testCase.verifySize(vel, [3, 1]);

            [ra, dec] = raAndDecFromR(pos);
            hMoon = cross(pos, vel);
            inclination = acosd(max(-1, min(1, hMoon(3) / norm(hMoon))));

            testCase.verifyEqual(norm(pos), 360785, 'RelTol', 1e-3);
            testCase.verifyEqual(ra, 185.107, 'AbsTol', 0.1);
            testCase.verifyEqual(dec, 2.917, 'AbsTol', 0.1);
            testCase.verifyEqual(inclination, 23.677, 'AbsTol', 0.1);

            % Finite-difference velocity consistency check
            dtSec = 10;
            dtDays = dtSec / 86400;
            [posPlus, ~] = simpsonsLunarEphemeris(jd0 + dtDays);
            [posMinus, ~] = simpsonsLunarEphemeris(jd0 - dtDays);
            velFd = (posPlus - posMinus) / (2 * dtSec);
            testCase.verifyEqual(vel, velFd, 'RelTol', 1e-5);
        end

        function testLaunchConditionsToRV(testCase)
            cfg = missionConfig();
            jd0 = julianDay(cfg.arrival.year, cfg.arrival.month, cfg.arrival.day, cfg.arrival.UT);
            [rm0, ~] = simpsonsLunarEphemeris(jd0);

            r0Mag = cfg.constants.Re + cfg.departure.alt0Km;
            v0Mag = cfg.departure.facNominal * sqrt(2 * cfg.constants.muEarth / r0Mag);

            % Column vector rm0
            [r0, v0, y0, w0Hat] = launchConditionsToRV( ...
                cfg.constants.Re, cfg.departure.dec0Deg, cfg.departure.alt0Km, ...
                cfg.departure.alpha0Deg, cfg.departure.gamma0Deg, v0Mag, rm0);

            % Row vector rm0 regression check (must succeed identically)
            [r0Row, v0Row, y0Row, w0Row] = launchConditionsToRV( ...
                cfg.constants.Re, cfg.departure.dec0Deg, cfg.departure.alt0Km, ...
                cfg.departure.alpha0Deg, cfg.departure.gamma0Deg, v0Mag, rm0');

            testCase.verifySize(r0, [3, 1]);
            testCase.verifySize(v0, [3, 1]);
            testCase.verifySize(y0, [6, 1]);
            testCase.verifyEqual(r0, r0Row, 'AbsTol', 1e-12);
            testCase.verifyEqual(v0, v0Row, 'AbsTol', 1e-12);
            testCase.verifyEqual(y0, y0Row, 'AbsTol', 1e-12);
            testCase.verifyEqual(w0Hat, w0Row, 'AbsTol', 1e-12);

            testCase.verifyEqual(norm(r0), r0Mag, 'RelTol', 1e-12);
            testCase.verifyEqual(norm(v0), v0Mag, 'RelTol', 1e-12);

            % Recover exact flight-path angle
            gammaRecovered = asind(dot(r0, v0) / (norm(r0) * norm(v0)));
            testCase.verifyEqual(gammaRecovered, cfg.departure.gamma0Deg, 'AbsTol', 1e-10);
            testCase.verifyEqual(acosd(w0Hat(3)), 15.5505, 'AbsTol', 0.05);

            % Collinear vectors must throw
            testCase.verifyError( ...
                @() launchConditionsToRV( ...
                    cfg.constants.Re, cfg.departure.dec0Deg, cfg.departure.alt0Km, ...
                    cfg.departure.alpha0Deg, cfg.departure.gamma0Deg, v0Mag, 50 * r0), ...
                'LION:CollinearVectors');
        end

        function testPropulsionAndOptimization(testCase)
            cfg = missionConfig();
            c = cfg.constants;
            sc = cfg.spacecraft;
            dep = cfg.departure;

            % Non-positive delta-V requires zero propellant
            testCase.verifyEqual(computeFuelUsed(0, sc.Isp, c.g0, sc.initialMass), 0);
            testCase.verifyEqual(computeFuelUsed(-0.5, sc.Isp, c.g0, sc.initialMass), 0);

            % Nominal TLI delta-V and propellant mass
            [deltaV, fuelUsed] = computeTotalDeltaVAndFuel( ...
                dep.alt0Km, c.muEarth, dep.facNominal, c.Re, sc.Isp, sc.initialMass, c.g0);
            testCase.verifyEqual(deltaV, 3.1125, 'AbsTol', 1e-3);
            testCase.verifyEqual(fuelUsed, 18420.9, 'AbsTol', 0.5);

            % Consistency with optimizer objective wrapper
            fuelObj = fuelUsedForFactor( ...
                dep.facNominal, dep.alt0Km, c.muEarth, c.Re, sc.Isp, sc.initialMass, c.g0);
            testCase.verifyEqual(fuelObj, fuelUsed, 'AbsTol', 1e-12);
        end

        function testEndToEndSimulation(testCase)
            cfg = missionConfig();
            results = runLunarTransferSimulation(cfg);

            % Verify lunar encounter metrics (consistent IAU 86400 s/day)
            testCase.verifyTrue(results.perilune.withinMoonSoi);
            testCase.verifyEqual(results.perilune.altitude, 1260.2451, 'AbsTol', 1.0);
            testCase.verifyEqual(results.perilune.relativeSpeed, 2.1102, 'AbsTol', 0.01);
            testCase.verifyEqual(results.perilune.timeHours, 69.1246, 'AbsTol', 0.1);
            testCase.verifyEqual(results.final.earthAltitude, 1270.8152, 'AbsTol', 1.0);

            % Moon-fixed sanity check: Moon lies on the +x axis
            testCase.verifyLessThan(max(abs(results.trajectory.ymMf)), 1e-6);
            testCase.verifyLessThan(max(abs(results.trajectory.zmMf)), 1e-6);
            testCase.verifyGreaterThan(min(results.trajectory.xmMf), 0);
        end

        function testVisualizationsHeadless(testCase)
            cfg = missionConfig();
            results = runLunarTransferSimulation(cfg);
            cleanupFigs = onCleanup(@() close('all'));

            fig1 = plotOptimizationCurve( ...
                results.optimization.facValues, ...
                results.optimization.fuelValues, ...
                results.nominal.fac, ...
                results.nominal.fuelUsed, ...
                results.optimization.facOpt, ...
                results.optimization.minFuelUsed, ...
                'Visible', 'off');
            testCase.verifyTrue(isvalid(fig1));

            fig2 = plotInclinationVsMoonDistance( ...
                results.trajectory.moonDistanceHistory, ...
                results.trajectory.inclinationHistory, ...
                'Visible', 'off');
            testCase.verifyTrue(isvalid(fig2));

            fig3 = plotFuelVsTime( ...
                results.trajectory.t, ...
                cfg.spacecraft.initialMass, ...
                results.nominal.deltaV, ...
                cfg.spacecraft.burnDuration, ...
                cfg.spacecraft.Isp, ...
                cfg.constants.g0, ...
                'Visible', 'off');
            testCase.verifyTrue(isvalid(fig3));

            fig4 = plotVelocityVsTime( ...
                results.trajectory.t, ...
                results.trajectory.speed, ...
                'Visible', 'off');
            testCase.verifyTrue(isvalid(fig4));

            fig5 = plotAnimatedEciTrajectory( ...
                results.trajectory.X, ...
                results.trajectory.Y, ...
                results.trajectory.Z, ...
                results.trajectory.Xm, ...
                results.trajectory.Ym, ...
                results.trajectory.Zm, ...
                results.perilune.index, ...
                cfg.constants.Re, ...
                cfg.constants.Rm, ...
                'Animate', false, ...
                'Visible', 'off');
            testCase.verifyTrue(isvalid(fig5));

            % Smoke-test animated branch on a short subsampled trajectory
            idx = unique(round(linspace(1, numel(results.trajectory.t), 10)));
            [~, iminSub] = min(abs(idx - results.perilune.index));
            fig6 = plotAnimatedEciTrajectory( ...
                results.trajectory.X(idx), ...
                results.trajectory.Y(idx), ...
                results.trajectory.Z(idx), ...
                results.trajectory.Xm(idx), ...
                results.trajectory.Ym(idx), ...
                results.trajectory.Zm(idx), ...
                iminSub, ...
                cfg.constants.Re, ...
                cfg.constants.Rm, ...
                'Animate', true, ...
                'Visible', 'off');
            testCase.verifyTrue(isvalid(fig6));

            fig7 = plotMoonFixedTrajectory( ...
                results.trajectory.xMf, ...
                results.trajectory.yMf, ...
                results.trajectory.zMf, ...
                results.trajectory.xmMf, ...
                results.trajectory.ymMf, ...
                results.trajectory.zmMf, ...
                results.perilune.index, ...
                cfg.constants.Re, ...
                cfg.constants.Rm, ...
                'Visible', 'off');
            testCase.verifyTrue(isvalid(fig7));

            clear cleanupFigs;
        end

        function testZeroCodeAnalyzerWarnings(testCase)
            mFiles = dir(fullfile(testCase.ProjectRoot, '**', '*.m'));
            testCase.verifyNotEmpty(mFiles);

            for k = 1:numel(mFiles)
                filePath = fullfile(mFiles(k).folder, mFiles(k).name);
                messages = checkcode(filePath);
                if ~isempty(messages)
                    details = strjoin(arrayfun( ...
                        @(m) sprintf('L%d: %s', m.line, m.message), ...
                        messages, 'UniformOutput', false), newline);
                    testCase.verifyEmpty(messages, ...
                        sprintf('Code Analyzer messages found in %s:\n%s', filePath, details));
                end
            end
        end
    end
end
