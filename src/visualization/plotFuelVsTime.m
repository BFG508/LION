function fig = plotFuelVsTime(t, m0, deltaVTotal, burnDuration, Isp, g0, options)
%PLOTFUELVSTIME Plots cumulative TLI propellant consumption vs elapsed time.
%
%   fig = plotFuelVsTime(t, m0, deltaVTotal, burnDuration, Isp, g0)
%   fig = plotFuelVsTime(..., 'Visible', 'off')
%
%   Evaluates cumulative fuel linearly against actual elapsed burn time
%   (not ODE step index), including exact endpoints at t = 0 and t = burnDuration.

    arguments
        t (:, 1) double {mustBeFinite}
        m0 (1, 1) double {mustBeNonnegative, mustBeFinite}
        deltaVTotal (1, 1) double {mustBeFinite}
        burnDuration (1, 1) double {mustBePositive, mustBeFinite}
        Isp (1, 1) double {mustBePositive, mustBeFinite}
        g0 (1, 1) double {mustBePositive, mustBeFinite} = 9.80665
        options.Visible {mustBeMember(options.Visible, {'on', 'off'})} = 'on'
    end

    fuelTotal = computeFuelUsed(deltaVTotal, Isp, g0, m0);

    % Build a time vector that always includes the exact burn start and cutoff
    tGrid = unique([t(:); 0; burnDuration]);
    tGrid = tGrid(tGrid >= t(1) & tGrid <= t(end));

    % Linear mass consumption with actual elapsed time during the burn
    burnFraction = min(max(tGrid / burnDuration, 0), 1);
    fuelProfile = fuelTotal * burnFraction;

    fig = figure( ...
        'Name', 'Main Maneuver Fuel Usage', ...
        'Color', 'w', ...
        'Visible', options.Visible);

    plot(tGrid / 3600, fuelProfile, 'r-', 'LineWidth', 2);
    xlabel('Time (hours)', 'Interpreter', 'latex');
    ylabel('Fuel Used (kg)', 'Interpreter', 'latex');
    title('\textbf{Main Maneuver Cumulative Fuel Usage}', 'Interpreter', 'latex');
    grid on;
end
