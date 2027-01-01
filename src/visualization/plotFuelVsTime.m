function fig = plotFuelVsTime(t, m0, deltaVTotal, burnDuration, Isp, g0, options)
%PLOTFUELVSTIME Plots cumulative TLI propellant consumption against elapsed time.
%
%   fig = plotFuelVsTime(t, m0, deltaVTotal, burnDuration, Isp, g0)
%   fig = plotFuelVsTime(..., 'Visible', 'off')
%
%   Fuel grows linearly with time during the burn. The curve includes
%   the exact points t = 0 and t = burnDuration.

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

    % Add the exact start and end of the burn to the time vector
    tGrid = unique([t(:); 0; burnDuration]);
    tGrid = tGrid(tGrid >= t(1) & tGrid <= t(end));

    % Fraction of the burn completed at each time
    burnFraction = min(max(tGrid / burnDuration, 0), 1);
    fuelProfile = fuelTotal * burnFraction;

    fig = figure( ...
        'Name', 'Fuel used in the main maneuver', ...
        'Color', 'w', ...
        'Visible', options.Visible);

    plot(tGrid / 3600, fuelProfile, 'r-', 'LineWidth', 2);
    xlabel('Time (hours)', 'Interpreter', 'latex');
    ylabel('Fuel used (kg)', 'Interpreter', 'latex');
    title('\textbf{Cumulative fuel used in the main maneuver}', 'Interpreter', 'latex');
    grid on;
end
