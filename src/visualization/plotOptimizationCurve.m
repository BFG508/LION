function fig = plotOptimizationCurve(facValues, fuelValues, facNominal, fuelNominal, facOpt, fuelOpt, options)
%PLOTOPTIMIZATIONCURVE Plots propellant consumption vs TLI velocity factor.
%
%   fig = plotOptimizationCurve(facValues, fuelValues, facNominal, fuelNominal, facOpt, fuelOpt)
%   fig = plotOptimizationCurve(..., 'Visible', 'off')

    arguments
        facValues (1, :) double {mustBeFinite}
        fuelValues (1, :) double {mustBeFinite}
        facNominal (1, 1) double {mustBeFinite}
        fuelNominal (1, 1) double {mustBeFinite}
        facOpt (1, 1) double {mustBeFinite}
        fuelOpt (1, 1) double {mustBeFinite}
        options.Visible {mustBeMember(options.Visible, {'on', 'off'})} = 'on'
    end

    fig = figure( ...
        'Name', 'TLI Fuel Optimization', ...
        'Color', 'w', ...
        'Visible', options.Visible);

    hold on;
    plot(facValues, fuelValues, 'b-', 'LineWidth', 2, 'DisplayName', 'Fuel Curve');
    plot(facNominal, fuelNominal, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', [0.95 0.65 0.1], ...
        'DisplayName', sprintf('Nominal ($\\mathrm{fac} = %.4f$)', facNominal));
    plot(facOpt, fuelOpt, 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r', ...
        'DisplayName', sprintf('Optimal ($\\mathrm{fac} = %.4f$)', facOpt));
    hold off;

    xlabel('Fraction of $v_{\mathrm{esc}}$', 'Interpreter', 'latex');
    ylabel('Fuel Used (kg)', 'Interpreter', 'latex');
    title('\textbf{Fuel Used vs Escape-Velocity Factor}', 'Interpreter', 'latex');
    legend('Location', 'best', 'Interpreter', 'latex');
    grid on;
end
