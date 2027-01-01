function fig = plotOptimizationCurve(facValues, fuelValues, facNominal, fuelNominal, facOpt, fuelOpt, facWindow, options)
%PLOTOPTIMIZATIONCURVE Plots propellant consumption against the TLI velocity factor.
%
%   fig = plotOptimizationCurve(facValues, fuelValues, facNominal, fuelNominal, facOpt, fuelOpt, facWindow)
%   fig = plotOptimizationCurve(..., 'Visible', 'off')
%
%   The shaded band is facWindow, the range of factors that give a free return.

    arguments
        facValues (1, :) double {mustBeFinite}
        fuelValues (1, :) double {mustBeFinite}
        facNominal (1, 1) double {mustBeFinite}
        fuelNominal (1, 1) double {mustBeFinite}
        facOpt (1, 1) double {mustBeFinite}
        fuelOpt (1, 1) double {mustBeFinite}
        facWindow (1, 2) double {mustBeFinite}
        options.Visible {mustBeMember(options.Visible, {'on', 'off'})} = 'on'
    end

    fig = figure( ...
        'Name', 'TLI fuel optimization', ...
        'Color', 'w', ...
        'Visible', options.Visible);

    hold on;
    fuelRange = [min(fuelValues), max(fuelValues)];
    patch(facWindow([1, 2, 2, 1]), fuelRange([1, 1, 2, 2]), [0.75 0.90 0.78], ...
        'EdgeColor', 'none', 'FaceAlpha', 0.6, 'DisplayName', 'Free return');
    plot(facValues, fuelValues, 'b-', 'LineWidth', 2, 'DisplayName', 'Fuel curve');
    plot(facNominal, fuelNominal, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', [0.95 0.65 0.1], ...
        'DisplayName', sprintf('Nominal ($\\mathrm{fac} = %.8f$)', facNominal));
    plot(facOpt, fuelOpt, 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r', ...
        'DisplayName', sprintf('Optimal ($\\mathrm{fac} = %.8f$)', facOpt));
    hold off;

    xlabel('Fraction of $v_{\mathrm{esc}}$', 'Interpreter', 'latex');
    ylabel('Fuel used (kg)', 'Interpreter', 'latex');
    title('\textbf{Fuel used against escape-velocity factor}', 'Interpreter', 'latex');
    legend('Location', 'best', 'Interpreter', 'latex');
    xtickformat('%.7f');
    ytickformat('%.3f');
    grid on;
end
