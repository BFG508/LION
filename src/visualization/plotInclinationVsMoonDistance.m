function fig = plotInclinationVsMoonDistance(moonDistance, inclination, options)
%PLOTINCLINATIONVSMOONDISTANCE Plots osculating inclination vs lunar distance.
%
%   fig = plotInclinationVsMoonDistance(moonDistance, inclination)
%   fig = plotInclinationVsMoonDistance(..., 'Visible', 'off')

    arguments
        moonDistance (:, 1) double {mustBeFinite}
        inclination (:, 1) double
        options.Visible {mustBeMember(options.Visible, {'on', 'off'})} = 'on'
    end

    fig = figure( ...
        'Name', 'Osculating Inclination vs Distance from Moon', ...
        'Color', 'w', ...
        'Visible', options.Visible);

    hold on;
    plot(moonDistance, inclination, 'b-', 'LineWidth', 2, ...
        'DisplayName', 'Osculating Inclination');
    plot(moonDistance(1), inclination(1), 'go', 'MarkerSize', 10, 'LineWidth', 2, ...
        'DisplayName', 'TLI');
    plot(moonDistance(end), inclination(end), 'ro', 'MarkerSize', 10, 'LineWidth', 2, ...
        'DisplayName', 'Perilune');
    hold off;

    xlabel('Distance from Moon (km)', 'Interpreter', 'latex');
    ylabel('Inclination (${}^\circ$)', 'Interpreter', 'latex');
    title('\textbf{Osculating Plane Inclination vs Distance from the Moon}', 'Interpreter', 'latex');
    legend('Location', 'best', 'Interpreter', 'latex');
    grid on;
end
