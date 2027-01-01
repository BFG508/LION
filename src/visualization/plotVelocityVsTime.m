function fig = plotVelocityVsTime(t, speed, options)
%PLOTVELOCITYVSTIME Plots spacecraft inertial speed against elapsed time.
%
%   fig = plotVelocityVsTime(t, speed)
%   fig = plotVelocityVsTime(..., 'Visible', 'off')

    arguments
        t (:, 1) double {mustBeFinite}
        speed (:, 1) double {mustBeFinite}
        options.Visible {mustBeMember(options.Visible, {'on', 'off'})} = 'on'
    end

    fig = figure( ...
        'Name', 'Spacecraft speed against time', ...
        'Color', 'w', ...
        'Visible', options.Visible);

    plot(t / 3600, speed, 'b-', 'LineWidth', 2);
    xlabel('Time (hours)', 'Interpreter', 'latex');
    ylabel('Speed (km/s)', 'Interpreter', 'latex');
    title('\textbf{Spacecraft speed against elapsed time}', 'Interpreter', 'latex');
    grid on;
end
