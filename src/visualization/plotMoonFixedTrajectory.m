function fig = plotMoonFixedTrajectory(x, y, z, xm, ym, zm, imin, Re, Rm, options)
%PLOTMOONFIXEDTRAJECTORY Plots 3D spacecraft trajectory in Moon-fixed frame.
%
%   fig = plotMoonFixedTrajectory(x, y, z, xm, ym, zm, imin, Re, Rm)
%   fig = plotMoonFixedTrajectory(..., 'Visible', 'off')

    arguments
        x (:, 1) double {mustBeFinite}
        y (:, 1) double {mustBeFinite}
        z (:, 1) double {mustBeFinite}
        xm (:, 1) double {mustBeFinite}
        ym (:, 1) double {mustBeFinite}
        zm (:, 1) double {mustBeFinite}
        imin (1, 1) double {mustBeInteger, mustBePositive}
        Re (1, 1) double {mustBePositive, mustBeFinite}
        Rm (1, 1) double {mustBePositive, mustBeFinite}
        options.Visible {mustBeMember(options.Visible, {'on', 'off'})} = 'on'
    end

    fig = figure( ...
        'Name', 'Spacecraft Trajectory in Moon-Fixed Rotating Frame', ...
        'Color', 'w', ...
        'Visible', options.Visible);
    ax = axes('Parent', fig);
    hold(ax, 'on');

    % Trajectory curves
    plot3(ax, x, y, z, 'r-', 'LineWidth', 2.0);
    plot3(ax, xm, ym, zm, '-', 'Color', [0.1 0.65 0.2], 'LineWidth', 0.8);

    % Unit sphere mesh for Earth and Moon rendering
    [sx, sy, sz] = sphere(48);

    % Earth at origin
    surf(ax, Re * sx, Re * sy, Re * sz, ...
        'FaceColor', [0.2 0.45 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.7);

    % Moon-fixed rotating frame axes
    L1 = 63 * Re;
    L2 = 20 * Re;
    L3 = 29 * Re;
    plot3(ax, [0 L1], [0 0], [0 0], 'k-', 'LineWidth', 0.8);
    text(ax, L1, 0, 0, 'x', 'FontSize', 11, 'FontAngle', 'italic');
    plot3(ax, [0 0], [0 L2], [0 0], 'k-', 'LineWidth', 0.8);
    text(ax, 0, L2, 0, 'y', 'FontSize', 11, 'FontAngle', 'italic');
    plot3(ax, [0 0], [0 0], [0 L3], 'k-', 'LineWidth', 0.8);
    text(ax, 0, 0, L3, 'z', 'FontSize', 11, 'FontAngle', 'italic');

    % Key spacecraft markers
    plot3(ax, x(1), y(1), z(1), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
    plot3(ax, x(imin), y(imin), z(imin), 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 4);
    plot3(ax, x(end), y(end), z(end), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 4);

    % Moon at TLI, perilune, and final positions
    moonColor = [0.65 0.65 0.65];
    surf(ax, Rm * sx + xm(1), Rm * sy + ym(1), Rm * sz + zm(1), ...
        'FaceColor', moonColor, 'EdgeColor', 'none', 'FaceAlpha', 0.95);
    text(ax, xm(1), ym(1), zm(1) + 2.5 * Rm, 'Moon at TLI', 'FontSize', 9);

    surf(ax, Rm * sx + xm(imin), Rm * sy + ym(imin), Rm * sz + zm(imin), ...
        'FaceColor', moonColor, 'EdgeColor', 'none', 'FaceAlpha', 0.95);

    surf(ax, Rm * sx + xm(end), Rm * sy + ym(end), Rm * sz + zm(end), ...
        'FaceColor', moonColor, 'EdgeColor', 'none', 'FaceAlpha', 0.95);

    hold(ax, 'off');

    title(ax, 'Spacecraft Trajectory (Moon-Fixed Rotating Frame)');
    axis(ax, 'equal');
    axis(ax, 'vis3d');
    axis(ax, 'off');
    view(ax, [1, 1, 1]);
end
