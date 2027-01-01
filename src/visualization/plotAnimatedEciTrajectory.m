function fig = plotAnimatedEciTrajectory(X, Y, Z, Xm, Ym, Zm, imin, Re, Rm, options)
%PLOTANIMATEDECITRAJECTORY Plots or animates the 3D paths of the spacecraft and the Moon in ECI.
%
%   fig = plotAnimatedEciTrajectory(X, Y, Z, Xm, Ym, Zm, imin, Re, Rm)
%   fig = plotAnimatedEciTrajectory(..., 'Animate', false, 'Visible', 'off')

    arguments
        X (:, 1) double {mustBeFinite}
        Y (:, 1) double {mustBeFinite}
        Z (:, 1) double {mustBeFinite}
        Xm (:, 1) double {mustBeFinite}
        Ym (:, 1) double {mustBeFinite}
        Zm (:, 1) double {mustBeFinite}
        imin (1, 1) double {mustBeInteger, mustBePositive}
        Re (1, 1) double {mustBePositive, mustBeFinite}
        Rm (1, 1) double {mustBePositive, mustBeFinite}
        options.Animate (1, 1) logical = true
        options.Visible {mustBeMember(options.Visible, {'on', 'off'})} = 'on'
    end

    fig = figure( ...
        'Name', 'ECI trajectories of the spacecraft (red) and the Moon (green)', ...
        'Color', 'w', ...
        'Visible', options.Visible);
    ax = axes('Parent', fig);
    hold(ax, 'on');

    % Unit sphere for the Earth and the Moon
    [sx, sy, sz] = sphere(48);

    % ECI axes
    axisLen = 20 * Re;
    plot3(ax, [0 axisLen], [0 0], [0 0], 'b-', 'LineWidth', 1.0);
    text(ax, axisLen, 0, 0, 'X', 'FontSize', 11, 'FontAngle', 'italic');
    plot3(ax, [0 0], [0 axisLen], [0 0], 'b-', 'LineWidth', 1.0);
    text(ax, 0, axisLen, 0, 'Y', 'FontSize', 11, 'FontAngle', 'italic');
    plot3(ax, [0 0], [0 0], [0 axisLen], 'b-', 'LineWidth', 1.0);
    text(ax, 0, 0, axisLen, 'Z', 'FontSize', 11, 'FontAngle', 'italic');

    % Earth at the origin
    surf(ax, Re * sx, Re * sy, Re * sz, ...
        'FaceColor', [0.2 0.45 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.7);

    % Moon at TLI, perilune and end of flight
    moonColor = [0.65 0.65 0.65];
    surf(ax, Rm * sx + Xm(1), Rm * sy + Ym(1), Rm * sz + Zm(1), ...
        'FaceColor', moonColor, 'EdgeColor', 'none', 'FaceAlpha', 0.95);
    text(ax, Xm(1), Ym(1), Zm(1) + 2.5 * Rm, 'Moon at TLI', 'FontSize', 9);

    surf(ax, Rm * sx + Xm(imin), Rm * sy + Ym(imin), Rm * sz + Zm(imin), ...
        'FaceColor', moonColor, 'EdgeColor', 'none', 'FaceAlpha', 0.95);
    text(ax, Xm(imin), Ym(imin), Zm(imin) + 2.5 * Rm, 'Moon at perilune', 'FontSize', 9);

    surf(ax, Rm * sx + Xm(end), Rm * sy + Ym(end), Rm * sz + Zm(end), ...
        'FaceColor', moonColor, 'EdgeColor', 'none', 'FaceAlpha', 0.95);

    % Spacecraft at TLI, perilune and end of flight
    plot3(ax, X(1), Y(1), Z(1), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
    plot3(ax, X(imin), Y(imin), Z(imin), 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 6);
    plot3(ax, X(end), Y(end), Z(end), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);

    xlabel(ax, 'X (km)');
    ylabel(ax, 'Y (km)');
    zlabel(ax, 'Z (km)');
    title(ax, 'Spacecraft and Moon trajectories in the ECI frame');
    grid(ax, 'on');
    axis(ax, 'equal');
    axis(ax, 'vis3d');
    view(ax, [1, 1, 1]);

    if options.Animate
        spacecraftLine = animatedline(ax, 'Color', 'r', 'LineWidth', 1.5);
        moonLine = animatedline(ax, 'Color', [0.1 0.65 0.2], 'LineWidth', 1.2);

        hProbe = plot3(ax, X(1), Y(1), Z(1), '^', ...
            'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
        tProbe = text(ax, X(1), Y(1), Z(1) + 0.8 * Re, 'Spacecraft', ...
            'FontSize', 9, 'FontWeight', 'bold', 'Color', 'r', ...
            'HorizontalAlignment', 'center');

        hMoon = plot3(ax, Xm(1), Ym(1), Zm(1), 'o', ...
            'MarkerFaceColor', [0.1 0.65 0.2], 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
        tMoon = text(ax, Xm(1), Ym(1), Zm(1) + 0.8 * Re, 'Moon', ...
            'FontSize', 9, 'FontWeight', 'bold', 'Color', [0.1 0.65 0.2], ...
            'HorizontalAlignment', 'center');

        for k = 1:numel(X)
            if ~isvalid(fig) || ~isvalid(ax)
                break;
            end
            addpoints(spacecraftLine, X(k), Y(k), Z(k));
            addpoints(moonLine, Xm(k), Ym(k), Zm(k));

            set(hProbe, 'XData', X(k), 'YData', Y(k), 'ZData', Z(k));
            set(tProbe, 'Position', [X(k), Y(k), Z(k) + 0.8 * Re]);
            set(hMoon, 'XData', Xm(k), 'YData', Ym(k), 'ZData', Zm(k));
            set(tMoon, 'Position', [Xm(k), Ym(k), Zm(k) + 0.8 * Re]);

            drawnow limitrate;
        end
    else
        plot3(ax, X, Y, Z, 'r-', 'LineWidth', 1.5);
        plot3(ax, Xm, Ym, Zm, '-', 'Color', [0.1 0.65 0.2], 'LineWidth', 1.2);
    end

    if isvalid(ax)
        hold(ax, 'off');
    end
end
