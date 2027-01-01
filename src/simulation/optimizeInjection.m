function [facOpt, facWindow] = optimizeInjection(cfg)
%OPTIMIZEINJECTION Finds the free return that uses the least propellant.
%
%   [facOpt, facWindow] = optimizeInjection(cfg)
%
%   Input:
%       cfg       - Configuration struct from missionConfig
%
%   Outputs:
%       facOpt    - Lowest fraction of escape velocity that gives a free return
%       facWindow - Lower and upper ends of the free-return window [1x2]
%
%   Propellant always grows with injection speed, so the lowest speed that
%   gives a free return is the optimum. The window is much narrower than any
%   practical grid. The function first simulates a grid to find speeds that
%   pass the Moon and reach the atmosphere, at any angle. Bisection then finds
%   the lowest of them, and the speed above it where the return perigee
%   becomes too low.

    arguments
        cfg (1, 1) struct
    end

    opt = cfg.optimization;
    facGrid = linspace(opt.facMin, opt.facMax, opt.gridPoints);
    reachesAtmosphere = arrayfun(@(f) evaluateFlyby(cfg, f).reachesAtmosphere, facGrid);

    first = find(reachesAtmosphere, 1);
    if isempty(first)
        error('LION:NoFreeReturn', ...
            'No injection speed between facMin and facMax gives a free return.');
    end

    facOpt = facGrid(first);
    if first > 1
        facOpt = refineEdge(cfg, facGrid(first - 1), facOpt, 'reachesAtmosphere');
    end
    if ~evaluateFlyby(cfg, facOpt).isFreeReturn
        error('LION:NoFreeReturn', ...
            'The lowest speed that reaches the atmosphere has a return perigee below the limit.');
    end

    % Upper end of the window
    facUpper = facOpt;
    for k = first:numel(facGrid)
        if ~evaluateFlyby(cfg, facGrid(k)).isFreeReturn
            facUpper = refineEdge(cfg, facGrid(k), facUpper, 'isFreeReturn');
            break;
        end
        facUpper = facGrid(k);
    end
    facWindow = [facOpt, facUpper];
end

function inside = refineEdge(cfg, outside, inside, condition)
% Bisects between a speed that fails the condition and a speed that meets it.
    while abs(inside - outside) > cfg.optimization.facTolerance
        middle = (inside + outside) / 2;
        flyby = evaluateFlyby(cfg, middle);
        if flyby.(condition)
            inside = middle;
        else
            outside = middle;
        end
    end
end
