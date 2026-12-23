function run_all(names)
%RUN_ALL Generates the performance figures in docs/figures.
%   run_all            all the figures
%   run_all("ode")     only one topic
    arguments
        names string = ["roots", "linear", "iterative", "interpolation", "differentiation", "integration", "ode"]
    end
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(genpath(fullfile(root, 'src')), fileparts(mfilename('fullpath')));
    for name = names
        fig = feval("bench_" + name);
        exportgraphics(fig, fullfile(root, 'docs', 'figures', name + ".png"), 'Resolution', 150, 'BackgroundColor', 'w');
        close(fig);
        fprintf('%s done\n', name);
    end
end
