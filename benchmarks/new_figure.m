function [fig, ax] = new_figure(titles, xlabels, ylabels)
%NEW_FIGURE Figure with one panel per title and the style of the repository.
    n = numel(titles);
    fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [50 50 560*n 430]);
    try, theme(fig, 'light'); catch, end   % R2025a or later
    layout = tiledlayout(fig, 1, n, 'TileSpacing', 'compact', 'Padding', 'compact');
    ink = [0.40 0.40 0.40];
    for i = 1:n
        ax(i) = nexttile(layout); %#ok<AGROW>
        hold(ax(i), 'on'); grid(ax(i), 'on'); box(ax(i), 'off');
        set(ax(i), 'XColor', ink, 'YColor', ink, 'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.6, ...
            'MinorGridLineStyle', 'none', 'FontSize', 10, 'ColorOrder', series_colors());
        title(ax(i), titles(i), 'Color', [0.1 0.1 0.1], 'FontWeight', 'bold', 'FontSize', 12);
        xlabel(ax(i), xlabels(i)); ylabel(ax(i), ylabels(i));
    end
end
