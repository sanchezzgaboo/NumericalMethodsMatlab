function add_series(ax, x, y, name, slot, style)
%ADD_SERIES Line with a color and a marker that depend on its slot.
    if nargin < 6, style = '-'; end
    markers = 'osd^v><'; c = series_colors();
    step = max(1, ceil(numel(x)/12));
    plot(ax, x, y, style, 'Color', c(slot, :), 'LineWidth', 1.6, 'Marker', markers(slot), ...
        'MarkerSize', 6, 'MarkerFaceColor', c(slot, :), 'MarkerEdgeColor', 'w', ...
        'MarkerIndices', 1:step:numel(x), 'DisplayName', name);
end
