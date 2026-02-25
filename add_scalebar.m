function [] = add_scalebar(L2)

hold on
% --- Get current axis limits ---
xlim_current = xlim;
ylim_current = ylim;

% --- Parameters for the scale bar ---
scalebar_length = round(L2/5); % length in data units
bar_thickness = 5; % visual thickness

% switch simtype
%     case 'lawn'
%         offset_x = 5; % pixels (data units) inward from right
%         offset_y = 15; % pixels (data units) upward from bottom
%     case 'colony'
%         offset_x = 20; % pixels (data units) inward from right
%         offset_y = 30; % pixels (data units) upward from bottom
% end

% Get axes position in pixels
ax_pos = getpixelposition(gca);  % [left, bottom, width, height]
y_per_pixel = diff(xlim)/ax_pos(3);
% y_per_pixel = diff(ylim) / ax_pos(4);  % Y data units per vertical pixel

% Fontsize for the text (it should fit the image, we change the position of
% the scalebar accordingly)
FontSize = 12;

% extra space above and under the text in pixels
Gap = 5;

offset_x = L2/25; % pixels (data units) inward from right
offset_y = y_per_pixel*(FontSize+bar_thickness+2*Gap); % pixels (data units) upward from bottom

% --- Calculate start and end points ---
x_end = xlim_current(2) - offset_x;
x_start = x_end - scalebar_length;
y_pos = ylim_current(1) + offset_y; % close to bottom
% y_pos = ylim_current(2) - offset_y; % close to bottom

% --- Plot the scale bar ---
plot3([x_start, x_end], [y_pos, y_pos], [10 10], 'w-', 'LineWidth', bar_thickness)

% --- Add text centered under the bar ---
% text((x_start + x_end)/2, y_pos + 0.02*(ylim_current(2)-ylim_current(1)), num2str(scalebar_length), ...
% text((x_start + x_end)/2, y_pos - 0.02*(ylim_current(2)-ylim_current(1)), 10, num2str(scalebar_length), ...
text((x_start + x_end)/2, y_pos - y_per_pixel*(Gap/2+FontSize/2+bar_thickness), 10, num2str(scalebar_length), ...
    'Color', 'w', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', ...
    'FontSize', FontSize, ...
    'FontWeight', 'bold');%,'BackgroundColor', 'k', 'Margin', 1);

end

