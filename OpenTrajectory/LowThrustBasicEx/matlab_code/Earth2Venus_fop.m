clear; clc; close all;

% 每次选择一个结果文件：取消注释对应行，并注释另外两行。
% data = readmatrix('../output/Earth2Venus_fop_tran.txt');
% data = readmatrix('../output/Earth2Venus_fop_tran_best.txt');
data = readmatrix('../output/Earth2Venus_fop_rend.txt');

font_name = 'Times New Roman';
font_size = 12;
line_width = 1.6;
figure_color = 'w';

index_list = [];
thrust = data(:, 24);
if thrust(1) > 0.5
    thrust_flag1 = true;
    index_list = [index_list; 1, 1];
else
    thrust_flag1 = false;
    index_list = [index_list; 0, 1];
end

for i = 1:length(thrust)
    if thrust(i) > 0.5
        thrust_flag2 = true;
    else
        thrust_flag2 = false;
    end

    if thrust_flag2 ~= thrust_flag1
        if thrust_flag2
            index_list = [index_list; 1, i];
        else
            index_list = [index_list; 0, i];
        end
        thrust_flag1 = thrust_flag2;
    end
end
index_list = [index_list; thrust_flag1, length(thrust)];

%% Trajectory
figure('Name', 'Trajectory', 'Color', figure_color, ...
    'Units', 'centimeters', 'Position', [3, 2, 22, 16]);
hold on;
h_coast = plot(nan, nan, 'b:', 'LineWidth', line_width);
h_thrust = plot(nan, nan, 'r-', 'LineWidth', line_width);
for i = 1:length(index_list) - 1
    plot_list = index_list(i, 2):index_list(i + 1, 2);
    if index_list(i, 1) == 1
        plot(data(plot_list, 16), data(plot_list, 17), ...
            'r-', 'LineWidth', line_width, 'HandleVisibility', 'off');
    else
        plot(data(plot_list, 16), data(plot_list, 17), ...
            'b:', 'LineWidth', line_width, 'HandleVisibility', 'off');
    end
end

h_start = plot(data(1, 16), data(1, 17), 'o', ...
    'MarkerSize', 8, 'MarkerFaceColor', [0.10, 0.60, 0.25], ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.0);
h_end = plot(data(end, 16), data(end, 17), 's', ...
    'MarkerSize', 8, 'MarkerFaceColor', [0.65, 0.20, 0.75], ...
    'MarkerEdgeColor', 'k', 'LineWidth', 1.0);

grid on;
box on;
xlabel('$x\ \mathrm{(normalized)}$', 'Interpreter', 'latex', ...
    'FontName', font_name, 'FontSize', font_size + 1);
ylabel('$y\ \mathrm{(normalized)}$', 'Interpreter', 'latex', ...
    'FontName', font_name, 'FontSize', font_size + 1);
title('Earth-to-Venus trajectory', ...
    'FontName', font_name, 'FontSize', font_size + 2);
legend([h_coast, h_thrust, h_start, h_end], ...
    {'Coast arc', 'Thrust arc', 'Start', 'End'}, ...
    'Location', 'best', 'FontName', font_name);
set(gca, 'FontName', font_name, 'FontSize', font_size, ...
    'LineWidth', 1.0, 'GridAlpha', 0.18, ...
    'TickLabelInterpreter', 'latex');
axis equal;

%% Hamiltonian
figure('Name', 'Hamiltonian', 'Color', figure_color, ...
    'Units', 'centimeters', 'Position', [4, 3, 22, 14]);
plot(data(:, 1), data(:, 22), 'Color', [0.00, 0.35, 0.70], ...
    'LineWidth', line_width);
grid on;
box on;
xlabel('$t\ \mathrm{(normalized)}$', 'Interpreter', 'latex', ...
    'FontName', font_name, 'FontSize', font_size + 1);
ylabel('$H$', 'Interpreter', 'latex', ...
    'FontName', font_name, 'FontSize', font_size + 1);
title('Hamiltonian history', ...
    'FontName', font_name, 'FontSize', font_size + 2);
set(gca, 'FontName', font_name, 'FontSize', font_size, ...
    'LineWidth', 1.0, 'GridAlpha', 0.18, ...
    'TickLabelInterpreter', 'latex');
xlim([data(1, 1), data(end, 1)]);

%% Switching function
figure('Name', 'Switching Function', 'Color', figure_color, ...
    'Units', 'centimeters', 'Position', [5, 4, 22, 14]);
plot(data(:, 1), zeros(size(data(:, 1))), 'k--', 'LineWidth', 1.0);
hold on;
plot(data(:, 1), data(:, 23), 'Color', [0.80, 0.20, 0.15], ...
    'LineWidth', line_width);
grid on;
box on;
xlabel('$t\ \mathrm{(normalized)}$', 'Interpreter', 'latex', ...
    'FontName', font_name, 'FontSize', font_size + 1);
ylabel('$\rho$', 'Interpreter', 'latex', ...
    'FontName', font_name, 'FontSize', font_size + 1);
title('Switching-function history', ...
    'FontName', font_name, 'FontSize', font_size + 2);
legend({'Zero line', 'Switching function'}, ...
    'Location', 'best', 'FontName', font_name);
set(gca, 'FontName', font_name, 'FontSize', font_size, ...
    'LineWidth', 1.0, 'GridAlpha', 0.18, ...
    'TickLabelInterpreter', 'latex');
xlim([data(1, 1), data(end, 1)]);

%% Throttle
figure('Name', 'Throttle', 'Color', figure_color, ...
    'Units', 'centimeters', 'Position', [6, 5, 22, 14]);
stairs(data(:, 1), data(:, 24), 'Color', [0.10, 0.55, 0.25], ...
    'LineWidth', line_width);
grid on;
box on;
xlabel('$t\ \mathrm{(normalized)}$', 'Interpreter', 'latex', ...
    'FontName', font_name, 'FontSize', font_size + 1);
ylabel('$u$', 'Interpreter', 'latex', ...
    'FontName', font_name, 'FontSize', font_size + 1);
title('Throttle history', ...
    'FontName', font_name, 'FontSize', font_size + 2);
set(gca, 'FontName', font_name, 'FontSize', font_size, ...
    'LineWidth', 1.0, 'GridAlpha', 0.18, ...
    'TickLabelInterpreter', 'latex');
xlim([data(1, 1), data(end, 1)]);
ylim([-0.05, 1.05]);

%% State variables
figure('Name', 'State Variables', 'Color', figure_color, ...
    'Units', 'centimeters', 'Position', [2, 1, 25, 21]);
state_layout = tiledlayout(4, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
state_labels = {'$p$', '$f$', '$g$', '$h$', '$k$', '$L$', '$m$'};
for i = 1:7
    nexttile;
    plot(data(:, 1), data(:, i + 1), ...
        'Color', [0.00, 0.35, 0.70], 'LineWidth', line_width);
    grid on;
    box on;
    ylabel(state_labels{i}, 'Interpreter', 'latex', ...
        'FontName', font_name, 'FontSize', font_size);
    set(gca, 'FontName', font_name, 'FontSize', font_size - 1, ...
        'LineWidth', 0.9, 'GridAlpha', 0.18, ...
        'TickLabelInterpreter', 'latex');
    xlim([data(1, 1), data(end, 1)]);
end
xlabel(state_layout, '$t\ \mathrm{(normalized)}$', ...
    'Interpreter', 'latex', 'FontName', font_name, ...
    'FontSize', font_size + 1);
title(state_layout, 'State-variable histories', ...
    'FontName', font_name, 'FontSize', font_size + 2);

%% Costate variables
figure('Name', 'Costate Variables', 'Color', figure_color, ...
    'Units', 'centimeters', 'Position', [3, 1, 25, 21]);
costate_layout = tiledlayout(4, 2, ...
    'TileSpacing', 'compact', 'Padding', 'compact');
costate_labels = {'$\lambda_p$', '$\lambda_f$', '$\lambda_g$', ...
    '$\lambda_h$', '$\lambda_k$', '$\lambda_L$', '$\lambda_m$'};
for i = 1:7
    nexttile;
    plot(data(:, 1), data(:, i + 8), ...
        'Color', [0.75, 0.20, 0.15], 'LineWidth', line_width);
    grid on;
    box on;
    ylabel(costate_labels{i}, 'Interpreter', 'latex', ...
        'FontName', font_name, 'FontSize', font_size);
    set(gca, 'FontName', font_name, 'FontSize', font_size - 1, ...
        'LineWidth', 0.9, 'GridAlpha', 0.18, ...
        'TickLabelInterpreter', 'latex');
    xlim([data(1, 1), data(end, 1)]);
end
xlabel(costate_layout, '$t\ \mathrm{(normalized)}$', ...
    'Interpreter', 'latex', 'FontName', font_name, ...
    'FontSize', font_size + 1);
title(costate_layout, 'Costate-variable histories', ...
    'FontName', font_name, 'FontSize', font_size + 2);
