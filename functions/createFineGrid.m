function out = createFineGrid(x_coarse,y_coarse)

% Create much finer grid using interpolation (one-time cost)
x_fine = linspace(min(x_coarse), max(x_coarse), 10000);  % 50k points
y_fine = interp1(x_coarse, y_coarse, x_fine, 'spline');  % or 'pchip'

% Create a gridded interpolant for fast interpolation during optimization
out = griddedInterpolant(x_fine, y_fine, 'linear');

end