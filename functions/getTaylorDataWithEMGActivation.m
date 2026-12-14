function [Taylor, testDataMTU] = getTaylorDataWithEMGActivation(t, pCatoAct)
% Load Taylor data and generate extrafusal muscle properties using:
% - Angle data for MTU length trajectory
% - EMG data for activation (normalized to 0.35-0.65 range)
%
% This function is similar to getTaylorData but uses empirical angle
% and EMG data to drive the extrafusal muscle model instead of
% sinusoidal inputs.

% Get paths from project configuration
paths = getProjectPaths();
fp = fullfile(paths.empirical, 'TaylorTAActivePassive');

% Specify the file names
angleTAFn = fullfile(fp, 'Taylor_TA_angle.csv');

% Set scale factor based on angle file
if contains(angleTAFn, 'Taylor_TA_angle2.csv')
    cycle_duration = 0.8;
else
    cycle_duration = 0.64;
end

emgTAFn = fullfile(fp, 'Taylor_TA_EMG.csv');
gStatTAFn = fullfile(fp, 'Taylor_TA_gstat.csv');
gDynTAFn = fullfile(fp, 'Taylor_TA_gdyn.csv');
passiveIaTAFn = fullfile(fp, 'Taylor_TA_IaPassive.csv');
activeTAIaFn = fullfile(fp, 'Taylor_TA_IaActive.csv');

% Read the data into matrices
Taylor.angleTA = readmatrix(angleTAFn);
Taylor.emgTA = readmatrix(emgTAFn);
Taylor.gStatTA = readmatrix(gStatTAFn);
Taylor.gDynTA = readmatrix(gDynTAFn);
Taylor.passiveIaTA = readmatrix(passiveIaTAFn);
Taylor.activeIaTA = readmatrix(activeTAIaFn);

% Sort active Ia data
[sorted_t, sort_idx] = sort(Taylor.activeIaTA(:,1));
sorted_Ia = Taylor.activeIaTA(sort_idx, 2);
[unique_t, unique_idx] = unique(sorted_t, 'stable');
sorted_Ia_unique = sorted_Ia(unique_idx);
sorted_t_unique = unique_t;
Taylor.activeIaTAsorted = [sorted_t_unique, sorted_Ia_unique];

% Create fine grid of the taylor data for fast lookup during optimization
% This allows quick estimation of RMSE for the cost function without
% interpolating within the optimization loop each time
x_coarse = sorted_t_unique;  % existing time values
y_coarse = sorted_Ia_unique;  % existing Ia firing values

% Create much finer grid using smoothing spline (one-time cost)
% Smoothing parameter: 0 = linear fit, 1 = interpolating spline
% Values like 0.95-0.99 balance smoothness with data fidelity
x_fine = linspace(min(x_coarse), max(x_coarse), 10000);  % 10k points
pp = csaps(x_coarse, y_coarse, 0.99);  % smoothing spline
y_fine = fnval(pp, x_fine);

% Apply low-pass filter
[b, a] = butter(4, 1.5/600, 'low');
y_fine_filtered = filtfilt(b, a, y_fine);

% Create a gridded interpolant for fast interpolation during optimization
Taylor.activeIaTA_fineGridded = griddedInterpolant(x_fine, y_fine_filtered, 'linear');

%% Process gamma static data the same way as Ia firing
% Sort and remove duplicates
[sorted_gstat_t, sort_gstat_idx] = sort(Taylor.gStatTA(:,1));
sorted_gstat = Taylor.gStatTA(sort_gstat_idx, 2);

% Remove NaNs first
valid_gstat = ~isnan(sorted_gstat);
sorted_gstat_t_valid = sorted_gstat_t(valid_gstat);
sorted_gstat_valid = sorted_gstat(valid_gstat);

[unique_gstat_t, unique_gstat_idx] = unique(sorted_gstat_t_valid, 'stable');
sorted_gstat_unique = sorted_gstat_valid(unique_gstat_idx);
Taylor.gStatTAsorted = [unique_gstat_t, sorted_gstat_unique];

% Create fine grid of the gamma static data for fast lookup
x_coarse_gstat = unique_gstat_t;
y_coarse_gstat = sorted_gstat_unique;

% Create much finer grid using smoothing spline (same as Ia firing)
x_fine_gstat = linspace(min(x_coarse_gstat), max(x_coarse_gstat), 10000);
pp_gstat = csaps(x_coarse_gstat, y_coarse_gstat, 0.99);  % smoothing spline
y_fine_gstat = fnval(pp_gstat, x_fine_gstat);

% Apply low-pass filter (same parameters as Ia firing)
[b_gstat, a_gstat] = butter(4, 1.5/600, 'low');
y_fine_gstat_filtered = filtfilt(b_gstat, a_gstat, y_fine_gstat);

% Create a gridded interpolant for fast interpolation
Taylor.gStatTA_fineGridded = griddedInterpolant(x_fine_gstat, y_fine_gstat_filtered, 'linear');

% Get extrafusal muscle-tendon properties using angle data for length
% and EMG data for activation
[testDataMTU.sineStart, testDataMTU.MTUfreq, testDataMTU.act_freq, ...
 testDataMTU.hsE, testDataMTU.mtData, testDataMTU.sarcE] = ...
    getExtrafusalFromAngleAndEMG(t, pCatoAct, Taylor.angleTA, Taylor.emgTA, cycle_duration);

end
