function config = getSimulationConfig()
% Returns shared simulation configuration parameters
%
% This function centralizes parameters that are used across multiple scripts
% to ensure consistency and make editing easier. Change values here instead
% of editing multiple files.
%
% Usage:
%   config = getSimulationConfig();
%   cycle_period = config.cycle_period;

config = struct();

%% Timing parameters
config.cycle_period = 0.64; %0.8      % seconds (one gait cycle from empirical data)
config.time_step = 0.001;       % seconds (temporal precision)
config.t_end = 4.5;             % seconds (end of simulation time)

%% Optimizer settings
config.MaxFunctionEvaluations = 1000;
config.MaxIterations = 250;
config.FunctionTolerance = 1e-6;
config.StepTolerance = 1e-12;
config.OptimalityTolerance = 1e-8;
config.ConstraintTolerance = 1e-8;
config.FiniteDifferenceStepSize = 1e-2;
%% pCa bounds (same for all fiber types)
config.pCa_min = 4.5;           % Maximum activation (lowest pCa)
config.pCa_max = 9.0;           % Minimum activation (highest pCa)

%% File paths (using project path configuration)
paths = getProjectPaths();
config.paths = paths;  % Include full paths structure for flexibility

%% Activation curve info
config.ActCurveDate = 20260814;  % data/model/ActCurveSim1_20260814.mat (simulations/model_activationCurve.m)
config.ActCurveSimNo = 1;

end
