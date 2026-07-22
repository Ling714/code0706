function opts = wl_common_options()
%WL_COMMON_OPTIONS Default options for water level calibration/estimation.
%
% The model uses the notation in 建模.tex. The scattering exponent B in
% the document is named scatterExp here to avoid confusion with params.B
% in the MAT files, which is the FMCW bandwidth.

opts = struct();

% Antenna/model settings
opts.sigmaThetaDeg = [];               % [] = read beam.el_bw_3db_deg and convert to Gaussian sigma
opts.useSimBeamGeometry = true;        % Match demo_river_sim beam pointing
opts.scatterExpBounds = [-8, 8];       % Search range for scattering exponent

% RD power extraction settings
opts.minAbsVelocity = 0.05;            % Exclude near-zero Doppler, m/s
opts.powerFloor = 1e-12;               % Prevent log(0) after optional noise subtraction
opts.rangeMinM = [];                   % Backward-compatible manual fit range lower bound
opts.rangeMaxM = [];                   % Backward-compatible manual fit range upper bound

% Noise floor / denoising settings
opts.noiseMode = 'far';                % none, local-lowest, or far
opts.noiseRange = [250, inf];          % Far-range window for noise-floor estimation, m
opts.noiseLowestFraction = 0.20;       % Fallback lowest-fraction noise estimator
opts.noiseLowestFractionFar = 0.30;    % Lowest fraction used inside far noise window
opts.noiseMinSamples = 20;
opts.noiseUseCfarExclusion = true;
opts.subtractNoiseBeforeLog = true;    % Fit log(max(P_range - noiseFloor, powerFloor))
opts.minPowerAboveNoiseRatio = 0.02;   % Valid gate threshold relative to noise floor

% Fit-range / CFAR settings
opts.fitRangeMode = 'auto';            % auto, waterline, manual, or cfar
opts.autoFitRangeScale = [0.6, 1.4];   % auto: scale around h/sin(theta0Ref)
opts.autoFitRangePaddingM = 3;          % waterline: h/sin(theta0Ref) +/- this padding
opts.minFitRange = [];
opts.maxFitRange = [];
opts.minValidRangeGates = 3;
opts.enableCfar = false;
opts.cfarUseRangeMask = true;
opts.cfarGuardCells = [1, 1];          % [doppler, range]
opts.cfarTrainCells = [3, 6];          % [doppler, range]
opts.cfarThresholdScale = 2.5;
opts.cfarMinDetectionsPerRange = 1;
opts.cfarCountSmoothBins = 3;
opts.cfarCountThresholdFraction = 0.05;
opts.cfarMinContiguousBins = 1;
opts.cfarFallbackToAutoRange = true;
opts.velocitySearchRange = [-4, 4];
opts.velocityBandRelThreshold = 0.25;
opts.velocityBandMinWidth = 0.25;
opts.velocitySmoothBins = 3;

% Data consistency checks
opts.elToleranceDeg = 0.05;
opts.heightConsistencyToleranceM = 0.05;

% Fitting/search settings
opts.logCModel = 'interp';             % interp, poly1, or poly2
opts.logCInterpMethod = 'pchip';
opts.logCPolyUseWeights = false;
opts.allowLogCExtrapolation = false;
opts.heightGridCount = 300;
opts.weightMode = 'uniform';           % uniform or power
opts.warnOnBoundary = true;
opts.boundaryToleranceH = [];
opts.boundaryToleranceScatterExp = [];
opts.enableObjectiveGridDiagnostics = true;
opts.objectiveHeightGridCount = 120;
opts.objectiveScatterGridCount = 80;
opts.objectiveGridMode = 'refit-logc'; % refit-logc or fixed-logc

% Plot/save behavior used by scripts
opts.plotDiagnostics = true;
opts.outputDir = pwd;
end
