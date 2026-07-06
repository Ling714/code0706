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
opts.powerFloor = 1e-12;               % Prevent log(0)
opts.rangeMinM = [];
opts.rangeMaxM = [];

% Data consistency checks
opts.elToleranceDeg = 0.05;
opts.heightConsistencyToleranceM = 0.05;

% Fitting/search settings
opts.logCInterpMethod = 'pchip';
opts.allowLogCExtrapolation = false;
opts.heightGridCount = 300;
opts.weightMode = 'uniform';           % uniform or power

% Plot/save behavior used by scripts
opts.plotDiagnostics = true;
opts.outputDir = pwd;
end
