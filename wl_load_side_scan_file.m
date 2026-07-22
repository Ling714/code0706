function sample = wl_load_side_scan_file(filePath, opts)
%WL_LOAD_SIDE_SCAN_FILE Load side-scan raw BIN data using jiebaoltk05 processing.
%
% File names are expected to be like 5m_10.3_1.bin:
%   <height>m_<fixed pitch angle>_<index>.bin

if nargin < 2 || isempty(opts)
    opts = wl_common_options();
end

if ~isfile(filePath)
    error('File does not exist: %s', filePath);
end

[folder, name, ext] = fileparts(filePath);
fileName = [name ext];

switch lower(ext)
    case '.mat'
        sample = wl_load_echo_mat(filePath, opts);
        return;
    case '.bin'
        [RD_mag, r_axis, v_axis, readDiag] = readJiebaoLtk05Bin(filePath);
    otherwise
        error('Unsupported file type %s. Please select .bin or .mat files.', ext);
end

height_m = readNumberFromName(fileName, '^([0-9]+(?:\.[0-9]+)?)m_');
el_deg = readNumberFromName(fileName, '^[0-9]+(?:\.[0-9]+)?m_([0-9]+(?:\.[0-9]+)?)_');
if ~isfinite(height_m) || ~isfinite(el_deg)
    error(['无法从文件名 %s 读取高度/俯仰角。新数据文件名应类似 ', ...
        '5m_10.3_1.bin 或 5.1m_10.3_2.bin。'], fileName);
end

[logPower, powerRange, validMask, powerDiag] = wl_extract_range_power(RD_mag, r_axis, v_axis, opts);

sample = struct();
sample.filePath = filePath;
sample.folder = folder;
sample.fileName = fileName;
sample.RD_mag = RD_mag;
sample.r_axis = r_axis;
sample.v_axis = v_axis;
sample.params = struct();
sample.height_m = height_m;
sample.el_deg = el_deg;
sample.sigmaThetaDeg = NaN;
sample.beamGeom = struct('radarX', NaN, 'radarY', NaN, 'targetX', NaN, 'targetY', NaN, ...
    'elOffsetDeg', el_deg, 'hasGeometry', false);
sample.range_m = r_axis;
sample.logPower = logPower;
sample.powerRange = powerRange;
sample.powerRangeRaw = powerDiag.powerRangeRaw;
sample.powerRangeDenoised = powerDiag.powerRangeDenoised;
sample.noiseFloor = powerDiag.noiseFloor;
sample.noiseInfo = powerDiag.noiseInfo;
sample.cfarInfo = powerDiag.cfarInfo;
sample.cfarRangeMask = powerDiag.cfarRangeMask;
sample.rangeDetectionCounts = powerDiag.rangeDetectionCounts;
sample.validMask = validMask;
sample.preprocessDiagnostics = powerDiag;
sample.loadDiagnostics = struct('reader', 'jiebaoltk05', ...
    'heightFromName', height_m, 'elFromName', el_deg, 'power', powerDiag, ...
    'rawRead', readDiag);
end

function [RD_mag, rangeAxis, velocityAxis, diagInfo] = readJiebaoLtk05Bin(filePath)
% Match the raw ADC + Range FFT + Doppler FFT processing in jiebaoltk05.m.

fid = fopen(filePath, 'rb');
if fid == -1
    error('无法打开文件: %s', filePath);
end
cleanupObj = onCleanup(@() fclose(fid));
data = fread(fid, Inf, 'uint16');
clear cleanupObj;

Ns = 256;
Np = 2048;
frameSize = 2 * Ns;

c = 3e8;
B = 210e6;
Tchirp = 366e-6;
Tperiod = 436e-6;
fs = 0.7e6;
lambda = c / 24e9;
dr = c * fs / (2 * Ns * (B / Tchirp));
dv = lambda / (2 * Np * Tperiod);

rangeAxis = (0:Ns/2-1) * dr;
velocityAxis = (-Np/2:Np/2-1)' * dv;
range_win = hann(Ns).';
doppler_win = hann(Np);

numChirps = floor(numel(data) / frameSize);
numFrames = floor(numChirps / Np);
if numFrames < 1
    error('文件 %s 数据不足：脉冲数 %d，不足一帧 %d 个 chirp。', filePath, numChirps, Np);
end

powerAccum = zeros(Np, Ns/2);
for frameIdx = 1:numFrames
    first = (frameIdx - 1) * Np * frameSize + 1;
    raw = reshape(double(data(first:first + Np * frameSize - 1)), frameSize, Np);
    adc = complex(raw(1:Ns, :), raw(Ns+1:end, :)).';

    IF1 = fft(adc .* range_win, [], 2);
    IF1 = IF1(:, 1:Ns/2);
    IF2_power = abs(fftshift(fft(IF1 .* doppler_win, [], 1), 1)).^2;
    IF2_power(Np/2:Np/2+2, :) = 10;
    powerAccum = powerAccum + IF2_power;
end

powerMean = powerAccum / numFrames;
RD_mag = sqrt(max(powerMean, 0));

diagInfo = struct('numSamples', numel(data), 'numChirps', numChirps, ...
    'numFrames', numFrames, 'Ns', Ns, 'Np', Np, 'dr', dr, 'dv', dv);
end

function value = readNumberFromName(fileName, pattern)
tok = regexp(fileName, pattern, 'tokens', 'once');
if isempty(tok)
    value = NaN;
else
    value = str2double(tok{1});
end
end
