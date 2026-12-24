% test_fbd_reader.m
%
% Write a small synthetic FBD file with known photons, read it with
% `fbd_reader` and check that every photon comes back in its place.
% No external data needed.
%
% Author:  Adrián Gómez-Sánchez
% Date Created: 2026-12-24
% License: MIT
% Version: v1.0

%% 1) Synthetic scan --------------------------------------------------------
rng(1);
n          = 64;          % image of 64 x 64 pixels
lineLength = 100;         % samples per line, retrace included
lineStart  = 2;           % samples before the image starts
nFrames    = 3;
dwell      = 25;          % microseconds per sample
frequency  = 40e6;        % Hz
trueFactor = 0.992;       % real ratio between scanner and FLIMbox clocks
fileFactor = 0.996;       % slightly wrong value stored in the header
units      = dwell*1e-6 * 128/127 * frequency * trueFactor;

% Three words per scanner sample, away from the sample edges
nSamples = nFrames * n * lineLength;
sample   = repelem((0:nSamples-1)', 3);
position = repmat([0.2; 0.5; 0.8], nSamples, 1) + 0.1*rand(3*nSamples, 1);
times    = round((sample + position) * units);
frameEdge = round((0:nFrames)' * n * lineLength * units);
isEdge   = [false(numel(times), 1); true(nFrames+1, 1)];
[times, order] = sort([1; times + 3100; frameEdge + 3100]);
isEdge   = [false; isEdge]; isEdge = isEdge(order);
% Before the first frame: gaps of exactly one turn of the 10-bit clock,
% where consecutive words repeat the same clock value
filler   = [1025; 2048; 3072];
[times, order] = sort([times; filler]);
isEdge   = [isEdge; false(3, 1)]; isEdge = isEdge(order);

% Codes: window 0-3 in channel 1, in channel 2, in both, or no photon
codes    = [1 3 5 7, 2 4 6 8, 9 16 23 30, 0];
window1  = [0 1 2 3, -1 -1 -1 -1, 0 1 2 3, -1];
window2  = [-1 -1 -1 -1, 0 1 2 3, 0 1 2 3, -1];
pick     = randi(numel(codes), numel(times), 1);
words    = uint16(mod(times, 1024) + 1024*isEdge + 2048*codes(pick)');

%% 2) Expected image, from the photons themselves ---------------------------
expected = zeros(n, n, 64, 2, 'uint32');
t0 = 3100;
for f = 1:nFrames
    first = find(isEdge & times == t0 + frameEdge(f));
    last  = find(isEdge & times == t0 + frameEdge(f+1)) - 1;
    for i = first:last
        s      = floor((times(i) - times(first)) / units);
        line   = floor(s / lineLength) + 1;
        column = mod(s, lineLength) - lineStart + 1;
        if line > n || column < 1 || column > n, continue; end
        w = [window1(pick(i)), window2(pick(i))];
        for c = 1:2
            if w(c) < 0, continue; end
            phase = mod(mod(times(i), 256) + 64*w(c), 128);
            bin   = floor((127 - phase) / 2) + 1;
            expected(line, column, bin, c) = expected(line, column, bin, c) + 1;
        end
    end
end

%% 3) Write the file and read it back ---------------------------------------
settings = '2ch/4w/Decoder4w/SecondHarmonic1/synthetic test';
file = [tempname '.fbd'];
cleanup = onCleanup(@() delete(file));
writeFbd(file, settings, lineLength, lineStart, dwell, n, frequency, fileFactor, words);

[H, info, photons] = fbd_reader(file);
assert(info.completeFrames == nFrames, 'Wrong number of frames');
assert(abs(info.laserFactor - trueFactor) < 1e-5, 'Wrong laser factor');
assert(isequal(photons.times, times - times(1)), 'Wrong photon times');
assert(isequal(H, expected), 'Wrong image');

% Frames read one by one must add up to the whole
parts = zeros(size(H), 'uint32');
for f = 1:nFrames, parts = parts + fbd_reader(file, 'Frames', f); end
assert(isequal(parts, H), 'Frames do not add up');

% The factor given by the user must be respected
[~, info] = fbd_reader(file, 'LaserFactor', trueFactor);
assert(info.laserFactor == trueFactor, 'LaserFactor ignored');

%% 4) Unsupported or damaged files must raise a clear error -----------------
other = strrep(settings, '4w', '8w');
writeFbd(file, other, lineLength, lineStart, dwell, n, frequency, fileFactor, words);
checkError(@() fbd_reader(file), 'fbd_reader:Unsupported');
writeFbd(file, '', lineLength, lineStart, dwell, n, frequency, fileFactor, words);
checkError(@() fbd_reader(file), 'fbd_reader:NoHeader');
writeFbd(file, settings, lineLength, lineStart, dwell, n, frequency, fileFactor, words(1:50));
checkError(@() fbd_reader(file), 'fbd_reader:NoFrames');
checkError(@() fbd_reader('missing_file.fbd'), 'fbd_reader:CannotOpen');

fprintf('Photons counted: %d and %d (channels 1 and 2)\n', ...
        sum(H(:,:,:,1), 'all'), sum(H(:,:,:,2), 'all'));
disp('All fbd_reader tests passed.');

%% Helpers ------------------------------------------------------------------
function writeFbd(file, settings, lineLength, lineStart, dwell, n, frequency, factor, words)
    fid = fopen(file, 'w', 'ieee-le');
    fwrite(fid, [settings, zeros(1, 1024 - numel(settings))], 'uint8');
    fwrite(fid, [0 0 0 lineLength 0 lineStart 0 0 0 0 0 0], 'int32');
    fwrite(fid, [lineLength, n*lineLength] * dwell, 'double');
    fwrite(fid, [0 0], 'int32');
    fwrite(fid, [frequency factor], 'double');
    fwrite(fid, zeros(1, 65536 - ftell(fid)), 'uint8');
    fwrite(fid, words, 'uint16');
    fclose(fid);
end

function checkError(action, identifier)
    try
        action();
    catch err
        assert(strcmp(err.identifier, identifier), 'Unexpected error: %s', err.message);
        return
    end
    error('Expected the error %s', identifier);
end
