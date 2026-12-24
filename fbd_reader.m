function [H, info, photons] = fbd_reader(filename, varargin)
% fbd_reader Read FLIMbox FBD files (fluorescence lifetime imaging)
%
% Author: Adrián Gómez-Sánchez
% Date Created: 2026-12-24
% License: MIT (see also THIRD_PARTY_NOTICES.txt)
% Version: 1.0
%
% The decoding table and the decoding and frame-detection steps are adapted
% from the Python library fbdfile, Copyright (c) 2012-2026 Christoph Gohlke,
% BSD-3-Clause license. See THIRD_PARTY_NOTICES.txt.
%
% Detailed function description:
% An FBD file is a stream of 16-bit words written by an ISS/SimFCS FLIMbox.
% Each word holds a clock counter, a frame marker and the detection window
% of the photon in each channel (or none). The function decodes the words,
% finds the complete scanner frames and counts the photons per pixel, phase
% bin and channel.
%
% Supported files: 16-bit, 2 channels, 4 windows, second harmonic, with the
% settings stored in the file header. Any other variant raises an error.
%
% Args:
%    filename (char): Path of the .fbd file.
%
% Optional name-value pairs:
%    'LaserFactor' (scalar): Correction between scanner and FLIMbox clocks.
%                  Default []: refined from the measured frame durations,
%                  starting at the value in the header.
%    'Frames' (vector): Complete frames to add up, e.g. 1:5.
%                  Default []: all of them.
%
% Returns:
%    H (uint32): Photon counts [lines x columns x phase bins x channels].
%    info (struct): Settings read from the file and the ones used.
%    photons (struct): Decoded stream: bins [words x channels] (1 to 64,
%                  0 = no photon), times (FLIMbox clock units) and markers
%                  (index of the first word of each frame).
%
% Use example:
%    [H, info] = fbd_reader('cells_000$CC0Z.fbd');
%    imagesc(sum(H(:,:,:,1), 3)); axis image; colorbar
%
% Disclaimer:
% Authors and Lovelace's Square are not responsible for any issues,
% inaccuracies, or data loss arising from the use of this function.

    p = inputParser;
    p.FunctionName = 'fbd_reader';
    addRequired(p, 'filename', @(x) ischar(x) || (isstring(x) && isscalar(x)));
    addParameter(p, 'LaserFactor', [], @(x) isempty(x) || ...
        (isnumeric(x) && isscalar(x) && isfinite(x) && x > 0));
    addParameter(p, 'Frames', [], @(x) isempty(x) || ...
        (isnumeric(x) && isvector(x) && all(x >= 1) && all(x == floor(x))));
    parse(p, filename, varargin{:});
    laserFactor = p.Results.LaserFactor;
    selected = p.Results.Frames;

    [info, words] = readFile(char(filename));
    [bins, times, markers] = decodeWords(words);
    clear words

    if numel(markers) < 2
        error('fbd_reader:NoFrames', ...
              'The file has fewer than two frame markers: no complete frame.');
    end

    % --- Complete frames: duration close to that of a square image --------
    durations = diff(times(markers));
    unitsAtFactor1 = info.pixelDwellTime * 1e-6 * 128/127 * info.laserFrequency;
    factor = info.headerLaserFactor;
    if ~isempty(laserFactor), factor = laserFactor; end

    [valid, nLines] = findFrames(durations, info, unitsAtFactor1 * factor);
    if ~any(valid)
        error('fbd_reader:NoFrames', ...
              'No complete frame matches the scanner settings of the header.');
    end
    if isempty(laserFactor)
        % The median frame must last a whole number of scan lines
        nLines = max(nLines, info.frameSize);
        factor = median(durations(valid)) / ...
                 (nLines * info.lineLength * unitsAtFactor1);
        valid = findFrames(durations, info, unitsAtFactor1 * factor);
    end
    unitsPerSample = unitsAtFactor1 * factor;

    frames = find(valid);
    if isempty(selected), selected = 1:numel(frames); end
    if any(selected > numel(frames))
        error('fbd_reader:InvalidFrames', ...
              'Frames must be between 1 and %d.', numel(frames));
    end

    % --- Count photons per pixel, phase bin and channel -------------------
    n = info.frameSize;
    nBins = 64;
    nChannels = size(bins, 2);
    H = zeros([n, n, nBins, nChannels], 'uint32');
    for f = reshape(frames(selected), 1, [])
        idx = (markers(f):markers(f+1)-1)';
        sample = floor((times(idx) - times(idx(1))) / unitsPerSample);
        line = floor(sample / info.lineLength);
        column = sample - line * info.lineLength - info.lineStart;
        inside = line < n & column >= 0 & column < n;
        for c = 1:nChannels
            b = double(bins(idx, c));
            k = inside & b > 0;
            counts = accumarray( ...
                1 + line(k) + n * (column(k) + n * (b(k) - 1)), 1, [n*n*nBins, 1]);
            H(:,:,:,c) = H(:,:,:,c) + uint32(reshape(counts, n, n, nBins));
        end
    end

    info.laserFactor = factor;
    info.unitsPerSample = unitsPerSample;
    info.markers = numel(markers);
    info.completeFrames = numel(frames);
    info.framesUsed = selected;
    info.photonsDecoded = sum(bins > 0, 1);
    info.phase = 2*pi * ((1:nBins) - 0.5) / nBins;   % bin centres, radians
    if nargout > 2
        photons = struct('bins', bins, 'times', times, 'markers', markers);
    end
end


function [info, words] = readFile(filename)
% Read the settings and the data words (little-endian)
    fid = fopen(filename, 'r', 'ieee-le');
    if fid < 0
        error('fbd_reader:CannotOpen', 'Cannot open the file: %s', filename);
    end
    closeFile = onCleanup(@() fclose(fid));

    % Bytes 0-1023: FLIMbox firmware settings as text
    raw = fread(fid, 1024, '*uint8')';
    last = find(raw == 0, 1);
    if isempty(last), last = numel(raw) + 1; end
    firmware = char(raw(1:last-1));
    if isempty(strfind(firmware, 'Decoder')) %#ok<STREMP>
        error('fbd_reader:NoHeader', ...
              'The file has no FLIMbox settings in its header.');
    end
    parts = strsplit(firmware, '/');
    if ~all(ismember({'2ch', '4w', 'Decoder4w', 'SecondHarmonic1'}, parts))
        error('fbd_reader:Unsupported', ...
              ['Only 16-bit files with 2 channels, 4 windows and second ' ...
               'harmonic are supported. Settings of this file: %s'], firmware);
    end

    % Bytes 1024 onwards: scanner settings
    a = fread(fid, 12, 'int32');
    t = fread(fid, 2, 'double');
    fread(fid, 2, 'int32');
    laser = fread(fid, 2, 'double');
    if numel(a) < 12 || numel(t) < 2 || numel(laser) < 2 || a(1) ~= 0
        error('fbd_reader:InvalidHeader', 'Unknown or incomplete header.');
    end

    info = struct();
    info.file = filename;
    info.firmware = firmware;
    info.lineLength = a(4);           % samples per line, retrace included
    info.lineStart = max(a(6), 0);    % samples before the image starts
    info.lineTime = t(1);             % microseconds
    info.frameTime = t(2);            % microseconds
    info.laserFrequency = laser(1);   % Hz
    info.headerLaserFactor = laser(2);
    if ~(t(1) > 1 && t(2) >= t(1) && a(4) > 0 && laser(1) > 0)
        error('fbd_reader:InvalidHeader', ...
              'The header lacks valid line, frame or laser settings.');
    end
    if ~(laser(2) > 0), info.headerLaserFactor = 1; end

    n = round(t(2) / t(1));
    sizes = [64 128 256 320 512 640 800 1024];
    near = find(abs(sizes - n) < 3, 1);
    if ~isempty(near), n = sizes(near); end
    info.frameSize = n;
    if info.lineLength < info.lineStart + n
        error('fbd_reader:InvalidHeader', ...
              'The scan line is shorter than the image.');
    end
    if info.lineStart > 0
        info.pixelDwellTime = t(1) / info.lineLength;
    else
        info.pixelDwellTime = t(2) / (n * info.lineLength);
    end

    % Byte 65536 onwards: photon words
    fseek(fid, 0, 'eof');
    if ftell(fid) < 65536 + 4
        error('fbd_reader:NoData', 'The file has no photon data.');
    end
    fseek(fid, 65536, 'bof');
    words = fread(fid, Inf, '*uint16');
end


function [bins, times, markers] = decodeWords(words)
% Bits 1-10: clock; bits 1-8: phase; bit 11: marker; bits 12-16: windows
    clock = double(bitand(words, 1023));
    step = diff(clock);
    % The counter restarts every 1024 units; the same value twice in a row
    % means a whole turn
    step(step <= 0) = step(step <= 0) + 1024;
    times = [0; cumsum(step)];

    mark = bitand(words, 1024) > 0;
    markers = find(mark(2:end) & ~mark(1:end-1)) + 1;

    % Detection window for each 5-bit code; -1 = no photon
    table = [-1 -1; 0 -1; -1 0; 1 -1; -1 1; 2 -1; -1 2; 3 -1; ...
             -1 3; 0 0; -1 -1; -1 -1; 1 0; 0 3; -1 -1; 2 0; ...
              1 1; 0 2; 3 2; 2 1; 1 2; 0 1; 3 1; 2 2; ...
              1 3; -1 -1; 3 0; 2 3; -1 -1; -1 -1; 3 3; -1 -1];
    code = double(bitshift(words, -11)) + 1;
    phase = mod(clock, 256);
    bins = zeros(numel(words), 2, 'uint8');
    for c = 1:2
        window = table(code, c);
        b = floor((127 - mod(window * 64 + phase, 128)) / 2) + 1;
        b(window < 0) = 0;
        bins(:, c) = b;
    end
end


function [valid, nLines] = findFrames(durations, info, unitsPerSample)
% Frames whose number of lines is within 0.8-1.2 of a square image
    lines = durations / (info.lineLength * unitsPerSample);
    ratio = info.frameSize ./ lines;
    valid = ratio > 0.8 & ratio < 1.2;
    nLines = round(min(lines(valid)));
end
