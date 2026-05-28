function [data, meta] = parseGNV1B(dataSubdir, filename)
%PARSEGNV1B  Parse a GRACE-FO GNV1B GPS-navigation Level-1B ASCII file.
%
%   [data, meta] = PARSEGNV1B(dataSubdir, filename) reads a GRACE-FO GNV1B
%   product file and returns its per-epoch trajectory states and header
%   metadata. GNV1B contains the reduced-dynamic precise orbit (position +
%   velocity) of one GRACE-FO satellite in the Earth-fixed (ITRF) frame,
%   sampled at 1 Hz.
%
%   The file is located as fullfile(projectRoot(), dataSubdir, filename).
%   The YAML header is skipped up to the '# End of YAML header' sentinel,
%   harvesting metadata along the way; the 16 space-delimited data columns
%   are then read in a single textscan pass.
%
%   This function performs NO time-scale conversion, frame transform, or
%   quality filtering — it returns the raw file values faithfully. Callers
%   are responsible for filtering on data.qual and for converting time and
%   frame when building measurements.
%
%   Inputs:
%     dataSubdir - Subfolder (relative to this function's location) holding
%                  the file, e.g. 'gracefo_data'.
%     filename   - GNV1B file name, e.g. 'GNV1B_2019-06-15_C_04.txt'.
%
%   Outputs:
%     data - struct of per-record arrays (N = number of epochs):
%              .t     [N x 1] GPS time, seconds past 2000-01-01 12:00:00
%              .satid [N x 1] char,   'C' or 'D'
%              .frame [N x 1] char,   'E' (Earth-fixed / ITRF)
%              .r     [N x 3] double, position [m], ITRF
%              .sig_r [N x 3] double, position 1-sigma [m]
%              .v     [N x 3] double, velocity [m/s], ITRF
%              .sig_v [N x 3] double, velocity 1-sigma [m/s]
%              .qual  [N x 1] string, 8-char quality flag ('00000000' = clean)
%     meta - struct of header fields:
%              .num_records, .epoch_time, .satid,
%              .coverage_start, .coverage_stop
%
%   Notes:
%     - Time is GPS-scale; convert with TimeScalesFactory.getGPS() at the
%       measurement-building stage, not here.
%     - Positions/velocities are ITRF; transform to the inertial estimation
%       frame (EME2000) with Transform.transformPVCoordinates so velocity
%       picks up the frame angular-velocity term.
%     - The quality flag is kept as a string to preserve leading zeros.
%
%   Example:
%     [data, meta] = parseGNV1B('gracefo_data', 'GNV1B_2019-06-15_C_04.txt');
%
%   See also TEXTSCAN, FOPEN.

    dataDir  = fullfile(projectRoot(), dataSubdir);
    filepath = fullfile(dataDir, filename);

    fid = fopen(filepath, 'r');
    if fid < 0
        error('GNV1B:open', 'Cannot open %s', filepath);
    end
    closer = onCleanup(@() fclose(fid));    % fires when function exits, even on error

    sentinel = '# End of YAML header';
    
    meta = struct('num_records',[], 'epoch_time',"", 'satid','', ...
            'coverage_start',"", 'coverage_stop',"");

    % advance line-by-line until we consume the sentinel line
    while true
        line = fgetl(fid);
        if ~ischar(line)
            error('GNV1B:noHeaderEnd', 'Sentinel not found');
        end

        if contains(line, sentinel)
            break;
        end

        % --- harvest metadata as we pass each header line ---
        if contains(line, 'num_records:')
            meta.num_records = sscanf(extractAfter(line, 'num_records:'), '%d');
        elseif contains(line, 'epoch_time:')
            meta.epoch_time = strtrim(extractAfter(line, 'epoch_time:'));
        elseif contains(line, 'time_coverage_start:')
            meta.coverage_start = strtrim(extractAfter(line, 'time_coverage_start:'));
        elseif contains(line, 'time_coverage_stop:')
            meta.coverage_stop = strtrim(extractAfter(line, 'time_coverage_stop:'));
        elseif contains(line, 'platform:')
            plat = strtrim(extractAfter(line, 'platform:'));   % "GRACE C"
            meta.satid = plat(end);                            % last char: 'C' or 'D'
        end
    end

    fmt = ['%f %c %c ' ...      % gps_time, GRACEFO_id, coord_ref
        '%f %f %f ' ...      % xpos ypos zpos
        '%f %f %f ' ...      % xpos_err ypos_err zpos_err
        '%f %f %f ' ...      % xvel yvel zvel
        '%f %f %f ' ...      % xvel_err yvel_err zvel_err
        '%s'];               % qualflg  <-- string, NOT %f

    C = textscan(fid, fmt, 'CollectOutput', false);

    % Map textscan columns into a struct-of-arrays (one row per epoch)
    data.t     = C{1};                         % N x 1, raw GPS seconds (keep raw!)
    data.satid = char(C{2});                   % N x 1 char
    data.frame = char(C{3});                   % expect all 'E'
    data.r     = [C{4},  C{5},  C{6}];         % N x 3  position  [m]
    data.sig_r = [C{7},  C{8},  C{9}];         % N x 3  pos sigma [m]
    data.v     = [C{10}, C{11}, C{12}];        % N x 3  velocity  [m/s]
    data.sig_v = [C{13}, C{14}, C{15}];        % N x 3  vel sigma [m/s]
    data.qual  = string(C{16});                % N x 1  flag string

    % --- integrity checks: cross-validate parsed data against header ---
    if ~all(data.frame == 'E')
        warning('parseGNV1B:frame', 'Not all records are Earth-fixed (ECF)');
    end
    if ~isempty(meta.num_records) && numel(data.t) ~= meta.num_records
        warning('parseGNV1B:count', 'Parsed %d records, header says %d', ...
                numel(data.t), meta.num_records);
    end
    if ~isempty(meta.satid) && ~all(data.satid == meta.satid)
        warning('parseGNV1B:satid', ...
                'Data rows disagree with header platform %s', meta.satid);
    end

end