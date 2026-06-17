function eop = loadEOP(eop_path)
% loadEOP  Read IERS EOP from a finals2000A.all file.
%
%   eop = loadEOP(eop_path)
%
%   eop_path : full path to the EOP file, e.g.:
%     .../Earth-Orientation-Parameters/IAU-2000/finals2000A.all
%
%   Returns struct with fields:
%     eop.mjd    [Nx1]  Modified Julian Date
%     eop.ut1utc [Nx1]  UT1-UTC [seconds]
%     eop.xp     [Nx1]  polar motion x [arcsec]
%     eop.yp     [Nx1]  polar motion y [arcsec]
%
%   IERS finals2000A fixed-width format (1-based column positions):
%     cols  8-12  : MJD (integer)
%     cols 19-27  : xp  [arcsec]
%     cols 38-46  : yp  [arcsec]
%     cols 59-68  : UT1-UTC [seconds]

    if ~isfile(eop_path)
        error('loadEOP:notfound', 'EOP file not found:\n  %s', eop_path);
    end

    fprintf('[EOP] Reading: %s\n', eop_path);
    fid = fopen(eop_path, 'r');

    mjd_list = zeros(30000,1);
    ut1_list = zeros(30000,1);
    xp_list  = zeros(30000,1);
    yp_list  = zeros(30000,1);
    count    = 0;

    while ~feof(fid)
        line = fgetl(fid);
        if ~ischar(line) || numel(line) < 68, continue; end

        mjd_val = str2double(strtrim(line(8:12)));
        if isnan(mjd_val) || mjd_val <= 0, continue; end

        xp_val  = str2double(strtrim(line(19:27)));
        yp_val  = str2double(strtrim(line(38:46)));
        ut1_val = str2double(strtrim(line(59:68)));

        if isnan(ut1_val) || isnan(xp_val) || isnan(yp_val), continue; end

        count = count + 1;
        mjd_list(count) = mjd_val;
        xp_list(count)  = xp_val;
        yp_list(count)  = yp_val;
        ut1_list(count) = ut1_val;
    end
    fclose(fid);

    if count == 0
        error('loadEOP:empty', 'No valid records parsed from:\n  %s', eop_path);
    end

    eop.mjd    = mjd_list(1:count);
    eop.ut1utc = ut1_list(1:count);
    eop.xp     = xp_list(1:count);
    eop.yp     = yp_list(1:count);

    fprintf('[EOP] Loaded %d records,  MJD %.1f to %.1f\n', ...
        count, min(eop.mjd), max(eop.mjd));
end