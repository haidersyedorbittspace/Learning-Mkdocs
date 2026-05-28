function SWData = getJB2008data(jd_start, n_days)
% GETJB2008DATA  Build JB2008 space weather tables from Orekit data files.
%
%   SWData = getJB2008data(jd_start, n_days)
%
%   Queries Orekit's bundled JB2008 space environment data (SOLFSMY + DTC)
%   and returns the SOLdata and DTCdata matrices in the format expected by
%   jb2008.m.
%
%   Inputs:
%     jd_start  - Start Julian Date (build tables from jd_start-5 to
%                 jd_start+n_days to cover all look-back offsets)
%     n_days    - Number of simulation days
%
%   Output:
%     SWData.SOL  - [11 x N] matrix, one column per day:
%                     row 1: year
%                     row 2: day-of-year
%                     row 3: Julian Date (integer)
%                     row 4: F10
%                     row 5: F10B  (81-day average)
%                     row 6: S10
%                     row 7: S10B
%                     row 8: XM10
%                     row 9: XM10B
%                     row 10: Y10
%                     row 11: Y10B
%     SWData.DTC  - [26 x M] matrix, one column per day:
%                     row 1: year
%                     row 2: day-of-year
%                     rows 3-26: hourly DSTDTC values (hours 0-23)

    setup_orekit();

    import org.orekit.time.AbsoluteDate;
    import org.orekit.time.TimeScalesFactory;
    import org.orekit.models.earth.atmosphere.data.JB2008SpaceEnvironmentData;

    utc = TimeScalesFactory.getUTC();

    sw = JB2008SpaceEnvironmentData( ...
        JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_SOLFSMY, ...
        JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_DTC);

    % Build 5 days before start to cover jb2008.m look-back offsets
    % (XM10 uses idx-1, Y10 uses idx-4 — so pad by 5 days)
    jd_first = floor(jd_start) - 5;
    n_total  = n_days + 10;   % pad both ends

    SOLdata = zeros(11, n_total);
    DTCdata = zeros(26, n_total);

    for k = 1 : n_total
        jd_k      = jd_first + (k - 1);
        offset_s  = (jd_k - 2451545.0) * 86400.0;
        date_k    = AbsoluteDate(AbsoluteDate.J2000_EPOCH, offset_s, utc);

        % Calendar info for this day — use MATLAB datetime from JD (avoids
        % Orekit getComponents/getMonth Java chain which breaks in some versions)
        date_noon  = date_k.shiftedBy(43200.0);
        dt_noon    = datetime(jd_k + 0.5, 'convertfrom', 'juliandate');
        yr  = dt_noon.Year;
        mo  = dt_noon.Month;
        dy  = dt_noon.Day;
        doy = day(dt_noon, 'dayofyear');

        % SOL indices — all queried at noon to match daily-average convention
        try
            f10   = sw.getF10Solar(date_noon);
            f10b  = sw.getF10BAverage(date_noon);
            s10   = sw.getS10Solar(date_noon);
            s10b  = sw.getS10BAverage(date_noon);
            xm10  = sw.getXM10Solar(date_noon);
            xm10b = sw.getXM10BAverage(date_noon);
            y10   = sw.getY10Solar(date_noon);
            y10b  = sw.getY10BAverage(date_noon);
        catch ME
            warning('getJB2008data: missing SOL data at JD=%.1f (%s)', jd_k, ME.message);
            if k > 1
                % Forward-fill from previous day
                SOLdata(:, k) = SOLdata(:, k-1);
                SOLdata(1, k) = yr;
                SOLdata(2, k) = doy;
                SOLdata(3, k) = jd_k;
            end
            f10 = []; % skip DTC too — handled below
        end

        if ~isempty(f10)
            SOLdata(1,  k) = yr;
            SOLdata(2,  k) = doy;
            SOLdata(3,  k) = jd_k;
            SOLdata(4,  k) = f10;
            SOLdata(5,  k) = f10b;
            SOLdata(6,  k) = s10;
            SOLdata(7,  k) = s10b;
            SOLdata(8,  k) = xm10;
            SOLdata(9,  k) = xm10b;
            SOLdata(10, k) = y10;
            SOLdata(11, k) = y10b;
        end

        % DTC — hourly values for this day
        DTCdata(1, k) = yr;
        DTCdata(2, k) = doy;
        for hr = 0 : 23
            date_hr = date_k.shiftedBy(hr * 3600.0);
            try
                dtc = sw.getDtc(date_hr);
            catch
                dtc = 0;
            end
            DTCdata(hr + 3, k) = dtc;
        end
    end

    SWData.SOL = SOLdata;
    SWData.DTC = DTCdata;

    fprintf('JB2008 SW tables built: %d days (JD %.1f to %.1f)\n', ...
        n_total, jd_first, jd_first + n_total - 1);
end
