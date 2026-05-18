function eop = getEOPparameters(jd_k, iers_convention)
% getEOPparameters  Return Earth Orientation Parameters at a given epoch.
%
%   eop = getEOPparameters(jd_k, iers_convention)
%
%   Inputs:
%     jd_k             - Julian Date (TT) of the desired epoch
%     iers_convention  - IERS convention string: '1996', '2003', or '2010'
%
%   Output:
%     eop  - struct with fields:
%              .x_pole   [rad]   Pole offset x (CIP x)
%              .y_pole   [rad]   Pole offset y (CIP y)
%              .dut1     [s]     UT1 - UTC
%              .lod      [s]     Length-of-day excess
%              .dx_nutation [rad]  Nutation correction dX (2003/2010 only)
%              .dy_nutation [rad]  Nutation correction dY (2003/2010 only)
%              .ddpsi    [rad]   Nutation correction ddPsi (1996 only)
%              .ddeps    [rad]   Nutation correction ddEps (1996 only)
%              .date_utc        AbsoluteDate object (UTC)

    %% Setup
    setup_orekit();

    %% Imports
    import org.orekit.time.AbsoluteDate;
    import org.orekit.time.TimeScalesFactory;
    import org.orekit.time.TimeScale;
    import org.orekit.frames.FramesFactory;
    import org.orekit.utils.IERSConventions;

    %% Resolve IERS convention
    switch strtrim(iers_convention)
        case '1996'
            convention = IERSConventions.IERS_1996;
        case '2003'
            convention = IERSConventions.IERS_2003;
        case '2010'
            convention = IERSConventions.IERS_2010;
        otherwise
            error('getEOPparameters:badConvention', ...
                'iers_convention must be ''1996'', ''2003'', or ''2010''. Got: %s', ...
                iers_convention);
    end

    %% Time scales
    utc = TimeScalesFactory.getUTC();
    tt  = TimeScalesFactory.getTT();

    %% JD (TT) -> AbsoluteDate
    offset_s = (jd_k - 2451545.0) * 86400.0;
    date_tt  = AbsoluteDate(AbsoluteDate.J2000_EPOCH, offset_s, tt);
    date_utc = AbsoluteDate(AbsoluteDate.J2000_EPOCH, offset_s, utc);

    %% Retrieve the EOP history for the chosen convention
    % simpleEOP = false -> full corrections (SP, tidal) are applied
    eop_history = FramesFactory.getEOPHistory(convention, false);

    %% Query individual EOP parameters
    eop.date_utc  = date_utc;
    eop.x_pole    = eop_history.getPoleCorrection(date_tt).getXp();   % rad
    eop.y_pole    = eop_history.getPoleCorrection(date_tt).getYp();   % rad
    eop.dut1      = eop_history.getUT1MinusUTC(date_utc);             % s
    eop.lod       = eop_history.getLOD(date_utc);                     % s

    %% Nutation corrections (convention-dependent)
    if strcmp(strtrim(iers_convention), '1996')
        nc = eop_history.getNutationCorrection(date_tt);
        eop.ddpsi        = nc.getDdPsi();   % rad
        eop.ddeps        = nc.getDdEps();   % rad
        eop.dx_nutation  = NaN;
        eop.dy_nutation  = NaN;
    else
        nc = eop_history.getNutationCorrection(date_tt);
        eop.dx_nutation  = nc.getDX();      % rad
        eop.dy_nutation  = nc.getDY();      % rad
        eop.ddpsi        = NaN;
        eop.ddeps        = NaN;
    end

end
