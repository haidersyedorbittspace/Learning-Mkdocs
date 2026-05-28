function [v_F107_SW, v_F107a_SW, v_Ap_SW] = getSpaceweatherdata(jd_k)

    %% Load Orekit Data
    setup_orekit()

    %% Imports
    import org.orekit.time.AbsoluteDate;
    import org.orekit.time.TimeScalesFactory;
    import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;

    %% Space weather loader
    sw_loader = CssiSpaceWeatherData( ...
        CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES);

    %% UTC
    utc = TimeScalesFactory.getUTC();

    %% JD -> AbsoluteDate
    offset_s = (jd_k - 2451545.0) * 86400.0;

    date_k = AbsoluteDate( ...
        AbsoluteDate.J2000_EPOCH, ...
        offset_s, ...
        utc);

    %% Space weather extraction
    v_F107_SW = sw_loader.getDailyFlux(date_k);

    v_F107a_SW = sw_loader.getMeanFlux(date_k);

    ap_arr = sw_loader.getAp(date_k);

    v_Ap_SW = ap_arr(1);

end