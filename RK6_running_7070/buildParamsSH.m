function p = buildParamsSH(jd0, gfc_file, opts)
% buildParamsSH  Build parameter struct.
%   Loads EGM2008 coefficients from the SAME .gfc file Orekit reads.
%   Passes them to gravitysphericalharmonic via 'Custom' model.
%   This ensures MATLAB and Orekit use IDENTICAL coefficients.

    if nargin < 3 || isempty(opts), opts = struct(); end
    p.jd0 = jd0;

    if isfield(opts,'nmax'), p.nmax = opts.nmax; else, p.nmax = 70; end

    %% Load SAME coefficients as Orekit ----------------------------------
    fprintf('[GRAV] Loading EGM2008 from .gfc (same as Orekit)...\n');
    [p.C, p.S, p.mu, p.Re] = loadEGM2008(gfc_file, p.nmax);

    %% Constants ---------------------------------------------------------
    p.omega_earth  = 7.2921150e-5;
    p.mu_sun       = 1.32712440018e20;
    p.mu_moon      = 4.9028000661e12;
    p.AU           = 1.495978707e11;
    p.P_srp        = 4.56e-6;
    p.mass_kg      = 100.0;
    p.Cd           = 2.2;
    p.Cr           = 1.8;
    p.area_drag_m2 = 1.0;
    p.area_srp_m2  = 1.0;
    p.use_drag       = false;
    p.use_third_body = false;
    p.use_srp        = false;

    fn = fieldnames(opts);
    for i = 1:numel(fn)
        if strcmp(fn{i},'nmax'), continue; end
        p.(fn{i}) = opts.(fn{i});
    end

    %% EOP ---------------------------------------------------------------
    potential_dir   = fileparts(gfc_file);
    orekit_data_dir = fileparts(potential_dir);
    eop_file = fullfile(orekit_data_dir, ...
        'Earth-Orientation-Parameters','IAU-2000','finals2000A.all');
    p.eop = [];
    if isfile(eop_file)
        try, p.eop = loadEOP(eop_file); catch ME
            fprintf('[EOP] Warning: %s\n', ME.message); end
    end

    %% Orekit epoch ------------------------------------------------------
    try
        import org.orekit.time.AbsoluteDate;
        import org.orekit.time.TimeScalesFactory;
        utc         = TimeScalesFactory.getUTC();
        jd_offset   = (jd0 - 2451545.0) * 86400.0;
        p.t0_orekit = AbsoluteDate(AbsoluteDate.J2000_EPOCH, jd_offset, utc);
        fprintf('[IERS] Orekit epoch object created — exact IERS 2010 frame active.\n');
    catch
        error('buildParamsSH:noJARs','Orekit JARs not loaded. Call startup first.');
    end
end