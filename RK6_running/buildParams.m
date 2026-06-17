function p = buildParams(jd0, opts)
% buildParams  Assemble physical constants + force-model flags.
%
%   p = buildParams(jd0, opts)
%
%   jd0  - epoch Julian Date (used by Sun/Moon ephemerides)
%   opts - optional struct of overrides (any field below)

    if nargin < 2 || isempty(opts), opts = struct(); end

    %% --- Epoch ---
    p.jd0 = jd0;

    %% --- Earth constants (WGS84 / EGM) ---
    p.mu          = 3.986004418e14;     % [m^3/s^2]
    p.Re          = 6378136.3;          % equatorial radius [m]
    p.omega_earth = 7.2921150e-5;       % Earth rotation rate [rad/s]

    %% --- Zonal harmonics J2..J6 (EGM2008, index = degree) ---
    p.J    = zeros(1,6);
    p.J(2) =  1.08262668355e-3;
    p.J(3) = -2.53265648533e-6;
    p.J(4) = -1.61962159137e-6;
    p.J(5) = -2.27296082869e-7;
    p.J(6) =  5.40681239107e-7;

    %% --- Third-body gravitational parameters ---
    p.mu_sun  = 1.32712440018e20;       % [m^3/s^2]
    p.mu_moon = 4.9028000661e12;        % [m^3/s^2]

    %% --- Solar radiation pressure ---
    p.AU    = 1.495978707e11;           % [m]
    p.P_srp = 4.56e-6;                  % solar pressure at 1 AU [N/m^2]

    %% --- Spacecraft ---
    p.mass_kg      = 100.0;
    p.Cd           = 2.2;
    p.Cr           = 1.8;
    p.area_drag_m2 = 1.0;
    p.area_srp_m2  = 1.0;

    %% --- Force-model toggles ---
    p.use_zonal       = true;   % J2..J6
    p.use_drag        = true;
    p.use_third_body  = true;
    p.use_srp         = true;

    %% --- Apply user overrides ---
    fn = fieldnames(opts);
    for i = 1:numel(fn)
        p.(fn{i}) = opts.(fn{i});
    end
end
