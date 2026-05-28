function [t_history, state_history, accel_history] = propagateOrbit(jd0, state0_eci, dt_s, tspan_s, opts)
% propagateOrbit  High-fidelity numerical orbit propagator using Orekit.
%
%   [t_history, state_history] = propagateOrbit(jd0, state0_eci, dt_s, tspan_s)
%   [t_history, state_history] = propagateOrbit(jd0, state0_eci, dt_s, tspan_s, opts)
%
%   Inputs:
%     jd0          - Initial epoch as Julian Date (UTC)
%     state0_eci   - Initial Cartesian state in EME2000 [m; m; m; m/s; m/s; m/s]
%     dt_s         - Output step size [s]
%     tspan_s      - Total propagation duration [s] (negative = backwards)
%     opts         - (optional) struct to override force model settings:
%                      .gravity_degree  (default 180) Gravity field degree
%                      .gravity_order   (default 180) Gravity field order
%                      .use_drag        (default true) Atmospheric drag
%                      .use_jb2008      (default false) true = JB2008 drag (requires data up to
%                                         epoch; ~2026 limit), false = NRLMSISE-00 + CSSI
%                                         (same data source as MATLAB getSpaceweatherdata.m)
%                      .use_srp         (default true) Solar radiation pressure
%                      .use_third_body  (default true) Sun + Moon third body
%                      .use_relativity  (default true) General relativistic
%                      .use_solid_tides (default true) Solid Earth tides
%                      .use_ocean_tides (default true) Ocean tides (FES2004)
%                      .mass_kg         (default 100)  Spacecraft mass [kg]
%                      .Cd              (default 2.2)  Drag coefficient
%                      .Cr              (default 1.8)  SRP reflectivity
%                      .area_drag_m2    (default 1.0)  Drag cross-section [m^2]
%                      .area_srp_m2     (default 1.0)  SRP cross-section [m^2]
%                      .iers_convention (default '2010')
%                      .integrator      (default 'DOP853')
%                        options: 'DOP853', 'DORMAND_PRINCE_54'
%                      .min_step_s      (default 0.001)
%                      .max_step_s      (default 300)
%                      .position_tol_m  (default 1e-3)  Adaptive step tolerance
%
%   Outputs:
%     t_history     - [N x 1] elapsed seconds from jd0
%     state_history - [N x 6] Cartesian states in EME2000 [m, m/s]

    %% Setup
    setup_orekit();

    %% Defaults
    if nargin < 5 || isempty(opts), opts = struct(); end
    opts = applyDefaults(opts);

    %% Imports — time
    import org.orekit.time.AbsoluteDate;
    import org.orekit.time.TimeScalesFactory;
    import org.orekit.utils.IERSConventions;

    %% Imports — frames
    import org.orekit.frames.FramesFactory;

    %% Imports — orbit / state
    import org.orekit.orbits.CartesianOrbit;
    import org.orekit.utils.PVCoordinates;
    import org.hipparchus.geometry.euclidean.threed.Vector3D;

    %% Imports — spacecraft
    import org.orekit.propagation.SpacecraftState;
    import org.orekit.propagation.numerical.NumericalPropagator;

    %% Imports — integrators
    import org.hipparchus.ode.nonstiff.DormandPrince853Integrator;
    import org.hipparchus.ode.nonstiff.DormandPrince54Integrator;

    %% Imports — force models
    import org.orekit.forces.gravity.HolmesFeatherstoneAttractionModel;
    import org.orekit.forces.gravity.potential.GravityFieldFactory;
    import org.orekit.forces.gravity.potential.ICGEMFormatReader;
    import org.orekit.forces.gravity.ThirdBodyAttraction;
    import org.orekit.forces.drag.DragForce;
    import org.orekit.forces.drag.IsotropicDrag;
    import org.orekit.forces.radiation.SolarRadiationPressure;
    import org.orekit.forces.radiation.IsotropicRadiationSingleCoefficient;
    import org.orekit.forces.gravity.Relativity;
    import org.orekit.forces.gravity.SolidTides;
    import org.orekit.forces.gravity.OceanTides;
    import org.orekit.models.earth.atmosphere.NRLMSISE00;
    import org.orekit.models.earth.atmosphere.data.MarshallSolarActivityFutureEstimation;
    import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;
    import org.orekit.models.earth.atmosphere.JB2008;
    import org.orekit.models.earth.atmosphere.data.JB2008SpaceEnvironmentData;
    import org.orekit.bodies.CelestialBodyFactory;
    import org.orekit.bodies.OneAxisEllipsoid;
    import org.orekit.utils.Constants;

    %% Imports — step handler
    import org.orekit.propagation.sampling.OrekitFixedStepHandler;

    %% ------------------------------------------------------------------ %%
    %% Resolve IERS convention
    switch strtrim(opts.iers_convention)
        case '1996', convention = IERSConventions.IERS_1996;
        case '2003', convention = IERSConventions.IERS_2003;
        case '2010', convention = IERSConventions.IERS_2010;
        otherwise
            error('propagateOrbit:badConvention', ...
                'opts.iers_convention must be ''1996'', ''2003'', or ''2010''.');
    end

    %% Reference frame (EME2000 inertial)
    utc    = TimeScalesFactory.getUTC();
    eme2000 = FramesFactory.getEME2000();
    itrf    = FramesFactory.getITRF(convention, false);

    %% Initial epoch
    jd_offset = (jd0 - 2451545.0) * 86400.0;
    t0 = AbsoluteDate(AbsoluteDate.J2000_EPOCH, jd_offset, utc);

    %% Initial state
    r0 = Vector3D(state0_eci(1), state0_eci(2), state0_eci(3));
    v0 = Vector3D(state0_eci(4), state0_eci(5), state0_eci(6));
    pv0    = PVCoordinates(r0, v0);
    mu     = Constants.WGS84_EARTH_MU;
    orbit0 = CartesianOrbit(pv0, eme2000, t0, mu);
    sc0    = SpacecraftState(orbit0, opts.mass_kg);

    %% ------------------------------------------------------------------ %%
    %% Integrator
    min_s = opts.min_step_s;
    max_s = opts.max_step_s;
    tol   = opts.position_tol_m;
    vec_atol = ones(1, 7);
    vec_atol(1:3) = tol;          % position tolerance [m]
    vec_atol(4:6) = tol * 1e-3;  % velocity tolerance [m/s]
    vec_atol(7)   = 1.0;          % mass tolerance [kg] (7th state component)
    vec_rtol = vec_atol * 1e-6;  % relative tolerance

    switch upper(opts.integrator)
        case 'DOP853'
            integrator = DormandPrince853Integrator( ...
                min_s, max_s, vec_atol, vec_rtol);
        case 'DORMAND_PRINCE_54'
            integrator = DormandPrince54Integrator( ...
                min_s, max_s, vec_atol, vec_rtol);
        otherwise
            error('propagateOrbit:badIntegrator', ...
                'opts.integrator must be DOP853 or DORMAND_PRINCE_54.');
    end

    propagator = NumericalPropagator(integrator);
    propagator.setInitialState(sc0);
    propagator.setOrbitType(org.orekit.orbits.OrbitType.CARTESIAN);

    %% ------------------------------------------------------------------ %%
    %% Force models

    % --- Gravity field: EGM2008 ------------------------------------------
    % Explicitly clear auto-detected readers and register only the ICGEM
    % reader pattern-matched to the EGM2008 file name. The EGM2008
    % coefficients file (e.g. "egm2008.gfc" or "EGM2008_to2190_TideFree.gz")
    % must be present in orekit-data-main/.
    GravityFieldFactory.clearPotentialCoefficientsReaders();
    GravityFieldFactory.addPotentialCoefficientsReader( ...
        ICGEMFormatReader('EGM2008*.gfc', false));
    gravity_provider = GravityFieldFactory.getNormalizedProvider( ...
        opts.gravity_degree, opts.gravity_order);
    propagator.addForceModel( ...
        HolmesFeatherstoneAttractionModel(itrf, gravity_provider));

    % --- Third-body: Sun & Moon ------------------------------------------
    if opts.use_third_body
        sun  = CelestialBodyFactory.getSun();
        moon = CelestialBodyFactory.getMoon();
        propagator.addForceModel(ThirdBodyAttraction(sun));
        propagator.addForceModel(ThirdBodyAttraction(moon));
    end

    % --- Atmospheric drag ------------------------------------------------
    if opts.use_drag
        earth_shape = OneAxisEllipsoid( ...
            Constants.WGS84_EARTH_EQUATORIAL_RADIUS, ...
            Constants.WGS84_EARTH_FLATTENING, ...
            itrf);
        sun_body   = CelestialBodyFactory.getSun();
        drag_cross = IsotropicDrag(opts.area_drag_m2, opts.Cd);
        if opts.use_jb2008
            % JB2008: high-accuracy empirical model; data range limited to
            % ~2026 — only valid for historical or near-future epochs.
            sw_jb     = JB2008SpaceEnvironmentData( ...
                JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_SOLFSMY, ...
                JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_DTC);
            atm_model = JB2008(sw_jb, sun_body, earth_shape);
        else
            % NRLMSISE-00 + CssiSpaceWeatherData: uses the same historical
            % daily SW data file as the MATLAB-side getSpaceweatherdata.m so
            % F10.7 and Ap inputs are identical on both ends.
            cssi      = CssiSpaceWeatherData( ...
                CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES);
            atm_model = NRLMSISE00(cssi, sun_body, earth_shape);
        end
        propagator.addForceModel(DragForce(atm_model, drag_cross));
    end

    % --- Solar radiation pressure ----------------------------------------
    if opts.use_srp
        sun_body   = CelestialBodyFactory.getSun();
        earth_srp  = OneAxisEllipsoid( ...
            Constants.WGS84_EARTH_EQUATORIAL_RADIUS, ...
            Constants.WGS84_EARTH_FLATTENING, ...
            itrf);
        srp_cross  = IsotropicRadiationSingleCoefficient( ...
            opts.area_srp_m2, opts.Cr);
        propagator.addForceModel( ...
            SolarRadiationPressure(sun_body, earth_srp, srp_cross));
    end

    % --- General relativity ----------------------------------------------
    if opts.use_relativity
        propagator.addForceModel(Relativity(mu));
    end

    % --- Solid Earth tides -----------------------------------------------
    % Deformation of the solid Earth by Sun and Moon; uses the same
    % normalized gravity provider so Love/Shida numbers are consistent.
    if opts.use_solid_tides
        sun_body  = CelestialBodyFactory.getSun();
        moon_body = CelestialBodyFactory.getMoon();
        propagator.addForceModel( ...
            SolidTides(itrf, gravity_provider, convention, ...
                       sun_body, moon_body));
    end

    % --- Ocean tides (FES2004) -------------------------------------------
    % Requires FES2004-format coefficients in orekit-data-main/.
    % Truncated at degree/order 50 to balance accuracy and cost.
    if opts.use_ocean_tides
        propagator.addForceModel( ...
            OceanTides(itrf, ...
                       Constants.WGS84_EARTH_EQUATORIAL_RADIUS, ...
                       mu, ...
                       min(opts.gravity_degree, 50), ...
                       min(opts.gravity_order,  50), ...
                       convention, ...
                       TimeScalesFactory.getUT1(convention, false)));
    end

    %% ------------------------------------------------------------------ %%
    %% Register ephemeris generator before propagation (Orekit 13.x API)
    ephem_gen = propagator.getEphemerisGenerator();

    %% ------------------------------------------------------------------ %%
    %% Propagate
    t_end = t0.shiftedBy(tspan_s);
    propagator.propagate(t_end);

    %% Extract ephemeris at uniform steps
    ephem = ephem_gen.getGeneratedEphemeris();
    n_pts = floor(abs(tspan_s) / abs(dt_s)) + 1;
    t_history     = zeros(n_pts, 1);
    state_history = zeros(n_pts, 6);
    accel_history = zeros(n_pts, 3);

    for k = 1:n_pts
        elapsed = (k - 1) * dt_s;
        t_k     = t0.shiftedBy(elapsed);
        sc_k    = ephem.propagate(t_k);
        pv_k    = sc_k.getPVCoordinates(eme2000);
        r_k     = pv_k.getPosition();
        v_k     = pv_k.getVelocity();
        a_k     = pv_k.getAcceleration();
        t_history(k)      = elapsed;
        state_history(k,:) = [ ...
            r_k.getX(), r_k.getY(), r_k.getZ(), ...
            v_k.getX(), v_k.getY(), v_k.getZ()];
        accel_history(k,:) = [ ...
            a_k.getX(), a_k.getY(), a_k.getZ()];
    end

end

%% ------------------------------------------------------------------ %%
function opts = applyDefaults(opts)
    if ~isfield(opts, 'gravity_degree'),  opts.gravity_degree  = 180;     end
    if ~isfield(opts, 'gravity_order'),   opts.gravity_order   = 180;     end
    if ~isfield(opts, 'use_drag'),        opts.use_drag        = true;    end
    if ~isfield(opts, 'use_jb2008'),     opts.use_jb2008      = false;   end
    if ~isfield(opts, 'use_srp'),         opts.use_srp         = true;    end
    if ~isfield(opts, 'use_third_body'),  opts.use_third_body  = true;    end
    if ~isfield(opts, 'use_relativity'),  opts.use_relativity  = true;    end
    if ~isfield(opts, 'use_solid_tides'), opts.use_solid_tides = true;    end
    if ~isfield(opts, 'use_ocean_tides'), opts.use_ocean_tides = true;    end
    if ~isfield(opts, 'mass_kg'),         opts.mass_kg         = 100.0;   end
    if ~isfield(opts, 'Cd'),              opts.Cd              = 2.2;     end
    if ~isfield(opts, 'Cr'),              opts.Cr              = 1.8;     end
    if ~isfield(opts, 'area_drag_m2'),    opts.area_drag_m2    = 1.0;     end
    if ~isfield(opts, 'area_srp_m2'),     opts.area_srp_m2     = 1.0;     end
    if ~isfield(opts, 'iers_convention'), opts.iers_convention = '1996';  end
    if ~isfield(opts, 'integrator'),      opts.integrator      = 'DOP853'; end
    if ~isfield(opts, 'min_step_s'),      opts.min_step_s      = 1.0;     end
    if ~isfield(opts, 'max_step_s'),      opts.max_step_s      = 20.0;    end
    if ~isfield(opts, 'position_tol_m'), opts.position_tol_m  = 1e-3;    end
end
