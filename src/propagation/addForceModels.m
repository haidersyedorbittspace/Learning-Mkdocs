function [] = addForceModels(target, itrf, mu, opts)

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
    import org.orekit.models.earth.atmosphere.data.CssiSpaceWeatherData;
    import org.orekit.models.earth.atmosphere.JB2008;
    import org.orekit.models.earth.atmosphere.data.JB2008SpaceEnvironmentData;
    import org.orekit.bodies.CelestialBodyFactory;
    import org.orekit.bodies.OneAxisEllipsoid;
    import org.orekit.utils.Constants;
    import org.orekit.time.TimeScalesFactory;
    import org.orekit.utils.IERSConventions;


    %% Resolve IERS convention
    switch strtrim(opts.iers_convention)
        case '1996', convention = IERSConventions.IERS_1996;
        case '2003', convention = IERSConventions.IERS_2003;
        case '2010', convention = IERSConventions.IERS_2010;
        otherwise
            error('propagateOrbit:badConvention', ...
                'opts.iers_convention must be ''1996'', ''2003'', or ''2010''.');
    end

    %% ------------------------------------------------------------------ %%
    %% Force models

    % --- Gravity field: EGM2008 ------------------------------------------
    % Explicitly clear auto-detected readers and register only the ICGEM
    % reader pattern-matched to the EGM2008 file name. The EGM2008
    % coefficients file (e.g. "egm2008.gfc" or "EGM2008_to2190_TideFree.gz")
    % must be present in orekit-data-main/.
    GravityFieldFactory.clearPotentialCoefficientsReaders();
    GravityFieldFactory.addPotentialCoefficientsReader( ...
        ICGEMFormatReader('EGM2008*.gfc', true));
    gravity_provider = GravityFieldFactory.getNormalizedProvider( ...
        opts.gravity_degree, opts.gravity_order);
    target.addForceModel( ...
        HolmesFeatherstoneAttractionModel(itrf, gravity_provider));

    % --- Third-body: Sun & Moon ------------------------------------------
    if opts.use_third_body
        sun  = CelestialBodyFactory.getSun();
        moon = CelestialBodyFactory.getMoon();
        target.addForceModel(ThirdBodyAttraction(sun));
        target.addForceModel(ThirdBodyAttraction(moon));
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
        target.addForceModel(DragForce(atm_model, drag_cross));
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
        target.addForceModel( ...
            SolarRadiationPressure(sun_body, earth_srp, srp_cross));
    end

    % --- General relativity ----------------------------------------------
    if opts.use_relativity
        target.addForceModel(Relativity(mu));
    end

    % --- Solid Earth tides -----------------------------------------------
    % Deformation of the solid Earth by Sun and Moon; uses the same
    % normalized gravity provider so Love/Shida numbers are consistent.
    if opts.use_solid_tides
    sun_body  = CelestialBodyFactory.getSun();
    moon_body = CelestialBodyFactory.getMoon();
    bodies = javaArray('org.orekit.bodies.CelestialBody', 2);
    bodies(1) = sun_body;
    bodies(2) = moon_body;
    target.addForceModel( ...
        SolidTides(itrf, ...
                   Constants.WGS84_EARTH_EQUATORIAL_RADIUS, ...
                   mu, ...
                   gravity_provider.getTideSystem(), ...
                   convention, ...
                   TimeScalesFactory.getUT1(convention, false), ...
                   bodies));
    end


    % --- Ocean tides (FES2004) -------------------------------------------
    % Requires FES2004-format coefficients in orekit-data-main/.
    % Truncated at degree/order 50 to balance accuracy and cost.
    if opts.use_ocean_tides
        target.addForceModel( ...
            OceanTides(itrf, ...
                       Constants.WGS84_EARTH_EQUATORIAL_RADIUS, ...
                       mu, ...
                       min(opts.gravity_degree, 50), ...
                       min(opts.gravity_order,  50), ...
                       convention, ...
                       TimeScalesFactory.getUT1(convention, false)));
    end





end