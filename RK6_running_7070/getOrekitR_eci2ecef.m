function [R, omega_vec] = getOrekitR_eci2ecef(jd_utc, t0_orekit)
% getOrekitR_eci2ecef  Exact ECI->ECEF rotation via Orekit getTransformTo.
%
%   This is the ONLY eci2ecef function needed. It calls the exact same
%   Java method that Orekit's HolmesFeatherstoneAttractionModel uses
%   internally — so MATLAB and Orekit evaluate gravity in identical frames.
%
%   Chain (matches propagateOrbit.m with opts.iers_convention='2010'):
%     EME2000
%       -> GCRF   (frame bias ~20 mas, fixed)
%       -> CIRF   (IAU 2006 precession + IAU 2000A nutation, 678 terms)
%       -> TIRF   (ERA from UT1, read from IAU-2000/finals2000A.all)
%       -> ITRF   (polar motion xp,yp from IAU-2000/finals2000A.all)
%
%   Convention: IERSConventions.IERS_2010
%   EOP source:  orekit-data-main/Earth-Orientation-Parameters/IAU-2000/finals2000A.all
%   (Orekit reads this automatically once registered via setup_orekit)
%
%   Inputs:
%     jd_utc    - Julian Date UTC
%     t0_orekit - AbsoluteDate for epoch jd0 (created in buildParamsSH)
%
%   Outputs:
%     R         - [3x3] rotation matrix:  r_ecef = R * r_eci
%     omega_vec - [3x1] Earth angular velocity in ECI [rad/s]

    import org.orekit.frames.FramesFactory;
    import org.orekit.utils.IERSConventions;
    import org.orekit.time.AbsoluteDate;
    import org.orekit.time.TimeScalesFactory;
    import org.hipparchus.geometry.euclidean.threed.Vector3D;

    %% Build AbsoluteDate for current propagation time
    utc       = TimeScalesFactory.getUTC();
    jd_offset = (jd_utc - 2451545.0) * 86400.0;
    date      = AbsoluteDate(2025,1,1,0,0,0, utc);
    disp(char(date.toString(utc)));
    %% Frames — MUST match propagateOrbit.m:
    %   eme2000 = FramesFactory.getEME2000()
    %   itrf    = FramesFactory.getITRF(IERSConventions.IERS_2010, false)
    %   (false = non-simple tidal corrections — same as propagateOrbit)
    eme2000 = FramesFactory.getEME2000();
    itrf    = FramesFactory.getITRF(IERSConventions.IERS_2010, false);

    %% Get the transform: EME2000 -> ITRF
    %  This is THE SAME CALL Orekit makes internally for every force evaluation.
    %  It applies the full IERS 2010 chain using the EOP data Orekit loaded
    %  from orekit-data-main/Earth-Orientation-Parameters/IAU-2000/finals2000A.all
    transform = eme2000.getTransformTo(itrf, date);

    %% Extract 3x3 rotation matrix
    rot = transform.getRotation();
    ex  = rot.applyTo(Vector3D.PLUS_I);
    ey  = rot.applyTo(Vector3D.PLUS_J);
    ez  = rot.applyTo(Vector3D.PLUS_K);

    R = [ ex.getX(),  ex.getY(),  ex.getZ(); ...
          ey.getX(),  ey.getY(),  ey.getZ(); ...
          ez.getX(),  ez.getY(),  ez.getZ() ];

    %% Earth angular velocity in ECI
    %  getRotationRate() returns omega in ITRF frame
    omega_java = transform.getRotationRate();
    omega_itrf = [omega_java.getX(); omega_java.getY(); omega_java.getZ()];
    omega_vec  = R' * omega_itrf;    % ITRF -> ECI
end