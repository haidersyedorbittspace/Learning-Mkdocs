function [a, a_ecef] = accelMatlabSH(t, rv, p)
% accelMatlabSH  Total ECI acceleration.
%
%   Gravity: gravitysphericalharmonic with 'Custom' model
%            using coefficients loaded from EGM2008.gfc
%            IDENTICAL to Orekit's coefficient source
%   Frame:   getOrekitR_eci2ecef — exact IERS 2010

    r = rv(1:3);
    v = rv(4:6);

    %% 1. Frame -----------------------------------------------------------
    jd = p.jd0 + t/86400;
    [R, omega_vec] = getOrekitR_eci2ecef(jd, p.t0_orekit);

    %% 2. Gravity with SAME coefficients as Orekit (.gfc source) --------------
    r_ecef = R * r;
    r_row  = r_ecef';

    sha_file = fullfile(fileparts(mfilename('fullpath')), 'EGM2008_SHA.txt');
    [gx, gy, gz] = gravitysphericalharmonic( ...
        r_row, 'Custom', p.nmax, {sha_file, @astReadSHAFile}, 'None');

    a_ecef = [gx; gy; gz];
    a      = R' * a_ecef;

    if t == 0
        fprintf('[ACCEL] g_ecef=[%.10f, %.10f, %.10f]\n', gx, gy, gz);
        fprintf('[ACCEL] a_eci =[%.10f, %.10f, %.10f]\n', a(1), a(2), a(3));
    end

    %% 3. Drag -----------------------------------------------------------
    if p.use_drag
        v_rel = v - cross(omega_vec, r);
        vrn   = norm(v_rel);
        rho   = atmDensity(norm(r) - p.Re, p);
        a     = a - 0.5*p.Cd*p.area_drag_m2/p.mass_kg * rho * vrn * v_rel;
    end

    %% 4. Third body + SRP -----------------------------------------------
    if p.use_third_body || p.use_srp
        [r_sun, r_moon] = sunMoonECI(jd);
    end
    if p.use_third_body
        a = a + thirdBody(r, r_sun,  p.mu_sun);
        a = a + thirdBody(r, r_moon, p.mu_moon);
    end
    if p.use_srp
        a = a + srpAccel(r, r_sun, p);
    end
end

function rho = atmDensity(alt, ~)
    alt_km = max(alt/1000, 0);
    h0  = [0 25 30 40 50 60 70 80 90 100 110 120 130 140 150 180 200 ...
           250 300 350 400 450 500 600 700 800];
    rho0= [1.225 3.899e-2 1.774e-2 3.972e-3 1.057e-3 3.206e-4 8.770e-5 ...
           1.905e-5 3.396e-6 5.297e-7 9.661e-8 2.438e-8 8.484e-9 3.845e-9 ...
           2.070e-9 5.464e-10 2.789e-10 7.248e-11 2.418e-11 9.518e-12 ...
           3.725e-12 1.585e-12 6.967e-13 1.454e-13 3.614e-14 1.170e-14];
    H   = [7.249 6.349 6.682 7.554 8.382 7.714 6.549 5.799 5.382 5.877 ...
           7.263 9.473 12.636 16.149 22.523 29.740 37.105 45.546 53.628 ...
           53.298 58.515 60.828 63.822 71.835 88.667 124.64];
    idx = find(alt_km >= h0, 1, 'last');
    if isempty(idx), idx = 1; end
    idx = min(idx, numel(rho0));
    rho = rho0(idx) * exp(-(alt_km - h0(idx)) / H(idx));
end
function a = thirdBody(r, r_body, mu_body)
    d = r_body - r;
    a = mu_body * (d/norm(d)^3 - r_body/norm(r_body)^3);
end
function a = srpAccel(r, r_sun, p)
    if inShadow(r, r_sun, p.Re), a=[0;0;0]; return; end
    d=r-r_sun; dn=norm(d);
    a=(p.AU/dn)^2*p.P_srp*p.Cr*p.area_srp_m2/p.mass_kg*(d/dn);
end
function s = inShadow(r, r_sun, Re)
    sh=-r_sun/norm(r_sun); proj=dot(r,sh);
    if proj<0, s=false; return; end
    s=norm(r-proj*sh)<Re;
end
function [r_sun, r_moon] = sunMoonECI(jd)
    T=(jd-2451545.0)/36525; eps=deg2rad(23.43929111);
    M=deg2rad(mod(357.5256+35999.049*T,360));
    lon=deg2rad(282.94)+M+deg2rad((6892*sin(M)+72*sin(2*M))/3600);
    rS=149.619e9-2.499e9*cos(M)-0.021e9*cos(2*M);
    r_sun=rS*[cos(lon);sin(lon)*cos(eps);sin(lon)*sin(eps)];
    L0=deg2rad(mod(218.31617+481267.88088*T,360));
    lM=deg2rad(mod(134.96292+477198.86753*T,360));
    lS=deg2rad(mod(357.52543+35999.04944*T,360));
    F=deg2rad(mod(93.27283+483202.01873*T,360));
    D=deg2rad(mod(297.85027+445267.11135*T,360));
    dlon=(22640*sin(lM)-4586*sin(lM-2*D)+2370*sin(2*D)+769*sin(2*lM)-668*sin(lS)-412*sin(2*F)-212*sin(2*lM-2*D)-206*sin(lM+lS-2*D)+192*sin(lM+2*D)-165*sin(lS-2*D)+148*sin(lM-lS)-125*sin(D)-110*sin(lM+lS)-55*sin(2*F-2*D))/3600;
    lon_m=L0+deg2rad(dlon); lat_m=deg2rad((18520*sin(F+deg2rad(dlon))-526*sin(F-2*D))/3600);
    rM=385000e3-20905e3*cos(lM)-3699e3*cos(2*D-lM)-2956e3*cos(2*D)-570e3*cos(2*lM);
    r_ecl=rM*[cos(lat_m)*cos(lon_m);cos(lat_m)*sin(lon_m);sin(lat_m)];
    Rx=[1 0 0;0 cos(eps) -sin(eps);0 sin(eps) cos(eps)]; r_moon=Rx*r_ecl;
end