%% runOrbitPropagator.m
%  Pipeline: Orekit → Force Model plug-in → Propagate → DOP853 → r, v, a
% -------------------------------------------------------------------------
clear; clc;

%% ── 0.  Bootstrap ────────────────────────────────────────────────────────
startup;
addpath('C:\Users\Orbitt16\Desktop\matlab-orekit\RK6_running_7070');

%% ── 1.  Initial Conditions ───────────────────────────────────────────────
jd0        = juliandate(datetime(2025, 1, 1, 0, 0, 0));
r0         = [6578136.0; 0.0; 0.0];    % [m]   200 km circular LEO
v0         = [0.0; 7784.26; 0.0];      % [m/s]
state0_eci = [r0; v0];

import org.orekit.time.AbsoluteDate;
import org.orekit.time.TimeScalesFactory;
utc = TimeScalesFactory.getUTC();
jd_offset = (jd0 - 2451545.0) * 86400.0;
t0_orekit = AbsoluteDate(AbsoluteDate.J2000_EPOCH, jd_offset, utc);


%% ── 2.  Propagation Settings ─────────────────────────────────────────────
dt_s    = 20.0;
tspan_s = 43200.0;

%% ── 3.  Force Model Options ──────────────────────────────────────────────
opts = struct();
opts.gravity_degree  = 70;
opts.gravity_order   = 70;
opts.use_drag        = false;
opts.use_jb2008      = false;
opts.use_srp         = false;
opts.use_third_body  = false;
opts.use_relativity  = false;
opts.use_solid_tides = false;   
opts.use_ocean_tides = false;
opts.mass_kg         = 100.0;
opts.Cd              = 2.2;
opts.Cr              = 1.8;
opts.area_drag_m2    = 1.0;
opts.area_srp_m2     = 1.0;
opts.iers_convention = '2010';

%% ── 4.  Integrator Settings ──────────────────────────────────────────────
% DOP853 settings (adaptive)
opts.min_step_s     = 1e-6;
opts.max_step_s     = 300.0;
opts.position_tol_m = 1e-3;

% Luther RK6 settings (fixed step)
opts.step_s         = 20.0;

%% ── 5.  Propagate: DOP853 (reference) ───────────────────────────────────
opts.integrator = 'DOP853';
fprintf('\n[PROP] DOP853 propagation (%.0f s, dt = %.0f s)...\n', tspan_s, dt_s);
tic;
[t_dop, state_dop, accel_dop, accel_dop_ecef] = ...
    propagateOrbit(jd0, state0_eci, dt_s, tspan_s, opts);
fprintf('[PROP] DOP853 done in %.2f s  →  %d state vectors\n\n', toc, size(state_dop,1));

%% ── 5b. Propagate: RK6 Luther (test) ────────────────────────────────────
opts.integrator = 'Luther';
fprintf('\n[PROP] RK6 Luther propagation (h = %.0f s)...\n', opts.step_s);
tic;
[t_rk6, state_rk6, accel_rk6, accel_rk6_ecef] = ...
    propagateOrbit(jd0, state0_eci, dt_s, tspan_s, opts);
fprintf('[PROP] RK6 Luther done in %.2f s  →  %d state vectors\n\n', toc, size(state_rk6,1));

%% ── 5c. Integrator Error ─────────────────────────────────────────────────
r_dop = state_dop(:,1:3);   v_dop = state_dop(:,4:6);
r_rk6 = state_rk6(:,1:3);   v_rk6 = state_rk6(:,4:6);
a_dop = accel_dop;           a_rk6 = accel_rk6;

dr     = r_rk6 - r_dop;
dv     = v_rk6 - v_dop;
dr_mag = vecnorm(dr,2,2);
dv_mag = vecnorm(dv,2,2);

fprintf('--- Integrator Error: RK6 Luther vs DOP853 ---\n');
fprintf('  |dr| at t=12h: %.6f m\n',  dr_mag(end));
fprintf('  |dr| max:      %.6f m\n',  max(dr_mag));
fprintf('  |dv| at t=12h: %.8f m/s\n', dv_mag(end));
fprintf('  |dv| max:      %.8f m/s\n', max(dv_mag));

%% ── 5d. Integrator Error Plots ───────────────────────────────────────────
t_min_int = t_dop/60;

figure('Name','Integrator Error: RK6 Luther vs DOP853','NumberTitle','off','Color','w');
subplot(2,1,1);
semilogy(t_min_int, dr_mag,'k','LineWidth',1.5); grid on;
xlabel('Time [min]'); ylabel('|Δr| [m]');
title('Position Error: RK6 Luther vs DOP853 | Same Orekit HF force model | EGM2008 70×70');
yline(dr_mag(end),'r--','LineWidth',1.2,'Label',sprintf('t=12h: %.4f m',dr_mag(end)));
yline(max(dr_mag),'b--','LineWidth',1.2,'Label',sprintf('max: %.4f m',max(dr_mag)));

subplot(2,1,2);
semilogy(t_min_int, dv_mag,'b','LineWidth',1.5); grid on;
xlabel('Time [min]'); ylabel('|Δv| [m/s]');
title('Velocity Error: RK6 Luther vs DOP853');
yline(dv_mag(end),'r--','LineWidth',1.2,'Label',sprintf('t=12h: %.6f m/s',dv_mag(end)));

sgtitle(sprintf('Integrator Error | EGM2008 70×70 | IERS 2010 | h_{RK6} = %.0f s | tspan = %.0f s', ...
    opts.step_s, tspan_s));


%% ── 5e. RK6 Luther Trajectory Plots ─────────────────────────────────────
r_rk6_plot = state_rk6(:,1:3);
v_rk6_plot = state_rk6(:,4:6);
a_rk6_plot = accel_rk6;
r_mag_rk6  = vecnorm(r_rk6_plot,2,2);
alt_km_rk6 = (r_mag_rk6 - 6378136.0)/1e3;
a_mag_rk6  = vecnorm(a_rk6_plot,2,2);
t_min_rk6  = t_rk6/60;

figure('Name','RK6 Luther — r and v','NumberTitle','off','Color','w');
subplot(2,2,1);
plot(t_min_rk6,r_rk6_plot(:,1)/1e3,'r', ...
     t_min_rk6,r_rk6_plot(:,2)/1e3,'g', ...
     t_min_rk6,r_rk6_plot(:,3)/1e3,'b','LineWidth',1.2);
xlabel('Time [min]'); ylabel('Position [km]');
title('EME2000 Position  r'); legend('r_x','r_y','r_z'); grid on;

subplot(2,2,2);
plot(t_min_rk6,v_rk6_plot(:,1)/1e3,'r', ...
     t_min_rk6,v_rk6_plot(:,2)/1e3,'g', ...
     t_min_rk6,v_rk6_plot(:,3)/1e3,'b','LineWidth',1.2);
xlabel('Time [min]'); ylabel('Velocity [km/s]');
title('EME2000 Velocity  v'); legend('v_x','v_y','v_z'); grid on;

subplot(2,2,3);
plot(t_min_rk6,alt_km_rk6,'k','LineWidth',1.2);
xlabel('Time [min]'); ylabel('Altitude [km]'); title('Altitude vs Time'); grid on;

subplot(2,2,4);
plot3(r_rk6_plot(:,1)/1e3,r_rk6_plot(:,2)/1e3,r_rk6_plot(:,3)/1e3,'b','LineWidth',1.5); hold on;
plot3(r_rk6_plot(1,1)/1e3,  r_rk6_plot(1,2)/1e3,  r_rk6_plot(1,3)/1e3,  'go','MarkerSize',8,'LineWidth',2);
plot3(r_rk6_plot(end,1)/1e3,r_rk6_plot(end,2)/1e3,r_rk6_plot(end,3)/1e3,'rs','MarkerSize',8,'LineWidth',2);
xlabel('X [km]'); ylabel('Y [km]'); zlabel('Z [km]');
title('3-D Orbit (EME2000)'); legend('Trajectory','Start','End','Location','best');
axis equal; grid on; view(30,20);
sgtitle(sprintf('Orekit RK6 Luther  |  h = %.0f s  |  t_{span} = %.0f s', opts.step_s, tspan_s));

figure('Name','RK6 Luther — Acceleration','NumberTitle','off','Color','w');
subplot(3,1,1);
plot(t_min_rk6,a_rk6_plot(:,1),'r','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('a_x [m/s²]');
title('Acceleration — X component (EME2000)');
subplot(3,1,2);
plot(t_min_rk6,a_rk6_plot(:,2),'g','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('a_y [m/s²]');
title('Acceleration — Y component (EME2000)');
subplot(3,1,3);
plot(t_min_rk6,a_rk6_plot(:,3),'b','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('a_z [m/s²]');
title('Acceleration — Z component (EME2000)');
sgtitle('EME2000 Acceleration Components  (RK6 Luther)');

figure('Name','RK6 Luther — |a|','NumberTitle','off','Color','w');
subplot(2,1,1);
plot(t_min_rk6,a_mag_rk6,'k','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('|a| [m/s²]');
title('Total Acceleration Magnitude  |a|');
subplot(2,1,2);
yyaxis left;  plot(t_min_rk6,alt_km_rk6,'b','LineWidth',1.2); ylabel('Altitude [km]');
yyaxis right; plot(t_min_rk6,a_mag_rk6,'r','LineWidth',1.2);  ylabel('|a| [m/s²]');
xlabel('Time [min]');
title('Altitude vs Acceleration Magnitude');
legend('Altitude','|a|','Location','best'); grid on;
sgtitle('RK6 Luther  |  EGM2008 70×70  |  IERS 2010');

%% ── 6.  Extract r, v, a  (DOP853 reference) ─────────────────────────────
t_history     = t_dop;
state_history = state_dop;
accel_history = accel_dop;
accel_history_ecef = accel_dop_ecef;

r_eci = state_history(:, 1:3);   % [m]
v_eci = state_history(:, 4:6);   % [m/s]
a_eci = accel_history;           % [m/s²]

n_steps    = size(state_history, 1);
a_ecef_mat = zeros(n_steps, 3);
for k = 1:n_steps
    jd_k            = jd0 + t_history(k)/86400;
    [R, ~]          = getOrekitR_eci2ecef(jd_k, t0_orekit);
    a_ecef_mat(k,:) = (R * a_eci(k,:)')';
end

a_itrf = accel_history_ecef;       % [m/s²] in ITRF (includes Coriolis + centrifugal)
%% ── Convert ECI -> ECEF for all timesteps ────────────────────────────────
n_steps = size(state_history, 1);
r_ecef  = zeros(n_steps, 3);
v_ecef  = zeros(n_steps, 3);
a_ecef  = zeros(n_steps, 3);

for k = 1:n_steps
    jd_k = jd0 + t_history(k)/86400;
    [R, ~] = getOrekitR_eci2ecef(jd_k, t0_orekit);
    r_ecef(k,:) = (R * r_eci(k,:)')';
    v_ecef(k,:) = (R * v_eci(k,:)')';
    a_ecef(k,:) = (R * a_eci(k,:)')';
end

fprintf('r_ecef at t=0: [%.4f, %.4f, %.4f] m\n', r_ecef(1,1), r_ecef(1,2), r_ecef(1,3));
fprintf('v_ecef at t=0: [%.6f, %.6f, %.6f] m/s\n', v_ecef(1,1), v_ecef(1,2), v_ecef(1,3));
fprintf('a_ecef at t=0: [%.10f, %.10f, %.10f] m/s^2\n', a_ecef(1,1), a_ecef(1,2), a_ecef(1,3));

[R, ~] = getOrekitR_eci2ecef(jd_k, t0_orekit);
a_ecef= R * a_eci';                 % [m/s²] in ECEF (for comparison with accelMatlabSH)
%% ── 7.  Derived Quantities ───────────────────────────────────────────────
r_mag  = vecnorm(r_eci, 2, 2);
v_mag  = vecnorm(v_eci, 2, 2);
a_mag  = vecnorm(a_eci, 2, 2);
alt_km = (r_mag - 6378136.0) / 1e3;
t_min  = t_history / 60;

%% ── 8.  Console Table: r, v, a_eci, a_ecef ──────────────────────────────
fprintf('%-8s | %-16s %-16s %-16s | %-14s %-14s %-14s | %-16s %-16s %-16s | %-16s %-16s %-16s | %-16s %-16s %-16s\n', ...
    't [s]', ...
    'r_x [m]', 'r_y [m]', 'r_z [m]', ...
    'v_x [m/s]', 'v_y [m/s]', 'v_z [m/s]', ...
    'a_eci_x', 'a_eci_y', 'a_eci_z', ...
    'a_ecef_x', 'a_ecef_y', 'a_ecef_z', ...
    'a_itrf_x', 'a_itrf_y', 'a_itrf_z');
fprintf('%s\n', repmat('-', 1, 240));

step_print = max(1, floor(size(state_history,1) / 10));
for k = 1 : step_print : size(state_history,1)
    fprintf('%8.1f | %+16.3f %+16.3f %+16.3f | %+14.4f %+14.4f %+14.4f | %+16.6f %+16.6f %+16.6f | %+16.6f %+16.6f %+16.6f | %+16.6f %+16.6f %+16.6f\n', ...
        t_history(k), ...
        r_eci(k,1),       r_eci(k,2),       r_eci(k,3), ...
        v_eci(k,1),       v_eci(k,2),       v_eci(k,3), ...
        a_eci(k,1),       a_eci(k,2),       a_eci(k,3), ...
        a_ecef_mat(k,1),  a_ecef_mat(k,2),  a_ecef_mat(k,3), ...
        accel_history_ecef(k,1), accel_history_ecef(k,2), accel_history_ecef(k,3));
end

fprintf('\n--- Acceleration Summary ---\n');
fprintf('  |a_eci| mean = %.6f m/s^2\n', mean(a_mag));
fprintf('  |a_eci| min  = %.6f m/s^2\n', min(a_mag));
fprintf('  |a_eci| max  = %.6f m/s^2\n', max(a_mag));
fprintf('  a_ecef_mat at t=0: [%.6f, %.6f, %.6f] m/s^2\n', ...
    a_ecef_mat(1,1), a_ecef_mat(1,2), a_ecef_mat(1,3));
fprintf('  a_itrf     at t=0: [%.6f, %.6f, %.6f] m/s^2\n', ...
    accel_history_ecef(1,1), accel_history_ecef(1,2), accel_history_ecef(1,3));

%% ── 9.  Figure 1: Position, Velocity, Altitude, 3D ──────────────────────
figure('Name','r and v','NumberTitle','off','Color','w');

subplot(2,2,1);
plot(t_min, r_eci(:,1)/1e3,'r', t_min, r_eci(:,2)/1e3,'g', t_min, r_eci(:,3)/1e3,'b','LineWidth',1.2);
xlabel('Time [min]'); ylabel('Position [km]');
title('EME2000 Position  r'); legend('r_x','r_y','r_z'); grid on;

subplot(2,2,2);
plot(t_min, v_eci(:,1)/1e3,'r', t_min, v_eci(:,2)/1e3,'g', t_min, v_eci(:,3)/1e3,'b','LineWidth',1.2);
xlabel('Time [min]'); ylabel('Velocity [km/s]');
title('EME2000 Velocity  v'); legend('v_x','v_y','v_z'); grid on;

subplot(2,2,3);
plot(t_min, alt_km,'k','LineWidth',1.2);
xlabel('Time [min]'); ylabel('Altitude [km]');
title('Altitude vs Time'); grid on;

subplot(2,2,4);
plot3(r_eci(:,1)/1e3, r_eci(:,2)/1e3, r_eci(:,3)/1e3,'b','LineWidth',1.5); hold on;
plot3(r_eci(1,1)/1e3,   r_eci(1,2)/1e3,   r_eci(1,3)/1e3,'go','MarkerSize',8,'LineWidth',2);
plot3(r_eci(end,1)/1e3, r_eci(end,2)/1e3, r_eci(end,3)/1e3,'rs','MarkerSize',8,'LineWidth',2);
xlabel('X [km]'); ylabel('Y [km]'); zlabel('Z [km]');
title('3-D Orbit (EME2000)'); legend('Trajectory','Start','End','Location','best');
axis equal; grid on; view(30,20);
sgtitle(sprintf('Orekit DOP853  |  t_{span} = %.0f s  |  dt = %.0f s', tspan_s, dt_s));

%% ── 10. Figure 2: Acceleration ───────────────────────────────────────────
figure('Name','Acceleration','NumberTitle','off','Color','w');

subplot(3,1,1);
plot(t_min, a_eci(:,1),'r','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('a_x [m/s²]');
title('Acceleration — X component (EME2000)');

subplot(3,1,2);
plot(t_min, a_eci(:,2),'g','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('a_y [m/s²]');
title('Acceleration — Y component (EME2000)');

subplot(3,1,3);
plot(t_min, a_eci(:,3),'b','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('a_z [m/s²]');
title('Acceleration — Z component (EME2000)');

sgtitle('EME2000 Acceleration Components  (DOP853)');

%% ── 11. Figure 3: Acceleration magnitude + overlay with altitude ─────────
figure('Name','Accel Magnitude','NumberTitle','off','Color','w');

subplot(2,1,1);
plot(t_min, a_mag,'k','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('|a| [m/s²]');
title('Total Acceleration Magnitude  |a|');

subplot(2,1,2);
yyaxis left;  plot(t_min, alt_km,'b','LineWidth',1.2); ylabel('Altitude [km]');
yyaxis right; plot(t_min, a_mag, 'r','LineWidth',1.2); ylabel('|a| [m/s²]');
xlabel('Time [min]');
title('Altitude vs Acceleration Magnitude  (correlated — lower alt = stronger gravity)');
legend('Altitude','|a|','Location','best'); grid on;