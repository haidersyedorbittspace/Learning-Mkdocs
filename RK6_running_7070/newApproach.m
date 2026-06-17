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

%% ── 4.  Integrator: DOP853 ───────────────────────────────────────────────
opts.integrator     = 'DOP853';
opts.min_step_s     = 0.001;
opts.max_step_s     = 300.0;
opts.position_tol_m = 1e-12;

%% ── 5.  Propagate ────────────────────────────────────────────────────────
fprintf('\n[PROP] Starting propagation (%.0f s, dt = %.0f s)...\n', tspan_s, dt_s);
tic;
[t_history, state_history, accel_history, accel_history_ecef] = ...
    propagateOrbit(jd0, state0_eci, dt_s, tspan_s, opts);
elapsed = toc;
fprintf('[PROP] Done in %.2f s  →  %d state vectors\n\n', elapsed, size(state_history,1));

%% ── 6.  Extract r, v, a ──────────────────────────────────────────────────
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

% [R, ~] = getOrekitR_eci2ecef(jd_k, t0_orekit);
% a_ecef= R * a_eci';                 % [m/s²] in ECEF (for comparison with accelMatlabSH)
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
        v_eci(k,1),       v_eci(k,2),       v_eci(k,3), ...ba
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
%% ── FORCE MODEL COMPARISON: DOP853 r,v → MATLAB accel -------------------
fprintf('\n[FORCE MODEL] Computing MATLAB accel at Orekit r,v positions...\n');

BASE_DIR = 'C:\Users\Orbitt16\Desktop\matlab-orekit';
gfc_file = fullfile(BASE_DIR,'orekit-data-main','Potential','EGM2008.gfc');
opts_mat = struct();
opts_mat.nmax=70; opts_mat.use_drag=false;
opts_mat.use_third_body=false; opts_mat.use_srp=false; opts_mat.h_int=20.0;
p_mat = buildParamsSH(jd0, gfc_file, opts_mat);

n_steps         = size(state_history,1);
a_matlab_at_ork = zeros(n_steps,3);
a_ecef_matlab   = zeros(n_steps,3);
a_ecef_orekit   = zeros(n_steps,3);   % Orekit a_eci rotated to ECEF

for k = 1:n_steps
    % Step 1: Orekit ECEF gravity (R * a_eci_orekit)
    jd_k   = jd0 + t_history(k)/86400;
    [R,~]  = getOrekitR_eci2ecef(jd_k, t0_orekit);
    a_ecef_orekit(k,:) = (R * a_eci(k,:)')';

    % Step 2: MATLAB gravity at same Orekit r,v
    rv_ork = [r_eci(k,:)'; v_eci(k,:)'];
    [a_mat_k, a_ecef_mat_k] = accelMatlabSH(t_history(k), rv_ork, p_mat);
    a_matlab_at_ork(k,:) = a_mat_k';
    a_ecef_matlab(k,:)   = a_ecef_mat_k';
end

% Differences
da_eci  = vecnorm(a_eci - a_matlab_at_ork, 2, 2);
da_ecef = vecnorm(a_ecef_orekit - a_ecef_matlab, 2, 2);

fprintf('[FORCE MODEL] Results:\n');
fprintf('  |da_eci|  t=0:  %.6e m/s^2\n', da_eci(1));
fprintf('  |da_ecef| t=0:  %.6e m/s^2\n', da_ecef(1));
fprintf('  |da_eci|  mean: %.6e m/s^2\n', mean(da_eci));
fprintf('  |da_ecef| mean: %.6e m/s^2\n', mean(da_ecef));
fprintf('  |da_eci|  max:  %.6e m/s^2\n', max(da_eci));

fprintf('\n%-8s | %-16s %-16s | %-14s %-14s\n', ...
    't [s]','|da_eci|','|da_ecef|','a_eci_ork_y','a_eci_mat_y');
fprintf('%s\n', repmat('-',1,75));
step_print = max(1, floor(n_steps/10));
for k = 1:step_print:n_steps
    fprintf('%8.1f | %16.6e %16.6e | %14.8f %14.8f\n', ...
        t_history(k), da_eci(k), da_ecef(k), ...
        a_eci(k,2), a_matlab_at_ork(k,2));
end

%% ── FORCE MODEL COMPARISON PLOTS ────────────────────────────────────────
% Add this after the force model comparison loop in runOrbitPropagator.m

t_min_fm = t_history / 60;   % time in minutes for x-axis

%% Figure: a_eci Orekit vs MATLAB (at same DOP853 r,v)
figure('Name','Force Model Comparison — a_eci','NumberTitle','off','Color','w');

subplot(3,1,1);
plot(t_min_fm, a_eci(:,1),'b','LineWidth',1.5); hold on;
plot(t_min_fm, a_matlab_at_ork(:,1),'r--','LineWidth',1.2);
xlabel('Time [min]'); ylabel('a_x [m/s²]');
title('a_x — Orekit (blue) vs MATLAB (red dashed)');
legend('Orekit HF','MATLAB gravSH'); grid on;

subplot(3,1,2);
plot(t_min_fm, a_eci(:,2),'b','LineWidth',1.5); hold on;
plot(t_min_fm, a_matlab_at_ork(:,2),'r--','LineWidth',1.2);
xlabel('Time [min]'); ylabel('a_y [m/s²]');
title('a_y — Orekit (blue) vs MATLAB (red dashed)');
legend('Orekit HF','MATLAB gravSH'); grid on;

subplot(3,1,3);
plot(t_min_fm, a_eci(:,3),'b','LineWidth',1.5); hold on;
plot(t_min_fm, a_matlab_at_ork(:,3),'r--','LineWidth',1.2);
xlabel('Time [min]'); ylabel('a_z [m/s²]');
title('a_z — Orekit (blue) vs MATLAB (red dashed)');
legend('Orekit HF','MATLAB gravSH'); grid on;

sgtitle(sprintf(['Force Model Comparison: Holmes-Featherstone vs gravitysphericalharmonic\n' ...
    'Same DOP853 r,v fed to both | EGM2008 70×70 | IERS 2010']));

%% Figure: |da_eci| and |da_ecef| over time
figure('Name','Force Model Difference','NumberTitle','off','Color','w');

subplot(2,1,1);
semilogy(t_min_fm, da_eci,'k','LineWidth',1.5); grid on;
xlabel('Time [min]'); ylabel('|Δa_{eci}| [m/s²]');
title('|Δa_{eci}| = |a_{Orekit} - a_{MATLAB}| at same position');
yline(mean(da_eci),'r--','LineWidth',1.2,'Label',sprintf('mean=%.3e',mean(da_eci)));
yline(max(da_eci), 'b--','LineWidth',1.2,'Label',sprintf('max=%.3e', max(da_eci)));

subplot(2,1,2);
semilogy(t_min_fm, da_ecef,'k','LineWidth',1.5); grid on;
xlabel('Time [min]'); ylabel('|Δa_{ecef}| [m/s²]');
title('|Δa_{ecef}| = |g_{Orekit} - g_{MATLAB}| in ECEF (pure gravity)');
yline(mean(da_ecef),'r--','LineWidth',1.2,'Label',sprintf('mean=%.3e',mean(da_ecef)));
yline(max(da_ecef), 'b--','LineWidth',1.2,'Label',sprintf('max=%.3e', max(da_ecef)));

sgtitle(sprintf(['Force Model Difference Over 12 Hours\n' ...
    'Mean |Δa| = %.3e m/s²  |  Max |Δa| = %.3e m/s²'], ...
    mean(da_eci), max(da_eci)));

%% Figure: a_ecef Orekit vs MATLAB
figure('Name','Force Model Comparison — a_ecef','NumberTitle','off','Color','w');

subplot(3,1,1);
plot(t_min_fm, a_ecef_orekit(:,1),'b','LineWidth',1.5); hold on;
plot(t_min_fm, a_ecef_matlab(:,1),'r--','LineWidth',1.2);
xlabel('Time [min]'); ylabel('g_x [m/s²]');
title('g_x ECEF — Orekit (blue) vs MATLAB (red dashed)');
legend('Orekit HF','MATLAB gravSH'); grid on;

subplot(3,1,2);
plot(t_min_fm, a_ecef_orekit(:,2),'b','LineWidth',1.5); hold on;
plot(t_min_fm, a_ecef_matlab(:,2),'r--','LineWidth',1.2);
xlabel('Time [min]'); ylabel('g_y [m/s²]');
title('g_y ECEF — Orekit (blue) vs MATLAB (red dashed)');
legend('Orekit HF','MATLAB gravSH'); grid on;

subplot(3,1,3);
plot(t_min_fm, a_ecef_orekit(:,3),'b','LineWidth',1.5); hold on;
plot(t_min_fm, a_ecef_matlab(:,3),'r--','LineWidth',1.2);
xlabel('Time [min]'); ylabel('g_z [m/s²]');
title('g_z ECEF — Orekit (blue) vs MATLAB (red dashed)');
legend('Orekit HF','MATLAB gravSH'); grid on;

sgtitle('ECEF Gravity Comparison: Pure gravitational acceleration (no kinematics)');

%% ── FORCE MODEL COMPARISON: DOP853 Orekit vs ode89 MATLAB ───────────────
% Both use equivalent high-order adaptive integrators
% Different force models: HF (Orekit) vs gravSH (MATLAB)
% Natural orbital cancellation preserved — no pre-computed da

fprintf('\n[FORCE MODEL] Running ode89 MATLAB propagation...\n');

% Build MATLAB params
BASE_DIR = 'C:\Users\Orbitt16\Desktop\matlab-orekit';
gfc_file = fullfile(BASE_DIR,'orekit-data-main','Potential','EGM2008.gfc');
opts_mat        = struct();
opts_mat.nmax   = 70;
opts_mat.use_drag       = false;
opts_mat.use_third_body = false;
opts_mat.use_srp        = false;
opts_mat.h_int          = 20.0;
p_mat = buildParamsSH(jd0, gfc_file, opts_mat);

% ode89 right-hand side using MATLAB gravSH force model
f_matlab = @(t, y) [y(4:6); accelMatlabSH(t, y, p_mat)];

% Run ode89
ode_opts = odeset('RelTol',1e-12,'AbsTol',1e-14,'MaxStep',20.0);
fprintf('[FORCE MODEL] ode89 propagating 12h...\n'); tic;
[t_ode89, y_ode89] = ode89(f_matlab, [0 tspan_s], state0_eci, ode_opts);
fprintf('[FORCE MODEL] ode89 done in %.2f s\n', toc);

% Interpolate onto uniform 20s grid matching DOP853 output
r_ode89 = interp1(t_ode89, y_ode89(:,1:3), t_history, 'linear');
v_ode89 = interp1(t_ode89, y_ode89(:,4:6), t_history, 'linear');

% Direct trajectory comparison
dr_fm     = r_eci - r_ode89;
dv_fm     = v_eci - v_ode89;
dr_fm_mag = vecnorm(dr_fm, 2, 2);
dv_fm_mag = vecnorm(dv_fm, 2, 2);

fprintf('\n--- Force Model Effect: DOP853 Orekit vs ode89 MATLAB ---\n');
fprintf('  |dr| at t=12h: %.6f m\n',  dr_fm_mag(end));
fprintf('  |dr| max:      %.6f m\n',  max(dr_fm_mag));
fprintf('  |dv| at t=12h: %.8f m/s\n', dv_fm_mag(end));

%% Plot
t_min_fm2 = t_history/60;
figure('Name','Force Model Effect: DOP853 Orekit vs ode89 MATLAB','NumberTitle','off','Color','w');
subplot(2,1,1);
semilogy(t_min_fm2, dr_fm_mag,'k','LineWidth',1.5); grid on;
xlabel('Time [min]'); ylabel('|Δr| [m]');
title('|Δr|: DOP853 Orekit (HF) vs ode89 MATLAB (gravSH) — same adaptive integrator family');
yline(dr_fm_mag(end),'r--','Label',sprintf('t=12h: %.2f m',dr_fm_mag(end)));
subplot(2,1,2);
semilogy(t_min_fm2, dv_fm_mag,'b','LineWidth',1.5); grid on;
xlabel('Time [min]'); ylabel('|Δv| [m/s]');
title('|Δv|: DOP853 Orekit vs ode89 MATLAB');
sgtitle(sprintf(['Force Model Difference: HF (Orekit DOP853) vs gravSH (MATLAB ode89)\n' ...
    'EGM2008 70×70 | IERS 2010 | Natural orbital cancellation preserved\n' ...
    '|dr| at 12h = %.2f m'], dr_fm_mag(end)));