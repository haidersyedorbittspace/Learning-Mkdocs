%% runMatlabPropagatorSH.m
%
%  PURE MATLAB orbit propagator — NO Orekit — FULL 70x70 EGM2008 gravity.
%
%  Pipeline:  MATLAB
%               -> acceleration (force model: accelMatlabSH, 70x70 + drag/SRP/3body)
%               -> propagate    (propagateMatlabSH)
%               -> integrate    (RK6 Luther: rk6_luther_step)
%               -> r, v, a
%
%  Files required on path (same folder):
%     loadEGM2008.m        - reads EGM2008 .gfc, converts to unnormalized C,S
%     gravitySH.m          - Cunningham 70x70 gravity acceleration
%     eci2ecef.m           - GMST-based ECI<->ECEF rotation
%     accelMatlabSH.m      - full force model
%     buildParamsSH.m      - constants + loads field
%     propagateMatlabSH.m  - fixed-step RK6 driver
%     rk6_luther_step.m    - your Luther integrator
%
%  REQUIRES: the EGM2008 .gfc file (same one Orekit reads), located at
%     C:\Users\Orbitt16\Desktop\matlab-orekit\orekit-data-main\Potential\EGM2008.gfc
% -------------------------------------------------------------------------
clear; clc;
%% ── 0. Bootstrap ─────────────────────────────────────────────────────────
startup;          % ← ADD THIS LINE — loads JARs, sets paths, registers Orekit data

%% ── 0.  Path to EGM2008 coefficient file ────────────────────────────────
BASE_DIR = 'C:\Users\Orbitt16\Desktop\matlab-orekit';
gfc_file = fullfile(BASE_DIR, 'orekit-data-main', 'Potential', 'EGM2008.gfc');
% If your file has a different name (e.g. EGM2008_to2190_TideFree.gfc),
% update the line above to match exactly.

%% ── 1.  Initial Conditions  (same as propagateOrbit) ────────────────────
jd0    = juliandate(datetime(2025,1,1,0,0,0));
disp(datetime(2025,1,1,0,0,0,"Format","uuuuMMdd'T'HHmmss"))
r0     = [6578136.0; 0.0; 0.0];     % [m]   200 km circular LEO
v0     = [0.0; 7784.26; 0.0];       % [m/s]
state0 = [r0; v0];

%% ── 2.  Propagation Settings ─────────────────────────────────────────────
dt_s    = 20.0;        % OUTPUT sample step [s]
tspan_s = 1000.0;     % total duration     [s]  (12 h)

%% ── 3.  Force-Model + Integrator Options ────────────────────────────────
opts = struct();
opts.nmax           = 70;      % gravity degree = order = 70  (70x70)
opts.use_drag       = false;
opts.use_third_body = false;    % Sun + Moon
opts.use_srp        = false;
opts.mass_kg        = 100.0;
opts.Cd             = 2.2;
opts.Cr             = 1.8;
opts.area_drag_m2   = 1.0;
opts.area_srp_m2    = 1.0;
opts.h_int          = 20.0;     % RK6 Luther FIXED step [s]

p = buildParamsSH(jd0, gfc_file, opts);
% Verify coefficients loaded correctly
fprintf('\n--- EGM2008 Coefficient Check ---\n');
fprintf('  C(0,0) = %.6f        (should be 1.000000)\n', p.C(1,1));
fprintf('  C(2,0) = %.15e  (should be -4.841651e-04)\n', p.C(3,1));
fprintf('  C(2,2) = %.15e  (should be  2.439384e-06)\n', p.C(3,3));
fprintf('  mu     = %.6e      (should be 3.986004e+14)\n', p.mu);
fprintf('  Re     = %.3f          (should be 6378136.300)\n', p.Re);
fprintf('  nmax   = %d\n', p.nmax);
fprintf('  size(C)= %dx%d\n', size(p.C,1), size(p.C,2));

%% ── 4.  Propagate + Integrate (RK6 Luther) ──────────────────────────────
fprintf('\n[PROP] Pure-MATLAB 70x70 + RK6 Luther  (tspan = %.0f s, out dt = %.0f s, step = %.1f s)...\n', ...
        tspan_s, dt_s, p.h_int);
fprintf('[PROP] (70x70 is heavy — expect this to take a while)\n');
tic;
[t_history, state_history, accel_history, accel_history_ecef] = ...
    propagateMatlabSH(jd0, state0, dt_s, tspan_s, p);
elapsed = toc;
fprintf('[PROP] Done in %.2f s  ->  %d state vectors\n\n', elapsed, size(state_history,1));

%% ── 5.  Extract r, v, a ──────────────────────────────────────────────────
r_eci  = state_history(:,1:3);
v_eci  = state_history(:,4:6);
a_eci  = accel_history;
a_ecef = accel_history_ecef;
r_mag  = vecnorm(r_eci,2,2);
v_mag  = vecnorm(v_eci,2,2);
a_mag  = vecnorm(a_eci,2,2);
alt_km = (r_mag - p.Re)/1e3;
t_min  = t_history/60;

% n_steps = size(state_history,1);
% a_ecef  = zeros(n_steps,3);
% for k = 1:n_steps
%     jd_k        = p.jd0 + t_history(k)/86400;
%     [R,~]       = getOrekitR_eci2ecef(jd_k, p.t0_orekit);
%     a_ecef(k,:) = (R * a_eci(k,:)')';
% end
% fprintf('  a_ecef t=0: [%.10f, %.10f, %.10f] m/s^2\n', ...
%     a_ecef(1,1), a_ecef(1,2), a_ecef(1,3));

%% ── 6.  Console Table: r, v, a together ─────────────────────────────────
fprintf('%-8s | %-16s %-16s %-16s | %-14s %-14s %-14s | %-16s %-16s %-16s | %-16s %-16s %-16s\n', ...
    't [s]', ...
    'r_x [m]','r_y [m]','r_z [m]', ...
    'v_x [m/s]','v_y [m/s]','v_z [m/s]', ...
    'a_eci_x','a_eci_y','a_eci_z', ...
    'a_ecef_x','a_ecef_y','a_ecef_z');
fprintf('%s\n', repmat('-',1,240));
sp = max(1, floor(size(state_history,1)/10));
for k = 1:sp:size(state_history,1)
    fprintf('%8.1f | %+16.3f %+16.3f %+16.3f | %+14.4f %+14.4f %+14.4f | %+16.8f %+16.8f %+16.8f | %+16.8f %+16.8f %+16.8f\n', ...
        t_history(k), ...
        r_eci(k,1),  r_eci(k,2),  r_eci(k,3), ...
        v_eci(k,1),  v_eci(k,2),  v_eci(k,3), ...
        a_eci(k,1),  a_eci(k,2),  a_eci(k,3), ...
        a_ecef(k,1), a_ecef(k,2), a_ecef(k,3));
end
fprintf('\n--- Acceleration Summary ---\n');
fprintf('  a_eci  t=0: [%.10f, %.10f, %.10f] m/s^2\n', a_eci(1,1),  a_eci(1,2),  a_eci(1,3));
fprintf('  a_ecef t=0: [%.10f, %.10f, %.10f] m/s^2\n', a_ecef(1,1), a_ecef(1,2), a_ecef(1,3));

%% ── 7.  Figure 1: r / v / altitude / 3D ─────────────────────────────────
figure('Name','MATLAB 70x70 — r and v','NumberTitle','off','Color','w');
subplot(2,2,1);
plot(t_min,r_eci(:,1)/1e3,'r',t_min,r_eci(:,2)/1e3,'g',t_min,r_eci(:,3)/1e3,'b','LineWidth',1.2);
xlabel('Time [min]');ylabel('Position [km]');title('ECI Position  r');legend('r_x','r_y','r_z');grid on;
subplot(2,2,2);
plot(t_min,v_eci(:,1)/1e3,'r',t_min,v_eci(:,2)/1e3,'g',t_min,v_eci(:,3)/1e3,'b','LineWidth',1.2);
xlabel('Time [min]');ylabel('Velocity [km/s]');title('ECI Velocity  v');legend('v_x','v_y','v_z');grid on;
subplot(2,2,3);
plot(t_min,alt_km,'k','LineWidth',1.2);
xlabel('Time [min]');ylabel('Altitude [km]');title('Altitude vs Time');grid on;
subplot(2,2,4);
plot3(r_eci(:,1)/1e3,r_eci(:,2)/1e3,r_eci(:,3)/1e3,'b','LineWidth',1.5);hold on;
plot3(r_eci(1,1)/1e3,r_eci(1,2)/1e3,r_eci(1,3)/1e3,'go','MarkerSize',8,'LineWidth',2);
plot3(r_eci(end,1)/1e3,r_eci(end,2)/1e3,r_eci(end,3)/1e3,'rs','MarkerSize',8,'LineWidth',2);
xlabel('X [km]');ylabel('Y [km]');zlabel('Z [km]');title('3-D Orbit (ECI)');
legend('Trajectory','Start','End','Location','best');axis equal;grid on;view(30,20);
sgtitle(sprintf('Pure MATLAB 70x70 + RK6 Luther  |  t_{span}=%.0f s  |  step=%.1f s',tspan_s,p.h_int));

%% ── 8.  Figure 2: acceleration components ───────────────────────────────
figure('Name','MATLAB 70x70 — Acceleration','NumberTitle','off','Color','w');
subplot(3,1,1);plot(t_min,a_eci(:,1),'r','LineWidth',1.2);grid on;
xlabel('Time [min]');ylabel('a_x [m/s^2]');title('Acceleration — X (ECI)');
subplot(3,1,2);plot(t_min,a_eci(:,2),'g','LineWidth',1.2);grid on;
xlabel('Time [min]');ylabel('a_y [m/s^2]');title('Acceleration — Y (ECI)');
subplot(3,1,3);plot(t_min,a_eci(:,3),'b','LineWidth',1.2);grid on;
xlabel('Time [min]');ylabel('a_z [m/s^2]');title('Acceleration — Z (ECI)');
sgtitle('ECI Acceleration Components  (70x70, RK6 Luther)');

%% ── 9.  Figure 3: |a| + altitude overlay ────────────────────────────────
figure('Name','MATLAB 70x70 — |a|','NumberTitle','off','Color','w');
subplot(2,1,1);plot(t_min,a_mag,'k','LineWidth',1.2);grid on;
xlabel('Time [min]');ylabel('|a| [m/s^2]');title('Total Acceleration Magnitude');
subplot(2,1,2);
yyaxis left; plot(t_min,alt_km,'b','LineWidth',1.2);ylabel('Altitude [km]');
yyaxis right;plot(t_min,a_mag,'r','LineWidth',1.2);ylabel('|a| [m/s^2]');
xlabel('Time [min]');title('Altitude vs |a|');
legend('Altitude','|a|','Location','best');grid on;
%% ── 10. Load Orekit RK6 and Compare ─────────────────────────────────────
ork_path = 'C:\Users\Orbitt16\Desktop\matlab-orekit\orekit_RK6_results.mat';
fprintf('\n[COMPARE] Loading Orekit RK6 results...\n');
load(ork_path, 't_history', 'state_history', 'accel_history', 'jd0');
% Note: t0_orekit is a Java object — cannot be saved/loaded
% Recreate it here from jd0

import org.orekit.time.AbsoluteDate;
import org.orekit.time.TimeScalesFactory;
utc_load    = TimeScalesFactory.getUTC();
jd_off_load = (jd0 - 2451545.0) * 86400.0;
t0_orekit   = AbsoluteDate(AbsoluteDate.J2000_EPOCH, jd_off_load, utc_load);

r_ork = state_history(:,1:3);
v_ork = state_history(:,4:6);
a_ork = accel_history;
t_ork = t_history;

%% ── 10a. Trajectory Difference ───────────────────────────────────────────
% r_eci, v_eci = MATLAB RK6 (already computed above)
% r_ork, v_ork = Orekit RK6
dr_traj     = r_eci - r_ork;
dv_traj     = v_eci - v_ork;
dr_traj_mag = vecnorm(dr_traj,2,2);
dv_traj_mag = vecnorm(dv_traj,2,2);

fprintf('\n--- Trajectory Difference: RK6 MATLAB (gravSH) vs RK6 Orekit (HF) ---\n');
fprintf('  |dr| at t=12h: %.6f m\n',  dr_traj_mag(end));
fprintf('  |dr| max:      %.6f m\n',  max(dr_traj_mag));
fprintf('  |dv| at t=12h: %.8f m/s\n', dv_traj_mag(end));
fprintf('  |dv| max:      %.8f m/s\n', max(dv_traj_mag));

%% ── 10b. Force Model Difference at Orekit RK6 Positions ─────────
% Feed r_ork into BOTH force models
% a_HF    = a_ork (already from Orekit RK6)
% a_gravSH = accelMatlabSH(r_ork)
% da = a_HF - a_gravSH → pure force model difference

fprintf('\n[COMPARE] Computing gravSH at Orekit RK6 positions...\n');
n_ork           = size(r_ork,1);
a_gravSH_at_ork = zeros(n_ork,3);
a_ecef_gravSH   = zeros(n_ork,3);
a_ecef_HF       = zeros(n_ork,3);

for k = 1:n_ork
    jd_k   = jd0 + t_ork(k)/86400;
    [R,~]  = getOrekitR_eci2ecef(jd_k, t0_orekit);
    a_ecef_HF(k,:) = (R * a_ork(k,:)')';

    rv_k   = [r_ork(k,:)'; v_ork(k,:)'];
    [a_gk, a_ek] = accelMatlabSH(t_ork(k), rv_k, p);
    a_gravSH_at_ork(k,:) = a_gk';
    a_ecef_gravSH(k,:)   = a_ek';
end
%%
% Signed vector difference
da_eci_vec  = a_ork - a_gravSH_at_ork;        % [2161×3] signed ECI
da_ecef_vec = a_ecef_HF - a_ecef_gravSH;      % [2161×3] signed ECEF

% Magnitudes for reporting
da_eci_mag  = vecnorm(da_eci_vec,  2, 2);
da_ecef_mag = vecnorm(da_ecef_vec, 2, 2);

fprintf('[COMPARE] Force Model Difference at Orekit RK6 positions:\n');
fprintf('  |da_eci|  mean: %.6e m/s^2\n', mean(da_eci_mag));
fprintf('  |da_eci|  max:  %.6e m/s^2\n', max(da_eci_mag));
fprintf('  |da_ecef| mean: %.6e m/s^2\n', mean(da_ecef_mag));

% Signed component check
fprintf('\n--- da_eci SIGNED components ---\n');
fprintf('  da_x: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(da_eci_vec(:,1)), max(da_eci_vec(:,1)), mean(da_eci_vec(:,1)));
fprintf('  da_y: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(da_eci_vec(:,2)), max(da_eci_vec(:,2)), mean(da_eci_vec(:,2)));
fprintf('  da_z: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(da_eci_vec(:,3)), max(da_eci_vec(:,3)), mean(da_eci_vec(:,3)));

% Plot da signed components
t_min_bi = t_ork/60;
figure('Name','da_eci signed components','NumberTitle','off','Color','w');
subplot(3,1,1);
plot(t_min_bi, da_eci_vec(:,1),'r','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('da_x [m/s²]');
title('da_x — should oscillate around zero');
yline(mean(da_eci_vec(:,1)),'k--','Label',sprintf('mean=%.2e',mean(da_eci_vec(:,1))));
yline(0,'b-');

subplot(3,1,2);
plot(t_min_bi, da_eci_vec(:,2),'g','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('da_y [m/s²]');
title('da_y — should oscillate around zero');
yline(mean(da_eci_vec(:,2)),'k--','Label',sprintf('mean=%.2e',mean(da_eci_vec(:,2))));
yline(0,'b-');

subplot(3,1,3);
plot(t_min_bi, da_eci_vec(:,3),'b','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('da_z [m/s²]');
title('da_z — should oscillate around zero');
yline(mean(da_eci_vec(:,3)),'k--','Label',sprintf('mean=%.2e',mean(da_eci_vec(:,3))));
yline(0,'b-');
sgtitle('da ECI signed components — verify before integration');

%% ── 10c. da dv dr from direct trajectory comparison ─────────────────────
da_traj     = a_eci - a_ork;
dv_traj_vec = v_eci - v_ork;
dr_traj_vec = r_eci - r_ork;

da_traj_mag = vecnorm(da_traj,    2,2);
dv_traj_mag = vecnorm(dv_traj_vec,2,2);
dr_traj_mag = vecnorm(dr_traj_vec,2,2);

fprintf('\n--- 10c: da/dv/dr direct comparison (own trajectories) ---\n');
fprintf('  da_x: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(da_traj(:,1)), max(da_traj(:,1)), mean(da_traj(:,1)));
fprintf('  da_y: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(da_traj(:,2)), max(da_traj(:,2)), mean(da_traj(:,2)));
fprintf('  da_z: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(da_traj(:,3)), max(da_traj(:,3)), mean(da_traj(:,3)));
fprintf('  dv_x: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(dv_traj_vec(:,1)), max(dv_traj_vec(:,1)), mean(dv_traj_vec(:,1)));
fprintf('  dv_y: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(dv_traj_vec(:,2)), max(dv_traj_vec(:,2)), mean(dv_traj_vec(:,2)));
fprintf('  dv_z: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(dv_traj_vec(:,3)), max(dv_traj_vec(:,3)), mean(dv_traj_vec(:,3)));
fprintf('  dr_x: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(dr_traj_vec(:,1)), max(dr_traj_vec(:,1)), mean(dr_traj_vec(:,1)));
fprintf('  dr_y: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(dr_traj_vec(:,2)), max(dr_traj_vec(:,2)), mean(dr_traj_vec(:,2)));
fprintf('  dr_z: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
    min(dr_traj_vec(:,3)), max(dr_traj_vec(:,3)), mean(dr_traj_vec(:,3)));
fprintf('  |da| mean=%.4e  max=%.4e\n', mean(da_traj_mag), max(da_traj_mag));
fprintf('  |dv| end=%.6f  max=%.6f\n',  dv_traj_mag(end), max(dv_traj_mag));
fprintf('  |dr| end=%.6f  max=%.6f\n',  dr_traj_mag(end), max(dr_traj_mag));

%% da plot
t_min_c = t_ork/60;
figure('Name','10c da direct comparison','NumberTitle','off','Color','w');
subplot(3,1,1);
plot(t_min_c, da_traj(:,1),'r','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('da_x [m/s²]');
title('da_x = a_{MATLAB,x} - a_{Orekit,x} (own trajectories)');
yline(mean(da_traj(:,1)),'k--','Label',sprintf('mean=%.2e',mean(da_traj(:,1))));
yline(0,'b-');
subplot(3,1,2);
plot(t_min_c, da_traj(:,2),'g','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('da_y [m/s²]');
title('da_y');
yline(mean(da_traj(:,2)),'k--','Label',sprintf('mean=%.2e',mean(da_traj(:,2))));
yline(0,'b-');
subplot(3,1,3);
plot(t_min_c, da_traj(:,3),'b','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('da_z [m/s²]');
title('da_z');
yline(mean(da_traj(:,3)),'k--','Label',sprintf('mean=%.2e',mean(da_traj(:,3))));
yline(0,'b-');
sgtitle(sprintf(['da: own trajectories | mean=%.3e  max=%.3e m/s²'], ...
    mean(da_traj_mag), max(da_traj_mag)));

%% dv plot
figure('Name','10c dv direct comparison','NumberTitle','off','Color','w');
subplot(4,1,1);
plot(t_min_c, dv_traj_vec(:,1),'r','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('Δv_x [m/s]');
title('Δv_x = v_{MATLAB,x} - v_{Orekit,x}');
yline(mean(dv_traj_vec(:,1)),'k--','Label',sprintf('mean=%.2e',mean(dv_traj_vec(:,1))));
yline(0,'b-');
subplot(4,1,2);
plot(t_min_c, dv_traj_vec(:,2),'g','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('Δv_y [m/s]');
title('Δv_y');
yline(mean(dv_traj_vec(:,2)),'k--','Label',sprintf('mean=%.2e',mean(dv_traj_vec(:,2))));
yline(0,'b-');
subplot(4,1,3);
plot(t_min_c, dv_traj_vec(:,3),'b','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('Δv_z [m/s]');
title('Δv_z');
yline(mean(dv_traj_vec(:,3)),'k--','Label',sprintf('mean=%.2e',mean(dv_traj_vec(:,3))));
yline(0,'b-');
subplot(4,1,4);
plot(t_min_c, dv_traj_mag,'k','LineWidth',1.5); grid on;
xlabel('Time [min]'); ylabel('|Δv| [m/s]');
title('|Δv| magnitude');
yline(mean(dv_traj_mag),'k--','Label',sprintf('mean=%.4f',mean(dv_traj_mag)));
yline(dv_traj_mag(end),'r--','Label',sprintf('end=%.4f m/s',dv_traj_mag(end)));
sgtitle(sprintf('dv direct comparison | |dv| at end = %.4f m/s',dv_traj_mag(end)));

%% dr plot — zoomed to show 1523m variation
figure('Name','10c dr direct comparison','NumberTitle','off','Color','w');
subplot(4,1,1);
plot(t_min_c, dr_traj_vec(:,1),'r','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('Δr_x [m]');
title('Δr_x = r_{MATLAB,x} - r_{Orekit,x}');
yline(mean(dr_traj_vec(:,1)),'k--','Label',sprintf('mean=%.2e',mean(dr_traj_vec(:,1))));
yline(0,'b-');

subplot(4,1,2);
plot(t_min_c, dr_traj_vec(:,2),'g','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('Δr_y [m]');
title('Δr_y');
yline(mean(dr_traj_vec(:,2)),'k--','Label',sprintf('mean=%.2e',mean(dr_traj_vec(:,2))));
yline(0,'b-');

subplot(4,1,3);
plot(t_min_c, dr_traj_vec(:,3),'b','LineWidth',1.2); grid on;
xlabel('Time [min]'); ylabel('Δr_z [m]');
title('Δr_z');
yline(mean(dr_traj_vec(:,3)),'k--','Label',sprintf('mean=%.2e',mean(dr_traj_vec(:,3))));
yline(0,'b-');

subplot(4,1,4);
plot(t_min_c, dr_traj_mag,'k','LineWidth',1.5); grid on;
xlabel('Time [min]'); ylabel('|Δr| [m]');
title('|Δr| magnitude — actual variation visible');
yline(mean(dr_traj_mag),'k--','Label',sprintf('mean=%.2f m',mean(dr_traj_mag)));
yline(dr_traj_mag(end),'r--','Label',sprintf('end=%.2f m',dr_traj_mag(end)));
sgtitle(sprintf(['dr direct comparison | RK6 both sides\n' ...
    'HF vs gravSH | |dr| at end = %.2f m'], dr_traj_mag(end)));

%% Separate zoomed figure for |dr| only
figure('Name','|dr| variation — zoomed','NumberTitle','off','Color','w');
plot(t_min_c, dr_traj_mag,'k','LineWidth',1.5); grid on;
xlabel('Time [min]'); ylabel('|Δr| [m]');
title('|Δr| — full variation visible at correct scale');
yline(mean(dr_traj_mag),'k--','LineWidth',1.2,...
    'Label',sprintf('mean=%.2f m',mean(dr_traj_mag)));
yline(max(dr_traj_mag),'b--','LineWidth',1.2,...
    'Label',sprintf('max=%.2f m',max(dr_traj_mag)));
yline(dr_traj_mag(end),'r--','LineWidth',1.2,...
    'Label',sprintf('end=%.2f m',dr_traj_mag(end)));
yline(min(dr_traj_mag),'g--','LineWidth',1.2,...
    'Label',sprintf('min=%.2f m',min(dr_traj_mag)));

% Mark each orbital period
T_orb_min = 88.3;
for k = 1:floor(t_min_c(end)/T_orb_min)
    xline(k*T_orb_min,'m:','LineWidth',0.8);
end

sgtitle(sprintf(['|Δr| direct RK6 comparison | HF vs gravSH\n' ...
    'min=%.2f  mean=%.2f  max=%.2f  end=%.2f  [m]'], ...
    min(dr_traj_mag), mean(dr_traj_mag), ...
    max(dr_traj_mag), dr_traj_mag(end)));

%%
% % ── dv from da: simple forward integration ───────────────────────────────
% dv_vec = zeros(n_ork,3);
% for k = 1:n_ork-1
%     dv_vec(k+1,:) = dv_vec(k,:) + da_eci_vec(k,:)*dt_s;
% end
% 
% fprintf('\n--- dv SIGNED components ---\n');
% fprintf('  dv_x: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
%     min(dv_vec(:,1)), max(dv_vec(:,1)), mean(dv_vec(:,1)));
% fprintf('  dv_y: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
%     min(dv_vec(:,2)), max(dv_vec(:,2)), mean(dv_vec(:,2)));
% fprintf('  dv_z: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
%     min(dv_vec(:,3)), max(dv_vec(:,3)), mean(dv_vec(:,3)));
% 
% dv_mag = vecnorm(dv_vec,2,2);
% fprintf('  |dv| at t=12h: %.8f m/s\n', dv_mag(end));
% fprintf('  |dv| max:      %.8f m/s\n', max(dv_mag));
% fprintf('  |dv| mean:     %.8f m/s\n', mean(dv_mag));
% 
% figure('Name','dv from da','NumberTitle','off','Color','w');
% subplot(4,1,1);
% plot(t_min_bi, dv_vec(:,1),'r','LineWidth',1.2); grid on;
% xlabel('Time [min]'); ylabel('Δv_x [m/s]');
% title('Δv_x'); 
% yline(mean(dv_vec(:,1)),'k--','Label',sprintf('mean=%.2e',mean(dv_vec(:,1))));
% yline(0,'b-');
% 
% subplot(4,1,2);
% plot(t_min_bi, dv_vec(:,2),'g','LineWidth',1.2); grid on;
% xlabel('Time [min]'); ylabel('Δv_y [m/s]');
% title('Δv_y');
% yline(mean(dv_vec(:,2)),'k--','Label',sprintf('mean=%.2e',mean(dv_vec(:,2))));
% yline(0,'b-');
% 
% subplot(4,1,3);
% plot(t_min_bi, dv_vec(:,3),'b','LineWidth',1.2); grid on;
% xlabel('Time [min]'); ylabel('Δv_z [m/s]');
% title('Δv_z');
% yline(mean(dv_vec(:,3)),'k--','Label',sprintf('mean=%.2e',mean(dv_vec(:,3))));
% yline(0,'b-');
% 
% subplot(4,1,4);
% plot(t_min_bi, dv_mag,'k','LineWidth',1.5); grid on;
% xlabel('Time [min]'); ylabel('|Δv| [m/s]');
% title('|Δv| magnitude');
% yline(mean(dv_mag),'k--','Label',sprintf('mean=%.2e',mean(dv_mag)));
% yline(dv_mag(end),'r--','Label',sprintf('t=12h=%.4f m/s',dv_mag(end)));
% 
% sgtitle(sprintf('dv = integral of da | |dv| at 12h = %.4f m/s', dv_mag(end)));
% %
% %% ── dr from dv: simple forward integration ───────────────────────────────
% dr_vec = zeros(n_ork,3);
% for k = 1:n_ork-1
%     dr_vec(k+1,:) = dr_vec(k,:) + dv_vec(k,:)*dt_s;
% end
% 
% fprintf('\n--- dr SIGNED components ---\n');
% fprintf('  dr_x: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
%     min(dr_vec(:,1)), max(dr_vec(:,1)), mean(dr_vec(:,1)));
% fprintf('  dr_y: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
%     min(dr_vec(:,2)), max(dr_vec(:,2)), mean(dr_vec(:,2)));
% fprintf('  dr_z: min=%+.6e  max=%+.6e  mean=%+.6e\n', ...
%     min(dr_vec(:,3)), max(dr_vec(:,3)), mean(dr_vec(:,3)));
% 
% dr_mag = vecnorm(dr_vec,2,2);
% fprintf('  |dr| at t=12h: %.6f m\n', dr_mag(end));
% fprintf('  |dr| max:      %.6f m\n', max(dr_mag));
% fprintf('  |dr| mean:     %.6f m\n', mean(dr_mag));
% 
% figure('Name','dr from dv','NumberTitle','off','Color','w');
% subplot(4,1,1);
% plot(t_min_bi, dr_vec(:,1),'r','LineWidth',1.2); grid on;
% xlabel('Time [min]'); ylabel('Δr_x [m]');
% title('Δr_x');
% yline(mean(dr_vec(:,1)),'k--','Label',sprintf('mean=%.2e',mean(dr_vec(:,1))));
% yline(0,'b-');
% 
% subplot(4,1,2);
% plot(t_min_bi, dr_vec(:,2),'g','LineWidth',1.2); grid on;
% xlabel('Time [min]'); ylabel('Δr_y [m]');
% title('Δr_y');
% yline(mean(dr_vec(:,2)),'k--','Label',sprintf('mean=%.2e',mean(dr_vec(:,2))));
% yline(0,'b-');
% 
% subplot(4,1,3);
% plot(t_min_bi, dr_vec(:,3),'b','LineWidth',1.2); grid on;
% xlabel('Time [min]'); ylabel('Δr_z [m]');
% title('Δr_z');
% yline(mean(dr_vec(:,3)),'k--','Label',sprintf('mean=%.2e',mean(dr_vec(:,3))));
% yline(0,'b-');
% 
% subplot(4,1,4);
% plot(t_min_bi, dr_mag,'k','LineWidth',1.5); grid on;
% xlabel('Time [min]'); ylabel('|Δr| [m]');
% title('|Δr| magnitude');
% yline(mean(dr_mag),'k--','Label',sprintf('mean=%.2e',mean(dr_mag)));
% yline(dr_mag(end),'r--','Label',sprintf('t=12h=%.2f m',dr_mag(end)));
% yline(1523.09,'b--','Label','Direct traj: 1523m');
% 
% sgtitle(sprintf('dr = integral of dv | |dr| at 12h = %.4f m', dr_mag(end)));