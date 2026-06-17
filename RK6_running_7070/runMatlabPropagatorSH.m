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
r0     = [6578136.0; 0.0; 0.0];     % [m]   200 km circular LEO
v0     = [0.0; 7784.26; 0.0];       % [m/s]
state0 = [r0; v0];

%% ── 2.  Propagation Settings ─────────────────────────────────────────────
dt_s    = 20.0;        % OUTPUT sample step [s]
tspan_s = 43200.0;     % total duration     [s]  (12 h)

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