%% runMatlabPropagator.m
%
%  PURE MATLAB orbit propagator — NO Orekit, NO Java, NO JARs.
%
%  Pipeline:  MATLAB
%               -> acceleration (force model: accelMatlab)
%               -> propagate    (propagateMatlab)
%               -> integrate    (RK6 Luther: rk6_luther_step)
%               -> r, v, a
%
%  Files required on path (same folder):
%     accelMatlab.m       - full force model (J2-J6, drag, SRP, Sun/Moon)
%     buildParams.m       - constants + toggles
%     propagateMatlab.m   - fixed-step driver around RK6
%     rk6_luther_step.m   - 6th-order Luther integrator (your file)
% -------------------------------------------------------------------------
clear; clc;

%% ── 1.  Initial Conditions ───────────────────────────────────────────────
jd0    = juliandate(datetime(2025,1,1,0,0,0));
r0     = [6578136.0; 0.0; 0.0];     % [m]   200 km circular LEO
v0     = [0.0; 7784.26; 0.0];       % [m/s]
state0 = [r0; v0];

%% ── 2.  Propagation Settings ─────────────────────────────────────────────
dt_s    = 20.0;        % OUTPUT sample step [s]
tspan_s = 43200.0;     % total duration     [s]  (12 h)

%% ── 3.  Force-Model + Integrator Options ────────────────────────────────
opts = struct();
opts.use_zonal      = true;    % J2..J6
opts.use_drag       = false;
opts.use_third_body = false;    % Sun + Moon
opts.use_srp        = false;
opts.mass_kg        = 100.0;
opts.Cd             = 2.2;
opts.Cr             = 1.8;
opts.area_drag_m2   = 1.0;
opts.area_srp_m2    = 1.0;
opts.h_int          = 5.0;     % RK6 Luther FIXED step [s] (accuracy knob)

p = buildParams(jd0, opts);

%% ── 4.  Propagate + Integrate (RK6 Luther) ──────────────────────────────
fprintf('\n[PROP] Pure-MATLAB RK6 Luther  (tspan = %.0f s, out dt = %.0f s, RK6 step = %.1f s)...\n', ...
        tspan_s, dt_s, p.h_int);
tic;
[t_history, state_history, accel_history] = ...
    propagateMatlab(jd0, state0, dt_s, tspan_s, p);
elapsed = toc;
fprintf('[PROP] Done in %.2f s  ->  %d state vectors\n\n', elapsed, size(state_history,1));

%% ── 5.  Extract r, v, a ──────────────────────────────────────────────────
r_eci = state_history(:,1:3);
v_eci = state_history(:,4:6);
a_eci = accel_history;

r_mag  = vecnorm(r_eci,2,2);
v_mag  = vecnorm(v_eci,2,2);
a_mag  = vecnorm(a_eci,2,2);
alt_km = (r_mag - p.Re)/1e3;
t_min  = t_history/60;

%% ── 6.  Console Table: r, v, a together ─────────────────────────────────
fprintf('%-8s | %-14s %-14s %-14s | %-12s %-12s %-12s | %-14s %-14s %-14s\n', ...
    't [s]','r_x [m]','r_y [m]','r_z [m]', ...
    'v_x [m/s]','v_y [m/s]','v_z [m/s]', ...
    'a_x [m/s2]','a_y [m/s2]','a_z [m/s2]');
fprintf('%s\n', repmat('-',1,130));
sp = max(1, floor(size(state_history,1)/10));
for k = 1:sp:size(state_history,1)
    fprintf('%8.1f | %+14.3f %+14.3f %+14.3f | %+12.4f %+12.4f %+12.4f | %+14.6f %+14.6f %+14.6f\n', ...
        t_history(k), r_eci(k,1),r_eci(k,2),r_eci(k,3), ...
        v_eci(k,1),v_eci(k,2),v_eci(k,3), ...
        a_eci(k,1),a_eci(k,2),a_eci(k,3));
end
fprintf('\n--- Acceleration Summary ---\n');
fprintf('  |a| mean = %.6f m/s^2\n', mean(a_mag));
fprintf('  |a| min  = %.6f m/s^2\n', min(a_mag));
fprintf('  |a| max  = %.6f m/s^2\n', max(a_mag));

%% ── 7.  Figure 1: r / v / altitude / 3D ─────────────────────────────────
figure('Name','Pure MATLAB — r and v','NumberTitle','off','Color','w');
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
sgtitle(sprintf('Pure MATLAB RK6 Luther  |  t_{span}=%.0f s  |  step=%.1f s',tspan_s,p.h_int));

%% ── 8.  Figure 2: acceleration components ───────────────────────────────
figure('Name','Pure MATLAB — Acceleration','NumberTitle','off','Color','w');
subplot(3,1,1);plot(t_min,a_eci(:,1),'r','LineWidth',1.2);grid on;
xlabel('Time [min]');ylabel('a_x [m/s^2]');title('Acceleration — X (ECI)');
subplot(3,1,2);plot(t_min,a_eci(:,2),'g','LineWidth',1.2);grid on;
xlabel('Time [min]');ylabel('a_y [m/s^2]');title('Acceleration — Y (ECI)');
subplot(3,1,3);plot(t_min,a_eci(:,3),'b','LineWidth',1.2);grid on;
xlabel('Time [min]');ylabel('a_z [m/s^2]');title('Acceleration — Z (ECI)');
sgtitle('ECI Acceleration Components  (RK6 Luther)');

%% ── 9.  Figure 3: |a| + altitude overlay ────────────────────────────────
figure('Name','Pure MATLAB — |a|','NumberTitle','off','Color','w');
subplot(2,1,1);plot(t_min,a_mag,'k','LineWidth',1.2);grid on;
xlabel('Time [min]');ylabel('|a| [m/s^2]');title('Total Acceleration Magnitude');
subplot(2,1,2);
yyaxis left; plot(t_min,alt_km,'b','LineWidth',1.2);ylabel('Altitude [km]');
yyaxis right;plot(t_min,a_mag,'r','LineWidth',1.2);ylabel('|a| [m/s^2]');
xlabel('Time [min]');title('Altitude vs |a|  (lower alt = stronger gravity)');
legend('Altitude','|a|','Location','best');grid on;
