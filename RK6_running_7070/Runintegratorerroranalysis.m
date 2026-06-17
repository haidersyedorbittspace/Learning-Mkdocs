%% runIntegratorErrorAnalysis.m
%
%  Measures PURE INTEGRATOR ERROR: RK6 Luther (fixed 5s) vs DOP853 (adaptive).
%
%  CRITICAL DESIGN:
%  ─────────────────────────────────────────────────────────────────────────
%  The MATLAB and Orekit frames differ (GMST vs IERS 2010). If we compare
%  r_mat vs r_ork directly, the difference is dominated by FRAME mismatch
%  (~km after 12h), not integrator error (~m).
%
%  Solution: Run BOTH integrators on EXACTLY the same force model (pure
%  MATLAB accelMatlabSH). DOP853 is driven via MATLAB's ode113 (high-order
%  adaptive) as the reference. RK6 Luther is the test integrator. Both use
%  identical accelMatlabSH — same frame, same coefficients.
%
%  Integrator error = |r_rk6 - r_ode113| (same force model, different integrator)
%
%  PIPELINE:
%    RUN A : RK6 Luther fixed 5s  →  [t, r_rk6, v_rk6, a_rk6]
%    RUN B : ode113 adaptive       →  [t, r_ref, v_ref, a_ref]
%             (both use accelMatlabSH, EGM2008 70x70, no drag)
%
%    err_r = r_rk6 - r_ref        (pure integrator error)
%    err_v = v_rk6 - v_ref
%
%  ALSO COMPUTED (for reference):
%    RUN C : Orekit DOP853         →  [t, r_ork, v_ork]
%    frame_diff = r_rk6 - r_ork   (integrator + frame combined, shown separately)
% ─────────────────────────────────────────────────────────────────────────
clear; clc;

%% ── SHARED SETTINGS ──────────────────────────────────────────────────────
BASE_DIR = 'C:\Users\Orbitt16\Desktop\matlab-orekit';
gfc_file = fullfile(BASE_DIR, 'orekit-data-main', 'Potential', 'EGM2008.gfc');

jd0    = juliandate(datetime(2025,1,1,0,0,0));
r0     = [6578136.0; 0.0; 0.0];
v0     = [0.0; 7784.26; 0.0];
state0 = [r0; v0];
dt_s    = 20.0;
tspan_s = 43200.0;
t_out   = (0 : dt_s : tspan_s)';
N       = numel(t_out);

%% ── BUILD FORCE MODEL PARAMS (shared by RUN A and RUN B) ─────────────────
fprintf('Loading EGM2008 70x70...\n');
opts_p = struct();
opts_p.nmax           = 70;
opts_p.use_drag       = false;   % gravity only — no atmosphere mismatch
opts_p.use_third_body = false;
opts_p.use_srp        = false;
opts_p.h_int          = 5.0;
p = buildParamsSH(jd0, gfc_file, opts_p);

%  RHS handle: dy/dt = [v ; accelMatlabSH(t, y, p)]
f_rhs = @(t, y) [ y(4:6); accelMatlabSH(t, y, p) ];

%% ════════════════════════════════════════════════════════════════════════
%% RUN A : RK6 Luther  (fixed step 5 s)
%% ════════════════════════════════════════════════════════════════════════
fprintf('\n===== RUN A: RK6 Luther (h = %.1f s) =====\n', p.h_int);
r_rk6 = zeros(N,3); v_rk6 = zeros(N,3); a_rk6 = zeros(N,3);
y = state0(:); tc = 0;
r_rk6(1,:) = y(1:3)'; v_rk6(1,:) = y(4:6)';
a_rk6(1,:) = accelMatlabSH(0, y, p)';

tic;
for j = 2:N
    t_target = t_out(j);
    while tc < t_target - 1e-9
        step = min(p.h_int, t_target - tc);
        y    = rk6_luther_step(f_rhs, tc, y, step);
        tc   = tc + step;
    end
    r_rk6(j,:) = y(1:3)';
    v_rk6(j,:) = y(4:6)';
    a_rk6(j,:) = accelMatlabSH(tc, y, p)';
end
fprintf('RUN A done in %.2f s\n', toc);

%% ════════════════════════════════════════════════════════════════════════
%% RUN B : ode113  (high-order Adams, variable step — used as reference)
%%         same f_rhs, same p → IDENTICAL force model to RUN A
%% ════════════════════════════════════════════════════════════════════════
fprintf('\n===== RUN B: ode113 reference (tol = 1e-12) =====\n');
ode_opts = odeset('RelTol',1e-12,'AbsTol',1e-12*ones(6,1));
tic;
sol = ode113(f_rhs, [0 tspan_s], state0, ode_opts);
fprintf('RUN B done in %.2f s\n', toc);

% Sample reference at the same output times
xy_ref = deval(sol, t_out);        % [6 x N]
r_ref  = xy_ref(1:3,:)';           % [N x 3]
v_ref  = xy_ref(4:6,:)';
a_ref  = zeros(N,3);
for k = 1:N
    a_ref(k,:) = accelMatlabSH(t_out(k), xy_ref(:,k), p)';
end

%% ════════════════════════════════════════════════════════════════════════
%% RUN C : Orekit DOP853  (for frame-difference reference)
%% ════════════════════════════════════════════════════════════════════════
fprintf('\n===== RUN C: Orekit DOP853 =====\n');
startup;
opts_ork = struct();
opts_ork.gravity_degree  = 70;  opts_ork.gravity_order   = 70;
opts_ork.use_drag        = false; opts_ork.use_srp         = false;
opts_ork.use_third_body  = false; opts_ork.use_relativity  = false;
opts_ork.use_solid_tides = false; opts_ork.use_ocean_tides = false;
opts_ork.iers_convention = '2010'; opts_ork.integrator = 'DOP853';
opts_ork.min_step_s = 0.001; opts_ork.max_step_s = 300.0;
opts_ork.position_tol_m = 1e-3;
opts_ork.mass_kg = 100.0; opts_ork.Cd = 2.2; opts_ork.Cr = 1.8;
opts_ork.area_drag_m2 = 1.0; opts_ork.area_srp_m2 = 1.0;
tic;
[~, state_ork, ~] = propagateOrbit(jd0, state0, dt_s, tspan_s, opts_ork);
fprintf('RUN C done in %.2f s\n', toc);
r_ork = state_ork(:,1:3);
v_ork = state_ork(:,4:6);

%% ════════════════════════════════════════════════════════════════════════
%% INTEGRATOR ERROR  (RUN A - RUN B, same force model)
%% ════════════════════════════════════════════════════════════════════════
err_r = r_rk6 - r_ref;
err_v = v_rk6 - v_ref;
err_a = a_rk6 - a_ref;

err_r_mag = vecnorm(err_r,2,2);
err_v_mag = vecnorm(err_v,2,2);
err_a_mag = vecnorm(err_a,2,2);

%% FRAME DIFFERENCE  (RUN A - RUN C, integrator + frame)
fdiff_r     = r_rk6 - r_ork;
fdiff_r_mag = vecnorm(fdiff_r,2,2);

t_min = t_out/60;

%% ── Console summary ──────────────────────────────────────────────────────
fprintf('\n============================================================\n');
fprintf('INTEGRATOR ERROR: RK6 Luther (5s) vs ode113 (1e-12)\n');
fprintf('Force model: EGM2008 70x70, gravity only, same MATLAB model\n');
fprintf('============================================================\n');
fprintf('               mean              max\n');
fprintf('  |err_r| [m]      %12.6f   %12.6f\n', mean(err_r_mag), max(err_r_mag));
fprintf('  |err_v| [m/s]    %12.8f   %12.8f\n', mean(err_v_mag), max(err_v_mag));
fprintf('  |err_a| [m/s2]   %12.4e   %12.4e\n', mean(err_a_mag), max(err_a_mag));
fprintf('------------------------------------------------------------\n');
fprintf('FRAME DIFF (RK6 vs Orekit DOP853, different frames):\n');
fprintf('  |Δr| mean [m]    %12.2f   max %12.2f\n', mean(fdiff_r_mag), max(fdiff_r_mag));
fprintf('============================================================\n\n');

fprintf('%-8s | %-12s %-12s %-12s | %-12s %-12s\n', ...
    't[s]','err_rx[m]','err_ry[m]','err_rz[m]','|err_r|[m]','|err_v|[m/s]');
fprintf('%s\n',repmat('-',1,78));
sp = max(1,floor(N/10));
for k = 1:sp:N
    fprintf('%8.1f | %+12.6f %+12.6f %+12.6f | %12.6f %12.8f\n', ...
        t_out(k), err_r(k,1),err_r(k,2),err_r(k,3), ...
        err_r_mag(k), err_v_mag(k));
end

%% ── Figure 1: Integrator error (RK6 vs ode113) ───────────────────────────
figure('Name','Integrator Error RK6 vs ode113','NumberTitle','off','Color','w');
subplot(2,2,1);
plot(t_min,err_r(:,1),'r',t_min,err_r(:,2),'g',t_min,err_r(:,3),'b','LineWidth',1.2);
xlabel('Time [min]'); ylabel('err_r [m]'); grid on;
title('Position Integrator Error (components)');
legend('x','y','z');

subplot(2,2,2);
plot(t_min,err_r_mag,'k','LineWidth',1.4); grid on;
xlabel('Time [min]'); ylabel('|err_r| [m]');
title(sprintf('|err_r|  mean=%.3f m  max=%.3f m',mean(err_r_mag),max(err_r_mag)));

subplot(2,2,3);
semilogy(t_min,max(err_r_mag,1e-12),'k','LineWidth',1.4); grid on;
xlabel('Time [min]'); ylabel('|err_r| [m] log');
title('Position Error (log scale)');

subplot(2,2,4);
plot(t_min,err_v_mag,'m','LineWidth',1.4); grid on;
xlabel('Time [min]'); ylabel('|err_v| [m/s]');
title(sprintf('|err_v|  mean=%.4e m/s',mean(err_v_mag)));

sgtitle('INTEGRATOR ERROR: RK6 Luther (5s) vs ode113 (1e-12) — EGM2008 70x70');

%% ── Figure 2: Frame difference (RK6 MATLAB vs Orekit DOP853) ────────────
figure('Name','Frame Difference','NumberTitle','off','Color','w');
subplot(2,1,1);
plot(t_min,fdiff_r(:,1),'r',t_min,fdiff_r(:,2),'g',t_min,fdiff_r(:,3),'b','LineWidth',1.2);
xlabel('Time [min]'); ylabel('\Deltar [m]'); grid on;
title('RK6(MATLAB) - DOP853(Orekit): GMST vs IERS frame + integrator difference');
legend('x','y','z');

subplot(2,1,2);
semilogy(t_min,max(fdiff_r_mag,1e-3),'k','LineWidth',1.4); grid on;
xlabel('Time [min]'); ylabel('|\Deltar| [m] log');
title(sprintf('|frame diff|  max=%.0f m  (dominated by GMST vs IERS, not integrator)',max(fdiff_r_mag)));
sgtitle('Frame Difference: MATLAB GMST vs Orekit IERS 2010');

%% ── Figure 3: Acceleration error ────────────────────────────────────────
figure('Name','Acceleration Error','NumberTitle','off','Color','w');
subplot(2,1,1);
plot(t_min,err_a(:,1),'r',t_min,err_a(:,2),'g',t_min,err_a(:,3),'b','LineWidth',1.2);
xlabel('Time [min]'); ylabel('err_a [m/s²]'); grid on;
title('Acceleration Error RK6 vs ode113 (same force model)');
legend('x','y','z');

subplot(2,1,2);
semilogy(t_min,max(err_a_mag,1e-20),'k','LineWidth',1.4); grid on;
xlabel('Time [min]'); ylabel('|err_a| [m/s²] log');
title(sprintf('|err_a| mean=%.2e  max=%.2e m/s²',mean(err_a_mag),max(err_a_mag)));
sgtitle('Integrator Acceleration Error: RK6 vs ode113');

%% ── Figure 4: Summary comparison ────────────────────────────────────────
figure('Name','Error Summary','NumberTitle','off','Color','w');
subplot(3,1,1);
semilogy(t_min,max(err_r_mag,1e-12),'b','LineWidth',1.4); hold on;
semilogy(t_min,max(fdiff_r_mag,1e-3),'r--','LineWidth',1.4); grid on;
xlabel('Time [min]'); ylabel('|err_r| [m] log');
legend('RK6 vs ode113 (integrator only)','RK6 vs Orekit (integrator + frame)');
title('Position Error Comparison');

subplot(3,1,2);
plot(t_min,err_r_mag,'b','LineWidth',1.4); grid on;
xlabel('Time [min]'); ylabel('|err_r| [m]');
title(sprintf('Integrator Error Only: RK6-ode113  max=%.3f m',max(err_r_mag)));

subplot(3,1,3);
plot(t_min,err_v_mag,'b','LineWidth',1.4); grid on;
xlabel('Time [min]'); ylabel('|err_v| [m/s]');
title(sprintf('Velocity Error: RK6-ode113  max=%.4e m/s',max(err_v_mag)));
sgtitle('Integrator Error Summary (EGM2008 70x70, gravity only, 12h LEO)');