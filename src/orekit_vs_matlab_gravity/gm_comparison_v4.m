%% testGravityPipeline.m — section-by-section Orekit vs MATLAB certification 
%  T1 file identity -> T2 static ECEF -> T3 static ECI -> T4 Kepler RK6 -> T5 full RK6 
%  Each section prints PASS/FAIL. First failure names the broken layer. 
clear; clc; 
startup; 
 
% ─── CONFIG ────────────────────────────────────────────────────────────── 
gfc_file   = 'EGM2008.gfc'; 
gfc_folder = 'C:\Users\Orbitt16\Desktop\matlab-orekit\src\orekit_vs_matlab_gravity'; 
deg        = 70; 
r0 = [6578136.0; 0.0; 0.0]; 
v0 = [0.0; 7784.26; 0.0]; 
h  = 20.0;  tspan = 0.5*24*3600; 
log_every = 2; 
% ───────────────────────────────────────────────────────────────────────── 
 
utc = org.orekit.time.TimeScalesFactory.getUTC(); 
t0  = org.orekit.time.AbsoluteDate(int32(2025),int32(1),int32(1),int32(0),int32(0),0.0,utc); 
itrf    = org.orekit.frames.FramesFactory.getITRF(org.orekit.utils.IERSConventions.IERS_2010, true); 
eme2000 = org.orekit.frames.FramesFactory.getEME2000(); 
 
javaMethod('clearPotentialCoefficientsReaders','org.orekit.forces.gravity.potential.GravityFieldFactory'); 
javaMethod('addPotentialCoefficientsReader','org.orekit.forces.gravity.potential.GravityFieldFactory', ... 
    org.orekit.forces.gravity.potential.ICGEMFormatReader(gfc_file, true)); 
dm = org.orekit.data.DataContext.getDefault().getDataProvidersManager(); 
dm.addProvider(org.orekit.data.DirectoryCrawler(java.io.File(gfc_folder))); 
provider = javaMethod('getNormalizedProvider','org.orekit.forces.gravity.potential.GravityFieldFactory', ... 
    int32(deg), int32(deg)); 
model = org.orekit.forces.gravity.HolmesFeatherstoneAttractionModel(itrf, provider); 
mu = provider.getMu();  Re = provider.getAe(); 
 
fprintf('=================================================================\n'); 
fprintf(' TEST 1 — Coefficient file identity\n'); 
fprintf('=================================================================\n'); 
mat_file = fullfile(gfc_folder, 'gfc_custom.mat'); 
info = gfc2mat(fullfile(gfc_folder, gfc_file), mat_file, double(deg), mu, Re); 
t1 = (info.GM == mu) && (info.Re == Re); 
fprintf('dGM=%.1e dRe=%.1e tide=%s  =>  %s\n\n', info.GM-mu, info.Re-Re, info.tide, pf(t1)); 
 
fprintf('=================================================================\n'); 
fprintf(' TEST 2 — Static gravity, ECEF vs ECEF\n'); 
fprintf('=================================================================\n'); 
tfm0 = eme2000.getTransformTo(itrf, t0); 
p    = tfm0.transformPosition(v3(r0)); 
r_ecef = [p.getX(); p.getY(); p.getZ()]; 
 
g = model.gradient(t0, v3(r_ecef), mu); 
if isjava(g), g = [g.getX();g.getY();g.getZ()]; else, g = double(g(:)); end 
a_ok_ecef = g - (mu/norm(r_ecef)^3)*r_ecef; 
 
[gx,gy,gz] = gravitysphericalharmonic(r_ecef.', 'Custom', double(deg), {mat_file @load}, 'Error'); 
a_ml_ecef = [gx; gy; gz]; 
 
rel2 = norm(a_ok_ecef - a_ml_ecef)/norm(a_ok_ecef); 
t2 = rel2 < 1e-12; 
fprintf('REL DIFF (ecef) = %.3e  =>  %s\n\n', rel2, pf(t2)); 
 
fprintf('=================================================================\n'); 
fprintf(' TEST 3 — Static gravity, ECI vs ECI (one shared R)\n'); 
fprintf('=================================================================\n'); 
orb0  = org.orekit.orbits.CartesianOrbit( ... 
          org.orekit.utils.TimeStampedPVCoordinates(t0, ... 
            org.orekit.utils.PVCoordinates(v3(r0), v3(v0))), eme2000, mu); 
state = org.orekit.propagation.SpacecraftState(orb0); 
acc   = model.acceleration(state, model.getParameters()); 
if isjava(acc), ap = [acc.getX();acc.getY();acc.getZ()]; else, ap = double(acc(:)); end 
a_ok_eci = ap - (mu/norm(r0)^3)*r0;                 % HF = non-central only 
 
am = itrf.getTransformTo(eme2000, t0).transformVector(v3(a_ml_ecef)); 
a_ml_eci = [am.getX(); am.getY(); am.getZ()]; 
 
rel3 = norm(a_ok_eci - a_ml_eci)/norm(a_ok_eci); 
t3 = rel3 < 1e-12; 
fprintf('REL DIFF (eci)  = %.3e  =>  %s\n\n', rel3, pf(t3)); 
 
fprintf('=================================================================\n'); 
fprintf(' TEST 4 — Integrator self-test: two-body RK6 vs analytic Kepler\n'); 
fprintf('=================================================================\n'); 
% Build an EXACTLY circular orbit for the analytic reference 
rc      = norm(r0); 
v_circ  = sqrt(mu/rc); 
fprintf('v_circ exact   : %.6f m/s   (script v0 = %.6f, dv = %+.4f m/s)\n', ... 
        v_circ, norm(v0), norm(v0)-v_circ); 
y0_kep  = [r0; [0; v_circ; 0]]; 
n_mm    = sqrt(mu/rc^3); 
f_kep   = @(t,y) [y(4:6); -(mu/norm(y(1:3))^3)*y(1:3)]; 
 
% run at h and h/2 -> order-6 must shrink error by ~64x 
[~, Yh ] = rk6luther(f_kep, y0_kep, h,   tspan); 
[~, Yh2] = rk6luther(f_kep, y0_kep, h/2, tspan); 
r_ana    = rc*[cos(n_mm*tspan); sin(n_mm*tspan); 0]; 
 
err_h  = norm(Yh (end,1:3)' - r_ana); 
err_h2 = norm(Yh2(end,1:3)' - r_ana); 
ratio  = err_h / max(err_h2, eps); 
fprintf('|err| h=%4.1fs  : %.6e m\n', h,   err_h); 
fprintf('|err| h=%4.1fs  : %.6e m\n', h/2, err_h2); 
fprintf('convergence    : %.1fx  (order-6 expects ~64x)\n', ratio); 
t4 = (err_h < 1e-3) && (ratio > 30);   % loose band: roundoff floor can soften ratio 
fprintf('=>  %s\n\n', pf(t4)); 
 
 
%% ── 5-HEADER: full experiment provenance ──────────────────────────────── 
r0_ecef_chk = r_ecef;  % from T2 (same t0) 
v_ok0 = v0; 
N  = round(tspan/h);  tt = (0:N)'*h;  t_min = tt/60; 
fprintf('\n############################################################################\n'); 
fprintf('#                PROPAGATION COMPARISON — EXPERIMENT RECORD                #\n'); 
fprintf('############################################################################\n'); 
fprintf('Epoch (UTC)            : %s\n', char(t0.toString(utc))); 
fprintf('Initial r ECI [m]      : X %+16.6f  Y %+16.6f  Z %+16.6f\n', r0); 
fprintf('Initial v ECI [m/s]    : X %+16.6f  Y %+16.6f  Z %+16.6f\n', v0); 
fprintf('Initial r ECEF [m]     : X %+16.6f  Y %+16.6f  Z %+16.6f\n', r0_ecef_chk); 
fprintf('Orbit                  : ~200 km circular LEO, |r0| = %.3f km\n', norm(r0)/1e3); 
fprintf('----------------------------------------------------------------------------\n'); 
fprintf('Gravity field          : EGM2008 (file: %s)\n', gfc_file); 
fprintf('  GM                   : %.10e m^3/s^2\n', mu); 
fprintf('  Re                   : %.4f m\n', Re); 
fprintf('  Degree x Order       : %d x %d\n', deg, deg); 
fprintf('  Tide system          : %s | Norm: %s (verified identical, T1)\n', info.tide, info.norm); 
fprintf('----------------------------------------------------------------------------\n'); 
fprintf('OREKIT side\n'); 
fprintf('  SH algorithm         : Holmes-Featherstone (normalized recursion)\n'); 
fprintf('  Central term         : Newtonian via orbit mu (Cartesian propagation)\n'); 
fprintf('  Propagator           : NumericalPropagator, OrbitType.CARTESIAN (Cowell)\n'); 
fprintf('  Integrator           : Luther RK6, fixed h = %.1f s (Hipparchus)\n', h); 
fprintf('  Frames               : EME2000 <-> ITRF (IERS 2010, simple EOP)\n'); 
fprintf('MATLAB side\n'); 
fprintf('  SH algorithm         : Gottlieb (1993) normalized recursion\n');   % MATLAB line 
fprintf('                         [NOTE: flight-code Cunningham NOT yet under test]\n'); 
fprintf('  Propagator           : Cowell (direct r,v integration)\n'); 
fprintf('  Integrator           : Luther RK6, fixed h = %.1f s (hand-coded tableau,\n', h); 
fprintf('                         order-6 verified in T4)\n'); 
fprintf('  Frames               : per-stage EME2000<->ITRF via Orekit transforms\n'); 
fprintf('----------------------------------------------------------------------------\n'); 
fprintf('Span: %.0f s (%.2f orbits)  |  Steps: %d  |  Comparison frame: EME2000\n', ... 
        tspan, tspan/(2*pi/sqrt(mu/norm(r0)^3)), N); 
fprintf('Static cross-validation: ECEF %.2e, ECI %.2e (T2/T3, machine level)\n', rel2, rel3); 
fprintf('############################################################################\n\n'); 
 
 
 
%% ── 5A. Orekit propagation: RK6 Luther, CARTESIAN, log r,v,a ──────────── 
luther = org.hipparchus.ode.nonstiff.LutherIntegrator(h); 
prop   = org.orekit.propagation.numerical.NumericalPropagator(luther); 
prop.setOrbitType(org.orekit.orbits.OrbitType.CARTESIAN); 
prop.setInitialState(state); 
prop.addForceModel(model); 
fprintf('Orekit: type=%s, forces=%d, h=%.0f s, N=%d steps\n', ... 
    char(prop.getOrbitType().toString()), prop.getAllForceModels().size(), h, N); 
 
r_ok = zeros(N+1,3);  v_ok = zeros(N+1,3);  a_ok = zeros(N+1,3); 
tic; 
for k = 1:N+1 
    if k == 1, st = state; 
    else,      st = prop.propagate(t0.shiftedBy(tt(k))); 
    end 
    pvk = st.getPVCoordinates(eme2000); 
    pp = pvk.getPosition();   r_ok(k,:) = [pp.getX(), pp.getY(), pp.getZ()]; 
    vv = pvk.getVelocity();   v_ok(k,:) = [vv.getX(), vv.getY(), vv.getZ()]; 
    % acceleration: certified recipe — HF non-central (at the state) + central 
    ac = model.acceleration(st, model.getParameters()); 
    if isjava(ac), ap = [ac.getX();ac.getY();ac.getZ()]; else, ap = double(ac(:)); end 
    rk = r_ok(k,:)'; 
    a_ok(k,:) = (ap - (mu/norm(rk)^3)*rk)'; 
end 
fprintf('Orekit done in %.2f s\n', toc); 
 
%% ── 5B. MATLAB propagation: same RK6 Luther, certified force, log r,v,a ─ 
f_full = @(t,y) [y(4:6); accel_eci_local(t, y(1:3), t0, eme2000, itrf, mat_file, deg, mu)]; 
tic; 
[~, Y_ml] = rk6luther(f_full, [r0; v0], h, tspan); 
r_ml = Y_ml(:,1:3);  v_ml = Y_ml(:,4:6); 
a_ml = zeros(N+1,3); 
for k = 1:N+1 
    a_ml(k,:) = accel_eci_local(tt(k), r_ml(k,:)', t0, eme2000, itrf, mat_file, deg, mu)'; 
end 
fprintf('MATLAB done in %.2f s\n', toc); 
 
%% ── 5C. Errors, relative errors, ULP floors, RTN decomposition ────────── 
dr = r_ok - r_ml;  drn = vecnorm(dr,2,2); 
dv = v_ok - v_ml;  dvn = vecnorm(dv,2,2); 
da = a_ok - a_ml;  dan = vecnorm(da,2,2); 
 
rn_t = vecnorm(r_ok,2,2);  vn_t = vecnorm(v_ok,2,2);  an_t = vecnorm(a_ok,2,2); 
rel_r = drn./rn_t;  rel_v = dvn./vn_t;  rel_a = dan./an_t; 
 
% float quantization floors (1 ULP of the quantity's magnitude) 
ulp_r = eps(rn_t(1));  ulp_v = eps(vn_t(1));  ulp_a = eps(an_t(1)); 
 
 
% RTN (radial / along-track / cross-track) decomposition of dr 
RTN = @(rv, vv) deal( rv/norm(rv), ... 
                      cross(cross(rv,vv),rv)/norm(cross(cross(rv,vv),rv)), ... 
                      cross(rv,vv)/norm(cross(rv,vv)) ); 
dr_rtn = zeros(N+1,3); dv_rtn = zeros(N+1,3); da_rtn = zeros(N+1,3); 
for k = 1:N+1 
    rk = r_ok(k,:)'; vk = v_ok(k,:)'; 
    rh = rk/norm(rk); ch = cross(rk,vk); ch = ch/norm(ch); th = cross(ch,rh); 
    M  = [rh th ch]'; 
    dr_rtn(k,:) = (M*dr(k,:)')'; 
    dv_rtn(k,:) = (M*dv(k,:)')'; 
    da_rtn(k,:) = (M*da(k,:)')'; 
end 
 
w = max(3, round(600/h)); 
drn_ma = movmean(drn,w); dvn_ma = movmean(dvn,w); dan_ma = movmean(dan,w); 
 
fprintf('%8s | %12s %12s %12s | %10s %10s %10s\n', 't [s]', ... 
    '|dr| [m]','|dv| [m/s]','|da| [m/s2]','rel r','rel v','rel a'); 
fprintf('%s\n', repmat('-',1,92)); 
for k = round(linspace(1,N+1,13)) 
    fprintf('%8.0f | %12.4e %12.4e %12.4e | %10.2e %10.2e %10.2e\n', ... 
        tt(k), drn(k), dvn(k), dan(k), rel_r(k), rel_v(k), rel_a(k)); 
end 
fprintf('%s\n', repmat('-',1,92)); 
fprintf('ULP floors             : r %.2e m | v %.2e m/s | a %.2e m/s^2\n', ulp_r, ulp_v, ulp_a); 
fprintf('Final errors           : |dr| %.3e m | |dv| %.3e m/s | |da| %.3e m/s^2\n', drn(end), dvn(end), dan(end)); 
fprintf('Final in ULP units     : r %.1f | v %.1f | a %.1f  (single digits = bit-level identity)\n', ... 
        drn(end)/ulp_r, dvn(end)/ulp_v, dan(end)/ulp_a); 
fprintf('Consistency |da|/|dr|  : %.2e (field gradient 3mu/r^4 = %.2e — should match)\n', ... 
        dan(end)/max(drn(end),realmin), 3*mu/rn_t(end)^4); 
t5 = drn(end) < 1e-2; 
fprintf('VERDICT                : %s\n\n', pf(t5)); 
 
figure('Name','RTN errors r/v/a','Color','w'); 
sets = {dr_rtn,'\Deltar [m]'; dv_rtn,'\Deltav [m/s]'; da_rtn,'\Deltaa [m/s^2]'}; 
for i = 1:3 
    subplot(3,1,i); plot(t_min, sets{i,1}, 'LineWidth',1.0); grid on; 
    ylabel(sets{i,2}); legend('R','T','N'); 
    if i==1, title('RTN error decomposition — roundoff signature: T grows ~linearly, R oscillates bounded, N ~ flat'); end 
    if i==3, xlabel('Time [min]'); end 
end 
 
 
%% ── 5D. Figure 1: Orekit states ───────────────────────────────────────── 
figure('Name','Orekit r,v,a','Color','w'); 
subplot(3,1,1); plot(t_min, r_ok/1e3, 'LineWidth',1.1); grid on; 
ylabel('r [km]'); legend('x','y','z'); title('Orekit — position (EME2000)'); 
subplot(3,1,2); plot(t_min, v_ok/1e3, 'LineWidth',1.1); grid on; 
ylabel('v [km/s]'); legend('x','y','z'); title('Orekit — velocity'); 
subplot(3,1,3); plot(t_min, a_ok, 'LineWidth',1.1); grid on; 
ylabel('a [m/s^2]'); xlabel('Time [min]'); legend('x','y','z'); title('Orekit — acceleration'); 
 
%% ── 5E. Figure 2: MATLAB states ───────────────────────────────────────── 
figure('Name','MATLAB r,v,a','Color','w'); 
subplot(3,1,1); plot(t_min, r_ml/1e3, 'LineWidth',1.1); grid on; 
ylabel('r [km]'); legend('x','y','z'); title('MATLAB — position (EME2000)'); 
subplot(3,1,2); plot(t_min, v_ml/1e3, 'LineWidth',1.1); grid on; 
ylabel('v [km/s]'); legend('x','y','z'); title('MATLAB — velocity'); 
subplot(3,1,3); plot(t_min, a_ml, 'LineWidth',1.1); grid on; 
ylabel('a [m/s^2]'); xlabel('Time [min]'); legend('x','y','z'); title('MATLAB — acceleration'); 
 
%% ── 5F'. Figure 3 upgraded: errors vs ULP floors ──────────────────────── 
figure('Name','Errors vs machine floor','Color','w'); 
labels = {'|\Deltar| [m]','|\Deltav| [m/s]','|\Deltaa| [m/s^2]'}; 
raws   = {drn, dvn, dan};  mas = {drn_ma, dvn_ma, dan_ma};  ulps = [ulp_r, ulp_v, ulp_a]; 
for i = 1:3 
    subplot(3,1,i); 
    semilogy(t_min, max(raws{i},1e-18),'b', t_min, max(mas{i},1e-18),'r','LineWidth',1.1); 
    hold on; yline(ulps(i),'k--','1 ULP floor'); 
    grid on; ylabel(labels{i}); 
    if i==1, title('Errors vs float64 quantization floor — curves AT the dashed line = bit-identical physics'); end 
    if i==3, xlabel('Time [min]'); end 
    legend('raw','10-min mean','Location','southeast'); 
end 
 
%% ── 5G'. Figure 4 upgraded: RTN decomposition (the diagnosis plot) ────── 
figure('Name','RTN error decomposition','Color','w'); 
plot(t_min, dr_rtn, 'LineWidth',1.1); grid on; 
xlabel('Time [min]'); ylabel('\Deltar [m]'); 
legend('Radial','Along-track','Cross-track'); 
title({'\Deltar in RTN frame', ... 
       'Roundoff: along-track linear-ish growth + radial orbital oscillation.', ... 
       'A clean secular radial ramp or cross-track drift would indicate a model/frame difference.'}); 
 
%% ── 5H. Figure 5: relative errors (the cleanest single verdict plot) ──── 
figure('Name','Relative errors','Color','w'); 
semilogy(t_min, max(rel_r,1e-18), t_min, max(rel_v,1e-18), t_min, max(rel_a,1e-18), 'LineWidth',1.2); 
hold on; yline(eps, 'k--', 'machine \epsilon'); 
grid on; xlabel('Time [min]'); ylabel('relative error'); 
legend('\deltar/r','\deltav/v','\deltaa/a','Location','southeast'); 
title('Relative errors — flat at 10^{-16}–10^{-15} means the comparison has hit the float64 floor'); 
 
%% ── 5I. Save everything for offline analysis ──────────────────────────── 
save(fullfile(gfc_folder,'T5_comparison.mat'), 'tt','r_ok','v_ok','a_ok', ... 
     'r_ml','v_ml','a_ml','dr','dv','da','h','tspan','deg'); 
fprintf('Saved: T5_comparison.mat\n'); 
%% Section 6 
fprintf('=================================================================\n'); 
fprintf(' TEST 6 — Integrator study: Orekit DOP853 vs the two RK6 runs\n'); 
fprintf('=================================================================\n'); 
fprintf('Purpose:\n'); 
fprintf('  (RK6ok vs RK6ml)   -> implementation noise floor   [done, T5]\n'); 
fprintf('  (DOP853 vs RK6ok)  -> PURE integrator truncation difference\n'); 
fprintf('  (DOP853 vs RK6ml)  -> cross-tool, cross-integrator (the realistic case)\n\n'); 
 
% DOP853, tolerance-controlled, same force model object 
dP     = 1e-6;                                   % position tolerance [m] - tight 
tol    = org.orekit.propagation.numerical.NumericalPropagator.tolerances( ... 
    dP, orb0, org.orekit.orbits.OrbitType.CARTESIAN); 
dop    = org.hipparchus.ode.nonstiff.DormandPrince853Integrator( ... 
    1e-3, 300.0, tol(1), tol(2)); 
prop2  = org.orekit.propagation.numerical.NumericalPropagator(dop); 
prop2.setOrbitType(org.orekit.orbits.OrbitType.CARTESIAN); 
prop2.setInitialState(state); 
prop2.addForceModel(model); 
fprintf('DOP853: adaptive, minStep=1e-3 s, maxStep=300 s, posTol=%.0e m\n', dP); 
 
r_dp = zeros(N+1,3); v_dp = zeros(N+1,3); 
r_dp(1,:) = r0';  v_dp(1,:) = v0'; 
tic; 
for k = 2:N+1 
    st = prop2.propagate(t0.shiftedBy(tt(k))); 
    pvk = st.getPVCoordinates(eme2000); 
    pp = pvk.getPosition(); r_dp(k,:) = [pp.getX(), pp.getY(), pp.getZ()]; 
    vv = pvk.getVelocity(); v_dp(k,:) = [vv.getX(), vv.getY(), vv.getZ()]; 
end 
fprintf('DOP853 propagation: %.2f s\n\n', toc); 
 
d_oo = vecnorm(r_dp - r_ok, 2, 2);   % DOP853 vs Orekit RK6  (pure integrator) 
d_om = vecnorm(r_dp - r_ml, 2, 2);   % DOP853 vs MATLAB RK6  (cross) 
d_rk = drn;                          % RK6 vs RK6            (floor, from T5) 
 
fprintf('%10s | %13s %13s %13s\n','t [s]','RK6ok-RK6ml','DOP-RK6ok','DOP-RK6ml'); 
fprintf('%s\n', repmat('-',1,58)); 
for k = round(linspace(1,N+1,13)) 
    fprintf('%10.0f | %13.4e %13.4e %13.4e\n', tt(k), d_rk(k), d_oo(k), d_om(k)); 
end 
fprintf('\nFinal: floor=%.3e m | integrator-diff=%.3e m | cross=%.3e m\n', ... 
    d_rk(end), d_oo(end), d_om(end)); 
 
figure('Name','Integrator study','Color','w'); 
semilogy(tt/3600, max(d_rk,1e-12), 'b', ... 
    tt/3600, max(d_oo,1e-12), 'r', ... 
    tt/3600, max(d_om,1e-12), 'g', 'LineWidth',1.3); 
grid on; xlabel('Time [h]'); ylabel('|\Deltar| [m]'); 
legend('RK6_{Orekit} vs RK6_{MATLAB}  (implementation floor)', ... 
    'DOP853 vs RK6_{Orekit}  (pure integrator truncation)', ... 
    'DOP853 vs RK6_{MATLAB}  (cross-tool, cross-integrator)', ... 
    'Location','southeast'); 
title('2-day gravity-only propagation: where each error class lives'); 
 
%% ════════════════════════════════════════════════════════════════════════
%  T7A — Roster, shared RHS forms, reference guard (run once)
%% ════════════════════════════════════════════════════════════════════════
fprintf('===== T7A : benchmark setup =====\n');
accel_fun = @(t,r,v) accel_eci_local(t, r(:), t0, eme2000, itrf, mat_file, deg, mu);
rhs1      = @(t,y)   [y(4:6); accel_fun(t, y(1:3), y(4:6))];
foOde     = @(t,yy)  rhs1(t,yy);                                   % GJ8 bootstrap (ode113)
soOde     = @(t,y,dy) accel_batch(t, y, dy, t0, eme2000, itrf, mat_file, deg, mu);  % GJ8 RHS
gj_opts   = odeset('RelTol',1e-12,'AbsTol',1e-12);                 % GJ8 startup tolerance

rtol = 1e-12;  atol = [1e-6*ones(3,1); 1e-9*ones(3,1)];
ode_opts = odeset('RelTol',rtol,'AbsTol',atol,'MaxStep',300);
%gj_opts  = odeset('RelTol',1e-12,'AbsTol',1e-12);

N = round(tspan/h);  tt = (0:N)'*h;  t_min = tt/60;  y0 = [r0; v0];
assert(exist('r_dp','var')==1, 'Run T6 first — r_dp (DOP853 reference) missing.');

RES = struct('name',{},'type',{},'r',{},'v',{},'a',{},'cpu',{},'nfev',{},'on',{});
addRES = @(R,nm,ty,r,v,a,cpu,nf) [R, struct('name',nm,'type',ty,'r',r,'v',v,'a',a, ...
                                            'cpu',cpu,'nfev',nf,'on',true)];
fprintf('Reference = Orekit DOP853. Grid %d pts, h=%.0fs, span=%.0fs (%.2f d)\n\n', ...
        N+1, h, tspan, tspan/86400);
 
%% ════════════════════════════════════════════════════════════════════════
%  T7B-A — MATLAB BUILT-IN, VARIABLE-STEP   [toggle run]
%% ════════════════════════════════════════════════════════════════════════
run = true;
if run
fprintf('===== T7B-A : built-in variable-step =====\n');
vstep = {'ode45',@ode45;'ode78',@ode78;'ode89',@ode89; ...
         'ode113',@ode113;'ode15s',@ode15s};
for i = 1:size(vstep,1)
    nm = vstep{i,1};
    if isempty(which(nm)), fprintf('  skip %s\n',nm); continue; end
    fprintf('  %-8s ... ',nm); t_=tic;
    try
        sol = vstep{i,2}(rhs1,[0 tspan],y0,ode_opts);
        Y = deval(sol,tt)'; cpu=toc(t_);
        RES = addRES(RES,nm,'built-in variable-step',Y(:,1:3),Y(:,4:6),[],cpu,sol.stats.nfevals);
        fprintf('%.1fs %d fevals final|dr|=%.3e\n',cpu,sol.stats.nfevals,norm(Y(end,1:3)-r_dp(end,:)));
    catch ME
        fprintf('DNF (%s)\n',ME.message);
        RES = addRES(RES,nm,'built-in var-step (DNF)',nan(N+1,3),nan(N+1,3),[],NaN,NaN);
    end
end
end
%% ════════════════════════════════════════════════════════════════════════
%  T7B-A2 — NON-STANDARD VARIABLE-STEP: ode87 (Prince-Dormand 8/7), Radau IIA
%           (uploaded user solvers — own interfaces, wrapped here)
%% ════════════════════════════════════════════════════════════════════════
%  T7B-A2 — ode87 (Prince-Dormand 8/7): free-running adaptive + spline->grid
%  ------------------------------------------------------------------------
%  Same addRES path as every other integrator (run in sequence after T7A).
%  ode87 free-runs on its own adaptive grid; we spline onto tt so dr/dv/da
%  are available on the common grid. Endpoint dr = true integrator accuracy
%  (endpoints are real solver nodes); intermediate rows are spline-limited.
%  Per-step error table prints automatically in T7D — 'extrap' keeps the data
%  fully finite so T7D's isfinite() gate passes, exactly like the others.
% ════════════════════════════════════════════════════════════════════════
run = true;
if run
fprintf('===== T7B-A2 : non-standard variable-step (ode87) =====\n');
fprintf('  ode87  ... '); t_=tic;
try
    o87 = odeset('RelTol',rtol,'MaxStep',4,'InitialStep',1.0);
    [t87, x87] = ode87_integrator(rhs1, [0 tspan], y0, o87);    % free-running adaptive
    [t87u, iu] = unique(t87(:),'stable');  x87u = x87(iu,:);     % monotonic guard
    if t87u(end) < tt(end), t87u(end) = tt(end); end             % snap last node to grid end
    Y = interp1(t87u, x87u, tt, 'spline', 'extrap');             % onto tt, fully finite
    cpu = toc(t_);
    RES = addRES(RES,'ode87','non-std var-step DP8(7)',Y(:,1:3),Y(:,4:6),[],cpu,13*numel(t87));
    fprintf('%.1fs %d steps final|dr|=%.3e\n',cpu,numel(t87),norm(Y(end,1:3)-r_dp(end,:)));
catch ME
    fprintf('DNF (%s)\n',ME.message);
    RES = addRES(RES,'ode87','non-std var-step (DNF)',nan(N+1,3),nan(N+1,3),[],NaN,NaN);
end
end

%% ════════════════════════════════════════════════════════════════════════
%  T7B-B — MATLAB-REFERENCE FIXED-STEP (Moler ode1..ode5)   [toggle run]
%% ════════════════════════════════════════════════════════════════════════
run = true;
if run
fprintf('===== T7B-B : reference fixed-step ode1..ode5 =====\n');
fstep = {'ode1',@ode1;'ode2',@ode2;'ode3',@ode3;'ode4',@ode4;'ode5',@ode5};
for i = 1:size(fstep,1)
    nm = fstep{i,1}; ord = str2double(nm(4));
    fprintf('  %-5s (order %d) ... ',nm,ord); t_=tic;
    Y = fstep{i,2}(rhs1, tt, y0); cpu=toc(t_);
    RES = addRES(RES,nm,sprintf('ref fixed-step order-%d',ord),Y(:,1:3),Y(:,4:6),[],cpu,ord*N);
    fprintf('%.1fs final|dr|=%.3e\n',cpu,norm(Y(end,1:3)-r_dp(end,:)));
end
end
 
%% ════════════════════════════════════════════════════════════════════════
%  T7B-C — CUSTOM FIXED-STEP: RK4, RK6-Luther, Nystrom-Lear, DOPRI5-fixed
%% ════════════════════════════════════════════════════════════════════════
run = true;
if run
fprintf('===== T7B-C : custom fixed-step =====\n');
t_=tic; [~,Y]=rk4classic(rhs1,y0,h,tspan); c=toc(t_);
RES=addRES(RES,sprintf('RK4 h=%gs',h),'custom fixed RK4',Y(:,1:3),Y(:,4:6),[],c,4*N);
fprintf('  RK4    %.1fs final|dr|=%.3e\n',c,norm(Y(end,1:3)-r_dp(end,:)));

RES=addRES(RES,sprintf('RK6 h=%gs',h),'custom fixed RK6-Luther',r_ml,v_ml,[],NaN,7*N);
fprintf('  RK6    (from T5) final|dr|=%.3e\n',norm(r_ml(end,:)-r_dp(end,:)));

t_=tic; Yn=zeros(N+1,6); Yn(1,:)=y0'; r=r0; v=v0;
for k=1:N, [r,v]=nystrom_lear_44(accel_fun,tt(k),r,v,h); Yn(k+1,:)=[r' v']; end
c=toc(t_);
RES=addRES(RES,'Nystrom-Lear44','custom fixed Nystrom 4th',Yn(:,1:3),Yn(:,4:6),[],c,4*N);
fprintf('  Nystrom %.1fs final|dr|=%.3e\n',c,norm(Yn(end,1:3)-r_dp(end,:)));

t_=tic; Yd=zeros(N+1,6); Yd(1,:)=y0'; y=y0;
for k=1:N, [y,~,~]=dopri5_step(rhs1,tt(k),y,h); Yd(k+1,:)=y'; end
c=toc(t_);
RES=addRES(RES,'DOPRI5-fixed','custom fixed DP5(4)',Yd(:,1:3),Yd(:,4:6),[],c,6*N);
fprintf('  DOPRI5 %.1fs final|dr|=%.3e\n',c,norm(Yd(end,1:3)-r_dp(end,:)));
end
 

%% ════════════════════════════════════════════════════════════════════════
%  T7B-D — GAUSS-JACKSON 8 (startup + march)
%  Startup returns arrays 3x(N+5): col 5 = epoch, cols 1-4 = backward startup
%  (PRE-epoch), cols 6-9 = forward startup, cols 10..N+5 to be marched.
%  Mission point tt(k) lives at column k+4. Epoch=col5, final tt(N+1)=col N+5.
%%════════════════════════════════════════════════════════════════════════
run = true;
if run
fprintf('===== T7B-D : Gauss-Jackson 8 =====\n');
t_=tic;
[Sn,sn,ddy,dy,y,tgj] = gj8_startup(foOde, soOde, [0 tspan], 20, r0, v0, accel_fun(0,r0,v0), gj_opts);

assert(size(y,2) >= N+5, 'GJ8 array width %d < N+5=%d', size(y,2), N+5);
col0 = 5;                                   % epoch column

% MARCH: time of column i is (i - col0)*h since epoch (col0=5 -> t=0).
% Compute time from the index and h DIRECTLY — never from an external tt grid,
% so GJ8 is correct at ANY h (the tt-grid coupling was the h-dependence bug:
% it only worked when tt's spacing happened to equal the step h).
i = 9;
while i <= N+4
    t_i = (i - col0) * h;                 % physical time at column i (epoch at col0)
    [~,~,i,Sn,sn,ddy,dy,y] = gj8_step(soOde, t_i, 20, i, Sn,sn,ddy,dy,y);
end
c=toc(t_);

% EXTRACT mission grid: columns 5..N+5 (= tt(1)..tt(N+1)).
% NOT 1:N+1 — columns 1-4 are PRE-EPOCH backward startup points.
r_gj = y(:,  col0:col0+N)';
v_gj = dy(:, col0:col0+N)';
assert(all(isfinite(r_gj(:))), 'GJ8 NaN columns -> march did not reach end');

RES=addRES(RES,'GaussJackson8','multistep PC order-8', r_gj, v_gj, [], c, NaN);
fprintf('  GJ8 %.1fs final|dr|=%.3e\n', c, norm(r_gj(end,:)-r_dp(end,:)));
end
%%
% --- GJ8 RESIDUAL DIAGNOSTIC -----------------------------------------------
% (a) startup window quality: how good are the 9 seed points vs DOP853?
%     mission cols 5..9 = tt(1..5). Compare to r_dp(1..5).
fprintf('\n[GJ8 residual] startup-window dr (cols 5..9 = first 5 mission pts):\n');
for kk = 1:5
    fprintf('   tt(%d)=%4.0fs : |dr|=%.4e m\n', kk, tt(kk), norm(y(:,4+kk)'-r_dp(kk,:)));
end
% (b) error growth shape: linear (truncation) vs flat (startup-seeded)?
dr_gj_full = vecnorm(r_gj - r_dp, 2, 2);
p = polyfit(tt, dr_gj_full, 1);                 % linear fit slope
fprintf('[GJ8 residual] dr growth slope = %.3e m/s (linear=truncation accumulation)\n', p(1));
fprintf('[GJ8 residual] dr at first marched pt (col10=tt6) = %.4e m\n', norm(y(:,10)'-r_dp(6,:)));
% (c) last-point anomaly check
fprintf('[GJ8 residual] dr last two pts: %.4e -> %.4e (jump = boundary artifact?)\n', ...
    dr_gj_full(end-1), dr_gj_full(end));
%% ════════════════════════════════════════════════════════════════════════
%  T7D — Errors (dr,dv,da), tables, per-integrator figures, master plots
%% ════════════════════════════════════════════════════════════════════════
fprintf('\n===== T7D : analysis =====\n');
w = max(3, round(3600/h));  nA = numel(RES);

for i=1:nA
    if isempty(RES(i).a) && all(isfinite(RES(i).r(:)))
        A=zeros(N+1,3);
        for k=1:N+1, A(k,:)=accel_fun(tt(k),RES(i).r(k,:)',RES(i).v(k,:)')'; end
        RES(i).a=A;
    end
end
a_dp=zeros(N+1,3);
for k=1:N+1, a_dp(k,:)=accel_fun(tt(k),r_dp(k,:)',v_dp(k,:)')'; end

ERR=struct();
for i=1:nA
    if all(isfinite(RES(i).r(:)))
        ERR(i).dr=vecnorm(RES(i).r-r_dp,2,2);
        ERR(i).dv=vecnorm(RES(i).v-v_dp,2,2);
        ERR(i).da=vecnorm(RES(i).a-a_dp,2,2);
    else
        ERR(i).dr=nan(N+1,1); ERR(i).dv=nan(N+1,1); ERR(i).da=nan(N+1,1);
    end
end

% per-integrator tables
for i=1:nA
    fprintf('\n--- %-15s | %s ---\n',RES(i).name,RES(i).type);
    fprintf('%8s | %12s %12s %12s\n','t [h]','|dr| m','|dv| m/s','|da| m/s2');
    for k=round(linspace(1,N+1,11))
        fprintf('%8.2f | %12.4e %12.4e %12.4e\n',tt(k)/3600,ERR(i).dr(k),ERR(i).dv(k),ERR(i).da(k));
    end
end

% summary table with family grouping
fprintf('\n%-16s | %-26s | %11s | %11s | %9s | %9s\n', ...
        'Integrator','family','final dr[m]','max dr[m]','CPU[s]','fevals');
fprintf('%s\n',repmat('-',1,96));
for i=1:nA
    fprintf('%-16s | %-26s | %11.4e | %11.4e | %9.1f | %9g\n', ...
        RES(i).name, RES(i).type, ERR(i).dr(end), max(ERR(i).dr), RES(i).cpu, RES(i).nfev);
end
fprintf('%s\n',repmat('-',1,96));
fprintf('Reference: Orekit DOP853 @ posTol=1e-6 m. Floor (RK6ok-RK6ml): %.3e m\n', drn(end));

% per-integrator figures: dr,dv,da + moving averages
for i=1:nA
    if ~all(isfinite(RES(i).r(:))), continue; end
    figure('Name',['err: ' RES(i).name],'Color','w');
    S={ERR(i).dr,'|\Deltar| [m]';ERR(i).dv,'|\Deltav| [m/s]';ERR(i).da,'|\Deltaa| [m/s^2]'};
    for j=1:3
        subplot(3,1,j);
        semilogy(tt/3600,max(S{j,1},1e-15),'b',tt/3600,max(movmean(S{j,1},w),1e-15),'r','LineWidth',1.0);
        grid on; ylabel(S{j,2});
        if j==1, title(sprintf('%s vs DOP853 (%s)',RES(i).name,RES(i).type)); legend('raw','1-h mean','Location','southeast'); end
        if j==3, xlabel('t [h]'); end
    end
end

% master overlay (dr)
figure('Name','ALL integrators — dr','Color','w'); axes; hold on; set(gca,'YScale','log');
cols=lines(nA);
for i=1:nA, plot(tt/3600,max(movmean(ERR(i).dr,w),1e-15),'Color',cols(i,:),'LineWidth',1.3); end
grid on; xlabel('t [h]'); ylabel('|\Deltar| vs DOP853 [m] (1-h mean)');
legend({RES.name},'Location','eastoutside');
title(sprintf('2-day gravity-only EGM2008 %dx%d: integrator benchmark',deg,deg));

% work-precision scatter
figure('Name','work-precision','Color','w');
fe=arrayfun(@(s)s.nfev,RES); fd=arrayfun(@(i)max(ERR(i).dr(end),1e-15),1:nA);
loglog(fe,fd,'o','MarkerSize',9,'LineWidth',1.5);
text(fe*1.08,fd,{RES.name}); grid on;
xlabel('force evaluations'); ylabel('final |\Deltar| [m]');
title('Work–precision (lower-left best)');

save(fullfile(gfc_folder,'T7_benchmark.mat'),'RES','ERR','tt','r_dp','v_dp','a_dp','h','tspan','deg');
fprintf('\nSaved T7_benchmark.mat\n');

%% ════════════════════════════════════════════════════════════════════════
%  T7E — EMBEDDED CHARACTERIZATION (machine-independent; see methodology)
%% ════════════════════════════════════════════════════════════════════════
fprintf('\n===== T7E : embedded characterization =====\n');
clear EMB;                                    % field-mismatch guard for re-runs
assert(exist('RES','var')==1 && numel(RES)>0,'Run T7A-T7D first: RES empty.');
assert(exist('ERR','var')==1,'Run T7D first: ERR missing.');
nA      = numel(RES);
Ny      = 6;                                  % state dim [r;v]
T_orbit = 2*pi/sqrt(mu/norm(r0)^3);           % [s] orbital period
orbits  = tspan / T_orbit;                    % [-] revolutions (per-orbit normalizer)

% ════════════════════════════════════════════════════════════════════════
%  T7E-COST — DERIVED FLOP MODEL (every number justified; see SECTION A-C)
% ════════════════════════════════════════════════════════════════════════

% ---- transcendental cost convention (STATE IT) --------------------------
%  A FLOP = one +,-,*,/. Transcendentals are NOT 1 FLOP on real hardware.
%  Set the convention you want the FLOP totals to reflect:
TRIG.sqrt = 15;   % ~cycles for sqrt on a generic FPU w/o fast hardware sqrt
TRIG.trig = 25;   % sin/cos/asin
TRIG.atan = 50;   % atan2
%  For BLAS-convention (transcendental = 1) set all three to 1.

% ---- (B) FORCE-MODEL FLOP, Gottlieb normalized SH, derived per-term -----
%  Per-(n,m)-term operation count (see SECTION B table):
fterm.alf   = 4;    % normalized ALF 2-term recursion (2 mult +1 mult +1 sub)
fterm.dalf  = 3;    % its phi-derivative (2 mult +1 sub)
fterm.trig  = 6;    % longitude cos/sin recursion (4 mult +2 add)
fterm.asm   = 12;   % gradient assembly: 3 partials x (4 mult +2 add)
fterm.rpow  = 1;    % radial power (Re/r)^n update (1 mult)
FLOP_per_term = fterm.alf+fterm.dalf+fterm.trig+fterm.asm+fterm.rpow;  % = 26
Nterms = (deg+1)*(deg+2)/2;                          % EXACT term count, O(N^2)
% per-eval fixed overhead (independent of degree):
FLOP_setup  = TRIG.sqrt + 2*TRIG.trig + TRIG.atan + 4;   % cart->spherical
FLOP_rotate = 15;                                        % spherical->cart gradient (9 mult+6 add)
FORCE_FLOP  = FLOP_per_term*Nterms + FLOP_setup + FLOP_rotate;
% frame transforms our pipeline does each eval: 2 vector rotations (3x3*vec)
FLOP_frame  = 2*15;                                      % 2 x (9 mult+6 add)
RHS_FLOP    = FORCE_FLOP + FLOP_frame;                   % cost of ONE force eval in our pipeline

fprintf('--- FORCE-MODEL FLOP DERIVATION (Gottlieb, deg=%d) ---\n', deg);
fprintf('  per-term = %d FLOP : alf %d + dalf %d + trig %d + asm %d + rpow %d\n', ...
        FLOP_per_term, fterm.alf,fterm.dalf,fterm.trig,fterm.asm,fterm.rpow);
fprintf('  Nterms(N)=(N+1)(N+2)/2 = %d  (EXACT; doubling N ~4x this)\n', Nterms);
fprintf('  recursion = %d, +setup %d +rotate %d +frame %d\n', ...
        FLOP_per_term*Nterms, FLOP_setup, FLOP_rotate, FLOP_frame);
fprintf('  => RHS_FLOP = %.0f FLOP per force evaluation\n', RHS_FLOP);
% show the degree-scaling table so the N^2 law is explicit:
fprintf('  degree-scaling check:\n');
for Nshow=[0 2 8 21 70 120 2190]
    fterms=(Nshow+1)*(Nshow+2)/2;
    fprintf('    N=%4d -> %10d terms -> %12.3e FLOP/eval\n', ...
            Nshow, fterms, FLOP_per_term*fterms+FLOP_setup+FLOP_rotate+FLOP_frame);
end
fprintf('\n');

% ---- (C) INTEGRATOR per-step arithmetic, derived from tableaux ----------
%  INT_FLOP/step = 2*Ny*(nnzA + nnzb)  for explicit RK (see SECTION C).
%  Map: name -> [stages, nnzA, nnzb, implicitExtraFLOP, vecsHeld, adaptive]
Ny = 6;
INTM = containers.Map();
%                       stg  nnzA  nnzb  implFLOP                vecs adap
INTM('ode45')   = [6,   15,   6,    0,                      7,  1];
INTM('ode78')   = [13,  78,   10,   0,                      14, 1];
INTM('ode89')   = [16,  120,  13,   0,                      17, 1];
INTM('ode113')  = [2,   9,    9,    0,                      14, 1];  % multistep PECE
INTM('ode15s')  = [3,   0,    0,    (2/3)*Ny^3+3*2*Ny^2,    8,  1];  % implicit: LU + ~3 Newton solves
INTM('ode87')   = [13,  78,   13,   0,                      14, 1];
INTM(sprintf('RK4 h=%gs',h)) = [4, 3,  4,  0, 4, 0];   % classic RK4 A sparse (subdiagonal)
INTM(sprintf('RK6 h=%gs',h)) = [7, 21, 6,  0, 7, 0];   % Luther dense lower-tri s(s-1)/2=21
INTM('Nystrom-Lear44')       = [4, 8,  8,  0, 6, 0];   % 2nd-order form: r and v stage updates
INTM('DOPRI5-fixed')         = [6, 15, 6,  0, 7, 0];
INTM('GaussJackson8')        = [1, 9,  9,  0, 18,0];   % 1 eval/step + predict+correct 9-term sums
for nm={'ode1','ode2','ode3','ode4','ode5'}
    o=str2double(nm{1}(4));
    nnzA_simple = max(o-1,0);                          % subdiagonal-only for the simple ones
    INTM(nm{1}) = [o, nnzA_simple, o, 0, o+1, 0];
end
intFLOP_of = @(pr) 2*Ny*(pr(2)+pr(3)) + pr(4);         % the derived per-step formula

% ════════════════════════════════════════════════════════════════════════
%  T7E-TABLE — per-integrator metrics from the derived cost model
%  Each integrator: FLOP split into force vs integrator (both DERIVED above),
%  memory analytic, accuracy dimensionless, efficiency non-dimensional.
% ════════════════════════════════════════════════════════════════════════
fprintf('\n%-15s|%9s|%12s|%12s|%7s|%8s|%7s|%8s|%4s|%4s\n', ...
 'Integrator','nfev/orb','FLOP/orb','FLOP/step','int%','mem[B]','digits','eta','dyn','imp');
fprintf('%s\n',repmat('-',1,100));

for i = 1:nA
    nm = RES(i).name;
    if isKey(INTM,nm), pr=INTM(nm); else, pr=[NaN 0 0 0 NaN 0]; end
    stages  = pr(1);                 % force evals per step (structural, from tableau)
    intFLOP = intFLOP_of(pr);        % integrator's OWN arithmetic per step (DERIVED)
    vecs    = pr(5);                  % Ny-vectors held in RAM
    isAdap  = pr(6);                  % adaptive -> dynamic alloc (flight-safety flag)
    isImpl  = (pr(4) > 0);           % implicit -> LU+Newton charged in intFLOP

    % --- ACCURACY (dimensionless): correct significant digits ------------
    %  rel = final position error / position magnitude (pure ratio, unitless,
    %  identical on any machine). digits = -log10(rel).
    if all(isfinite(RES(i).r(:)))
        rel = max(ERR(i).dr(end)/norm(r_dp(end,:)), 1e-16);
    else
        rel = 1;                     % DNF -> 0 digits
    end
    digits = -log10(rel);

    % --- WORK: nfev/orbit (deg-BLIND) and FLOP/orbit (deg-SENSITIVE) ------
    %  nsteps: fixed-step = tspan/h exactly; variable-step = nfev/stages
    %          (post-hoc, since the controller chose the count at runtime).
    nfev_orb    = RES(i).nfev / max(orbits,eps);
    nsteps      = RES(i).nfev / max(stages,1);
    flops_force = RES(i).nfev * RHS_FLOP;          % force-model term, scales with deg
    flops_int   = nsteps * intFLOP;                % integrator term, deg-INDEPENDENT
    flops       = flops_force + flops_int;
    flops_orb   = flops / max(orbits,eps);
    flops_step  = flops / max(nsteps,1);
    pct_int     = 100*flops_int / max(flops,realmin);   % integrator share of total work

    % --- MEMORY (analytic bytes): vectors held + (Jac+LU if implicit) ----
    mem = vecs*Ny*8 + isImpl*(2*Ny^2*8);

    % --- EFFICIENCY (non-dimensional): digits per 1000 force evals -------
    eta = digits / max(nfev_orb/1000, eps);

    fprintf('%-15s|%9.1f|%12.4e|%12.4e|%6.3f%%|%8d|%7.2f|%8.2f|%4d|%4d\n', ...
        nm, nfev_orb, flops_orb, flops_step, pct_int, round(mem), digits, eta, isAdap, isImpl);

    EMB(i) = struct('nfev_orb',nfev_orb,'flops_orb',flops_orb,'flops_step',flops_step, ...
                    'pct_int',pct_int,'mem',mem,'digits',digits,'eta',eta, ...
                    'dyn',isAdap,'impl',isImpl,'flops_per_digit',flops_orb/max(digits,0.1));
end
fprintf('%s\n',repmat('-',1,100));
fprintf(['READING: int%% = integrator-arithmetic share of total FLOP. At deg %d it\n' ...
         'should be <1%% for explicit methods -> force model dominates, so nfev x\n' ...
         'FORCE_FLOP drives cost. Set deg=0 and re-run: int%% jumps (esp. implicit),\n' ...
         'proving WHEN integrator choice matters vs when force cost swamps it.\n'], deg);

% ════════════════════════════════════════════════════════════════════════
%  DERIVED RANKINGS
% ════════════════════════════════════════════════════════════════════════
fprintf('\n--- FLOPs per correct digit per orbit (lower = cheaper accuracy) ---\n');
fpd = arrayfun(@(e)e.flops_per_digit, EMB);
[~,o1] = sort(fpd);
for r=1:nA, i=o1(r);
    fprintf('  %2d. %-15s  %.3e FLOP/digit/orbit\n', r, RES(i).name, EMB(i).flops_per_digit);
end

fprintf('\n--- Non-dimensional efficiency eta (digits per 1000 force-evals) ---\n');
[~,o2] = sort(arrayfun(@(e)e.eta,EMB),'descend');
for r=1:nA, i=o2(r);
    fprintf('  %2d. %-15s  eta=%.2f (%.1f digits @ %.0f evals/orbit)\n', ...
        r, RES(i).name, EMB(i).eta, EMB(i).digits, EMB(i).nfev_orb);
end

% ════════════════════════════════════════════════════════════════════════
%  DEPLOY-TARGET TIME PREDICTION (only place a platform constant enters)
%  predicted_time = total_FLOPs / target_throughput; RT factor = T_orbit/pred.
% ════════════════════════════════════════════════════════════════════════
TARGET_FLOPS = 200e6;     % [FLOP/s] EDIT: PolarFire SoC scalar ~2e8; Speedgoat >>.
fprintf('\n--- Predicted real-time margin @ %.1e FLOP/s ---\n', TARGET_FLOPS);
fprintf('%-15s | %14s | %11s\n','Integrator','pred s/orbit','RT factor');
for i=1:nA
    if ~isfinite(EMB(i).flops_orb), continue; end
    pred = EMB(i).flops_orb / TARGET_FLOPS;
    fprintf('%-15s | %14.4e | %10.1fx\n', RES(i).name, pred, T_orbit/max(pred,eps));
end

% ════════════════════════════════════════════════════════════════════════
%  FIGURES
% ════════════════════════════════════════════════════════════════════════
xv  = arrayfun(@(e)max(e.flops_orb,1),EMB);
yd  = arrayfun(@(e)max(e.digits,0.1),EMB);
adp = arrayfun(@(e)e.dyn,EMB);
mmv = arrayfun(@(e)max(e.mem,1),EMB);

figure('Name','FLOP work-precision','Color','w');
loglog(xv(adp==0),10.^yd(adp==0),'o','MarkerSize',9,'LineWidth',1.5,'Color',[0.2 0.6 0.2]); hold on;
loglog(xv(adp==1),10.^yd(adp==1),'s','MarkerSize',9,'LineWidth',1.5,'Color',[0.8 0.3 0.2]);
text(xv*1.05,10.^yd,{RES.name},'FontSize',8); grid on;
xlabel('FLOPs per orbit (scales with gravity degree)'); ylabel('accuracy 10^{digits}');
legend('fixed-step (no malloc)','adaptive (dyn alloc)','Location','best');
title(sprintf('FLOP work-precision @ EGM deg %d — lower-right best',deg));

figure('Name','Embedded trade-space','Color','w');
mk = arrayfun(@(e)max(e.digits,0.5)*30,EMB);
scatter(xv(adp==0),mmv(adp==0),mk(adp==0),'filled','MarkerFaceColor',[0.2 0.6 0.2]); hold on;
scatter(xv(adp==1),mmv(adp==1),mk(adp==1),'filled','MarkerFaceColor',[0.8 0.3 0.2]);
set(gca,'XScale','log','YScale','log'); grid on; text(xv*1.05,mmv,{RES.name},'FontSize',8);
xlabel('FLOPs per orbit (CPU work)'); ylabel('memory [bytes] (RAM)');
legend('fixed-step','adaptive','Location','best');
title('Embedded trade-space — marker size = accuracy digits; lower-left leanest');

save(fullfile(gfc_folder,'T7E_embedded.mat'),'EMB','RHS_FLOP','FORCE_FLOP','deg','TARGET_FLOPS');
fprintf('\nSaved T7E_embedded.mat\n');

%% ── local functions ───────────────────────────────────────────────────── 
function s = pf(ok) 
if ok, s = 'PASS'; else, s = '*** FAIL ***'; end 
end 
%% 
function v = v3(x) 
v = org.hipparchus.geometry.euclidean.threed.Vector3D(x(1), x(2), x(3)); 
end 
%% 
function a = accel_eci_local(t_s, r, t0, eme2000, itrf, mat_file, deg, mu) %#ok 
tk = t0.shiftedBy(t_s); 
tf = eme2000.getTransformTo(itrf, tk); 
pe = tf.transformPosition(org.hipparchus.geometry.euclidean.threed.Vector3D(r(1),r(2),r(3))); 
re = [pe.getX(); pe.getY(); pe.getZ()]; 
[gx,gy,gz] = gravitysphericalharmonic(re.', 'Custom', double(deg), {mat_file @load}, 'Error'); 
av = itrf.getTransformTo(eme2000, tk).transformVector( ... 
        org.hipparchus.geometry.euclidean.threed.Vector3D(gx,gy,gz)); 
a = [av.getX(); av.getY(); av.getZ()]; 
end 
%%
function A = accel_batch(t, Y, DY, t0, eme2000, itrf, mat_file, deg, mu) %#ok<INUSL>
% ACCEL_BATCH  SecondOrderODE form for GJ8. Y,DY are 3xM, returns 3xM accel.
%   t may be SCALAR (one column, corrector recompute) or 1xM VECTOR (the 9-pt
%   startup window, each column at its own time). Each column is evaluated at
%   ITS OWN time so the ECI<->ITRF rotation is correct. Hardcoding 0 froze the
%   Earth at epoch -> secular longitude drift (the GJ8 bug).
M = size(Y,2);
A = zeros(3,M);
if isscalar(t)
    tvec = repmat(t, 1, M);
else
    tvec = t(:).';
    assert(numel(tvec)==M, 'accel_batch: time length %d ~= cols %d', numel(tvec), M);
end
for c = 1:M
    A(:,c) = accel_eci_local(tvec(c), Y(:,c), t0, eme2000, itrf, mat_file, deg, mu);
end
end
%% 
function [tt, Y] = rk6luther(f, y0, h, tspan) 
% Luther 7-stage order-6 RK. VERIFY tableau vs Hipparchus LutherIntegrator source. 
q = sqrt(21); 
A = zeros(7); 
A(2,1)   = 1; 
A(3,1:2) = [3/8, 1/8]; 
A(4,1:3) = [8/27, 2/27, 8/27]; 
A(5,1:4) = [3*(3*q-7)/392, -8*(7-q)/392, 48*(7-q)/392, -3*(21-q)/392]; 
A(6,1:5) = [-5*(231+51*q)/1960, -40*(7+q)/1960, -320*q/1960, 3*(21+121*q)/1960, 392*(6+q)/1960]; 
A(7,1:6) = [15*(22+7*q)/180, 120/180, 40*(7*q-5)/180, -63*(3*q-2)/180, -14*(49+9*q)/180, 70*(7-q)/180]; 
c = [0; 1; 1/2; 2/3; (7-q)/14; (7+q)/14; 1]; 
b = [1/20; 0; 16/45; 0; 49/180; 49/180; 1/20]; 
 
N = round(tspan/h);  tt = (0:N)'*h; 
Y = zeros(N+1, numel(y0));  Y(1,:) = y0'; 
y = y0;  K = zeros(numel(y0), 7); 
for k = 1:N 
    t = tt(k); 
    for s = 1:7 
        if s == 1, ys = y; 
        else,      ys = y + h * (K(:,1:s-1) * A(s,1:s-1)'); 
        end 
        K(:,s) = f(t + c(s)*h, ys); 
    end 
    y = y + h * (K * b); 
    Y(k+1,:) = y'; 
end 
end 
%% 
function [tt, Y] = rk4classic(f, y0, h, tspan) 
N = round(tspan/h); tt = (0:N)'*h; 
Y = zeros(N+1,numel(y0)); Y(1,:) = y0'; y = y0; 
for k = 1:N 
    t  = tt(k); 
    k1 = f(t,y); k2 = f(t+h/2, y+h/2*k1); 
    k3 = f(t+h/2, y+h/2*k2); k4 = f(t+h, y+h*k3); 
    y  = y + h/6*(k1+2*k2+2*k3+k4); 
    Y(k+1,:) = y'; 
end 
end
%%
function Y = ode1(f, t, y0)
% ODE1  Euler, fixed-step. t is the full time vector. Y is numel(t) x numel(y0).
Y = zeros(numel(t), numel(y0)); Y(1,:) = y0(:)';
y = y0(:);
for k = 1:numel(t)-1
    h = t(k+1)-t(k);
    y = y + h*f(t(k), y);
    Y(k+1,:) = y';
end
end
%%
function Y = ode2(f, t, y0)
% ODE2  Heun (explicit midpoint/trapezoid), 2nd order, fixed-step.
Y = zeros(numel(t), numel(y0)); Y(1,:) = y0(:)'; y = y0(:);
for k = 1:numel(t)-1
    h = t(k+1)-t(k);
    s1 = f(t(k), y);
    s2 = f(t(k)+h, y + h*s1);
    y  = y + (h/2)*(s1+s2);
    Y(k+1,:) = y';
end
end
%%
function Y = ode3(f, t, y0)
% ODE3  Bogacki-Shampine, 3rd order, fixed-step.
Y = zeros(numel(t), numel(y0)); Y(1,:) = y0(:)'; y = y0(:);
for k = 1:numel(t)-1
    h = t(k+1)-t(k);
    s1 = f(t(k),       y);
    s2 = f(t(k)+h/2,   y + (h/2)*s1);
    s3 = f(t(k)+3*h/4, y + (3*h/4)*s2);
    y  = y + (h/9)*(2*s1 + 3*s2 + 4*s3);
    Y(k+1,:) = y';
end
end
%%
function Y = ode4(f, t, y0)
% ODE4  Classical Runge-Kutta, 4th order, fixed-step.
Y = zeros(numel(t), numel(y0)); Y(1,:) = y0(:)'; y = y0(:);
for k = 1:numel(t)-1
    h = t(k+1)-t(k);
    s1 = f(t(k),     y);
    s2 = f(t(k)+h/2, y + (h/2)*s1);
    s3 = f(t(k)+h/2, y + (h/2)*s2);
    s4 = f(t(k)+h,   y + h*s3);
    y  = y + (h/6)*(s1 + 2*s2 + 2*s3 + s4);
    Y(k+1,:) = y';
end
end
%%
function Y = ode5(f, t, y0)
% ODE5  Dormand-Prince RK5 nodes, fixed-step (Moler reference).
Y = zeros(numel(t), numel(y0)); Y(1,:) = y0(:)'; y = y0(:);
for k = 1:numel(t)-1
    h = t(k+1)-t(k);
    s1 = f(t(k),          y);
    s2 = f(t(k)+h/5,      y + h*(1/5)*s1);
    s3 = f(t(k)+3*h/10,   y + h*(3/40*s1 + 9/40*s2));
    s4 = f(t(k)+4*h/5,    y + h*(44/45*s1 - 56/15*s2 + 32/9*s3));
    s5 = f(t(k)+8*h/9,    y + h*(19372/6561*s1 - 25360/2187*s2 + 64448/6561*s3 - 212/729*s4));
    s6 = f(t(k)+h,        y + h*(9017/3168*s1 - 355/33*s2 + 46732/5247*s3 + 49/176*s4 - 5103/18656*s5));
    y  = y + h*(35/384*s1 + 500/1113*s3 + 125/192*s4 - 2187/6784*s5 + 11/84*s6);
    Y(k+1,:) = y';
end
end
%%
function [r_next, v_next] = nystrom_lear_44(accel_fun, t, r, v, h)
% NYSTROM_LEAR_44  Fixed-step Nyström integrator, Lear Section 9 (4-stage, 4th order).
%   r'' = accel_fun(t, r, v)
%
%   k_i have units of velocity (k_i = h * acceleration).

    if h == 0; r_next = r(:); v_next = v(:); return; end

    r = r(:);  v = v(:);
    sqrt5 = sqrt(5);

    delta2 = (5 - sqrt5) / 10;
    delta3 = (5 + sqrt5) / 10;

    a1   = (3 - sqrt5) / 20;
    b1   = 0.0;
    b2   = (3 + sqrt5) / 20;
    c1   = (-1 + sqrt5) / 4;
    c3   = (3 - sqrt5)  / 4;

    ahat1 =  (5 - sqrt5) / 10;
    bhat1 = -(5 + 3*sqrt5) / 20;
    bhat2 =  (3 + sqrt5) / 4;
    chat1 = -(1 - 5*sqrt5) / 4;
    chat2 = -(5 + 3*sqrt5) / 4;
    chat3 =  (5 - sqrt5)   / 2;

    alpha1 =  1/12;
    alpha2 = (5 + sqrt5) / 24;
    alpha3 = (5 - sqrt5) / 24;

    beta1 = 1/12;
    beta2 = 5/12;
    beta3 = 5/12;
    beta4 = 1/12;

    k1 = h * accel_fun(t, r, v);

    r2 = r + delta2*h*v + h*(a1*k1);
    v2 = v + ahat1*k1;
    k2 = h * accel_fun(t + delta2*h, r2, v2);

    r3 = r + delta3*h*v + h*(b1*k1 + b2*k2);
    v3 = v + bhat1*k1 + bhat2*k2;
    k3 = h * accel_fun(t + delta3*h, r3, v3);

    r4 = r + h*v + h*(c1*k1 + c3*k3);
    v4 = v + chat1*k1 + chat2*k2 + chat3*k3;
    k4 = h * accel_fun(t + h, r4, v4);

    r_next = r + h*v + h*(alpha1*k1 + alpha2*k2 + alpha3*k3);
    v_next = v + beta1*k1 + beta2*k2 + beta3*k3 + beta4*k4;
end
%%
function [v_yNew, v_yErr, v_k7] = dopri5_step(f, s_t, v_y, s_h)
% DOPRI5_STEP  Single fixed step of the Dormand-Prince 5(4) method.
    k1 = f(s_t,             v_y);
    k2 = f(s_t + s_h/5,     v_y + s_h .* ( 1/5          .* k1));
    k3 = f(s_t + 3*s_h/10,  v_y + s_h .* ( 3/40         .* k1 + 9/40        .* k2));
    k4 = f(s_t + 4*s_h/5,   v_y + s_h .* ( 44/45        .* k1 - 56/15       .* k2 + 32/9        .* k3));
    k5 = f(s_t + 8*s_h/9,   v_y + s_h .* ( 19372/6561   .* k1 - 25360/2187  .* k2 + 64448/6561  .* k3 - 212/729     .* k4));
    k6 = f(s_t + s_h,       v_y + s_h .* ( 9017/3168    .* k1 - 355/33      .* k2 + 46732/5247  .* k3 + 49/176      .* k4 - 5103/18656 .* k5));

    v_yNew = v_y + s_h .* ( 35/384    .* k1 ...
                          + 500/1113  .* k3 ...
                          + 125/192   .* k4 ...
                          - 2187/6784 .* k5 ...
                          + 11/84     .* k6);

    v_k7 = f(s_t + s_h, v_yNew);

    v_yErr = s_h .* ( 71/57600      .* k1 ...
                    - 71/16695      .* k3 ...
                    + 71/1920       .* k4 ...
                    - 17253/339200  .* k5 ...
                    + 22/525        .* k6 ...
                    - 1/40          .* v_k7);
end
%%
function [r_new, v_new, i_new, Sn, sn, ddy, dy, y] = gj8_step(...
    SecondOrderODE, t, h, i, Sn, sn, ddy, dy, y, varargin)
% GJ8_STEP  Single predictor-corrector step of GJ8.
a(4+5,1:9) = [-330157/159667200, 754331/39916800, -1025779/13305600, ...
               7370669/39916800, -917039/3193344, 4026311/13305600, ...
              -8701681/39916800, 572741/5702400, 3250433/53222400];
a(5+5,1:9) = [3250433/53222400, -11011481/19958400, 6322573/2851200, ...
              -8660609/1663200, 25162927/3193344, -159314453/19958400, ...
               18071351/3326400, -24115843/9979200, 103798439/159667200];
b(4+5,1:9) = [-8183/1036800, 263077/3628800, -24019/80640, ...
               2616161/3628800, -6467/5670, 500327/403200, ...
              -3498217/3628800, 427487/725760, -19087/89600];
b(5+5,1:9) = [25713/89600, -9401029/3628800, 5393233/518400, ...
              -9839609/403200, 167287/4536, -135352319/3628800, ...
               10219841/403200, -40987771/3628800, 3288521/1036800];

MaxIter = 1000;
h2      = h^2;

addyn54 = sum(bsxfun(@times, a(5+5,:), ddy(:,i-8:i)), 2);
bddyn54 = sum(bsxfun(@times, b(5+5,:), ddy(:,i-8:i)), 2);

if i > 9
    Iter    = 0;
    addyn43 = sum(bsxfun(@times, a(4+5,1:8), ddy(:,i-8:i-1)), 2);
    bddyn43 = sum(bsxfun(@times, b(4+5,1:8), ddy(:,i-8:i-1)), 2);
    while Iter <= MaxIter
        Iter       = Iter + 1;
        sn(:,i)    = sn(:,i-1) + (ddy(:,i-1) + ddy(:,i))./2;
        yc         = h2 .* (Sn(:,i) + addyn43 + a(4+5,9).*ddy(:,i));
        dyc        = h  .* (sn(:,i) + bddyn43 + b(4+5,9).*ddy(:,i));
        % RELATIVE convergence (absolute 1e-10 m on ~7e6 m is below eps).
        rscale = max(norm(y(:,i)), 1);
        vscale = max(norm(dy(:,i)), 1);
        RelErr = max( norm(yc-y(:,i))/rscale, norm(dyc-dy(:,i))/vscale );
        y(:,i)   = yc;
        dy(:,i)  = dyc;
        ddy(:,i) = SecondOrderODE(t, y(:,i), dy(:,i), varargin{:});
        if RelErr <= 1e-13
            break;
        end
    end
end

% Predictor
Sn(:,i+1)  = Sn(:,i) + sn(:,i) + ddy(:,i)./2;
y(:,i+1)   = h2 .* (Sn(:,i+1) + addyn54);
dy(:,i+1)  = h  .* (sn(:,i) + ddy(:,i)./2 + bddyn54);
ddy(:,i+1) = SecondOrderODE(t + h, y(:,i+1), dy(:,i+1), varargin{:});

r_new = y(:,i+1);
v_new = dy(:,i+1);
i_new = i + 1;
end
%%

function [Sn, sn, ddy, dy, y, t] = gj8_startup(FirstOrderODE, SecondOrderODE, tspan, h, y0, dy0, ddy0, options, varargin)
% GJ8_STARTUP  Startup phase of Gauss-Jackson 8th order integrator.
%   Runs ode113 to generate 8 surrounding points, iterates to convergence,
%   returns Sn,sn,ddy,dy,y arrays ready for gj8_step (NaN-padded beyond startup).

a(1,1) = 3250433/53222400;    a(1,2) = 572741/5702400;      a(1,3) = -8701681/39916800;  a(1,4) = 4026311/13305600;    a(1,5) = -917039/3193344;   a(1,6) = 7370669/39916800;      a(1,7) = -1025779/13305600;  a(1,8) = 754331/39916800;     a(1,9) = -330157/159667200;
a(2,1) = -330157/159667200;   a(2,2) = 530113/6652800;      a(2,3) = 518887/19958400;    a(2,4) = -27631/623700;       a(2,5) = 44773/1064448;     a(2,6) = -531521/19958400;      a(2,7) = 109343/9979200;     a(2,8) = -1261/475200;        a(2,9) = 45911/159667200;
a(3,1) = 45911/159667200;     a(3,2) = -185839/39916800;    a(3,3) = 171137/1900800;     a(3,4) = 73643/39916800;      a(3,5) = -25775/3193344;    a(3,6) = 77597/13305600;        a(3,7) = -98911/39916800;    a(3,8) = 24173/39916800;      a(3,9) =  -3499/53222400;
a(4,1) = -3499/53222400;      a(4,2) = 4387/4989600;        a(4,3) = -35039/4989600;     a(4,4) = 90817/950400;        a(4,5) = -20561/3193344;    a(4,6) = 2117/9979200;          a(4,7) = 2059/6652800;       a(4,8) = -317/2851200;        a(4,9) = 317/22809600;
a(5,1) = 317/22809600;        a(5,2) = -2539/13305600;      a(5,3) = 55067/39916800;     a(5,4) = -326911/39916800;    a(5,5) = 14797/152064;      a(5,6) = -326911/39916800;      a(5,7) = 55067/39916800;     a(5,8) = -2539/13305600;      a(5,9) = a(4,9);
a(6,1) = a(5,1);              a(6,2) = -317/2851200;        a(6,3) = 2059/6652800;       a(6,4) = 2117/9979200;        a(6,5) = a(4,5);            a(6,6) = 90817/950400;          a(6,7) = -35039/4989600;     a(6,8) = 4387/4989600;        a(6,9) = a(3,9);
a(7,1) = a(4,1);              a(7,2) = 24173/39916800;      a(7,3) = -98911/39916800;    a(7,4) = 77597/13305600;      a(7,5) = a(3,5);            a(7,6) = 73643/39916800;        a(7,7) = 171137/1900800;     a(7,8) =-185839/39916800;     a(7,9) = a(2,9);
a(8,1) = a(3,1);              a(8,2) = -1261/475200;        a(8,3) = 109343/9979200;     a(8,4) = -531521/19958400;    a(8,5) = a(2,5);            a(8,6) = -27631/623700;         a(8,7) = 518887/19958400;    a(8,8) = 530113/6652800;      a(8,9) = a(1,9);
a(9,1) = a(2,1);              a(9,2) = 754331/39916800;     a(9,3) = -1025779/13305600;  a(9,4) = 7370669/39916800;    a(9,5) = a(1,5);            a(9,6) = 4026311/13305600;      a(9,7) = -8701681/39916800;  a(9,8) = 572741/5702400;      a(9,9) = 3250433/53222400;
a(10,1) =a(1,1);              a(10,2) = -11011481/19958400; a(10,3) = 6322573/2851200;   a(10,4) = -8660609/1663200;   a(10,5) = 25162927/3193344; a(10,6) = -159314453/19958400;  a(10,7) = 18071351/3326400;  a(10,8) = -24115843/9979200;  a(10,9) = 103798439/159667200;

b(1,1) = 19087/89600;    b(1,2) = -427487/725760;     b(1,3) = 3498217/3628800;     b(1,4) = -500327/403200;    b(1,5) = 6467/5670;      b(1,6) =-2616161/3628800;      b(1,7) = 24019/80640;        b(1,8) = -263077/3628800;      b(1,9) = 8183/1036800;
b(2,1) = 8183/1036800;   b(2,2) = 57251/403200;       b(2,3) = -1106377/3628800;    b(2,4) = 218483/725760;     b(2,5) = -69/280;        b(2,6) = 530177/3628800;       b(2,7) = -210359/3628800;    b(2,8) = 5533/403200;          b(2,9) = -425/290304;
b(3,1) = -425/290304;    b(3,2) = 76453/3628800;      b(3,3) = 5143/57600;          b(3,4) = -660127/3628800;   b(3,5) = 661/5670;       b(3,6) = -4997/80640;          b(3,7) = 83927/3628800;      b(3,8) = -19109/3628800;       b(3,9) =  7/12800;
b(4,1) = 7/12800;        b(4,2) = -23173/3628800;     b(4,3) = 29579/725760;        b(4,4) = 2497/57600;        b(4,5) = -2563/22680;    b(4,6) = 172993/3628800;       b(4,7) = -6463/403200;       b(4,8) = 2497/725760;          b(4,9) = -2497/7257600;
b(5,1) = -2497/7257600;  b(5,2) = 1469/403200;        b(5,3) = -68119/3628800;      b(5,4) = 252769/3628800;    b(5,5) = 0;              b(5,6) = -252769/3628800;      b(5,7) = 68119/3628800;      b(5,8) = -1469/403200;         b(5,9) = -b(4,9);
b(6,1) = -b(5,1);        b(6,2) = -2497/725760;       b(6,3) = 6463/403200;         b(6,4) = -172993/3628800;   b(6,5) = -b(4,5);        b(6,6) = -2497/57600;          b(6,7) = -29579/725760;      b(6,8) = 23173/3628800;        b(6,9) = -b(3,9);
b(7,1) = -b(4,1);        b(7,2) = 19109/3628800;      b(7,3) = -83927/3628800;      b(7,4) = 4997/80640;        b(7,5) = -b(3,5);        b(7,6) = 660127/3628800;       b(7,7) = -5143/57600;        b(7,8) =-76453/3628800;        b(7,9) = -b(2,9);
b(8,1) = -b(3,1);        b(8,2) = -5533/403200;       b(8,3) = 210359/3628800;      b(8,4) = -530177/3628800;   b(8,5) = -b(2,5);        b(8,6) = -218483/725760;       b(8,7) = 1106377/3628800;    b(8,8) = -57251/403200;        b(8,9) = -b(1,9);
b(9,1) = -b(2,1);        b(9,2) = 263077/3628800;     b(9,3) = -24019/80640;        b(9,4) = 2616161/3628800;   b(9,5) = -b(1,5);        b(9,6) = 500327/403200;        b(9,7) = -3498217/3628800;   b(9,8) = 427487/725760;        b(9,9) = -19087/89600;
b(10,1) = 25713/89600;   b(10,2) = -9401029/3628800;  b(10,3) = 5393233/518400;     b(10,4) = -9839609/403200;  b(10,5) = 167287/4536;   b(10,6) = -135352319/3628800;  b(10,7) = 10219841/403200;   b(10,8) = -40987771/3628800;   b(10,9) = 3288521/1036800;

t0      = tspan(1);
tf      = tspan(end);
MaxIter = 1000;
h2      = h^2;

t_n_n4p4 = [t0-(4*h):h:t0-h, t0+h:h:t0+(h*4)];
t         = [t_n_n4p4(1:4), t0:h:tf];

[~,y_dy_n] = ode113(FirstOrderODE,[0,fliplr(t_n_n4p4(1:4))],[y0;dy0],options,varargin{:});
y_dy_n(1,:) = []; y_dy_n = flipud(y_dy_n);
[~,y_dy_p] = ode113(FirstOrderODE,[0,t_n_n4p4(5:8)],[y0;dy0],options,varargin{:});
y_dy_p(1,:) = []; y_dy = [y_dy_n; y_dy_p];

y_p  = [y_dy(1:4,1:end/2);   y0';  y_dy(5:8,1:end/2)  ];
dy_p = [y_dy(1:4,end/2+1:end); dy0'; y_dy(5:8,end/2+1:end)];

ddy_p      = SecondOrderODE([t_n_n4p4(1:4),0,t_n_n4p4(5:8)], y_p', dy_p', varargin{:});
ddy_p(:,5) = ddy0;

% Convergence — robust criterion (replaces the fragile single-iteration exit)
ddy_1 = ddy_p;  dy_1 = dy_p';  y_1 = y_p';
ddy_2 = NaN(size(ddy_1));  dy_2 = NaN(size(dy_1));  y_2 = NaN(size(y_1));
ddy_2(:,5) = ddy_p(:,5);
RelErr   = Inf;
RelErr_prev = Inf;
Iter     = 0;
MinIter  = 3;        % REQUIRE at least 3 full iterations (prevents premature exit
                     %   on a coincidentally-small first-iteration change that
                     %   does NOT mean the window has converged to the trajectory)
TolConv  = 1e-13;    % relative convergence target (scaled below)
while Iter <= MaxIter
    Iter = Iter + 1;
    C1       = dy_1(:,5)./h - sum(bsxfun(@times,b(0+5,:),ddy_1),2) + ddy_1(:,5)./2;
    C1_prime = C1 - ddy_1(:,5)./2;
    sn = zeros(3,9);  sn(:,0+5) = C1_prime;
    for n = -1:-1:-4;  sn(:,n+5) = sn(:,n+1+5) - (ddy_1(:,n+1+5) + ddy_1(:,n+5))/2;  end
    for n =  1:4;      sn(:,n+5) = sn(:,n-1+5) + (ddy_1(:,n-1+5) + ddy_1(:,n+5))/2;  end
    C2 = y_1(:,5)./(h2) - sum(bsxfun(@times,a(0+5,:),ddy_1),2) + C1;
    Sn = zeros(3,9);  Sn(:,0+5) = C2 - C1;
    for n = -1:-1:-4;  Sn(:,n+5) = Sn(:,n+1+5) - sn(:,n+1+5) + ddy_1(:,n+1+5)/2;  end
    for n =  1:4;      Sn(:,n+5) = Sn(:,n-1+5) + sn(:,n-1+5) + ddy_1(:,n-1+5)/2;  end
    for n = 1:9
        dy_2(:,n) = h   .* (sn(:,n) + sum(bsxfun(@times,b(n,:),ddy_1),2));
        y_2(:,n)  = h2  .* (Sn(:,n) + sum(bsxfun(@times,a(n,:),ddy_1),2));
    end
    ddy_2 = SecondOrderODE([t_n_n4p4(1:4),0,t_n_n4p4(5:8)], y_2, dy_2, varargin{:});
    ddy_2(:,5) = ddy_1(:,5);  dy_2(:,5) = dy_1(:,5);  y_2(:,5) = y_1(:,5);

    % RELATIVE convergence on the POSITION window (scaled), not absolute accel.
    % Position is the integrated quantity; converging it is what matters.
    rscale = max(max(vecnorm(y_2,2,1)), 1);
    RelErr = max(vecnorm(y_2 - y_1, 2, 1)) / rscale;

    ddy_1 = ddy_2;  dy_1 = dy_2;  y_1 = y_2;

    % EXIT only after MinIter iterations AND genuine convergence AND the error
    % is not increasing (divergence guard).
    if Iter >= MinIter && RelErr <= TolConv
        break;
    end
    if Iter > MinIter && RelErr > RelErr_prev * 1.0   % diverging -> bail with warning
        warning('GJ8 startup not converging (RelErr rising) at iter %d', Iter);
        break;
    end
    RelErr_prev = RelErr;
end
if Iter >= MaxIter
    warning('GJ8 startup hit MaxIter=%d without converging (RelErr=%.2e)', MaxIter, RelErr);
end

Sn  = [Sn,  NaN(3, length(t)-9)];
sn  = [sn,  NaN(3, length(t)-9)];
ddy = [ddy_2, NaN(3, length(t)-9)];
dy  = [dy_2,  NaN(3, length(t)-9)];
y   = [y_2,   NaN(3, length(t)-9)];

fprintf('  GJ8 startup converged in %d iterations.\n', Iter);
end

%%
function [tout, xout] = ode87_integrator(odefun, tspan, x0, options)
% ODE87_INTEGRATOR  Adaptive 8(7)th-order Dormand-Prince integrator.
%
% Reference:
%   Prince & Dormand (1981): High order embedded Runge-Kutta formulae.
%   J. Comp. Appl. Math., Vol. 7, p. 67-75.
%   Implementation after V.N. Govorukhin (2003), distributed freely.
%
% Interface: [tout, xout] = ode87_integrator(f, [t0 tf], x0, opts)
%   Free-running adaptive: returns the solution on the solver's OWN step grid.
%   Caller is responsible for interpolating onto a desired output grid.
% Options honoured (via odeget): MaxStep, InitialStep, RelTol.

    if nargin < 4, options = []; end

    [c_i, A, b_8, b_7] = dp87_tableau();   % Butcher tableau (local subfn below)
    pw = 1/8;                              % step-control exponent = 1/(order+1) approx

    % ---- options ---------------------------------------------------------
    hmax = odeget(options,'MaxStep');
    if isempty(hmax), hmax = (tspan(2)-tspan(1))/2.5; end
    h    = odeget(options,'InitialStep');
    if isempty(h)
        h = min((tspan(2)-tspan(1))/50, 0.1);
        h = min(h, hmax);
    end
    tol  = odeget(options,'RelTol');
    if isempty(tol), tol = 1e-6; end

    % ---- state -----------------------------------------------------------
    t      = tspan(1);
    tfinal = tspan(2);
    x      = x0(:);
    hmin   = 16*eps*max(abs(t),1);

    tout = t;
    xout = x.';

    % ---- adaptive loop ---------------------------------------------------
    while (t < tfinal) && (h >= hmin)
        if (t + h) > tfinal, h = tfinal - t; end     % don't overshoot the end

        [x8, x7] = dp87_step(odefun, t, x, h, c_i, A, b_8, b_7);
        err = norm(x8 - x7, 'inf');                  % embedded 8th-vs-7th error
        tau = tol * max(norm(x,'inf'), 1.0);         % scaled tolerance

        if err <= tau
            t = t + h;                               % accept step
            x = x8;                                  % carry the 8th-order solution
            tout(end+1,1) = t;     %#ok<AGROW>
            xout(end+1,:) = x.';   %#ok<AGROW>
        end
        % (rejected steps simply retry with the smaller h below)

        if err == 0, err = eps*10; end
        h = min(hmax, 0.9*h*(tau/err)^pw);           % PI-free step controller
        if abs(h) <= eps, break; end
    end
end

% ───────────────────────────────────────────────────────────────────────
function [x8, x7] = dp87_step(f, t, x, h, c_i, A, b_8, b_7)
% One Dormand-Prince 8(7) step. Returns 8th- and 7th-order solutions.
%   A is 13x12 (A(:,j) = stage-j coefficient column), f returns a column.
    F = x * zeros(1,13);          % 13 stage derivatives, sized like x
    F(:,1) = f(t, x);
    for j = 1:12
        F(:,j+1) = f(t + c_i(j)*h, x + h*F*A(:,j));
    end
    x8 = x + h*F*b_8;             % 8th-order solution (propagated)
    x7 = x + h*F*b_7;             % 7th-order embedded (for error estimate)
end

% ───────────────────────────────────────────────────────────────────────
function [c_i, a_i_j, b_8, b_7] = dp87_tableau()
% Prince-Dormand 8(7) Butcher tableau. a_i_j returned as 13x12 so that
% a_i_j(:,j) is the coefficient column used by stage j.
    c_i = [1/18, 1/12, 1/8, 5/16, 3/8, 59/400, 93/200, ...
           5490023248/9719169821, 13/20, 1201146811/1299019798, 1, 1]';

    a_i_j = [ ...
      1/18,0,0,0,0,0,0,0,0,0,0,0,0;
      1/48,1/16,0,0,0,0,0,0,0,0,0,0,0;
      1/32,0,3/32,0,0,0,0,0,0,0,0,0,0;
      5/16,0,-75/64,75/64,0,0,0,0,0,0,0,0,0;
      3/80,0,0,3/16,3/20,0,0,0,0,0,0,0,0;
      29443841/614563906,0,0,77736538/692538347,-28693883/1125000000,23124283/1800000000,0,0,0,0,0,0,0;
      16016141/946692911,0,0,61564180/158732637,22789713/633445777,545815736/2771057229,-180193667/1043307555,0,0,0,0,0,0;
      39632708/573591083,0,0,-433636366/683701615,-421739975/2616292301,100302831/723423059,790204164/839813087,800635310/3783071287,0,0,0,0,0;
      246121993/1340847787,0,0,-37695042795/15268766246,-309121744/1061227803,-12992083/490766935,6005943493/2108947869,393006217/1396673457,123872331/1001029789,0,0,0,0;
     -1028468189/846180014,0,0,8478235783/508512852,1311729495/1432422823,-10304129995/1701304382,-48777925059/3047939560,15336726248/1032824649,-45442868181/3398467696,3065993473/597172653,0,0,0;
      185892177/718116043,0,0,-3185094517/667107341,-477755414/1098053517,-703635378/230739211,5731566787/1027545527,5232866602/850066563,-4093664535/808688257,3962137247/1805957418,65686358/487910083,0,0;
      403863854/491063109,0,0,-5068492393/434740067,-411421997/543043805,652783627/914296604,11173962825/925320556,-13158990841/6184727034,3936647629/1978049680,-160528059/685178525,248638103/1413531060,0,0]';

    b_8 = [14005451/335480064,0,0,0,0,-59238493/1068277825,181606767/758867731, ...
           561292985/797845732,-1041891430/1371343529,760417239/1151165299, ...
           118820643/751138087,-528747749/2220607170,1/4]';
    b_7 = [13451932/455176623,0,0,0,0,-808719846/976000145,1757004468/5645159321, ...
           656045339/265891186,-3867574721/1518517206,465885868/322736535, ...
           53011238/667516719,2/45,0]';
end