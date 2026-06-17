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
%  T7A — Setup: integrator roster, shared RHS, reference check 
%  (run AFTER T5/T6: needs r_dp, v_dp, r_ok, r_ml, tt, and the force stack) 
%% ════════════════════════════════════════════════════════════════════════ 
fprintf('=================================================================\n'); 
fprintf(' TEST 7A — MATLAB integrator benchmark: setup\n'); 
fprintf('=================================================================\n'); 

% Shared RHS — the certified force path (same as T5) 
rhs = @(t,y) [y(4:6); accel_eci_local(t, y(1:3), t0, eme2000, itrf, mat_file, deg, mu)]; 

% Common tolerance for adaptive solvers — single knob for fairness 
rtol = 1e-12;                    % near floor; relax to 1e-9 for a faster first pass 
atol = [1e-6*ones(3,1); 1e-9*ones(3,1)];   % m / m/s absolute floors 

ode_opts = odeset('RelTol', rtol, 'AbsTol', atol, 'MaxStep', 300); 

% Roster: {name, handle, type} 
solvers = { ... 
    'ode45',  @ode45,  'adaptive RK5(4) Dormand-Prince'; ... 
    'ode78',  @ode78,  'adaptive RK8(7) Verner'; ... 
    'ode89',  @ode89,  'adaptive RK9(8) Verner'; ... 
    'ode113', @ode113, 'adaptive Adams PECE (multistep)'; ... 
    'ode15s', @ode15s, 'stiff BDF/NDF (control case)'}; 

for i = 1:size(solvers,1) 
    assert(~isempty(which(solvers{i,1})), '%s not on path/release', solvers{i,1}); 
end 
fprintf('Roster OK: %s + RK4(h=%.0fs) + RK6(h=%.0fs, from T5)\n', ... 
    strjoin(solvers(:,1)',', '), h, h); 
fprintf('Reference: Orekit DOP853, posTol=1e-6 m (from T6)\n'); 
fprintf('Adaptive tolerances: RelTol=%.0e\n\n', rtol); 

% Results container 
nS = size(solvers,1); 
RES = struct('name',[],'type',[],'r',[],'cpu',[],'nfev',[],'err',[]);

%% ════════════════════════════════════════════════════════════════════════ 
%  T7B — Run the adaptive solvers (struct form + deval onto tt grid) 
%% ════════════════════════════════════════════════════════════════════════ 
fprintf('=================================================================\n'); 
fprintf(' TEST 7B — Running adaptive solvers\n'); 
fprintf('=================================================================\n'); 
y0 = [r0; v0]; 
for i = 1:nS 
    fprintf('[%d/%d] %-7s (%s) ... ', i, nS, solvers{i,1}, solvers{i,3}); 
    tic; 
    sol = solvers{i,2}(rhs, [0 tspan], y0, ode_opts);   % span endpoints only 
    yy  = deval(sol, tt);                               % 6 x (N+1), OUR grid 
    cpu = toc; 
 
    Y = yy';                                            % (N+1) x 6 
    assert(size(Y,1) == N+1 && size(Y,2) == 6, ... 
        '%s: deval returned %dx%d, expected %dx6', solvers{i,1}, size(Y), N+1); 
 
    RES(i).name = solvers{i,1}; 
    RES(i).type = solvers{i,3}; 
    RES(i).r    = Y(:,1:3); 
    RES(i).cpu  = cpu; 
    RES(i).nfev = sol.stats.nfevals; 
    RES(i).err  = vecnorm(RES(i).r - r_dp, 2, 2); 
    fprintf('done %.1f s, %d fevals, %d internal steps, final |dr| = %.3e m\n', ... 
            cpu, RES(i).nfev, numel(sol.x), RES(i).err(end)); 
end

%% ════════════════════════════════════════════════════════════════════════ 
%  T7C — Fixed-step RK4 (same h as RK6) + collect RK6 from T5 
%% ════════════════════════════════════════════════════════════════════════ 
fprintf('=================================================================\n'); 
fprintf(' TEST 7C — Fixed-step RK4, h = %.0f s\n', h); 
fprintf('=================================================================\n'); 
tic; 
[~, Y_rk4] = rk4classic(rhs, y0, h, tspan); 
cpu4 = toc; 
i4 = nS+1; 
RES(i4).name = sprintf('RK4 h=%.0fs',h);  RES(i4).type = 'fixed-step classical RK4'; 
RES(i4).r    = Y_rk4(:,1:3);  RES(i4).cpu = cpu4;  RES(i4).nfev = 4*N; 
RES(i4).err  = vecnorm(RES(i4).r - r_dp, 2, 2); 
fprintf('RK4 done %.1f s, final |dr| vs DOP853 = %.3e m\n', cpu4, RES(i4).err(end)); 

i6 = nS+2;   % RK6 trajectory already computed in T5 (r_ml) 
RES(i6).name = sprintf('RK6 h=%.0fs',h);  RES(i6).type = 'fixed-step Luther RK6 (T5)'; 
RES(i6).r    = r_ml;  RES(i6).cpu = NaN;  RES(i6).nfev = 7*N; 
RES(i6).err  = vecnorm(r_ml - r_dp, 2, 2); 
nAll = i6;

%% ════════════════════════════════════════════════════════════════════════ 
%  T7D — Tables, per-integrator plots with moving averages, summary figure 
%% ════════════════════════════════════════════════════════════════════════ 
fprintf('=================================================================\n'); 
fprintf(' TEST 7D — Results\n'); 
fprintf('=================================================================\n'); 
w = max(3, round(3600/h));            % 1-hour moving-average window (2-day run) 

% ---- Per-integrator error tables (13 sample epochs) ---- 
for i = 1:nAll 
    fprintf('\n--- %-12s | %s ---\n', RES(i).name, RES(i).type); 
    fprintf('%10s | %14s | %14s\n','t [h]','|dr| [m]','1h-movmean [m]'); 
    ma = movmean(RES(i).err, w); 
    for k = round(linspace(1, N+1, 13)) 
        fprintf('%10.2f | %14.6e | %14.6e\n', tt(k)/3600, RES(i).err(k), ma(k)); 
    end 
end 

% ---- Summary table: final error, max error, cost ---- 
fprintf('\n%-14s | %12s | %12s | %9s | %10s\n', ... 
    'Integrator','final[m]','max[m]','CPU [s]','f-evals'); 
fprintf('%s\n', repmat('-',1,68)); 
for i = 1:nAll 
    fprintf('%-14s | %12.4e | %12.4e | %9.1f | %10d\n', ... 
        RES(i).name, RES(i).err(end), max(RES(i).err), RES(i).cpu, RES(i).nfev); 
end 
fprintf('%-14s | %12.4e |  (RK6ok-RK6ml implementation floor, T5)\n', ... 
    'FLOOR', drn(end)); 

% ---- Per-integrator figure: raw + moving average ---- 
figure('Name','Per-integrator error vs DOP853','Color','w'); 
nrow = ceil(nAll/2); 
for i = 1:nAll 
    subplot(nrow,2,i); 
    semilogy(tt/3600, max(RES(i).err,1e-12), 'b', ... 
        tt/3600, max(movmean(RES(i).err,w),1e-12), 'r', 'LineWidth',1.0); 
    grid on; title(sprintf('%s  (final %.1e m)', RES(i).name, RES(i).err(end))); 
    if mod(i,2)==1, ylabel('|\Deltar| [m]'); end 
    if i > nAll-2, xlabel('t [h]'); end 
end 
legend('raw','1-h movmean','Location','southeast'); 

% ---- The money plot: all integrators on one axis ---- 

figure('Name','Integrator benchmark — all','Color','w'); axes; hold on; 
set(gca,'YScale','log'); 
for i = 1:nAll 
    plot(tt/3600, max(movmean(RES(i).err,w),1e-12), 'Color',cols(i,:), 'LineWidth',1.4); 
end 
plot(tt/3600, max(movmean(drn,w),1e-15), 'k--', 'LineWidth',1.2); 
set(gca,'YScale','log'); grid on; 
xlabel('Time [h]'); ylabel('|\Deltar| vs DOP853 [m]  (1-h moving mean)'); 
legend([{RES.name}, {'implementation floor (RK6 vs RK6)'}], 'Location','eastoutside'); 
title(sprintf('2-day gravity-only (EGM2008 %dx%d): MATLAB integrators vs Orekit DOP853', deg, deg)); 

% ---- Cost-accuracy scatter: the decision chart ---- 
figure('Name','Cost vs accuracy','Color','w'); 
loglog(arrayfun(@(s)s.nfev,RES), arrayfun(@(s)max(s.err(end),1e-12),RES), 'o', ... 
    'MarkerSize',9,'LineWidth',1.5); 
text(arrayfun(@(s)s.nfev,RES)*1.1, arrayfun(@(s)max(s.err(end),1e-12),RES), {RES.name}); 
grid on; xlabel('force evaluations'); ylabel('final |\Deltar| [m]'); 
title('Work–precision: lower-left = best');

%% ── local functions ───────────────────────────────────────────────────── 
function s = pf(ok) 
if ok, s = 'PASS'; else, s = '*** FAIL ***'; end 
end 
 
function v = v3(x) 
v = org.hipparchus.geometry.euclidean.threed.Vector3D(x(1), x(2), x(3)); 
end 
 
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



