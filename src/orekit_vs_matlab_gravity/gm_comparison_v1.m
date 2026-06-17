%% compareGravityECEF_gfc.m — ECEF vs ECEF, IDENTICAL coefficient file 
clear; clc; 
startup; 

% ─── EDIT THESE TWO LINES ──────────────────────────────────────────────── 
gfc_file   = 'EGM2008.gfc';                              % exact filename 
gfc_folder = 'C:\Users\Orbitt16\Desktop\matlab-orekit\src\orekit_vs_matlab_gravity';  % folder containing it 
% ───────────────────────────────────────────────────────────────────────── 
deg = 70; 

%% 0. Time / frames 
utc = org.orekit.time.TimeScalesFactory.getUTC(); 
t0  = org.orekit.time.AbsoluteDate(int32(2025),int32(1),int32(1), ... 
    int32(0),int32(0),0.0, utc); 
itrf    = org.orekit.frames.FramesFactory.getITRF( ... 
    org.orekit.utils.IERSConventions.IERS_2010, true); 
eme2000 = org.orekit.frames.FramesFactory.getEME2000(); 

%% 1. Force Orekit to load YOUR .gfc and nothing else 
import_done = false; %#ok  % (no imports — fully qualified everywhere) 
 
% clear any default/previously-registered gravity readers 
javaMethod('clearPotentialCoefficientsReaders', ... 
    'org.orekit.forces.gravity.potential.GravityFieldFactory'); 
 
% register a reader for YOUR file 
reader = org.orekit.forces.gravity.potential.ICGEMFormatReader(gfc_file, true); 
javaMethod('addPotentialCoefficientsReader', ... 
    'org.orekit.forces.gravity.potential.GravityFieldFactory', reader); 
 
% make the folder containing the .gfc visible to the data manager 
dm = org.orekit.data.DataContext.getDefault().getDataProvidersManager(); 
dm.addProvider(org.orekit.data.DirectoryCrawler(java.io.File(gfc_folder))); 
 
% now build the provider (also via javaMethod for consistency) 
provider = javaMethod('getNormalizedProvider', ... 
    'org.orekit.forces.gravity.potential.GravityFieldFactory', ... 
    int32(deg), int32(deg)); 
model = org.orekit.forces.gravity.HolmesFeatherstoneAttractionModel(itrf, provider); 
mu = provider.getMu(); 
Re = provider.getAe(); 
fprintf('Orekit provider : deg=%d  mu=%.10e  ae=%.4f\n', ... 
        provider.getMaxDegree(), mu, Re);

%% 2. Parse the SAME .gfc for MATLAB 
mat_file = fullfile(gfc_folder, 'gfc_custom.mat'); 
info = gfc2mat(fullfile(gfc_folder, gfc_file), mat_file, double(deg), mu, Re); 
fprintf('File identity   : dGM = %.3e   dRe = %.3e   tide = %s\n', ... 
        info.GM - mu, info.Re - Re, info.tide); 
assert(info.GM == mu && info.Re == Re, ... 
    'Header constants differ from Orekit provider — different file loaded?'); 

%% 3. Test point (any ECEF point; R used once to make it, then irrelevant) 
r_eci = [6578136.0; 0.0; 0.0]; 
tfm = eme2000.getTransformTo(itrf, t0); 
p   = tfm.transformPosition(org.hipparchus.geometry.euclidean.threed.Vector3D( ... 
    r_eci(1), r_eci(2), r_eci(3))); 
r_ecef = [p.getX(); p.getY(); p.getZ()]; 
fprintf('r_ecef          : [%.6f, %.6f, %.6f] m\n\n', r_ecef); 

%% 4. Orekit evaluation (ECEF in -> ECEF out) 
pos = org.hipparchus.geometry.euclidean.threed.Vector3D( ... 
    r_ecef(1), r_ecef(2), r_ecef(3)); 
g = model.gradient(t0, pos, mu); 
if isjava(g), g = [g.getX(); g.getY(); g.getZ()]; else, g = double(g(:)); end 
a_orekit = g - (mu/norm(r_ecef)^3) * r_ecef; 


%% 5. MATLAB evaluation — SAME .gfc via 'Custom' mode 
[gx, gy, gz] = gravitysphericalharmonic(r_ecef.', 'Custom', double(deg), ... 
                                        {mat_file @load}, 'Error'); 
a_matlab = [gx; gy; gz]; 

%% 6. Verdict 
d   = a_orekit - a_matlab; 
rel = norm(d)/norm(a_orekit); 
fprintf('Orekit a_ecef : %+18.12f %+18.12f %+18.12f\n', a_orekit); 
fprintf('MATLAB a_ecef : %+18.12f %+18.12f %+18.12f\n', a_matlab); 
fprintf('diff          : %+13.6e %+13.6e %+13.6e\n', d); 
fprintf('REL DIFF      : %.6e\n', rel); 
if rel < 1e-11 
    fprintf('=> Pure-algorithm agreement at machine level. Case closed.\n'); 
elseif rel < 1e-8 
    fprintf('=> Effectively identical; residual is float-ordering noise.\n'); 
else 
    fprintf('=> Unexpected — check section-2 constants line and C20 print.\n'); 
end
%% 7. ECI-side comparison — one R, used by both sides (complete, fixed) 
% -- 7a. Build a state at t0 and get Orekit's a_eci ----------------------- 
pv = org.orekit.utils.PVCoordinates( ... 
        org.hipparchus.geometry.euclidean.threed.Vector3D( ... 
            r_eci(1), r_eci(2), r_eci(3)), ... 
        org.hipparchus.geometry.euclidean.threed.Vector3D(0.0, 7784.26, 0.0)); 
orbit = org.orekit.orbits.CartesianOrbit( ... 
            org.orekit.utils.TimeStampedPVCoordinates(t0, pv), ... 
            eme2000, mu); 
state = org.orekit.propagation.SpacecraftState(orbit); 
 
acc = model.acceleration(state, model.getParameters());   % NON-central only 
if isjava(acc), a_pert_eci = [acc.getX(); acc.getY(); acc.getZ()]; 
else,           a_pert_eci = double(acc(:)); end 
 
rn_eci       = norm(r_eci); 
a_eci_orekit = a_pert_eci - (mu/rn_eci^3) * r_eci(:);     % + central term 
 
% -- 7b. MATLAB a_ecef -> ECI via Orekit's OWN inverse transform ---------- 
tfm_inv = itrf.getTransformTo(eme2000, t0); 
am = tfm_inv.transformVector( ... 
        org.hipparchus.geometry.euclidean.threed.Vector3D( ... 
            a_matlab(1), a_matlab(2), a_matlab(3))); 
a_eci_matlab = [am.getX(); am.getY(); am.getZ()]; 
 
% -- 7c. Verdict ---------------------------------------------------------- 
d_eci   = a_eci_orekit - a_eci_matlab; 
rel_eci = norm(d_eci)/norm(a_eci_orekit); 
fprintf('\nOrekit a_eci  : %+18.12f %+18.12f %+18.12f\n', a_eci_orekit); 
fprintf('MATLAB->eci   : %+18.12f %+18.12f %+18.12f\n', a_eci_matlab); 
fprintf('diff          : %+13.6e %+13.6e %+13.6e\n', d_eci); 
fprintf('REL DIFF (eci): %.6e\n', rel_eci); 
 
% -- 7d. Roundtrip: Orekit a_eci -> ECEF vs Orekit's own a_ecef ----------- 
tfm_fwd = eme2000.getTransformTo(itrf, t0); 
ab = tfm_fwd.transformVector( ... 
        org.hipparchus.geometry.euclidean.threed.Vector3D( ... 
            a_eci_orekit(1), a_eci_orekit(2), a_eci_orekit(3))); 
a_ecef_rt = [ab.getX(); ab.getY(); ab.getZ()]; 
fprintf('roundtrip rel : %.6e\n', norm(a_ecef_rt - a_orekit)/norm(a_orekit));



























