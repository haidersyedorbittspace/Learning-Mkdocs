%% checkEGM2008  Verify that the EGM2008 gravity file loads correctly.

setup_orekit();

import org.orekit.forces.gravity.potential.GravityFieldFactory;
import org.orekit.forces.gravity.potential.ICGEMFormatReader;

%% Register EGM2008 reader (same pattern as propagateOrbit)
GravityFieldFactory.clearPotentialCoefficientsReaders();
GravityFieldFactory.addPotentialCoefficientsReader( ...
    ICGEMFormatReader('EGM2008*.gfc', false));

%% Load a low-degree provider (degree 2 is enough to check C(2,0); fast)
try
    provider = GravityFieldFactory.getNormalizedProvider(2, 0);
catch ME
    fprintf('[FAIL] Could not load gravity provider.\n');
    fprintf('       %s\n', ME.message);
    fprintf('\nCheck that an EGM2008*.gfc file exists in orekit-data-main/\n');
    return
end

%% Print header info
fprintf('[OK]  Gravity model loaded successfully.\n');
fprintf('      Max degree available : %d\n', provider.getMaxDegree());
fprintf('      Max order  available : %d\n', provider.getMaxOrder());
fprintf('      Central body mu      : %.6e m^3/s^2\n', provider.getMu());
fprintf('      Reference radius     : %.3f m\n',       provider.getAe());

%% Spot-check a known EGM2008 coefficient: C(2,0) ~ -4.84165e-4
import org.orekit.time.AbsoluteDate;
c20 = provider.onDate(AbsoluteDate.J2000_EPOCH).getNormalizedCnm(2, 0);
fprintf('\n      C(2,0) = %.8e\n', c20);
if abs(c20 - (-4.84165e-4)) < 1e-8
    fprintf('[OK]  C(2,0) matches EGM2008 reference value.\n');
else
    fprintf('[WARN] C(2,0) = %.8e does not match expected EGM2008 value (~-4.84165e-4).\n', c20);
    fprintf('       A different gravity model may have been loaded.\n');
end

%% Also confirm a high-degree load if user wants 120x120
fprintf('\nTesting full 120x120 load...\n');
try
    provider120 = GravityFieldFactory.getNormalizedProvider(120, 120);
    fprintf('[OK]  120x120 provider loaded (degree=%d, order=%d).\n', ...
        provider120.getMaxDegree(), provider120.getMaxOrder());
catch ME
    fprintf('[FAIL] 120x120 load failed: %s\n', ME.message);
    fprintf('       The .gfc file may be truncated below degree 120.\n');
end
