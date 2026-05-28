%% Load the respective packages
import org.orekit.time.*                              % AbsoluteDate, TimeScalesFactory
import org.orekit.frames.*                            % FramesFactory (ITRF, EME2000)
import org.orekit.utils.*                             % PVCoordinates, IERSConventions
import org.hipparchus.geometry.euclidean.threed.*     % Vector3D
import org.orekit.estimation.measurements.*           % PV, ObservableSatellite

%% Simulation Parameters
stride = 1; % in seconds
iers_version = '2010';

%% Parse the GNV1B file to extract PV 

[data, meta] = parseGNV1B('gracefo_data', 'GNV1B_2019-06-15_C_04.txt');

keep = (data.qual == "00000000");          % string compare preserves the bits
fprintf('GNV1B: keeping %d of %d records (%.1f%%)\n', ...
        nnz(keep), numel(keep), 100*nnz(keep)/numel(keep));

% then index every field by `keep` if you want a filtered copy
% (or carry `keep` alongside and let the measurement-builder skip flagged rows)

%% PreAllocate arrays
pv_eci_array = zeros(6, numel(data.t));

%% Initial Conditions
gps = TimeScalesFactory.getGPS();
graceEpoch = AbsoluteDate(2000, 1, 1, 12, 0, 0.0, gps);
eme2000 = FramesFactory.getEME2000();
sat = ObservableSatellite(0);
measurements = java.util.ArrayList();    % Array list to store measurements for estimator

switch strtrim(iers_version)
        case '1996', convention = IERSConventions.IERS_1996;
        case '2003', convention = IERSConventions.IERS_2003;
        case '2010', convention = IERSConventions.IERS_2010;
        otherwise
            error('propagateOrbit:badConvention', ...
                'iers_version must be ''1996'', ''2003'', or ''2010''.');
end
itrf = FramesFactory.getITRF(convention, false);  % Set to false to ignore Tidal Effects in EOP



%% Generate Measurements
for k = 1:stride:numel(data.t)/10
        time = k - 1

        if ~keep(k)
                continue;
        end
        date = graceEpoch.shiftedBy(data.t(k));
        r_itrf = Vector3D(data.r(k,1), data.r(k,2), data.r(k,3));
        v_itrf = Vector3D(data.v(k,1), data.v(k,2), data.v(k,3));
        pv_itrf = PVCoordinates(r_itrf, v_itrf);

        sigmaPos = data.sig_r(k, :);
        sigmaVel = data.sig_v(k, :);

        itrf2eci = itrf.getTransformTo(eme2000, date);
        pv_eci = itrf2eci.transformPVCoordinates(pv_itrf);

        pv = PV(date, pv_eci.getPosition(), pv_eci.getVelocity(), ...
                sigmaPos, sigmaVel, 1.0, sat);

        measurements.add(pv);

        p = pv.getPosition();
        v = pv.getVelocity();

        pv_eci_array(:, k) = [p.getX(); p.getY(); p.getZ(); ...
                              v.getX(); v.getY(); v.getZ()];
end

fprintf('Built %d measurements!\n', measurements.size());

%% Diagnostic plots — sanity-check the EME2000 states before estimation

% Drop any all-zero columns (unfilled preallocation / skipped records).
nonzero = any(pv_eci_array ~= 0, 1);
pv_plot = pv_eci_array(:, nonzero);
N_plot  = size(pv_plot, 2);

% Time axis in hours from the first record, matching the stride.
t_idx = 1:stride:numel(data.t);
t_idx = t_idx(1:N_plot);
t_hr  = (data.t(t_idx) - data.t(t_idx(1))) / 3600;

r_plot = pv_plot(1:3, :);                  % position [m]
v_plot = pv_plot(4:6, :);                  % velocity [m/s]

rNorm    = vecnorm(r_plot, 2, 1);          % geocentric radius [m]
speed    = vecnorm(v_plot, 2, 1);          % speed [m/s]
Re       = 6378137.0;                      % WGS84 equatorial radius [m]
altitude = (rNorm - Re) / 1e3;             % approx altitude [km]

% Figure 1 — 3D orbit track in EME2000
figure('Name', 'EME2000 orbit track', 'Color', 'w');
plot3(r_plot(1,:)/1e3, r_plot(2,:)/1e3, r_plot(3,:)/1e3, 'b-');
hold on;
plot3(0, 0, 0, 'k.', 'MarkerSize', 20);    % Earth centre
grid on; axis equal;
xlabel('X [km]'); ylabel('Y [km]'); zlabel('Z [km]');
title('GRACE-FO trajectory in EME2000');
legend('Orbit', 'Earth centre', 'Location', 'best');

% Figure 2 — altitude vs. time
figure('Name', 'Altitude vs time', 'Color', 'w');
plot(t_hr, altitude, 'b-');
grid on;
xlabel('Time [h]'); ylabel('Altitude [km]');
title(sprintf('Approx. altitude (mean %.1f km)', mean(altitude)));

% Figure 3 — position and velocity components vs. time
figure('Name', 'PV components vs time', 'Color', 'w');
subplot(2,1,1);
plot(t_hr, r_plot(1,:)/1e3, t_hr, r_plot(2,:)/1e3, t_hr, r_plot(3,:)/1e3);
grid on; ylabel('Position [km]');
legend('X', 'Y', 'Z', 'Location', 'best');
title('EME2000 position components');
subplot(2,1,2);
plot(t_hr, v_plot(1,:)/1e3, t_hr, v_plot(2,:)/1e3, t_hr, v_plot(3,:)/1e3);
grid on; xlabel('Time [h]'); ylabel('Velocity [km/s]');
legend('Vx', 'Vy', 'Vz', 'Location', 'best');
title('EME2000 velocity components');

% Figure 4 — speed vs. time
figure('Name', 'Speed vs time', 'Color', 'w');
plot(t_hr, speed/1e3, 'b-');
grid on;
xlabel('Time [h]'); ylabel('Speed [km/s]');
title(sprintf('Orbital speed (mean %.3f km/s)', mean(speed)/1e3));