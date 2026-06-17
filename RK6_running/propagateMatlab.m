function [t_hist, state_hist, accel_hist] = propagateMatlab(jd0, state0, dt_s, tspan_s, p)
% propagateMatlab  Pure-MATLAB orbit propagator using RK6 Luther.
%
%   [t_hist, state_hist, accel_hist] = propagateMatlab(jd0, state0, dt_s, tspan_s, p)
%
%   Pipeline:  acceleration (accelMatlab) -> propagate -> integrate (RK6 Luther)
%              -> r, v, a
%
%   Inputs:
%     jd0      - epoch Julian Date (UTC)
%     state0   - [6x1] initial ECI state [x;y;z;vx;vy;vz]  [m, m/s]
%     dt_s     - OUTPUT step size [s]
%     tspan_s  - total duration [s]
%     p        - parameter struct from buildParams (must contain p.h_int)
%
%   Outputs:
%     t_hist     - [N x 1] elapsed seconds
%     state_hist - [N x 6] ECI states [m, m/s]
%     accel_hist - [N x 3] ECI acceleration [m/s^2]

    % RHS handle: dy/dt = [v; a]
    f = @(t, y) [ y(4:6); accelMatlab(t, y, p) ];

    % Internal fixed integration step (RK6). Output sampled every dt_s.
    h = p.h_int;
    n_out = floor(abs(tspan_s)/abs(dt_s)) + 1;

    t_hist     = zeros(n_out, 1);
    state_hist = zeros(n_out, 6);
    accel_hist = zeros(n_out, 3);

    % Initial sample
    y = state0(:);
    t = 0;
    t_hist(1)       = 0;
    state_hist(1,:) = y';
    accel_hist(1,:) = accelMatlab(0, y, p)';

    for j = 2:n_out
        t_target = (j-1)*dt_s;
        % March with fixed RK6 steps of size h until reaching t_target
        while t < t_target - 1e-9
            step = min(h, t_target - t);
            y = rk6_luther_step(f, t, y, step);   % <-- YOUR RK6 file
            t = t + step;
        end
        t_hist(j)       = t;
        state_hist(j,:) = y';
        accel_hist(j,:) = accelMatlab(t, y, p)';
    end
end
