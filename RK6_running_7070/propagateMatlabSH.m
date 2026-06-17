function [t_hist, state_hist, accel_hist, accel_hist_ecef] = propagateMatlabSH(jd0, state0, dt_s, tspan_s, p)

    % f only needs ECI acceleration for integration
    f = @(t, y) [ y(4:6); accelMatlabSH(t, y, p) ];

    h     = p.h_int;
    n_out = floor(abs(tspan_s)/abs(dt_s)) + 1;
    t_hist          = zeros(n_out,1);
    state_hist      = zeros(n_out,6);
    accel_hist      = zeros(n_out,3);
    accel_hist_ecef = zeros(n_out,3);

    y = state0(:); t = 0;
    t_hist(1)             = 0;
    state_hist(1,:)       = y';
    [a0, ae0]             = accelMatlabSH(0, y, p);
    accel_hist(1,:)       = a0';
    accel_hist_ecef(1,:)  = ae0';

    for j = 2:n_out
        t_target = (j-1)*dt_s;
        while t < t_target - 1e-9
            step = min(h, t_target - t);
            y    = rk6_luther_step(f, t, y, step);
            t    = t + step;
        end
        t_hist(j)            = t;
        state_hist(j,:)      = y';
        [aj, aej]            = accelMatlabSH(t, y, p);
        accel_hist(j,:)      = aj';
        accel_hist_ecef(j,:) = aej';
    end
end