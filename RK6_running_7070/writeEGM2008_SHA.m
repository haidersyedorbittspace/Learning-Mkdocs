function writeEGM2008_SHA(p, output_file)
% writeEGM2008_SHA  Write EGM2008 coefficients to SHA format file.
%
%   Compatible with MATLAB's gravitysphericalharmonic 'Custom' model.
%   Format matches GMM2BC80_SHA.txt from Aerospace Toolbox.
%
%   Usage:
%     writeEGM2008_SHA(p, 'EGM2008_SHA.txt');
%     [gx,gy,gz] = gravitysphericalharmonic(r_row, 'Custom', p.nmax, ...
%         {'EGM2008_SHA.txt', @astReadSHAFile}, 'None');
%
%   Inputs:
%     p           - parameter struct from buildParamsSH (has p.C, p.S, p.mu, p.Re, p.nmax)
%     output_file - path to write SHA file

    Re_km    = p.Re / 1e3;           % SHA format uses km
    GM_km3s2 = p.mu / 1e9;           % SHA format uses km^3/s^2
    omega    = 7.2921150e-5;          % rad/s

    fprintf('Writing SHA file: %s\n', output_file);

    fid = fopen(output_file, 'w');
    if fid < 0
        error('Cannot open file: %s', output_file);
    end

    % Header line: Re[km], GM[km^3/s^2], omega[rad/s], nmax, mmax, 1, 0, 0
    fprintf(fid, ' %22.16E, %22.16E, %22.16E, %4d, %4d, %4d, %22.16E, %22.16E\n', ...
        Re_km, GM_km3s2, omega, p.nmax, p.nmax, 1, 0.0, 0.0);

    % Coefficient lines: n, m, Cnm, Snm, sigma_Cnm, sigma_Snm
    % sigma values set to 0 (not needed for gravity evaluation)
    for n = 2:p.nmax
        for m = 0:n
            Cnm = p.C(n+1, m+1);
            Snm = p.S(n+1, m+1);
            fprintf(fid, ' %5d, %4d, %22.16E, %22.16E, %22.16E, %22.16E\n', ...
                n, m, Cnm, Snm, 0.0, 0.0);
        end
    end

    fclose(fid);
    fprintf('SHA file written: %d degrees, %d coefficients.\n', ...
        p.nmax, p.nmax*(p.nmax+2)-3);
end