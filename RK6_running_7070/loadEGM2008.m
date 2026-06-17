function [Cbar, Sbar, mu, Re] = loadEGM2008(gfc_file, nmax)
% loadEGM2008  Read fully-normalized EGM2008 coefficients from .gfc file.
%
%   Same file Orekit reads — ensures identical coefficients on both sides.
%   Handles Fortran D/d exponent notation (1.0d0, 1.0D0).

    fid = fopen(gfc_file, 'r');
    if fid < 0
        error('loadEGM2008:open', 'Cannot open: %s', gfc_file);
    end

    mu   = 3.986004415e14;
    Re   = 6378136.3;
    Cbar = zeros(nmax+1, nmax+1);
    Sbar = zeros(nmax+1, nmax+1);

    while ~feof(fid)
        line = strtrim(fgetl(fid));
        if ~ischar(line) || isempty(line), continue; end
        tok = strsplit(line);
        key = lower(tok{1});

        if strcmp(key,'earth_gravity_constant') || strcmp(key,'gravity_constant')
            mu = str2double(strrep(strrep(tok{2},'D','e'),'d','e'));
            continue;
        elseif strcmp(key,'radius')
            Re = str2double(strrep(strrep(tok{2},'D','e'),'d','e'));
            continue;
        end

        if numel(tok) >= 5 && (strcmp(key,'gfc') || strcmp(key,'gfct'))
            n = str2double(tok{2});
            m = str2double(tok{3});
            
            if n > nmax, break; end

            if isnan(n) || isnan(m) || n > nmax || m > nmax || m > n
                continue;
            end
            c_str = strrep(strrep(tok{4},'D','e'),'d','e');
            s_str = strrep(strrep(tok{5},'D','e'),'d','e');
            Cbar(n+1, m+1) = str2double(c_str);
            Sbar(n+1, m+1) = str2double(s_str);
        end
    end
    fclose(fid);

    if isnan(Cbar(1,1)) || Cbar(1,1) == 0
        Cbar(1,1) = 1.0;
    end

    fprintf('[GRAV] Loaded EGM2008 degree %d: mu=%.6e  Re=%.3f\n', nmax, mu, Re);
end