function info = gfc2mat(gfcFile, matFile, maxdeg, GM_in, Re_in) 
% GFC2MAT  ICGEM .gfc OR raw "n m C S" file -> MAT for 
% gravitysphericalharmonic(...,'Custom',...). Normalized C,S required. 
 
fid = fopen(gfcFile, 'r'); 
assert(fid > 0, 'Cannot open %s', gfcFile); 
 
% FORTRAN exponent fixer: 1.0d0 / 2.5D-11 -> 1.0e0 / 2.5e-11. 
% Touches ONLY digit[dD][sign]digit patterns — keywords are safe. 
fixexp = @(s) regexprep(s, '(\d)[dD]([+\-]?\d)', '$1e$2'); 
 
% ── diagnostic peek ────────────────────────────────────────────────────── 
fprintf('[gfc2mat] First lines of %s:\n', gfcFile); 
for i = 1:5 
    pk = fgetl(fid); 
    if ~ischar(pk), break; end 
    if ~isempty(pk) && (any(double(pk) > 127) || double(pk(1)) == 31) 
        fclose(fid); error('File appears binary/gzipped — extract first.'); 
    end 
    fprintf('   |%s|\n', pk(1:min(end,90))); 
end 
frewind(fid); 
 
% ── ICGEM header: keyword match on RAW line ────────────────────────────── 
GM = []; Re = []; nmax_file = []; tide = 'unknown'; nrm = 'unknown'; 
is_icgem = false; 
while true 
    line = fgetl(fid); 
    if ~ischar(line), break; end 
    raw = strtrim(line); 
    if startsWith(raw, 'earth_gravity_constant') 
        GM = sscanf(fixexp(raw), '%*s %f'); 
    elseif startsWith(raw, 'radius') 
        Re = sscanf(fixexp(raw), '%*s %f'); 
    elseif startsWith(raw, 'max_degree') 
        nmax_file = sscanf(raw, '%*s %d'); 
    elseif startsWith(raw, 'tide_system') 
        t = textscan(raw, '%s'); tide = t{1}{end}; 
    elseif startsWith(raw, 'norm') 
        t = textscan(raw, '%s'); nrm = t{1}{end}; 
    elseif startsWith(raw, 'end_of_head') 
        is_icgem = true; break; 
    end 
end 
 
if ~is_icgem 
    fprintf('[gfc2mat] No ICGEM header -> raw "n m C S" format assumed.\n'); 
    assert(nargin >= 5, 'Headerless file: call gfc2mat(file,out,deg,GM,Re).'); 
    GM = GM_in; Re = Re_in; nmax_file = maxdeg; 
    frewind(fid); 
end 
assert(~isempty(GM) && ~isempty(Re) && ~isempty(nmax_file), ... 
       'GM/Re/max_degree unresolved from header.'); 
if is_icgem && ~strcmp(nrm,'unknown') && ~contains(nrm,'fully_normalized') 
    fclose(fid); 
    error('File norm="%s" — ''Custom'' mode needs fully normalized coeffs.', nrm); 
end 
 
degree = min(double(maxdeg), double(nmax_file)); 
C = zeros(degree+1, degree+1);  S = zeros(degree+1, degree+1); 
C(1,1) = 1.0; 
count = 0; 
 
% ── coefficients ───────────────────────────────────────────────────────── 
while true 
    line = fgetl(fid); 
    if ~ischar(line), break; end 
    line = strtrim(line); 
    if isempty(line), continue; end 
    if is_icgem 
        if ~startsWith(line, 'gfc'), continue; end 
        v = sscanf(fixexp(line), '%*s %d %d %f %f'); 
    else 
        v = sscanf(fixexp(line), '%d %d %f %f'); 
    end 
    if numel(v) < 4, continue; end 
    n = v(1); m = v(2); 
    if n > degree, break; end            % file sorted by degree -> early exit 
    if m <= n 
        C(n+1,m+1) = v(3);  S(n+1,m+1) = v(4); 
        count = count + 1; 
    end 
end 
fclose(fid); 
 
expected = (degree+1)*(degree+2)/2 - 3;  % n=1 terms absent in EGM2008 
assert(count >= 0.95*expected, ... 
    'Parsed %d coeff lines, expected ~%d — format mismatch?', count, expected); 
 
save(matFile, 'GM', 'Re', 'degree', 'C', 'S'); 
info = struct('GM',GM,'Re',Re,'degree',degree,'tide',tide,'norm',nrm,'count',count); 
fprintf(['[gfc2mat] OK: %d coeffs, deg %d, GM=%.10e, Re=%.4f\n' ... 
         '          tide=%s | norm=%s\n' ... 
         '          C20=%+.15e (ref -4.84165143790815e-04)\n'], ... 
        count, degree, GM, Re, tide, nrm, C(3,1)); 
end