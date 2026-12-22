% anim.m : génère img*.png à partir de save*.m
dx = str2double(getenv('DX'));   % même valeur que -dx
dt = str2double(getenv('DT'));   % même valeur que -dt

if isfinite(dx) && dx > 0
    if dx > 1
        error('DX doit être strictement positif et inférieur ou égal à 1.');
    end
    % Le solveur utilise un domaine [0,1] et ceil(1/dx) intervalles.
    M = ceil(1 / dx) + 1;
    N = M;
    dx = 1 / (M - 1);            % pas réellement utilisé après arrondi
else
    M = str2double(getenv('M')); % dimensions explicites si DX n'est pas fourni
    N = str2double(getenv('N'));
    if ~isfinite(M) || ~isfinite(N) || M < 2 || N < 2 || M ~= fix(M) || N ~= fix(N)
        error('Définir DX, ou des dimensions entières M et N supérieures ou égales à 2.');
    end
    dx = 1 / (M - 1);
end

if ~isfinite(dt) || dt <= 0
    error('DT doit être un nombre strictement positif.');
end

figure('visible','off');
colormap('jet');

files = dir('save*.m');
nums  = sort(cellfun(@(s) sscanf(s,'save%d.m'), {files.name}));
if isempty(nums)
    error('Aucun fichier save*.m trouvé dans le répertoire courant.');
end

x = (0:M-1) * dx;
y = linspace(0, 1, N);

for k = 1:numel(nums)
    i = nums(k);
    eval(sprintf('save%d;', i));          % définit X
    if numel(X) ~= 2 * M * N
        error('save%d.m contient %d valeurs; DX=%g implique une grille %dx%d (attendu %d).', ...
              i, numel(X), dx, M, N, 2 * M * N);
    end
    iso = reshape(X, [2, numel(X)/2]);    % DOF entrelacés : ligne 1 = omega
    w = reshape(iso(1,:), [M, N]);        % x varie le plus vite
    contourf(x, y, w', -5:0.5:5);         % transposée : x horizontal, y vertical
    axis equal tight;
    colorbar;
    title(sprintf('omega, t = %g', i*dt));
    print('-dpng', '-r100', sprintf('img%05d.png', k));
end