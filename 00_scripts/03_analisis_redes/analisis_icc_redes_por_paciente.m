% analisis_icc_redes_por_paciente.m
% Analisis ICC(A,1) por red promediada (RS vs Pseudo-RS) para un paciente.
% Usa solo redes "networks.*" y combina todos los SBC_*.
%
% Salidas en: 05_resultados/resultados_icc_rs_residuales/<Paciente>/.
%
% Uso:
%   analisis_icc_redes_por_paciente
%   analisis_icc_redes_por_paciente('Paciente_002')
%
% Requiere SPM en el path.

function analisis_icc_redes_por_paciente(pacienteNombre)
    if nargin < 1, pacienteNombre = ''; end
    fprintf('Ejecutando analisis_icc_redes_por_paciente desde: %s\n', mfilename('fullpath'));

    workspaceRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    raizPacientes = fullfile(workspaceRoot, '03_datos_pacientes');
    if isempty(raizPacientes), raizPacientes = pwd; end

    carpetaPaciente = elegirCarpetaPacienteICC(raizPacientes, pacienteNombre);
    [~, pacienteNombreSolo] = fileparts(carpetaPaciente);

    dirRest = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'resting', 'CONN_project', 'resting_state');
    dirRes  = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'resting', 'CONN_project', 'task_residuals');
    maskFile = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'GLM_1stLevel_AR1', 'mask.nii');

    if ~isfolder(dirRest), error('No existe: %s', dirRest); end
    if ~isfolder(dirRes),  error('No existe: %s', dirRes); end
    if ~isfile(maskFile),  error('No existe mascara: %s', maskFile); end

    % Listar SBC_*
    sbcListRest = localizarSBCsICC(dirRest);
    sbcListRes  = localizarSBCsICC(dirRes);

    % Leer _list_sources.txt de todas las carpetas SBC_*
    [nombresRest, archivosRest, dirsRest] = leerListaFuentesMultiplesICC(sbcListRest);
    [nombresRes, archivosRes, dirsRes]   = leerListaFuentesMultiplesICC(sbcListRes);

    % Agrupar por red (solo networks.*)
    [redes, mapaRedRest] = agruparPorRedICC(nombresRest);
    [redesRes, mapaRedRes] = agruparPorRedICC(nombresRes);
    redesComunes = intersect(redes, redesRes, 'stable');
    if isempty(redesComunes)
        error('No hay redes en comun entre resting y residuals.');
    end

    % Cargar espacio referencia y mascara
    Vref = spm_vol(fullfile(dirsRest{1}, archivosRest{1}));
    Vmask = spm_vol(maskFile);
    % La mascara del GLM se lleva a la grilla de los mapas CONN
    msk = remuestrearMascaraNNICC(Vmask, Vref) > 0;

    outDir = fullfile(workspaceRoot, '05_resultados', ...
        'resultados_icc_rs_residuales', pacienteNombreSolo);
    if ~isfolder(outDir), mkdir(outDir); end

    fprintf('Paciente: %s\n', carpetaPaciente);
    fprintf('Redes comunes encontradas: %d\n', numel(redesComunes));

    T = table('Size', [numel(redesComunes) 8], ...
        'VariableTypes', {'string','double','double','double','double','double','double','string'}, ...
        'VariableNames', {'red','n_vox','icc_A1','ccc_lin','pearson_r','mean_diff','rmse','interpretacion_icc'});

    for i = 1:numel(redesComunes)
        red = redesComunes{i};
        fprintf('Procesando red: %s\n', red);

        key = matlab.lang.makeValidName(red);
        idxRest = mapaRedRest(key);
        idxRes  = mapaRedRes(key);

        avgRest = promedioMapasMultiplesICC(archivosRest, dirsRest, idxRest, Vref, msk);
        avgRes  = promedioMapasMultiplesICC(archivosRes, dirsRes, idxRes, Vref, msk);

        vRest = avgRest(msk);
        vRes  = avgRes(msk);
        vfin = isfinite(vRest) & isfinite(vRes);
        vRest = vRest(vfin);
        vRes  = vRes(vfin);
        nvox = numel(vRest);

        if nvox < 2
            iccA1 = NaN; rpear = NaN; mdiff = NaN; rmse = NaN; ccc = NaN;
        else
            rpear = corr(vRest, vRes, 'Type', 'Pearson');
            mdiff = mean(vRest - vRes);
            rmse = sqrt(mean((vRest - vRes).^2));
            iccA1 = icc_a1_two_measurements(vRest, vRes);
            ccc = ccc_lin_vmc(vRest, vRes);
        end

        T.red(i) = string(red);
        T.n_vox(i) = nvox;
        T.icc_A1(i) = iccA1;
        T.ccc_lin(i) = ccc;
        T.pearson_r(i) = rpear;
        T.mean_diff(i) = mdiff;
        T.rmse(i) = rmse;
        T.interpretacion_icc(i) = string(interpretar_icc(iccA1));
    end

    csvFile = fullfile(outDir, 'icc_por_red.csv');
    writetable(T, csvFile);
    fprintf('CSV guardado: %s\n', csvFile);

    % Grafico: ICC(A,1) por red, con valores y guias
    fig = figure('Color', 'w', 'Position', [100 100 1200 600]);
    y = T.icc_A1;
    x = 1:height(T);
    b = bar(x, y, 'FaceColor', [0.2 0.4 0.7]);
    hold on;
    yline(0, 'k--', 'LineWidth', 1);
    yline(0.5, 'r:', 'LineWidth', 1);
    yline(0.75, 'r--', 'LineWidth', 1);
    txtVal = arrayfun(@(v) sprintf('%.3f', v), y, 'UniformOutput', false);
    text(x, y + 0.02 * sign(y + eps), txtVal, 'HorizontalAlignment', 'center', 'FontSize', 9);
    set(gca, 'XTick', x, 'XTickLabel', T.red, 'XTickLabelRotation', 60);
    ylim([min(-0.2, min(y) - 0.1), max(1.05, max(y) + 0.1)]);
    ylabel('ICC(A,1)');
    title(sprintf('ICC(A,1) por red (RS vs Pseudo-RS) - %s', pacienteNombreSolo), 'Interpreter', 'none');
    legend([b, yline(0.5), yline(0.75)], {'ICC(A,1)', 'limite moderada=0.5', 'limite buena=0.75'}, 'Location', 'best');
    grid on;
    hold off;
    pngFile = fullfile(outDir, 'icc_por_red.png');
    exportgraphics(fig, pngFile, 'Resolution', 300);
    close(fig);
    fprintf('PNG guardado: %s\n', pngFile);

    % Mostrar en consola como se calcula el ICC(A,1) para la primera red
    fprintf('\n--- Como se calcula ICC(A,1) (ejemplo: primera red) ---\n');
    redEj = redesComunes{1};
    keyEj = matlab.lang.makeValidName(redEj);
    idxRestEj = mapaRedRest(keyEj);
    idxResEj = mapaRedRes(keyEj);
    aRest = promedioMapasMultiplesICC(archivosRest, dirsRest, idxRestEj, Vref, msk);
    aRes = promedioMapasMultiplesICC(archivosRes, dirsRes, idxResEj, Vref, msk);
    v1 = aRest(msk); v2 = aRes(msk);
    vf = isfinite(v1) & isfinite(v2);
    v1 = v1(vf); v2 = v2(vf);
    [iccEj, comps] = icc_a1_two_measurements_det(v1, v2);
    fprintf('Red: %s | n_voxeles=%d\n', redEj, numel(v1));
    fprintf(['ICC(A,1) = (MS_filas - MS_error) / ' ...
        '(MS_filas + MS_error + (k/n)*(MS_columnas - MS_error))\n']);
    fprintf('  MS_filas   = %.6g (varianza entre voxeles)\n', comps.MSr);
    fprintf('  MS_columnas= %.6g (varianza entre RS y Pseudo-RS; sesgo sistematico)\n', comps.MSc);
    fprintf('  MS_error   = %.6g (residual / desacuerdo voxel a voxel)\n', comps.MSe);
    fprintf('  k=2 mediciones, n=%d voxeles -> ICC(A,1)=%.4f\n', numel(v1), iccEj);
    fprintf('Nota: los "sujetos" son voxeles y los "raters" son RS y Pseudo-RS; el calculo es sobre vectores de la mascara.\n');

    fprintf('\nListo. Resultados en: %s\n', outDir);
end

function icc = icc_a1_two_measurements(x, y)
    % ICC(A,1) two-way random, absolute agreement, single measure
    % Usando 2 mediciones: tratamos sujetos = voxeles (filas), raters = 2 columnas (RS, Pseudo-RS)
    [icc, ~] = icc_a1_two_measurements_det(x, y);
end

function [icc, comps] = icc_a1_two_measurements_det(x, y)
    % Igual que icc_a1_two_measurements, pero devuelve MSr/MSc/MSe para explicar el calculo
    data = [x(:), y(:)];
    n = size(data, 1);
    k = size(data, 2);
    comps = struct('MSr', NaN, 'MSc', NaN, 'MSe', NaN);
    if n < 2 || k ~= 2
        icc = NaN;
        return;
    end
    rowMeans = mean(data, 2);
    colMeans = mean(data, 1);
    grandMean = mean(data(:));
    SSr = k * sum((rowMeans - grandMean).^2);      % filas (sujetos/voxeles)
    SSc = n * sum((colMeans - grandMean).^2);      % columnas (mediciones)
    SSt = sum((data(:) - grandMean).^2);
    SSe = SSt - SSr - SSc;                          % residual
    if n <= 1 || (k - 1) <= 0
        icc = NaN;
        return;
    end
    MSr = SSr / (n - 1);
    MSc = SSc / (k - 1);
    MSe = SSe / ((n - 1) * (k - 1));
    comps.MSr = MSr; comps.MSc = MSc; comps.MSe = MSe;
    % ICC(A,1): acuerdo absoluto, medición única.
    % MSC debe ajustarse por el número de sujetos (voxeles) antes de
    % incorporarlo al denominador.
    denom = MSr + MSe + (k / n) * (MSc - MSe);
    if denom == 0
        icc = NaN;
        return;
    end
    icc = (MSr - MSe) / denom;
end

function ccc = ccc_lin_vmc(x, y)
    % Lin's Concordance Correlation Coefficient (CCC)
    x = x(:); y = y(:);
    vfin = isfinite(x) & isfinite(y);
    x = x(vfin); y = y(vfin);
    if numel(x) < 2
        ccc = NaN;
        return;
    end
    mx = mean(x); my = mean(y);
    vx = var(x, 1); vy = var(y, 1); % poblacional
    sxy = mean((x - mx) .* (y - my));
    denom = vx + vy + (mx - my)^2;
    if denom == 0
        ccc = NaN;
        return;
    end
    ccc = (2 * sxy) / denom;
end

function s = interpretar_icc(v)
    if isnan(v)
        s = 'NA';
        return;
    end
    if v < 0.5
        s = 'baja';
    elseif v < 0.75
        s = 'moderada';
    elseif v < 0.9
        s = 'buena';
    else
        s = 'excelente';
    end
end

function carpetaPaciente = elegirCarpetaPacienteICC(raizPacientes, pacienteNombre)
    if isempty(pacienteNombre)
        carpetaSel = uigetdir(raizPacientes, 'Selecciona la carpeta del paciente');
        if isequal(carpetaSel, 0)
            d = dir(fullfile(raizPacientes, 'Paciente_*'));
            carpetas = {d([d.isdir]).name};
            if isempty(carpetas), error('No se encontraron carpetas Paciente_*'); end
            carpetaPaciente = fullfile(raizPacientes, carpetas{1});
        else
            carpetaPaciente = carpetaSel;
        end
    else
        if isfolder(pacienteNombre)
            carpetaPaciente = pacienteNombre;
        else
            carpetaPaciente = fullfile(raizPacientes, pacienteNombre);
        end
    end
    if ~isfolder(carpetaPaciente), error('No existe la carpeta: %s', carpetaPaciente); end
end

function sbcDirs = localizarSBCsICC(dirProyecto)
    dirFirstLevel = fullfile(dirProyecto, 'results', 'firstlevel');
    if ~isfolder(dirFirstLevel), error('No existe: %s', dirFirstLevel); end
    d = dir(fullfile(dirFirstLevel, 'SBC_*'));
    d = d([d.isdir]);
    if isempty(d), error('No se encontraron SBC_*'); end
    [~, ord] = sort({d.name});
    d = d(ord);
    sbcDirs = cell(numel(d), 1);
    for k = 1:numel(d)
        sbcDirs{k} = fullfile(dirFirstLevel, d(k).name);
    end
end

function [nombres, archivosBeta, dirsArchivos] = leerListaFuentesMultiplesICC(sbcDirs)
    nombres = strings(0,1);
    archivosBeta = strings(0,1);
    dirsArchivos = {};
    for s = 1:numel(sbcDirs)
        sbcDir = sbcDirs{s};
        ftxt = fullfile(sbcDir, '_list_sources.txt');
        if ~isfile(ftxt), continue; end
        lineas = readlines(ftxt);
        for i = 1:numel(lineas)
            ln = strtrim(lineas(i));
            if strlength(ln) == 0, continue; end
            if contains(ln, '=')
                parts = split(ln, '=', 2);
            else
                parts = split(ln, char(9), 2);
                if numel(parts) < 2, parts = split(ln, ' ', 2); end
            end
            if numel(parts) < 2, continue; end
            srcToken = strtrim(parts(1));
            nomFuente = strtrim(parts(2));
            numStr = regexp(char(srcToken), '\d+', 'match', 'once');
            if isempty(numStr), continue; end
            n = str2double(numStr);
            fnameBeta = sprintf('BETA_Subject001_Condition001_Source%03d.nii', n);
            nombres(end+1,1) = nomFuente; %#ok<AGROW>
            archivosBeta(end+1,1) = string(fnameBeta); %#ok<AGROW>
            dirsArchivos{end+1,1} = sbcDir; %#ok<AGROW>
        end
    end
    if isempty(nombres), error('No se pudieron leer fuentes SBC.'); end
end

function [redesOrden, mapaRed] = agruparPorRedICC(nombres)
    redesOrden = {};
    mapaRed = containers.Map();
    for i = 1:numel(nombres)
        nm = char(nombres(i));
        if ~startsWith(nm, 'networks.')
            continue;
        end
        partes = split(nm, '.');
        if numel(partes) >= 2
            red = partes{2};
        else
            continue;
        end
        key = matlab.lang.makeValidName(red);
        if ~isKey(mapaRed, key)
            mapaRed(key) = [];
            redesOrden{end+1} = red; %#ok<AGROW>
        end
        mapaRed(key) = [mapaRed(key); i];
    end
end

function avgMap = promedioMapasMultiplesICC(archivosLista, dirsLista, indices, Vref, msk)
    suma = zeros(Vref.dim(1:3));
    cuenta = 0;
    for k = 1:numel(indices)
        idx = indices(k);
        fname = archivosLista(idx);
        dbase = dirsLista{idx};
        fpath = fullfile(dbase, char(fname));
        if ~isfile(fpath), continue; end
        V = spm_vol(fpath);
        Y = spm_read_vols(V);
        if ~isequal(size(Y), Vref.dim(1:3)), continue; end
        suma = suma + Y;
        cuenta = cuenta + 1;
    end
    if cuenta == 0
        avgMap = nan(Vref.dim(1:3));
    else
        avgMap = suma ./ cuenta;
    end
    avgMap(~msk) = 0;
end

function mskNN = remuestrearMascaraNNICC(Vmask, Vref)
    M = spm_read_vols(Vmask);
    if isequal(size(M), Vref.dim(1:3))
        mskNN = M;
        return;
    end
    tmpDir = tempname;
    mkdir(tmpDir);
    Vtmp = Vmask;
    Vtmp.fname = fullfile(tmpDir, 'mask_tmp.nii');
    spm_write_vol(Vtmp, M);
    flags.mask = 0; flags.mean = 0; flags.interp = 0; flags.which = 1; flags.wrap = [0 0 0]; flags.prefix = 'r';
    spm_reslice({Vref.fname; Vtmp.fname}, flags);
    mskNN = spm_read_vols(spm_vol(fullfile(tmpDir, 'rmask_tmp.nii')));
    try, rmdir(tmpDir, 's'); end
end
