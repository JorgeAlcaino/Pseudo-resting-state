% grafico_matriz_cruzada_redes_por_paciente.m
% Genera, por paciente, una matriz cruzada de similitud entre redes:
%   - Eje X: redes del rs-fMRI real (promedio de mapas SBC por red)
%   - Eje Y: redes del pseudo-rs (residuales; promedio de mapas SBC por red)
% Metrica inicial: correlacion de Pearson espacial (r) entre mapas promediados,
% usando la misma mascara cerebral del GLM (mask.nii) remuestreada al grid CONN.
%
% Uso (desde MATLAB, con rutas absolutas o nombres de paciente):
%   grafico_matriz_cruzada_redes_por_paciente
%   grafico_matriz_cruzada_redes_por_paciente('Paciente_001')
%   grafico_matriz_cruzada_redes_por_paciente('C:\ruta\completa\Paciente_001')
%
% Comentarios en espanol.
% Requiere SPM en el path.

function grafico_matriz_cruzada_redes_por_paciente(pacienteNombre)
    if nargin < 1
        pacienteNombre = '';
    end

    workspaceRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    raizPacientes = fullfile(workspaceRoot, '03_datos_pacientes');
    if isempty(raizPacientes)
        raizPacientes = pwd;
    end

    carpetaPaciente = '';
    if isempty(pacienteNombre)
        % Opcion 1: selector de carpeta del paciente
        carpetaSel = uigetdir(raizPacientes, 'Selecciona la carpeta del paciente');
        if isequal(carpetaSel, 0)
            % Opcion 2: si cancela, intentar primer Paciente_* encontrado
            d = dir(fullfile(raizPacientes, 'Paciente_*'));
            carpetas = {d([d.isdir]).name};
            if isempty(carpetas)
                error('No se selecciono carpeta y no hay carpetas Paciente_* en: %s', raizPacientes);
            end
            fprintf('No se selecciono carpeta. Procesando primer paciente encontrado: %s\n', carpetas{1});
            carpetaPaciente = fullfile(raizPacientes, carpetas{1});
        else
            carpetaPaciente = carpetaSel;
        end
    else
        % Si se paso una ruta absoluta existente
        if isfolder(pacienteNombre)
            carpetaPaciente = pacienteNombre;
        else
            carpetaPaciente = fullfile(raizPacientes, pacienteNombre);
        end
    end

    if ~isfolder(carpetaPaciente)
        error('No existe la carpeta del paciente: %s', carpetaPaciente);
    end
    [~, pacienteNombreSolo] = fileparts(carpetaPaciente);

    dirRest = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'resting', 'CONN_project', 'resting_state');
    dirRes  = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'resting', 'CONN_project', 'task_residuals');
    maskFile = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'GLM_1stLevel_AR1', 'mask.nii');

    if ~isfolder(dirRest) || ~isfolder(dirRes)
        error('Faltan carpetas CONN (resting_state o task_residuals) en: %s', carpetaPaciente);
    end
    if ~isfile(maskFile)
        error('No existe la mascara: %s', maskFile);
    end

    sbcListRest = localizarSBCs(dirRest);
    sbcListRes  = localizarSBCs(dirRes);
    fprintf('SBC encontrados (rs): %d | (residuales): %d\n', numel(sbcListRest), numel(sbcListRes));

    [nombresRest, archivosRest, dirsRest] = leerListaFuentesMultiples(sbcListRest);
    [nombresRes, archivosRes, dirsRes]   = leerListaFuentesMultiples(sbcListRes);

    [redes, mapaRedRest] = agruparPorRed(nombresRest);
    [redesRes, mapaRedRes] = agruparPorRed(nombresRes);
    redesComunes = intersect(redes, redesRes, 'stable');
    if isempty(redesComunes)
        error('No hay redes comunes entre rs y residuales (solo se consideran networks.*).');
    end
    fprintf('Redes comunes (%d): %s\n', numel(redesComunes), strjoin(redesComunes, ', '));

    Vref = spm_vol(fullfile(dirsRest{1}, archivosRest{1}));
    Vmask = spm_vol(maskFile);
    msk = remuestrearMascaraNN(Vmask, Vref);
    msk = msk > 0;

    avgRest = containers.Map();
    avgRes  = containers.Map();
    for i = 1:numel(redesComunes)
        red = redesComunes{i};
        keyR = matlab.lang.makeValidName(red);
        idxR = mapaRedRest(keyR);
        idxP = mapaRedRes(keyR);
        avgRest(red) = promedioMapasMultiples(archivosRest, dirsRest, idxR, Vref, msk);
        avgRes(red)  = promedioMapasMultiples(archivosRes, dirsRes, idxP, Vref, msk);
    end

    nR = numel(redesComunes);
    M = nan(nR, nR);
    for iy = 1:nR
        redY = redesComunes{iy};
        vY = avgRes(redY);
        for ix = 1:nR
            redX = redesComunes{ix};
            vX = avgRest(redX);
            M(iy, ix) = corrPearsonVec(vX, vY);
        end
    end

    outDir = fullfile(workspaceRoot, '05_resultados', ...
        'resultados_graficos_matriz_cruzada', pacienteNombreSolo);
    if ~isfolder(outDir)
        mkdir(outDir);
    end
    csvPath = fullfile(outDir, 'matriz_cruzada_r_por_red.csv');
    fid = fopen(csvPath, 'w', 'n', 'UTF-8');
    fprintf(fid, 'red_pseudoRS\\red_RS,%s\n', strjoin(redesComunes, ','));
    for iy = 1:nR
        filaNums = arrayfun(@(v) sprintf('%.6f', v), M(iy,:), 'UniformOutput', false);
        fprintf(fid, '%s,%s\n', redesComunes{iy}, strjoin(filaNums, ','));
    end
    fclose(fid);
    fprintf('CSV guardado: %s\n', csvPath);

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 950 800]);
    hMatrix = imagesc(M);
    set(hMatrix, 'AlphaData', ~isnan(M));
    axis equal tight;
    set(gca, 'Color', [0.9 0.9 0.9]);
    set(gca, 'XTick', 1:nR, 'XTickLabel', redesComunes, 'XTickLabelRotation', 45, 'TickLabelInterpreter', 'none');
    set(gca, 'YTick', 1:nR, 'YTickLabel', redesComunes, 'TickLabelInterpreter', 'none');
    xlabel('Redes RS (promedio mapas SBC)', 'FontWeight', 'bold');
    ylabel('Redes pseudo-RS / residuales (promedio mapas SBC)', 'FontWeight', 'bold');
    title(sprintf('Matriz cruzada r por redes promediadas - %s', pacienteNombreSolo), 'Interpreter', 'none');
    cb = colorbar;
    cb.Label.String = 'Pearson r (espacial)';
    colormap(gca, 'jet');
    caxis([-1 1]);
    for iy = 1:nR
        for ix = 1:nR
            if ~isnan(M(iy, ix))
                text(ix, iy, sprintf('%.2f', M(iy, ix)), 'HorizontalAlignment', 'center', ...
                    'Color', 'k', 'FontSize', 8);
            else
                text(ix, iy, 'NaN', 'HorizontalAlignment', 'center', ...
                    'Color', [0.35 0.35 0.35], 'FontSize', 8);
            end
        end
    end
    pngPath = fullfile(outDir, 'matriz_cruzada_r_por_red.png');
    exportgraphics(fig, pngPath, 'Resolution', 150);
    close(fig);
    fprintf('Figura guardada: %s\n', pngPath);
end

function sbcDirs = localizarSBCs(dirProyecto)
    dirFirst = fullfile(dirProyecto, 'results', 'firstlevel');
    if ~isfolder(dirFirst)
        error('No existe results/firstlevel en: %s', dirProyecto);
    end
    d = dir(fullfile(dirFirst, 'SBC_*'));
    d = d([d.isdir]);
    if isempty(d)
        error('No se encontraron carpetas SBC_* en: %s', dirFirst);
    end
    % Ordenar por nombre
    [~, ord] = sort({d.name});
    d = d(ord);
    sbcDirs = cell(numel(d), 1);
    for k = 1:numel(d)
        sbcDirs{k} = fullfile(dirFirst, d(k).name);
    end
end

function [nombres, archivos, dirsArchivos] = leerListaFuentesMultiples(sbcDirs)
    nombres = strings(0,1);
    archivos = strings(0,1);
    dirsArchivos = {};
    for s = 1:numel(sbcDirs)
        sbcDir = sbcDirs{s};
        ftxt = fullfile(sbcDir, '_list_sources.txt');
        if ~isfile(ftxt)
            warning('No existe _list_sources.txt en: %s (se omite)', sbcDir);
            continue;
        end
        lineas = readlines(ftxt);
        for i = 1:numel(lineas)
            ln = strtrim(lineas(i));
            if strlength(ln) == 0
                continue;
            end
            if contains(ln, '=')
                parts = split(ln, '=', 2);
            else
                parts = split(ln, char(9), 2);
                if numel(parts) < 2
                    parts = split(ln, ' ', 2);
                end
            end
            if numel(parts) < 2
                continue;
            end
            srcToken = strtrim(parts(1));
            nom = strtrim(parts(2));
            numStr = regexp(char(srcToken), '(\d+)', 'tokens', 'once');
            if isempty(numStr)
                continue;
            end
            n = str2double(numStr{1});
            fname = sprintf('BETA_Subject001_Condition001_Source%03d.nii', n);
            nombres(end+1,1) = nom; %#ok<AGROW>
            archivos(end+1,1) = string(fname); %#ok<AGROW>
            dirsArchivos{end+1,1} = sbcDir; %#ok<AGROW>
        end
    end
    if isempty(nombres)
        error('No se pudieron parsear fuentes desde las carpetas SBC.');
    end
end

function [redesOrden, mapaRed] = agruparPorRed(nombres)
    % Solo se usan fuentes de redes CONN: nombres que comienzan con "networks."
    redesOrden = {};
    mapaRed = containers.Map();
    for i = 1:numel(nombres)
        nm = char(nombres(i));
        if ~startsWith(nm, 'networks.')
            continue; % ignorar atlas.*, schaefer.*, etc.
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

function mskNN = remuestrearMascaraNN(Vmask, Vref)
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
    Vr = spm_vol(fullfile(tmpDir, 'rmask_tmp.nii'));
    mskNN = spm_read_vols(Vr);
    try, rmdir(tmpDir, 's'); end
end

function avgMap = promedioMapasMultiples(archivosLista, dirsLista, indices, Vref, msk)
    suma = zeros(Vref.dim(1:3));
    cuenta = 0;
    for k = 1:numel(indices)
        idx = indices(k);
        fname = archivosLista(idx);
        dbase = dirsLista{idx};
        fpath = fullfile(dbase, char(fname));
        if ~isfile(fpath)
            warning('No se encuentra archivo: %s', fpath);
            continue;
        end
        V = spm_vol(fpath);
        Y = spm_read_vols(V);
        if ~isequal(size(Y), Vref.dim(1:3))
            warning('Tamano distinto en %s, se omite.', fpath);
            continue;
        end
        suma = suma + Y;
        cuenta = cuenta + 1;
    end
    if cuenta == 0
        avgMap = nan(Vref.dim(1:3));
    else
        avgMap = suma ./ cuenta;
    end
    avgMap(~msk) = NaN;
end

function r = corrPearsonVec(v1, v2)
    x = v1(:);
    y = v2(:);
    ok = isfinite(x) & isfinite(y);
    x = x(ok); y = y(ok);
    if numel(x) < 10
        r = NaN;
        return;
    end
    R = corrcoef(x, y);
    if numel(R) < 4
        r = NaN;
    else
        r = R(1,2);
    end
end