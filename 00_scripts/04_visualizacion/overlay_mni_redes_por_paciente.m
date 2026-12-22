% overlay_mni_redes_por_paciente.m
% Genera overlays sobre plantilla MNI (single_subj_T1.nii) para mapas promedio
% por red (networks.*) en rs real y en pseudo-rs, mostrando solo valores > 0.3.
%
% Entradas: carpeta del paciente (selector o argumento). Usa SPM para leer NIfTI.
% Plantilla: canonical/single_subj_T1.nii de la instalacion de SPM
%
% Salidas (por paciente): 05_resultados/resultados_overlays_mni/<Paciente>/<red>/
%   - overlay_rs_<red>.png
%   - overlay_pseudoRS_<red>.png
%
% Comentarios en espanol. Requiere SPM en el path.

function overlay_mni_redes_por_paciente(pacienteNombre)
    if nargin < 1
        pacienteNombre = '';
    end

    umbral = 0.3; % solo valores positivos > 0.3
    plantillaPath = fullfile(spm('Dir'), 'canonical', 'single_subj_T1.nii');
    if ~isfile(plantillaPath)
        error('No se encuentra la plantilla MNI: %s', plantillaPath);
    end

    workspaceRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    raizPacientes = fullfile(workspaceRoot, '03_datos_pacientes');
    if isempty(raizPacientes)
        raizPacientes = pwd;
    end

    carpetaPaciente = '';
    if isempty(pacienteNombre)
        carpetaSel = uigetdir(raizPacientes, 'Selecciona la carpeta del paciente');
        if isequal(carpetaSel, 0)
            d = dir(fullfile(raizPacientes, 'Paciente_*'));
            carpetas = {d([d.isdir]).name};
            if isempty(carpetas)
                error('No se selecciono carpeta y no hay carpetas Paciente_* en: %s', raizPacientes);
            end
            fprintf('No se selecciono carpeta. Procesando: %s\n', carpetas{1});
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
    if ~isfolder(carpetaPaciente)
        error('No existe la carpeta del paciente: %s', carpetaPaciente);
    end
    [~, pacienteNombreSolo] = fileparts(carpetaPaciente);

    dirRest = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'resting', 'CONN_project', 'resting_state');
    dirRes  = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'resting', 'CONN_project', 'task_residuals');
    maskFile = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'GLM_1stLevel_AR1', 'mask.nii');

    if ~isfolder(dirRest) || ~isfolder(dirRes)
        error('Faltan carpetas CONN en: %s', carpetaPaciente);
    end
    if ~isfile(maskFile)
        error('No existe la mascara: %s', maskFile);
    end

    sbcListRest = localizarSBCs(dirRest);
    sbcListRes  = localizarSBCs(dirRes);
    [nombresRest, archivosRest, dirsRest] = leerListaFuentesMultiples(sbcListRest);
    [nombresRes, archivosRes, dirsRes]   = leerListaFuentesMultiples(sbcListRes);

    [redes, mapaRedRest] = agruparPorRed(nombresRest);
    [redesRes, mapaRedRes] = agruparPorRed(nombresRes);
    redesComunes = intersect(redes, redesRes, 'stable');
    if isempty(redesComunes)
        error('No hay redes comunes (networks.*).');
    end
    fprintf('Generando overlays para %d redes: %s\n', numel(redesComunes), strjoin(redesComunes, ', '));

    Vplant = spm_vol(plantillaPath);
    Yplant = spm_read_vols(Vplant);

    Vref = spm_vol(fullfile(dirsRest{1}, archivosRest{1}));
    Vmask = spm_vol(maskFile);
    msk = remuestrearMascaraNN(Vmask, Vref);
    msk = msk > 0;

    outRoot = fullfile(workspaceRoot, '05_resultados', ...
        'resultados_overlays_mni', pacienteNombreSolo);
    if ~isfolder(outRoot)
        mkdir(outRoot);
    end

    for i = 1:numel(redesComunes)
        red = redesComunes{i};
        keyR = matlab.lang.makeValidName(red);
        idxR = mapaRedRest(keyR);
        idxP = mapaRedRes(keyR);
        avgR = promedioMapasMultiples(archivosRest, dirsRest, idxR, Vref, msk);
        avgP = promedioMapasMultiples(archivosRes, dirsRes, idxP, Vref, msk);

        % Llevar mapas al espacio de la plantilla si difieren
        avgR_inPlant = llevarAlEspacioDePlantilla(avgR, Vref, Vplant);
        avgP_inPlant = llevarAlEspacioDePlantilla(avgP, Vref, Vplant);

        redDir = fullfile(outRoot, red);
        if ~isfolder(redDir)
            mkdir(redDir);
        end

        diffMap = avgR_inPlant - avgP_inPlant;
        guardarOverlayRS(Yplant, avgR_inPlant, umbral, fullfile(redDir, sprintf('overlay_rs_%s.png', red)), red);
        guardarOverlayPseudoRS(Yplant, avgP_inPlant, umbral, fullfile(redDir, sprintf('overlay_pseudoRS_%s.png', red)), red);
        guardarOverlayDiferenciaFijo(Yplant, diffMap, umbral, fullfile(redDir, sprintf('overlay_diferencia_%s.png', red)), red);
        fprintf('Listo red: %s\n', red);
    end
    fprintf('Listo. Salida en: %s\n', outRoot);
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
            if strlength(ln) == 0, continue; end
            if contains(ln, '=')
                parts = split(ln, '=', 2);
            else
                parts = split(ln, char(9), 2);
                if numel(parts) < 2, parts = split(ln, ' ', 2); end
            end
            if numel(parts) < 2, continue; end
            srcToken = strtrim(parts(1));
            nom = strtrim(parts(2));
            numStr = regexp(char(srcToken), '(\d+)', 'tokens', 'once');
            if isempty(numStr), continue; end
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

function Yout = llevarAlEspacioDePlantilla(Ymap, VmapSpace, Vplant)
    if isequal(size(Ymap), Vplant.dim(1:3))
        Yout = Ymap;
        return;
    end
    % Resamplear mapa (en espacio VmapSpace) al espacio de la plantilla usando spm_reslice
    tmpDir = tempname;
    mkdir(tmpDir);
    Vtmp = VmapSpace;
    Vtmp.fname = fullfile(tmpDir, 'map_tmp.nii');
    spm_write_vol(Vtmp, Ymap);
    flags.mask = 0; flags.mean = 0; flags.interp = 1; flags.which = 1; flags.wrap = [0 0 0]; flags.prefix = 'r';
    spm_reslice({Vplant.fname; Vtmp.fname}, flags);
    Vr = spm_vol(fullfile(tmpDir, 'rmap_tmp.nii'));
    Yout = spm_read_vols(Vr);
    try, rmdir(tmpDir, 's'); end
end

function cmap = cmapDivergenteFijo()
    % Colormap divergente fijo: azul -> blanco -> rojo (256 pasos)
    n = 128;
    azul = [0 0.2 0.8];
    blanco = [1 1 1];
    rojo = [0.85 0.1 0.1];
    c1 = [linspace(azul(1), blanco(1), n)', linspace(azul(2), blanco(2), n)', linspace(azul(3), blanco(3), n)'];
    c2 = [linspace(blanco(1), rojo(1), n)', linspace(blanco(2), rojo(2), n)', linspace(blanco(3), rojo(3), n)'];
    cmap = [c1; c2];
end

function guardarOverlayRS(Yplant, Ymap, umbral, outPng, nombreRed)
    Ym = Ymap; Ym(~isfinite(Ym)) = 0; Ym(Ym <= umbral) = 0;
    vmax = max(Ym(:));
    if isempty(vmax) || vmax <= 0, vmax = umbral + eps; end
    nz = size(Yplant, 3);
    zUse = min(max(43, 1), nz);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 700]);
    slP = rot90(squeeze(Yplant(:,:,zUse)));
    slM = rot90(squeeze(Ym(:,:,zUse)));
    imagesc(slP); colormap gray; axis image off; hold on;
    slM2 = slM; slM2(slM2 <= 0) = NaN;
    h = imagesc(slM2); set(h, 'AlphaData', ~isnan(slM2) * 0.65);
    colormap(gca, parula); caxis([umbral vmax]);
    title(sprintf('Corte axial z = %d', zUse), 'FontSize', 10);
    hold off;
    sgtitle({sprintf('%s - RS (mapa promedio)', nombreRed), ...
        sprintf('Solo valores > %.1f', umbral)}, 'Interpreter', 'none', 'FontSize', 10);
    cb = colorbar; cb.Label.String = sprintf('RS (> %.1f)', umbral);
    annotation('textbox', [0.01 0.01 0.45 0.10], 'String', ...
        'Leyenda (fijo): parula | mas claro = valor mayor', ...
        'EdgeColor', 'k', 'BackgroundColor', 'w', 'Interpreter', 'none', 'FontSize', 8);
    exportgraphics(fig, outPng, 'Resolution', 150);
    close(fig);
end

function guardarOverlayPseudoRS(Yplant, Ymap, umbral, outPng, nombreRed)
    Ym = Ymap; Ym(~isfinite(Ym)) = 0; Ym(Ym <= umbral) = 0;
    vmax = max(Ym(:));
    if isempty(vmax) || vmax <= 0, vmax = umbral + eps; end
    nz = size(Yplant, 3);
    zUse = min(max(43, 1), nz);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 700]);
    slP = rot90(squeeze(Yplant(:,:,zUse)));
    slM = rot90(squeeze(Ym(:,:,zUse)));
    imagesc(slP); colormap gray; axis image off; hold on;
    slM2 = slM; slM2(slM2 <= 0) = NaN;
    h = imagesc(slM2); set(h, 'AlphaData', ~isnan(slM2) * 0.65);
    colormap(gca, parula); caxis([umbral vmax]);
    title(sprintf('Corte axial z = %d', zUse), 'FontSize', 10);
    hold off;
    sgtitle({sprintf('%s - Pseudo-RS (mapa promedio)', nombreRed), ...
        sprintf('Solo valores > %.1f', umbral)}, 'Interpreter', 'none', 'FontSize', 10);
    cb = colorbar; cb.Label.String = sprintf('Pseudo-RS (> %.1f)', umbral);
    annotation('textbox', [0.01 0.01 0.45 0.10], 'String', ...
        'Leyenda (fijo): parula | mas claro = valor mayor', ...
        'EdgeColor', 'k', 'BackgroundColor', 'w', 'Interpreter', 'none', 'FontSize', 8);
    exportgraphics(fig, outPng, 'Resolution', 150);
    close(fig);
end

function guardarOverlayDiferenciaFijo(Yplant, Ydiff, umbralAbs, outPng, nombreRed)
    Yd = Ydiff; Yd(~isfinite(Yd)) = 0; Yd(abs(Yd) <= umbralAbs) = 0;
    vmax = max(abs(Yd(:)));
    if isempty(vmax) || vmax <= 0, vmax = umbralAbs + eps; end
    nz = size(Yplant, 3);
    zUse = min(max(43, 1), nz);
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 700]);
    slP = rot90(squeeze(Yplant(:,:,zUse)));
    slD = rot90(squeeze(Yd(:,:,zUse)));
    imagesc(slP); colormap gray; axis image off; hold on;
    slD2 = slD; slD2(slD2 == 0) = NaN;
    h = imagesc(slD2); set(h, 'AlphaData', ~isnan(slD2) * 0.65);
    colormap(gca, cmapDivergenteFijo()); caxis([-vmax vmax]);
    title(sprintf('Corte axial z = %d (solo |diff| > %.1f)', zUse, umbralAbs), 'FontSize', 10);
    hold off;
    sgtitle(sprintf('%s - Diferencia RS - Pseudo-RS', nombreRed), 'Interpreter', 'none', 'FontSize', 10);
    cb = colorbar; cb.Label.String = 'RS - Pseudo-RS';
    annotation('textbox', [0.01 0.01 0.45 0.10], 'String', ...
        {'Leyenda (fijo divergente):', 'azul = Pseudo-RS mayor', 'blanco = ~0', 'rojo = RS mayor'}, ...
        'EdgeColor', 'k', 'BackgroundColor', 'w', 'Interpreter', 'none', 'FontSize', 8);
    exportgraphics(fig, outPng, 'Resolution', 150);
    close(fig);
end
