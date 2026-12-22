function reparar_sbc_conn_pacientes(patientIds, sourceRoot, outRoot, useScrubbing, fdThresh, opts)
%REPARAR_SBC_CONN_PACIENTES Re-ejecuta denoising + first-level SBC de CONN
% trabajando sobre una COPIA del proyecto (no escribe en sourceRoot).
%
% Modos de scrubbing (useScrubbing; fdThresh en mm):
%   'motion' (default): recalcula scrubbing solo por movimiento (FD > fdThresh, default 0.9)
%   false             : omite scrubbing en Denoising.
%   true              : usa el scrubbing original del proyecto.
%
% opts (struct opcional):
%   opts.restingIds : IDs en los que se regenera resting_state (el resto: task_residuals)
%   opts.remapIds   : celda Nx2 {idPaciente, idErroneo}; corrige proyectos que
%                     apuntan a la carpeta de otro paciente
%   opts.oldRoots   : celda de raices antiguas (terminadas en separador) que se
%                     reemplazan por sourceRoot
%
% Uso:
%   reparar_sbc_conn_pacientes({'001'})
%   opts = struct('restingIds', {{'002'}}, 'oldRoots', {{'E:\datos\'}});
%   reparar_sbc_conn_pacientes({'001','002'}, 'F:\pacientes', [], 'motion', 0.9, opts)
%
% Requisitos: MATLAB + SPM + CONN en el path.

if nargin < 1 || isempty(patientIds)
    error('Indique los IDs de los pacientes, p. ej. {''001''}.');
end
if nargin < 6 || isempty(opts)
    opts = struct();
end
if ~isfield(opts, 'restingIds'), opts.restingIds = {}; end
if ~isfield(opts, 'remapIds'), opts.remapIds = cell(0, 2); end
if ~isfield(opts, 'oldRoots'), opts.oldRoots = {}; end
if nargin < 2 || isempty(sourceRoot)
    sourceRoot = uigetdir('', 'Selecciona la carpeta contenedora de los pacientes');
    if isequal(sourceRoot, 0)
        disp('Operación cancelada: no se seleccionó ninguna carpeta.');
        return;
    end
end
if nargin < 3 || isempty(outRoot)
    scriptDir = fileparts(mfilename('fullpath'));
    workspaceRoot = fileparts(fileparts(scriptDir));
    outRoot = fullfile(workspaceRoot, '06_reparacion_conn');
end
if nargin < 4 || isempty(useScrubbing)
    useScrubbing = 'motion';
end
if nargin < 5 || isempty(fdThresh)
    fdThresh = 0.9;
end
if ~iscell(patientIds), patientIds = cellstr(patientIds); end
if ~exist(outRoot, 'dir'), mkdir(outRoot); end

logPath = fullfile(outRoot, 'reparacion_log.txt');
fid = fopen(logPath, 'a');
if fid < 0, error('No se pudo abrir log: %s', logPath); end
cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

logf(fid, '==== Inicio %s ====', datestr(now, 31));
logf(fid, 'sourceRoot=%s', sourceRoot);
logf(fid, 'outRoot=%s', outRoot);
logf(fid, 'pacientes=%s', strjoin(patientIds, ', '));

for i = 1:numel(patientIds)
    pid = char(strtrim(patientIds{i}));
    if any(strcmp(pid, opts.restingIds))
        projects = {'resting_state'};
    else
        projects = {'task_residuals'};
    end

    srcPatient = fullfile(sourceRoot, ['Paciente ' pid]);
    if ~exist(srcPatient, 'dir')
        srcPatient = fullfile(sourceRoot, ['Paciente_' pid]);
    end
    if ~exist(srcPatient, 'dir')
        logf(fid, '[SKIP] Paciente %s: no encontrado en %s', pid, sourceRoot);
        continue;
    end

    for j = 1:numel(projects)
        projName = projects{j};
        srcConn = fullfile(srcPatient, 'SPM25_task_based_AR1', 'resting', 'CONN_project');
        srcMat = fullfile(srcConn, [projName '.mat']);
        srcProjDir = fullfile(srcConn, projName);

        if ~exist(srcMat, 'file')
            logf(fid, '[SKIP] P%s %s: falta .mat (%s)', pid, projName, srcMat);
            continue;
        end
        if ~exist(srcProjDir, 'dir')
            logf(fid, '[SKIP] P%s %s: falta carpeta proyecto (%s)', pid, projName, srcProjDir);
            continue;
        end

        dstConn = fullfile(outRoot, ['Paciente_' pid], 'resting', 'CONN_project');
        if ~exist(dstConn, 'dir'), mkdir(dstConn); end
        dstMat = fullfile(dstConn, [projName '.mat']);
        dstProjDir = fullfile(dstConn, projName);

        logf(fid, '[COPY] P%s %s', pid, projName);
        logf(fid, '  src: %s', srcProjDir);
        logf(fid, '  dst: %s', dstProjDir);
        copyfile(srcMat, dstMat);
        copyProjectSelective(srcProjDir, dstProjDir, fid);

        % Parcheo SOLO en la copia (no toca sourceRoot)
        patchMatPaths(dstMat, pid, fid, sourceRoot, opts);

        % Preparar scrubbing según modo ('motion', true, false)
        hasScrubbing = prepareScrubbing(dstMat, dstProjDir, useScrubbing, fdThresh, fid);

        if strcmp(projName, 'resting_state')
            ok = rerun_rs(dstMat, dstProjDir, fid, pid, hasScrubbing);
        else
            ok = rerun_residual(dstMat, dstProjDir, fid, pid, hasScrubbing);
        end
        logf(fid, '[RESULT] P%s %s ok=%d', pid, projName, ok);
        quickCheck(dstProjDir, fid, pid, projName);
    end
end

logf(fid, '==== Fin %s ====', datestr(now, 31));
disp(['Log: ' logPath]);
disp(['Salida (PC): ' outRoot]);
end

function copyProjectSelective(src, dst, fid)
% Copia lo mínimo necesario para re-ejecutar denoising+first-level:
%   - data/  y  results/preprocessing/
% No copia results/firstlevel (se regenera) ni results/secondlevel.
if ~exist(dst, 'dir'), mkdir(dst); end
srcData = fullfile(src, 'data');
if exist(srcData, 'dir')
    logf(fid, '  copiando data/ ...');
    copyfile(srcData, fullfile(dst, 'data'));
else
    logf(fid, '  [WARN] no existe data/ en origen');
end
srcPre = fullfile(src, 'results', 'preprocessing');
if exist(srcPre, 'dir')
    logf(fid, '  copiando results/preprocessing/ ...');
    copyfile(srcPre, fullfile(dst, 'results', 'preprocessing'));
else
    logf(fid, '  [WARN] no existe results/preprocessing/ en origen');
end
d = dir(src);
for k = 1:numel(d)
    n = d(k).name;
    if strcmp(n,'.') || strcmp(n,'..'), continue; end
    if d(k).isdir, continue; end
    copyfile(fullfile(src, n), fullfile(dst, n));
end
end

function patchMatPaths(matPath, pid, fid, sourceRoot, opts)
% Corrige referencias de ruta dentro del .mat (SOLO la copia en PC).
% - Remapea las raices de opts.oldRoots -> sourceRoot
% - Corrige los desajustes de carpeta declarados en opts.remapIds
% - Actualiza filename interno al path de la copia
srcWin = char(sourceRoot);
if ~endsWith(srcWin, '\') && ~endsWith(srcWin, '/')
    srcWin = [srcWin filesep];
end
srcFwd = strrep(srcWin, '\', '/');
srcWinNoSlash = srcWin(1:end-1);
srcFwdNoSlash = srcFwd(1:end-1);
try
    S = load(matPath);
    if ~isfield(S, 'CONN_x')
        logf(fid, '  [WARN] %s no tiene CONN_x, no se parchea', matPath);
        return;
    end
    changed = false;
    total = 0;

    % 1) Proyectos que referencian la carpeta de otro paciente
    for r = 1:size(opts.remapIds, 1)
        if strcmp(pid, opts.remapIds{r,1})
            wrong = opts.remapIds{r,2};
            [S, n1] = replaceInStruct(S, ['Paciente ' wrong], ['Paciente ' pid]);
            [S, n2] = replaceInStruct(S, ['Paciente_' wrong], ['Paciente_' pid]);
            total = total + n1 + n2;
            logf(fid, '  [PATCH] remapeo de carpeta de paciente = %d', n1 + n2);
            changed = changed || (n1 + n2) > 0;
        end
    end

    % 2) Remap generico de raices conocidas -> sourceRoot usando token temporal
    %    para evitar doble reemplazo cuando sourceRoot esta dentro de una raiz antigua.
    tok = '__SRC_ROOT__';
    tokFwd = '__SRC_ROOT_FWD__';
    nRemap = 0;
    prefixesWin = cellstr(opts.oldRoots);
    [~, ord] = sort(cellfun(@numel, prefixesWin), 'descend');
    prefixesWin = prefixesWin(ord);
    prefixesFwd = strrep(prefixesWin, '\', '/');
    for ip = 1:numel(prefixesWin)
        [S, np] = replaceInStruct(S, prefixesWin{ip}, tok); nRemap = nRemap + np;
    end
    for ip = 1:numel(prefixesFwd)
        [S, np] = replaceInStruct(S, prefixesFwd{ip}, tokFwd); nRemap = nRemap + np;
    end
    if nRemap > 0
        [S, ~] = replaceInStruct(S, tok, srcWin);
        [S, ~] = replaceInStruct(S, tokFwd, srcFwd);
        total = total + nRemap;
        logf(fid, '  [PATCH] remap raiz -> %s (reemplazos=%d, acumulado=%d)', srcWin, nRemap, total);
        changed = true;
    end

    % 3) filename interno -> copia
    try
        S.CONN_x.filename = matPath;
        changed = true;
        logf(fid, '  [PATCH] filename interno -> copia');
    catch
    end

    % 4) Forzar rutas de carpetas del proyecto a la copia local
    try
        [dstDir, ~, ~] = fileparts(matPath);
        if isfield(S.CONN_x, 'folders')
            % no tocar estructura completa; solo asegurar fields comunes si existen
        end
    catch
    end

    if changed
        save(matPath, '-struct', 'S', '-v7.3');
        logf(fid, '  [PATCH] mat guardado (copia)');
    end
catch e
    logf(fid, '  [WARN] patchMatPaths: %s', e.message);
end
end

function [obj, n] = replaceInStruct(obj, from, to)
n = 0;
if ischar(obj)
    if contains(obj, from)
        obj = strrep(obj, from, to);
        n = 1;
    end
elseif isstring(obj)
    idx = contains(obj, from);
    if any(idx(:))
        obj = replace(obj, from, to);
        n = nnz(idx);
    end
elseif iscell(obj)
    for k = 1:numel(obj)
        try
            [obj{k}, nk] = replaceInStruct(obj{k}, from, to);
            n = n + nk;
        catch
            % saltar celdas no-texto
        end
    end
elseif isstruct(obj)
    fn = fieldnames(obj);
    for ii = 1:numel(obj)
        for f = 1:numel(fn)
            try
                [obj(ii).(fn{f}), nk] = replaceInStruct(obj(ii).(fn{f}), from, to);
                n = n + nk;
            catch
                % saltar campos no-texto
            end
        end
    end
end
end

function ok = rerun_rs(matPath, projDir, fid, pid, hasScrubbing)
ok = false;
try
    logf(fid, '[RUN] P%s resting_state: Denoising + Analysis(SBC) (hasScrubbing=%d)', pid, hasScrubbing);
    fl = fullfile(projDir, 'results', 'firstlevel');
    if exist(fl, 'dir')
        logf(fid, '  eliminando firstlevel previo en copia...');
        rmdir(fl, 's');
    end
    pre = fullfile(projDir, 'results', 'preprocessing');
    cleanPreprocessingOutputs(pre);

    clear batch;
    batch.filename = matPath;
    batch.Denoising.filter = [0.008 0.09];
    batch.Denoising.detrending = 1;
    batch.Denoising.despiking = 0;
    if hasScrubbing
        batch.Denoising.confounds.names = {'White Matter','CSF','realignment','scrubbing','Effect of rest'};
        batch.Denoising.confounds.dimensions = {5,5,6,inf,1};
        batch.Denoising.confounds.deriv = {0,0,1,0,1};
        batch.Denoising.confounds.power = {1,1,2,1,1};
        batch.Denoising.confounds.filter = {0,0,0,0,0};
    else
        batch.Denoising.confounds.names = {'White Matter','CSF','realignment','Effect of rest'};
        batch.Denoising.confounds.dimensions = {5,5,6,1};
        batch.Denoising.confounds.deriv = {0,0,1,1};
        batch.Denoising.confounds.power = {1,1,2,1};
        batch.Denoising.confounds.filter = {0,0,0,0};
    end
    batch.Denoising.done = 1;
    batch.Denoising.overwrite = 1;
    batch.Analysis.analysis_number = 1;
    batch.Analysis.done = 1;
    batch.Analysis.overwrite = 1;
    conn_batch(batch);
    ok = true;
catch e
    logf(fid, '[ERR] P%s RS: %s', pid, getReport(e, 'basic', 'hyperlinks', 'off'));
end
end

function ok = rerun_residual(matPath, projDir, fid, pid, hasScrubbing)
ok = false;
try
    logf(fid, '[RUN] P%s task_residuals: Denoising + Analysis(SBC) (hasScrubbing=%d)', pid, hasScrubbing);
    fl = fullfile(projDir, 'results', 'firstlevel');
    if exist(fl, 'dir')
        logf(fid, '  eliminando firstlevel previo en copia...');
        rmdir(fl, 's');
    end
    pre = fullfile(projDir, 'results', 'preprocessing');
    cleanPreprocessingOutputs(pre);

    clear batch;
    batch.filename = matPath;
    batch.Denoising.filter = [0.008 0.09];
    batch.Denoising.regbp = 2;
    batch.Denoising.detrending = 1;
    batch.Denoising.despiking = 0;
    if hasScrubbing
        batch.Denoising.confounds.names = {'White Matter','CSF','realignment','scrubbing','Effect of rest'};
        batch.Denoising.confounds.dimensions = {5,5,6,inf,1};
        batch.Denoising.confounds.deriv = {0,0,1,0,1};
        batch.Denoising.confounds.power = {1,1,1,1,1};
        batch.Denoising.confounds.filter = {0,0,0,0,0};
    else
        batch.Denoising.confounds.names = {'White Matter','CSF','realignment','Effect of rest'};
        batch.Denoising.confounds.dimensions = {5,5,6,1};
        batch.Denoising.confounds.deriv = {0,0,1,1};
        batch.Denoising.confounds.power = {1,1,1,1};
        batch.Denoising.confounds.filter = {0,0,0,0};
    end
    batch.Denoising.done = 1;
    batch.Denoising.overwrite = 1;
    batch.Analysis.analysis_number = 1;
    batch.Analysis.done = 1;
    batch.Analysis.overwrite = 1;
    conn_batch(batch);
    ok = true;
catch e
    logf(fid, '[ERR] P%s RES: %s', pid, getReport(e, 'basic', 'hyperlinks', 'off'));
end
end

function quickCheck(projDir, fid, pid, projName)
try
    fl = fullfile(projDir, 'results', 'firstlevel');
    if ~exist(fl, 'dir')
        logf(fid, '  [CHECK] P%s %s: NO hay firstlevel', pid, projName);
        return;
    end
    d = dir(fl);
    d = d([d.isdir] & ~startsWith({d.name}, '.'));
    if isempty(d)
        logf(fid, '  [CHECK] P%s %s: firstlevel vacío', pid, projName);
        return;
    end
    ad = fullfile(fl, d(1).name);
    betas = dir(fullfile(ad, 'BETA_Subject001_Condition001_Source*.nii'));
    logf(fid, '  [CHECK] P%s %s: %d BETAs en %s', pid, projName, numel(betas), d(1).name);
    if numel(betas) >= 2
        v1 = spm_read_vols(spm_vol(fullfile(ad, betas(1).name)));
        v2 = spm_read_vols(spm_vol(fullfile(ad, betas(end).name)));
        v1 = v1(isfinite(v1) & v1~=0);
        v2 = v2(isfinite(v2) & v2~=0);
        if isempty(v1) || isempty(v2)
            logf(fid, '  [CHECK] WARNING: betas vacíos/ceros');
        else
            r = corr(double(v1(:)), double(v2(:)));
            logf(fid, '  [CHECK] std1=%.6g stdLast=%.6g corr(first,last)=%.4f', std(double(v1(:))), std(double(v2(:))), r);
        end
    end
catch e
    logf(fid, '  [CHECK] error: %s', e.message);
end
end

function hasScrubbing = prepareScrubbing(matPath, projDir, useScrubbing, fdThresh, fid)
hasScrubbing = false;
if islogical(useScrubbing) || isnumeric(useScrubbing)
    if ~logical(useScrubbing)
        logf(fid, '  [SCRUB] modo=off (omitido en Denoising)');
        return;
    end
    mode = 'original';
else
    mode = lower(char(string(useScrubbing)));
end

if strcmp(mode, 'off') || strcmp(mode, 'false') || strcmp(mode, 'none')
    logf(fid, '  [SCRUB] modo=off (omitido en Denoising)');
    return;
end

try
    S = load(matPath);
    names = S.CONN_x.Setup.l1covariates.names;
    if ischar(names), names = {names}; end
    scrubIdx = 0;
    qcIdx = 0;
    for k = 1:numel(names)
        nm = lower(char(string(names{k})));
        if contains(nm, 'scrub'), scrubIdx = k; end
        if contains(nm, 'qc_timeseries'), qcIdx = k; end
    end
    if scrubIdx == 0
        logf(fid, '  [SCRUB] no existe covariable scrubbing en CONN_x');
        return;
    end

    if strcmp(mode, 'original') || strcmp(mode, 'true')
        hasScrubbing = true;
        logf(fid, '  [SCRUB] modo=original (se mantiene scrubbing previo)');
        return;
    end

    % Modo 'motion': recalcula scrubbing solo por FD (col 2 de QC_timeseries) > fdThresh
    fd = [];
    if qcIdx > 0
        try
            qcFile = S.CONN_x.Setup.l1covariates.files{1}{qcIdx}{1}{1};
            if exist(qcFile, 'file')
                Q = load(qcFile);
                if isfield(Q, 'R') && size(Q.R, 2) >= 2
                    fd = double(Q.R(:, 2));
                end
            end
        catch
        end
    end
    if isempty(fd)
        covMat = fullfile(projDir, 'data', 'COV_Subject001_Session001.mat');
        if exist(covMat, 'file')
            C = load(covMat);
            for k = 1:numel(C.names)
                if contains(lower(char(string(C.names{k}))), 'qc_timeseries') && size(C.data{k}, 2) >= 2
                    fd = double(C.data{k}(:, 2));
                    break;
                end
            end
        end
    end
    if isempty(fd)
        logf(fid, '  [SCRUB] WARN: no se pudo leer QC_timeseries; se omite scrubbing');
        return;
    end

    idxOut = find(fd > fdThresh);
    nVol = numel(fd);
    R = zeros(nVol, numel(idxOut));
    for m = 1:numel(idxOut)
        R(idxOut(m), m) = 1;
    end
    localScrub = fullfile(projDir, 'data', 'art_regression_outliers_motion_only.mat');
    save(localScrub, 'R');
    S.CONN_x.Setup.l1covariates.files{1}{scrubIdx}{1} = conn_file(localScrub);
    save(matPath, '-struct', 'S', '-v7.3');

    hasScrubbing = ~isempty(idxOut);
    logf(fid, '  [SCRUB] modo=motion (FD > %.2f mm): %d/%d volúmenes marcados (FD_max=%.3f mm)', ...
        fdThresh, numel(idxOut), nVol, max(fd));
catch e
    logf(fid, '  [SCRUB] WARN error al recalcular: %s (se omite scrubbing)', e.message);
    hasScrubbing = false;
end
end

function cleanPreprocessingOutputs(pre)
if ~exist(pre, 'dir'), return; end
patterns = {'DATA_Subject*', 'niftiDATA_*', 'NORMS_Subject*', 'niftiNORMS_*', 'ROI_Subject*', 'cachetmp_*'};
for ip = 1:numel(patterns)
    d = dir(fullfile(pre, patterns{ip}));
    for k = 1:numel(d)
        if ~d(k).isdir
            deleteIfExists(fullfile(pre, d(k).name));
        end
    end
end
end

function deleteIfExists(p)
if exist(p, 'file')
    try, delete(p); catch, end
end
end

function logf(fid, varargin)
msg = sprintf(varargin{:});
fprintf('%s\n', msg);
if fid > 0
    fprintf(fid, '%s\n', msg);
end
end
