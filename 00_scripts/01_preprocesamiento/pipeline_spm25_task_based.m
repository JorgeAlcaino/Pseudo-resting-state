%% Automatizacion SPM25 para task-based y resting-state en CONN25.b
% Editar patientDir y, si hace falta, los parametros de adquisicion.
% Se aceptan NIfTI crudos o DICOM; los datos originales no se modifican.
% El flujo procesa task-based en SPM25 y resting-state en CONN25.b.

clearvars;

cfg.patientDir = '';
cfg.spmDir = '';
cfg.TR = [];
cfg.manualSliceOrder = [];
cfg.nDummy = 3;
cfg.onsetsOriginal = [30 90 150 210 270];
cfg.blockDuration = 30;
cfg.restingInputDir = '';
cfg.restTR = [];
cfg.restManualSliceOrder = [];
cfg.nDummyRest = 3;
cfg.runRestingConn = true;
cfg.runResidualConn = true;
cfg.residualScrubbing = true;
% true sobrescribe el bloque; false reutiliza sus resultados si existen.
cfg.overwriteTaskSpm = true;
cfg.overwriteRestConn = true;
cfg.overwriteResidualConn = true;
% false reanuda y reutiliza resultados; true elimina la carpeta de salida y reinicia.
cfg.overwriteOutput = true;

validateBooleanOption(cfg.overwriteTaskSpm, 'cfg.overwriteTaskSpm');
validateBooleanOption(cfg.overwriteRestConn, 'cfg.overwriteRestConn');
validateBooleanOption(cfg.overwriteResidualConn, 'cfg.overwriteResidualConn');
if cfg.overwriteRestConn && ~cfg.runRestingConn
    error('cfg.overwriteRestConn=true requiere cfg.runRestingConn=true.');
end
if cfg.overwriteResidualConn && ~cfg.runResidualConn
    error('cfg.overwriteResidualConn=true requiere cfg.runResidualConn=true.');
end
taskSpmStages = {'slice_timing', 'realign', 'coregister', 'segment', ...
    'normalise', 'smooth', 'glm_specification', 'glm_estimation', ...
    'glm_contrast', 'residual_nan_cleanup'};
restConnStages = {'conn_setup', 'conn_denoising', 'conn_analysis'};
residualConnStages = {'residual_conn_setup', 'residual_conn_denoising', ...
    'residual_conn_analysis'};
forcedStages = {};
if cfg.overwriteTaskSpm
    forcedStages = [forcedStages taskSpmStages];
end
if cfg.overwriteRestConn
    forcedStages = [forcedStages restConnStages];
end
if cfg.overwriteResidualConn
    forcedStages = [forcedStages residualConnStages];
end
if cfg.overwriteTaskSpm && cfg.runResidualConn && ...
        ~cfg.overwriteResidualConn && ~cfg.overwriteOutput
    warning('pipeline:ResidualProjectMayBeStale', ...
        ['Se sobrescribiran los resultados task-based de SPM, pero se reutilizara ' ...
        'el proyecto CONN de residuales. Active cfg.overwriteResidualConn para ' ...
        'actualizarlo con los nuevos residuales.']);
end

if isempty(cfg.patientDir)
    cfg.patientDir = uigetdir(pwd, 'Seleccione la carpeta del paciente');
    if isequal(cfg.patientDir, 0)
        error('No se selecciono una carpeta de paciente.');
    end
end
if ~isempty(cfg.spmDir)
    addpath(genpath(cfg.spmDir));
end
if exist('spm', 'file') ~= 2
    error('SPM25 no esta en el MATLAB path. Configure cfg.spmDir al inicio del script.');
end

spm('defaults', 'FMRI');
spm_jobman('initcfg');
spmVersion = spm('Ver');
fprintf('Version SPM detectada: %s\n', spmVersion);
if ~contains(upper(spmVersion), 'SPM25')
    error('Este procedimiento requiere SPM25; se encontro %s.', spmVersion);
end
connRoot = fullfile(fileparts(spm('Dir')), 'conn');
if exist('conn_batch', 'file') ~= 2 && exist(fullfile(connRoot, 'conn_batch.m'), 'file')
    addpath(connRoot);
end
if (cfg.runRestingConn || cfg.runResidualConn) && exist('conn_batch', 'file') ~= 2
    error('No se encontro CONN25.b. Agregue su carpeta al MATLAB path.');
end
connVersion = '';
if cfg.runRestingConn || cfg.runResidualConn
    connVersion = conn('ver');
    if ~contains(connVersion, '25')
        error('Este pipeline requiere CONN25.b; se encontro CONN %s.', connVersion);
    end
end

anatInputDir = findInputDir(cfg.patientDir, ...
    {fullfile('ANAT'), fullfile('Nii_original', 'Anatomico')}, 'anatomica');
funcInputDir = findInputDir(cfg.patientDir, ...
    {fullfile('MOTOR MANO'), fullfile('Nii_original', 'motor_mano'), ...
    fullfile('Nii_original', 'fmri motor mano')}, 'funcional task-based');
if isempty(cfg.restingInputDir)
    restInputDir = findFirstInputDir(cfg.patientDir, ...
        {fullfile('DICOM_original', 'RESTING-STATE'), fullfile('RESTING-STATE'), ...
        fullfile('RESTING'), fullfile('REST'), fullfile('RS'), ...
        fullfile('Nii_original', 'fmri resting state'), ...
        fullfile('Nii_original', 'fmri resting-state')}, 'resting-state');
else
    restInputDir = cfg.restingInputDir;
    if ~exist(restInputDir, 'dir')
        error('La carpeta configurada para resting-state no existe: %s', restInputDir);
    end
end
outputDir = fullfile(cfg.patientDir, 'SPM25_task_based_AR1');
if exist(outputDir, 'dir')
    if cfg.overwriteOutput
        [removed, message] = rmdir(outputDir, 's');
        if ~removed
            error('No se pudo eliminar la salida existente %s: %s', outputDir, message);
        end
    end
end

workFuncDir = fullfile(outputDir, 'funcional');
workAnatDir = fullfile(outputDir, 'anatomica');
glmDir = fullfile(outputDir, 'GLM_1stLevel_AR1');
restingDir = fullfile(outputDir, 'resting');
restNiftiDir = fullfile(restingDir, 'nifti');
restStructuralDir = fullfile(restingDir, 'structural');
connProjectDir = fullfile(restingDir, 'CONN_project');
connProject = fullfile(connProjectDir, 'resting_state.mat');
residualConnProject = fullfile(connProjectDir, 'task_residuals.mat');
residualAnalysisSources = {'networks'};
residualConditionName = 'rest';
residualConnDenoisingConfig = struct();
residualConnDenoisingConfig.filter = [0.008 0.09];
residualConnDenoisingConfig.regbp = 2;
residualConnDenoisingConfig.detrending = 1;
residualConnDenoisingConfig.despiking = 0;
residualConnDenoisingConfig.confounds.names = ...
    {'White Matter', 'CSF', 'realignment', 'scrubbing', 'Effect of rest'};
residualConnDenoisingConfig.confounds.dimensions = {5, 5, 6, inf, 1};
residualConnDenoisingConfig.confounds.deriv = {0, 0, 1, 0, 1};
residualConnDenoisingConfig.confounds.power = {1, 1, 1, 1, 1};
residualConnDenoisingConfig.confounds.filter = {0, 0, 0, 0, 0};
residualConnDenoisingConfig.confounds.fixed = {0, 0, 0, 0, 0};
residualConnSetupConfig = struct();
residualConnAnalysisConfig = struct('type', 3, 'sources', {residualAnalysisSources});
resumeFile = fullfile(outputDir, 'pipeline_resume.mat');
configFile = fullfile(outputDir, 'configuracion_pipeline.mat');
ensureDirectory(outputDir);
resumeConfig.cfg = rmfield(cfg, {'overwriteOutput', 'overwriteTaskSpm', ...
    'overwriteRestConn', 'overwriteResidualConn', 'residualScrubbing'});
resumeConfig.inputs = struct('anatomical', anatInputDir, ...
    'functional', funcInputDir, 'resting', restInputDir);
resumeConfig.spmVersion = spmVersion;
resumeConfig.connVersion = connVersion;
initializeResumeState(resumeFile, resumeConfig, configFile);
clearResumeStages(resumeFile, forcedStages);
clearResumeStage(resumeFile, 'pipeline_complete');
ensureDirectory(workFuncDir);
ensureDirectory(workAnatDir);
ensureDirectory(glmDir);
ensureDirectory(restingDir);
ensureDirectory(restNiftiDir);
ensureDirectory(restStructuralDir);
ensureDirectory(connProjectDir);

seedSeriesCache(configFile, 'funcFiles', workFuncDir, funcInputDir, 'functional');
seedSeriesCache(configFile, 'anatFiles', workAnatDir, anatInputDir, 'anatomical');
seedSeriesCache(configFile, 'restFiles', restNiftiDir, restInputDir, 'functional');

funcFiles = prepareInputSeries(funcInputDir, workFuncDir, 'functional');
anatFiles = prepareInputSeries(anatInputDir, workAnatDir, 'anatomical');
if numel(anatFiles) ~= 1
    error('Se esperaba un unico NIfTI anatomico T1; se encontraron %d.', numel(anatFiles));
end
if numel(spm_vol(anatFiles{1})) ~= 1
    error('El T1 anatomico debe ser un NIfTI 3D: %s', anatFiles{1});
end
connStructural = fullfile(restStructuralDir, 'T1_original.nii');
if ~exist(connStructural, 'file')
    if ~copyfile(anatFiles{1}, connStructural)
        error('No se pudo crear una copia del T1 original para CONN: %s', connStructural);
    end
end
[anatFolder, anatName] = fileparts(anatFiles{1});
anatMat = fullfile(anatFolder, [anatName '.mat']);
connStructuralMat = fullfile(restStructuralDir, 'T1_original.mat');
if exist(anatMat, 'file') && ~exist(connStructuralMat, 'file')
    if ~copyfile(anatMat, connStructuralMat)
        error('No se pudo copiar la matriz SPM asociada al T1: %s', anatMat);
    end
end
if numel(funcFiles) <= cfg.nDummy
    error('Hay %d volumenes funcionales y se solicitan %d dummy scans.', ...
        numel(funcFiles), cfg.nDummy);
end
if ~isscalar(cfg.nDummyRest) || cfg.nDummyRest < 0 || cfg.nDummyRest ~= fix(cfg.nDummyRest)
    error('cfg.nDummyRest debe ser un entero no negativo.');
end

restFiles = prepareInputSeries(restInputDir, restNiftiDir, ...
    'functional', 'resting-state');
if numel(restFiles) <= cfg.nDummyRest
    error('Hay %d volumenes resting-state y se solicitan %d dummy scans.', ...
        numel(restFiles), cfg.nDummyRest);
end
restVolume = spm_vol(restFiles{1});
if numel(restVolume) ~= 1
    error('Cada volumen resting-state debe ser un NIfTI 3D separado: %s', restFiles{1});
end
for k = 1:numel(restFiles)
    currentVolume = spm_vol(restFiles{k});
    if numel(currentVolume) ~= 1 || any(currentVolume.dim ~= restVolume.dim)
        error('Los volumenes resting-state deben ser 3D y compartir dimensiones: %s', ...
            restFiles{k});
    end
end
restNSlices = restVolume.dim(3);
restCfg.TR = cfg.restTR;
restCfg.manualSliceOrder = cfg.restManualSliceOrder;
[restTR, restSliceOrder] = getAcquisitionParameters( ...
    restInputDir, restFiles{1}, restNSlices, restCfg);
if numel(restSliceOrder) ~= restNSlices || ...
        ~isequal(sort(restSliceOrder), 1:restNSlices)
    error('El orden de cortes resting-state debe ser una permutacion de 1:%d.', ...
        restNSlices);
end
restScans = restFiles(cfg.nDummyRest + 1:end);
fprintf(['[Resting-state] %d volumenes originales; excluidos: %d; usados: %d\n' ...
    'Cortes: %d; TR: %.6g s; orden de cortes: [%s]\n'], ...
    numel(restFiles), cfg.nDummyRest, numel(restScans), restNSlices, ...
    restTR, num2str(restSliceOrder));

taskFiles = funcFiles(cfg.nDummy + 1:end);
volumes = spm_vol(taskFiles{1});
if numel(volumes) ~= 1
    error('Cada volumen funcional debe ser un NIfTI 3D separado; revise %s.', taskFiles{1});
end
for k = 1:numel(taskFiles)
    currentVolume = spm_vol(taskFiles{k});
    if numel(currentVolume) ~= 1 || any(currentVolume.dim ~= volumes.dim)
        error('Los volumenes funcionales deben ser 3D y compartir dimensiones; revise %s.', ...
            taskFiles{k});
    end
end
nSlices = volumes.dim(3);
[TR, sliceOrder] = getAcquisitionParameters(funcInputDir, funcFiles{1}, nSlices, cfg);
if numel(sliceOrder) ~= nSlices || ~isequal(sort(sliceOrder), 1:nSlices)
    error('El orden de cortes debe ser una permutacion de 1:%d.', nSlices);
end
refSlice = 1;
adjustedOnsets = cfg.onsetsOriginal - cfg.nDummy * TR;
if any(adjustedOnsets < 0) || any(adjustedOnsets + cfg.blockDuration > numel(taskFiles) * TR)
    error(['Los onsets/duraciones configurados no caben en la corrida tras excluir ' ...
        'los dummy scans. Revise TR, volumenes y diseno experimental.']);
end
fprintf(['Paciente: %s\nVolumenes originales: %d; excluidos: %d; usados: %d\n' ...
    'Cortes: %d; TR: %.6g s; slice de referencia: %d\n' ...
    'Orden temporal de cortes: [%s]\nOnsets ajustados: [%s]\n'], ...
    cfg.patientDir, numel(funcFiles), cfg.nDummy, numel(taskFiles), ...
    nSlices, TR, refSlice, num2str(sliceOrder), num2str(adjustedOnsets));
%% Paso 4: Slice Timing
sliceTimedFiles = prefixedFilePaths(taskFiles, 'a');
if ~resumeStage(resumeFile, 'slice_timing', sliceTimedFiles, forcedStages)
    removeFilesAndSidecars(sliceTimedFiles);
    batch = {};
    batch{1}.spm.temporal.st.scans = {taskFiles(:)};
    batch{1}.spm.temporal.st.nslices = nSlices;
    batch{1}.spm.temporal.st.tr = TR;
    batch{1}.spm.temporal.st.ta = TR - TR / nSlices;
    batch{1}.spm.temporal.st.so = sliceOrder;
    batch{1}.spm.temporal.st.refslice = refSlice;
    batch{1}.spm.temporal.st.prefix = 'a';
    spm_jobman('run', batch);
    if ~allFilesExist(sliceTimedFiles)
        error('Slice Timing no genero todos los volumenes esperados.');
    end
    markResumeStage(resumeFile, 'slice_timing');
end

%% Paso 5: Realign Estimate & Reslice (Mean Image Only)
meanFile = findOptionalSingleFile(workFuncDir, '^mean.*\.nii$');
rpFile = findOptionalSingleFile(workFuncDir, '^rp_.*\.txt$');
if isempty(meanFile) || isempty(rpFile) || isStageForced(forcedStages, 'realign')
    removeFilesMatching(workFuncDir, {'^mean.*\.nii$', '^rp_.*\.txt$'});
    batch = {};
    batch{1}.spm.spatial.realign.estwrite.data = {sliceTimedFiles(:)};
    batch{1}.spm.spatial.realign.estwrite.eoptions.quality = 0.95;
    batch{1}.spm.spatial.realign.estwrite.eoptions.sep = 1.5;
    batch{1}.spm.spatial.realign.estwrite.eoptions.fwhm = 1;
    batch{1}.spm.spatial.realign.estwrite.eoptions.rtm = 1;
    batch{1}.spm.spatial.realign.estwrite.eoptions.interp = 2;
    batch{1}.spm.spatial.realign.estwrite.eoptions.wrap = [0 0 0];
    batch{1}.spm.spatial.realign.estwrite.eoptions.weight = '';
    batch{1}.spm.spatial.realign.estwrite.roptions.which = [0 1];
    batch{1}.spm.spatial.realign.estwrite.roptions.interp = 4;
    batch{1}.spm.spatial.realign.estwrite.roptions.wrap = [0 0 0];
    batch{1}.spm.spatial.realign.estwrite.roptions.mask = 1;
    batch{1}.spm.spatial.realign.estwrite.roptions.prefix = 'r';
    spm_jobman('run', batch);
    meanFile = findSingleFile(workFuncDir, '^mean.*\.nii$', 'imagen media de Realign');
    rpFile = findSingleFile(workFuncDir, '^rp_.*\.txt$', 'parametros de movimiento rp_*.txt');
    markResumeStage(resumeFile, 'realign');
else
    resumeStage(resumeFile, 'realign', {meanFile, rpFile}, forcedStages);
end
motion = load(rpFile);
if size(motion, 1) ~= numel(taskFiles) || size(motion, 2) ~= 6
    error('El rp_*.txt debe tener %d filas y 6 columnas; se obtuvo %d x %d.', ...
        numel(taskFiles), size(motion, 1), size(motion, 2));
end

%% Paso 6: Coregister Estimate (T1 -> mean funcional, sin Reslice)
tpmFile = fullfile(spm('Dir'), 'tpm', 'TPM.nii');
if ~exist(tpmFile, 'file')
    error('No se encontro el TPM de SPM25: %s', tpmFile);
end

deformation = findOptionalSingleFile(workAnatDir, '^y_.*\.nii$');
biasCorrectedT1 = findOptionalSingleFile(workAnatDir, '^m.*\.nii$');
segmentFiles = {deformation, biasCorrectedT1, ...
    findOptionalSingleFile(workAnatDir, '^c1.*\.nii$'), ...
    findOptionalSingleFile(workAnatDir, '^c2.*\.nii$'), ...
    findOptionalSingleFile(workAnatDir, '^c3.*\.nii$')};
if ~allFilesExist(segmentFiles) || isStageForced(forcedStages, 'coregister') || ...
    isStageForced(forcedStages, 'segment')
    if ~resumeStage(resumeFile, 'coregister', {}, forcedStages)
        batch = {};
        batch{1}.spm.spatial.coreg.estimate.ref = {meanFile};
        batch{1}.spm.spatial.coreg.estimate.source = anatFiles;
        batch{1}.spm.spatial.coreg.estimate.other = {''};
        batch{1}.spm.spatial.coreg.estimate.eoptions.cost_fun = 'nmi';
        batch{1}.spm.spatial.coreg.estimate.eoptions.sep = [4 2];
        batch{1}.spm.spatial.coreg.estimate.eoptions.tol = ...
            [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
        batch{1}.spm.spatial.coreg.estimate.eoptions.fwhm = [7 7];
        spm_jobman('run', batch);
        markResumeStage(resumeFile, 'coregister');
    end

    %% Paso 7: Segmentacion del T1
    removeFilesMatching(workAnatDir, ...
        {'^y_.*\.nii$', '^m.*\.nii$', '^c[1-3].*\.nii$', '^wc[1-3].*\.nii$'});
    batch = {};
    batch{1}.spm.spatial.preproc.channel.vols = anatFiles;
    batch{1}.spm.spatial.preproc.channel.biasreg = 0.001;
    batch{1}.spm.spatial.preproc.channel.biasfwhm = 60;
    batch{1}.spm.spatial.preproc.channel.write = [0 1];
    gaussians = [1 1 2 3 4 2];
    for tissue = 1:6
        batch{1}.spm.spatial.preproc.tissue(tissue).tpm = ...
            {[tpmFile ',' num2str(tissue)]};
        batch{1}.spm.spatial.preproc.tissue(tissue).ngaus = gaussians(tissue);
        if tissue <= 3
            batch{1}.spm.spatial.preproc.tissue(tissue).native = [1 0];
            batch{1}.spm.spatial.preproc.tissue(tissue).warped = [1 0];
        else
            batch{1}.spm.spatial.preproc.tissue(tissue).native = [0 0];
            batch{1}.spm.spatial.preproc.tissue(tissue).warped = [0 0];
        end
    end
    batch{1}.spm.spatial.preproc.warp.mrf = 1;
    batch{1}.spm.spatial.preproc.warp.cleanup = 1;
    batch{1}.spm.spatial.preproc.warp.reg = [0 0.001 0.5 0.05 0.2];
    batch{1}.spm.spatial.preproc.warp.affreg = 'mni';
    batch{1}.spm.spatial.preproc.warp.fwhm = 0;
    batch{1}.spm.spatial.preproc.warp.samp = 3;
    batch{1}.spm.spatial.preproc.warp.write = [0 1];
    spm_jobman('run', batch);
    markResumeStage(resumeFile, 'segment');
end
deformation = findSingleFile(workAnatDir, '^y_.*\.nii$', 'campo de deformacion forward');
biasCorrectedT1 = findSingleFile(workAnatDir, '^m.*\.nii$', 'T1 corregido por bias');

%% Paso 8: Normalise Write (una unica interpolacion espacial)
normalisedFuncFiles = prefixedFilePaths(sliceTimedFiles, 'w');
normalisedT1Path = prefixedFilePaths({biasCorrectedT1}, 'w');
normalisationOutputs = [normalisedFuncFiles(:); normalisedT1Path(:)];
if ~resumeStage(resumeFile, 'normalise', normalisationOutputs, forcedStages)
    removeFilesAndSidecars(normalisationOutputs);
    batch = {};
    batch{1}.spm.spatial.normalise.write.subj.def = {deformation};
    batch{1}.spm.spatial.normalise.write.subj.resample = sliceTimedFiles(:);
    batch{1}.spm.spatial.normalise.write.woptions.bb = [-78 -112 -70; 78 76 85];
    batch{1}.spm.spatial.normalise.write.woptions.vox = [2 2 2];
    batch{1}.spm.spatial.normalise.write.woptions.interp = 4;
    spm_jobman('run', batch);

    batch = {};
    batch{1}.spm.spatial.normalise.write.subj.def = {deformation};
    batch{1}.spm.spatial.normalise.write.subj.resample = {biasCorrectedT1};
    batch{1}.spm.spatial.normalise.write.woptions.bb = [-78 -112 -70; 78 76 85];
    batch{1}.spm.spatial.normalise.write.woptions.vox = [1 1 1];
    batch{1}.spm.spatial.normalise.write.woptions.interp = 4;
    spm_jobman('run', batch);
    if ~allFilesExist(normalisationOutputs)
        error('Normalise Write no genero todos los archivos esperados.');
    end
    markResumeStage(resumeFile, 'normalise');
end
normalisedT1 = findSingleFile(workAnatDir, '^wm.*\.nii$', 'T1 normalizado a MNI');

%% Paso 9: Smooth [6 6 6] mm
smoothedFuncFiles = prefixedFilePaths(normalisedFuncFiles, 's');
if ~resumeStage(resumeFile, 'smooth', smoothedFuncFiles, forcedStages)
    removeFilesAndSidecars(smoothedFuncFiles);
    batch = {};
    batch{1}.spm.spatial.smooth.data = normalisedFuncFiles(:);
    batch{1}.spm.spatial.smooth.fwhm = [6 6 6];
    batch{1}.spm.spatial.smooth.dtype = 0;
    batch{1}.spm.spatial.smooth.im = 0;
    batch{1}.spm.spatial.smooth.prefix = 's';
    spm_jobman('run', batch);
    if ~allFilesExist(smoothedFuncFiles)
        error('Smooth no genero todos los volumenes esperados.');
    end
    markResumeStage(resumeFile, 'smooth');
end

%% Pasos 10-11: GLM task-based AR(1) y escritura de residuales
spmMat = fullfile(glmDir, 'SPM.mat');
if ~resumeStage(resumeFile, 'glm_specification', {spmMat}, forcedStages)
    batch = {};
    batch{1}.spm.stats.fmri_spec.dir = {glmDir};
    batch{1}.spm.stats.fmri_spec.timing.units = 'secs';
    batch{1}.spm.stats.fmri_spec.timing.RT = TR;
    batch{1}.spm.stats.fmri_spec.timing.fmri_t = 16;
    batch{1}.spm.stats.fmri_spec.timing.fmri_t0 = 8;
    batch{1}.spm.stats.fmri_spec.sess.scans = smoothedFuncFiles(:);
    batch{1}.spm.stats.fmri_spec.sess.cond(1).name = 'Tarea_motor_mano';
    batch{1}.spm.stats.fmri_spec.sess.cond(1).onset = adjustedOnsets;
    batch{1}.spm.stats.fmri_spec.sess.cond(1).duration = cfg.blockDuration;
    batch{1}.spm.stats.fmri_spec.sess.cond(1).tmod = 0;
    batch{1}.spm.stats.fmri_spec.sess.cond(1).pmod = struct('name', {}, 'param', {}, 'poly', {});
    batch{1}.spm.stats.fmri_spec.sess.cond(1).orth = 1;
    batch{1}.spm.stats.fmri_spec.sess.multi = {''};
    batch{1}.spm.stats.fmri_spec.sess.multi_reg = {''};
    batch{1}.spm.stats.fmri_spec.sess.hpf = 128;
    batch{1}.spm.stats.fmri_spec.fact = struct('name', {}, 'levels', {});
    batch{1}.spm.stats.fmri_spec.bases.hrf.derivs = [1 1];
    batch{1}.spm.stats.fmri_spec.volt = 1;
    batch{1}.spm.stats.fmri_spec.global = 'None';
    batch{1}.spm.stats.fmri_spec.mthresh = 0.8;
    batch{1}.spm.stats.fmri_spec.mask = {''};
    batch{1}.spm.stats.fmri_spec.cvi = 'AR(1)';
    spm_jobman('run', batch);
    markResumeStage(resumeFile, 'glm_specification');
end

residualFiles = dir(fullfile(glmDir, 'Res_*.nii'));
if numel(residualFiles) ~= numel(taskFiles) || ...
        isStageForced(forcedStages, 'glm_estimation')
    removeFilesMatching(glmDir, ...
        {'^Res_.*\.nii$', '^beta_.*\.nii$', '^ResMS\.nii$', '^RPV\.nii$', ...
        '^mask\.nii$', '^con_.*\.nii$', '^spmT_.*\.nii$', '^spmF_.*\.nii$'});
    batch = {};
    batch{1}.spm.stats.fmri_est.spmmat = {spmMat};
    batch{1}.spm.stats.fmri_est.write_residuals = 1;
    batch{1}.spm.stats.fmri_est.method.Classical = 1;
    spm_jobman('run', batch);
    residualFiles = dir(fullfile(glmDir, 'Res_*.nii'));
    if numel(residualFiles) ~= numel(taskFiles)
        error('Se esperaban %d residuales y se encontraron %d.', ...
            numel(taskFiles), numel(residualFiles));
    end
end
residualPaths = fullfile({residualFiles.folder}, {residualFiles.name});
if ~allFilesExist(residualPaths(:))
    error('La estimacion del GLM no genero todos los residuales esperados.');
end
markResumeStage(resumeFile, 'glm_estimation');

%% Paso 12: Contraste de activacion y limpieza de NaN en residuales
contrastFiles = {fullfile(glmDir, 'con_0001.nii'), ...
    fullfile(glmDir, 'spmT_0001.nii')};
if ~resumeStage(resumeFile, 'glm_contrast', contrastFiles, forcedStages)
    batch = {};
    batch{1}.spm.stats.con.spmmat = {spmMat};
    batch{1}.spm.stats.con.consess{1}.tcon.name = 'Activacion_Mano';
    batch{1}.spm.stats.con.consess{1}.tcon.weights = [1 0 0];
    batch{1}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
    batch{1}.spm.stats.con.delete = 1;
    spm_jobman('run', batch);
    if ~allFilesExist(contrastFiles)
        error('El contraste Activacion_Mano no genero todos los archivos esperados.');
    end
    markResumeStage(resumeFile, 'glm_contrast');
end

residualFiles = dir(fullfile(glmDir, 'Res_*.nii'));
if numel(residualFiles) ~= numel(taskFiles)
    error('Se esperaban %d residuales y se encontraron %d.', ...
        numel(taskFiles), numel(residualFiles));
end
if ~resumeStage(resumeFile, 'residual_nan_cleanup', {}, forcedStages)
   for k = 1:numel(residualFiles)
       residualPath = fullfile(residualFiles(k).folder, residualFiles(k).name);
       header = spm_vol(residualPath);
       image = spm_read_vols(header);
       image(isnan(image)) = 0;
       spm_write_vol(header, image);
   end
   markResumeStage(resumeFile, 'residual_nan_cleanup');
end

if cfg.runRestingConn
    %% Resting-state: preprocesamiento, denoising y conectividad en CONN25.b
    if exist(configFile, 'file') && exist(connProject, 'file')
        connStages = {'conn_setup', 'conn_denoising', 'conn_analysis'};
        for stageIndex = 1:numel(connStages)
            if ~isStageForced(forcedStages, connStages{stageIndex})
                markResumeStage(resumeFile, connStages{stageIndex});
            end
        end
    end
    if ~resumeStage(resumeFile, 'conn_setup', {}, forcedStages)
        connBatch = struct();
        connBatch.filename = connProject;
        connBatch.Setup.isnew = 1;
        connBatch.Setup.nsubjects = 1;
        connBatch.Setup.RT = restTR;
        connBatch.Setup.structurals = {connStructural};
        connBatch.Setup.functionals = {{restScans(:)}};
        connBatch.Setup.conditions.names = {'rest'};
        connBatch.Setup.conditions.onsets{1}{1}{1} = 0;
        connBatch.Setup.conditions.durations{1}{1}{1} = inf;
        connBatch.Setup.preprocessing.steps = 'default_mni';
        connBatch.Setup.preprocessing.sliceorder = restSliceOrder;
        connBatch.Setup.preprocessing.fwhm = 6;
        connBatch.Setup.preprocessing.art_thresholds = [5 0.9 1 1 1];
        connBatch.Setup.analyses = [1 2];
        connBatch.Setup.done = 1;
        connBatch.Setup.overwrite = 1;
        conn_batch(connBatch);
        markResumeStage(resumeFile, 'conn_setup');
    end
    if ~resumeStage(resumeFile, 'conn_denoising', {}, forcedStages)
        connBatch = struct();
        connBatch.filename = connProject;
        connBatch.Denoising.filter = [0.008 0.09];
        connBatch.Denoising.regbp = 2;
        connBatch.Denoising.confounds.names = {};
        connBatch.Denoising.done = 1;
        connBatch.Denoising.overwrite = 1;
        conn_batch(connBatch);
        markResumeStage(resumeFile, 'conn_denoising');
    end
    if ~resumeStage(resumeFile, 'conn_analysis', {}, forcedStages)
        connBatch = struct();
        connBatch.filename = connProject;
        connBatch.Analysis.done = 1;
        connBatch.Analysis.overwrite = 1;
        conn_batch(connBatch);
        markResumeStage(resumeFile, 'conn_analysis');
    end
end

if cfg.runResidualConn
    %% Pseudo-rest: importar residuales SPM en CONN sin repetir spatial preprocessing
    greyMask = findSingleFile(workAnatDir, '^wc1.*\.nii$', 'mascara normalizada de materia gris');
    whiteMask = findSingleFile(workAnatDir, '^wc2.*\.nii$', 'mascara normalizada de materia blanca');
    csfMask = findSingleFile(workAnatDir, '^wc3.*\.nii$', 'mascara normalizada de LCR');
    residualScans = fullfile({residualFiles.folder}, {residualFiles.name});
    residualScans = residualScans(:);
    if numel(residualScans) ~= numel(taskFiles)
        error('El proyecto pseudo-rest requiere un residual por cada volumen de tarea.');
    end
    residualConnSetupConfig = struct();
    residualConnSetupConfig.RT = TR;
    residualConnSetupConfig.structural = normalisedT1;
    residualConnSetupConfig.functionals = residualScans;
    residualConnSetupConfig.masks = {greyMask, whiteMask, csfMask};
    residualConnSetupConfig.condition = residualConditionName;
    residualConnSetupConfig.realignment = rpFile;
    residualConnSetupConfig.scrubbing = cfg.residualScrubbing;
    residualConnSetupConfig.artThresholds = [5 0.9 1 1 1];
    savedResidualConfig = loadResidualConnConfig(configFile);
    if ~isfield(savedResidualConfig, 'residualConnSetupConfig') || ...
            ~isequaln(savedResidualConfig.residualConnSetupConfig, residualConnSetupConfig)
        clearResumeStages(resumeFile, ...
            {'residual_conn_setup', 'residual_conn_denoising', 'residual_conn_analysis'});
    end
    if ~isfield(savedResidualConfig, 'residualConnDenoisingConfig') || ...
            ~isequaln(savedResidualConfig.residualConnDenoisingConfig, ...
            residualConnDenoisingConfig)
        clearResumeStages(resumeFile, {'residual_conn_denoising', 'residual_conn_analysis'});
    end
    if ~isfield(savedResidualConfig, 'residualConnAnalysisConfig') || ...
            ~isequaln(savedResidualConfig.residualConnAnalysisConfig, residualConnAnalysisConfig)
        clearResumeStage(resumeFile, 'residual_conn_analysis');
    end
    if ~exist(residualConnProject, 'file')
        clearResumeStages(resumeFile, ...
            {'residual_conn_setup', 'residual_conn_denoising', 'residual_conn_analysis'});
    end
    if ~resumeStage(resumeFile, 'residual_conn_setup', {}, forcedStages)
        connBatch = struct();
        connBatch.filename = residualConnProject;
        connBatch.Setup.isnew = 1;
        connBatch.Setup.nsubjects = 1;
        connBatch.Setup.RT = TR;
        connBatch.Setup.structurals = {normalisedT1};
        connBatch.Setup.functionals = {{residualScans}};
        connBatch.Setup.masks.Grey = {greyMask};
        connBatch.Setup.masks.White = {whiteMask};
        connBatch.Setup.masks.CSF = {csfMask};
        connBatch.Setup.conditions.names = {residualConditionName};
        connBatch.Setup.conditions.onsets{1}{1}{1} = 0;
        connBatch.Setup.conditions.durations{1}{1}{1} = inf;
        connBatch.Setup.covariates.names = {'realignment'};
        connBatch.Setup.covariates.files{1}{1}{1} = {rpFile};
        if cfg.residualScrubbing
            connBatch.Setup.preprocessing.steps = {'functional_art'};
            connBatch.Setup.preprocessing.art_thresholds = [5 0.9 1 1 1];
        end
        connBatch.Setup.analyses = [1 2];
        connBatch.Setup.done = 1;
        connBatch.Setup.overwrite = 1;
        conn_batch(connBatch);
        markResumeStage(resumeFile, 'residual_conn_setup');
    end
    if ~resumeStage(resumeFile, 'residual_conn_denoising', {}, forcedStages)
        connBatch = struct();
        connBatch.filename = residualConnProject;
        denoisingConfig = residualConnDenoisingConfig;
        if ~cfg.residualScrubbing
            confoundFields = fieldnames(denoisingConfig.confounds);
            for fieldIndex = 1:numel(confoundFields)
                fieldName = confoundFields{fieldIndex};
                fieldValues = denoisingConfig.confounds.(fieldName);
                fieldValues(4) = [];
                denoisingConfig.confounds.(fieldName) = fieldValues;
            end
        end
        connBatch.Denoising.filter = denoisingConfig.filter;
        connBatch.Denoising.regbp = denoisingConfig.regbp;
        connBatch.Denoising.detrending = denoisingConfig.detrending;
        connBatch.Denoising.despiking = denoisingConfig.despiking;
        connBatch.Denoising.confounds = denoisingConfig.confounds;
        connBatch.Denoising.done = 1;
        connBatch.Denoising.overwrite = 1;
        conn_batch(connBatch);
        markResumeStage(resumeFile, 'residual_conn_denoising');
    end
    if ~resumeStage(resumeFile, 'residual_conn_analysis', {}, forcedStages)
        connBatch = struct();
        connBatch.filename = residualConnProject;
        connBatch.Analysis.type = residualConnAnalysisConfig.type;
        connBatch.Analysis.sources = residualConnAnalysisConfig.sources;
        connBatch.Analysis.done = 1;
        connBatch.Analysis.overwrite = 1;
        conn_batch(connBatch);
        markResumeStage(resumeFile, 'residual_conn_analysis');
    end
end

save(fullfile(outputDir, 'configuracion_pipeline.mat'), 'cfg', 'spmVersion', ...
    'connVersion', 'restInputDir', 'restFiles', 'restScans', 'restTR', ...
    'restSliceOrder', 'connProject', 'residualConnProject', ...
    'residualAnalysisSources', 'residualConnSetupConfig', ...
    'residualConnDenoisingConfig', 'residualConnAnalysisConfig', ...
    'TR', 'sliceOrder', 'refSlice', 'nSlices', 'funcFiles', 'taskFiles', ...
    'anatFiles', 'adjustedOnsets', 'rpFile', 'normalisedT1', 'residualFiles');
    markResumeStage(resumeFile, 'pipeline_complete');
fprintf(['Proceso completado. GLM: %s\nResiduales: %d\n' ...
    'Resting-state NIfTI: %s\nProyecto CONN resting: %s\n' ...
    'Proyecto CONN pseudo-rest: %s\n' ...
    'En SPM Results, revise Activacion_Mano con FWE p < 0.05 y extent = 0.\n' ...
    'QC espacial pendiente: comprobar was*.nii y wmT1 sobre plantilla MNI.\n'], ...
    glmDir, numel(residualFiles), restNiftiDir, connProject, residualConnProject);

function folder = findInputDir(patientDir, candidates, label)
matches = {};
for k = 1:numel(candidates)
    candidate = fullfile(patientDir, candidates{k});
    if exist(candidate, 'dir')
        matches{end + 1} = candidate; %#ok<AGROW>
    end
end
if numel(matches) ~= 1
    error('Se esperaba una carpeta de entrada %s entre las ubicaciones previstas; se hallaron %d.', ...
        label, numel(matches));
end
folder = matches{1};
end

function folder = findFirstInputDir(patientDir, candidates, label)
for k = 1:numel(candidates)
    candidate = fullfile(patientDir, candidates{k});
    if exist(candidate, 'dir')
        folder = candidate;
        return;
    end
end
error('No se encontro una carpeta de entrada %s en las ubicaciones previstas.', label);
end

function ensureDirectory(folder)
if ~exist(folder, 'dir')
    [created, message] = mkdir(folder);
    if ~created
        error('No se pudo crear la carpeta %s: %s', folder, message);
    end
end
end

function initializeResumeState(resumeFile, resumeConfig, legacyConfigFile)
if exist(resumeFile, 'file')
    savedState = load(resumeFile, 'resumeConfig');
    if ~resumeConfigurationsCompatible(savedState.resumeConfig, resumeConfig)
        error(['La configuracion o las carpetas de entrada cambiaron desde la ejecucion ' ...
            'anterior. Use cfg.overwriteOutput = true para iniciar una salida limpia.']);
    end
    if ~isequaln(savedState.resumeConfig, resumeConfig)
        save(resumeFile, 'resumeConfig', '-append');
    end
    return;
end
if exist(legacyConfigFile, 'file')
    savedConfig = load(legacyConfigFile, 'cfg');
    if isfield(savedConfig, 'cfg')
        previousCfg = savedConfig.cfg;
        runtimeFields = intersect(fieldnames(previousCfg), {'overwriteOutput', ...
            'overwriteTaskSpm', 'overwriteRestConn', 'overwriteResidualConn', ...
            'residualScrubbing'});
        if ~isempty(runtimeFields)
            previousCfg = rmfield(previousCfg, runtimeFields);
        end
        if ~configsCompatible(previousCfg, resumeConfig.cfg)
            error(['La configuracion guardada no coincide con la actual. Use ' ...
                'cfg.overwriteOutput = true para iniciar una salida limpia.']);
        end
    end
end
completedStages = struct();
save(resumeFile, 'resumeConfig', 'completedStages');
end

function compatible = resumeConfigurationsCompatible(savedConfig, currentConfig)
if ~isfield(savedConfig, 'cfg')
    compatible = false;
    return;
end
savedCfg = savedConfig.cfg;
runtimeFields = intersect(fieldnames(savedCfg), {'overwriteOutput', ...
    'overwriteTaskSpm', 'overwriteRestConn', 'overwriteResidualConn', ...
    'residualScrubbing'});
if ~isempty(runtimeFields)
    savedCfg = rmfield(savedCfg, runtimeFields);
end
compatible = configsCompatible(savedCfg, currentConfig.cfg) && ...
    isequaln(savedConfig.inputs, currentConfig.inputs) && ...
    isequaln(savedConfig.spmVersion, currentConfig.spmVersion) && ...
    isequaln(savedConfig.connVersion, currentConfig.connVersion);
end

function compatible = configsCompatible(savedCfg, currentCfg)
fields = fieldnames(savedCfg);
compatible = true;
for k = 1:numel(fields)
    field = fields{k};
    if ~isfield(currentCfg, field) || ...
            ~isequaln(savedCfg.(field), currentCfg.(field))
        compatible = false;
        return;
    end
end
end

function seedSeriesCache(configFile, variableName, workDir, sourceDir, modality)
manifestFile = fullfile(workDir, '.series_cache.mat');
if exist(manifestFile, 'file') || ~exist(configFile, 'file')
    return;
end
savedConfig = load(configFile, variableName);
if ~isfield(savedConfig, variableName)
    return;
end
savedFiles = savedConfig.(variableName);
if isempty(savedFiles) || ~iscell(savedFiles) || ...
        ~all(cellfun(@(path) exist(path, 'file') == 2, savedFiles))
    return;
end
currentFiles = findRawNiftis(workDir, modality);
if isequal(savedFiles(:), currentFiles(:))
    saveSeriesCache(manifestFile, sourceDir, modality, currentFiles);
end
end

function validateBooleanOption(value, optionName)
if ~islogical(value) || ~isscalar(value)
    error('%s debe ser true o false.', optionName);
end
end

function forced = isStageForced(forcedStages, stageName)
forced = any(strcmp(forcedStages, stageName));
end

function done = resumeStage(resumeFile, stageName, requiredFiles, forcedStages)
if nargin < 4
    forcedStages = {};
end
if isStageForced(forcedStages, stageName)
    clearResumeStage(resumeFile, stageName);
    fprintf('Reproceso solicitado: se ejecutara la etapa %s.\n', stageName);
    done = false;
    return;
end
if isempty(requiredFiles)
    savedState = load(resumeFile, 'completedStages');
    done = isfield(savedState, 'completedStages') && ...
        isfield(savedState.completedStages, stageName) && ...
        savedState.completedStages.(stageName);
    if done
        fprintf('Reanudacion: se conserva la etapa %s.\n', stageName);
    end
    return;
end
done = allFilesExist(requiredFiles);
if done
    savedState = load(resumeFile);
    if ~isfield(savedState, 'completedStages')
        completedStages = struct();
    else
        completedStages = savedState.completedStages;
    end
    completedStages.(stageName) = true;
    savedState.completedStages = completedStages;
    save(resumeFile, '-struct', 'savedState');
    fprintf('Reanudacion: se reutilizan las salidas de %s.\n', stageName);
end
end

function markResumeStage(resumeFile, stageName)
savedState = load(resumeFile);
if ~isfield(savedState, 'completedStages')
    savedState.completedStages = struct();
end
savedState.completedStages.(stageName) = true;
save(resumeFile, '-struct', 'savedState');
end

function clearResumeStage(resumeFile, stageName)
if ~exist(resumeFile, 'file')
    return;
end
savedState = load(resumeFile);
if ~isfield(savedState, 'completedStages') || ...
        ~isfield(savedState.completedStages, stageName)
    return;
end
savedState.completedStages = rmfield(savedState.completedStages, stageName);
save(resumeFile, '-struct', 'savedState');
end

function clearResumeStages(resumeFile, stageNames)
for k = 1:numel(stageNames)
    clearResumeStage(resumeFile, stageNames{k});
end
end

function savedConfig = loadResidualConnConfig(configFile)
savedConfig = struct();
if ~exist(configFile, 'file')
    return;
end
availableVariables = whos('-file', configFile);
configNames = {'residualConnSetupConfig', 'residualConnDenoisingConfig', ...
    'residualConnAnalysisConfig'};
configNames = configNames(ismember(configNames, {availableVariables.name}));
if ~isempty(configNames)
    savedConfig = load(configFile, configNames{:});
end
end

function done = allFilesExist(files)
if isempty(files)
    done = false;
elseif ischar(files)
    done = exist(files, 'file') == 2;
else
    done = all(cellfun(@(path) exist(path, 'file') == 2, files));
end
end

function files = prepareInputSeries(sourceDir, workDir, modality, label)
if nargin < 4
    label = modality;
end
manifestFile = fullfile(workDir, '.series_cache.mat');
if exist(manifestFile, 'file')
    cached = load(manifestFile, 'sourceDir', 'modality', 'files', 'sourceSignature');
    if ~strcmp(cached.sourceDir, sourceDir) || ~strcmp(cached.modality, modality)
        error(['La cache NIfTI de %s corresponde a otra entrada. Use ' ...
            'cfg.overwriteOutput = true para volver a importarla.'], workDir);
    end
    if ~isequaln(cached.sourceSignature, inputFolderSignature(sourceDir))
        error(['Los archivos de entrada cambiaron desde la conversion. Use ' ...
            'cfg.overwriteOutput = true para reconstruir los resultados.']);
    end
    if ~allFilesExist(cached.files)
        error('La cache NIfTI esta incompleta en %s; reinicie con overwriteOutput=true.', workDir);
    end
    files = cached.files;
    return;
end

files = findRawNiftis(sourceDir, modality);
if isempty(files)
    dicomFiles = findDicomCandidates(sourceDir);
    if isempty(dicomFiles)
        error('No se encontraron NIfTI crudos ni DICOM en %s.', sourceDir);
    end
    removeUncachedSeries(workDir, modality);
    fprintf('Importando DICOM de %s con SPM...\n', label);
    batch = {};
    batch{1}.spm.util.import.dicom.data = dicomFiles;
    batch{1}.spm.util.import.dicom.root = 'flat';
    batch{1}.spm.util.import.dicom.outdir = {workDir};
    batch{1}.spm.util.import.dicom.protfilter = '.*';
    batch{1}.spm.util.import.dicom.convopts.format = 'nii';
    batch{1}.spm.util.import.dicom.convopts.meta = 1;
    batch{1}.spm.util.import.dicom.convopts.icedims = 0;
    spm_jobman('run', batch);
    files = findRawNiftis(workDir, modality);
    if isempty(files)
        error('La importacion DICOM no genero NIfTI crudos en %s.', workDir);
    end
else
    removeUncachedSeries(workDir, modality);
    for k = 1:numel(files)
        [~, name, ext] = fileparts(files{k});
        target = fullfile(workDir, [name ext]);
        if ~copyfile(files{k}, target)
            error('No se pudo copiar el NIfTI de entrada: %s', files{k});
        end
        sidecar = fullfile(fileparts(files{k}), [name '.json']);
        if exist(sidecar, 'file')
            if ~copyfile(sidecar, fullfile(workDir, [name '.json']))
                error('No se pudo copiar el JSON asociado: %s', sidecar);
            end
        end
        matSidecar = fullfile(fileparts(files{k}), [name '.mat']);
        if exist(matSidecar, 'file') && ...
                ~copyfile(matSidecar, fullfile(workDir, [name '.mat']))
            error('No se pudo copiar la matriz SPM asociada: %s', matSidecar);
        end
        files{k} = target;
    end
end
saveSeriesCache(manifestFile, sourceDir, modality, files);
end

function saveSeriesCache(manifestFile, sourceDir, modality, files)
sourceSignature = inputFolderSignature(sourceDir);
save(manifestFile, 'sourceDir', 'modality', 'files', 'sourceSignature');
end

function signature = inputFolderSignature(folder)
listing = dir(fullfile(folder, '**', '*'));
listing = listing(~[listing.isdir]);
paths = fullfile({listing.folder}, {listing.name});
[paths, order] = sort(paths);
listing = listing(order);
signature.paths = paths(:);
signature.bytes = [listing.bytes]';
signature.datenum = [listing.datenum]';
end

function removeUncachedSeries(workDir, modality)
files = findRawNiftis(workDir, modality);
for k = 1:numel(files)
    [folder, name] = fileparts(files{k});
    relatedFiles = {files{k}, fullfile(folder, [name '.json']), ...
        fullfile(folder, [name '.mat'])};
    for j = 1:numel(relatedFiles)
        if exist(relatedFiles{j}, 'file')
            delete(relatedFiles{j});
        end
    end
end
end

function removeFilesAndSidecars(files)
for k = 1:numel(files)
    [folder, name] = fileparts(files{k});
    relatedFiles = {files{k}, fullfile(folder, [name '.mat']), ...
        fullfile(folder, [name '.json'])};
    for j = 1:numel(relatedFiles)
        if exist(relatedFiles{j}, 'file')
            delete(relatedFiles{j});
        end
    end
end
end

function removeFilesMatching(folder, patterns)
listing = dir(folder);
for k = 1:numel(listing)
    if listing(k).isdir
        continue;
    end
    isMatch = false;
    for j = 1:numel(patterns)
        if ~isempty(regexp(listing(k).name, patterns{j}, 'once'))
            isMatch = true;
            break;
        end
    end
    if isMatch
        removeFilesAndSidecars({fullfile(folder, listing(k).name)});
    end
end
end

function file = findOptionalSingleFile(folder, pattern)
listing = dir(folder);
keep = false(size(listing));
for k = 1:numel(listing)
    keep(k) = ~listing(k).isdir && ~isempty(regexp(listing(k).name, pattern, 'once'));
end
listing = listing(keep);
if numel(listing) > 1
    error('Se esperaba como maximo un archivo %s en %s; se encontraron %d.', ...
        pattern, folder, numel(listing));
end
if isempty(listing)
    file = '';
else
    file = fullfile(listing(1).folder, listing(1).name);
end
end

function files = findRawNiftis(folder, modality)
listing = dir(fullfile(folder, '**', '*.nii'));
keep = false(size(listing));
for k = 1:numel(listing)
    name = listing(k).name;
    inDummyFolder = contains(listing(k).folder, 'dummy_scans', 'IgnoreCase', true);
    if inDummyFolder || isempty(regexp(name, '^s.*\.nii$', 'once'))
        continue;
    end
    if any(startsWith(name, {'swa', 'sma', 'sra'}, 'IgnoreCase', true))
        continue;
    end
    if strcmpi(modality, 'functional') && startsWith(name, 'sw', 'IgnoreCase', true)
        continue;
    end
    keep(k) = true;
end
listing = listing(keep);
if isempty(listing)
    files = {};
    return;
end
[~, order] = sort(string({listing.name}));
listing = listing(order);
if numel(unique(lower(string({listing.name})))) ~= numel(listing)
    error('Hay nombres NIfTI duplicados bajo %s; separe las series antes de ejecutar.', folder);
end
files = fullfile({listing.folder}, {listing.name});
files = files(:);
end

function files = findDicomCandidates(folder)
listing = dir(fullfile(folder, '**', '*'));
files = {};
excluded = {'.nii', '.nii.gz', '.json', '.txt', '.mat', '.ps', '.pdf', ...
    '.png', '.jpg', '.jpeg', '.zip', '.xml', '.csv', '.tsv'};
for k = 1:numel(listing)
    if listing(k).isdir || startsWith(listing(k).name, '.')
        continue;
    end
    [~, ~, ext] = fileparts(listing(k).name);
    if ~endsWith(lower(listing(k).name), '.nii.gz') && ~any(strcmpi(ext, excluded))
        files{end + 1, 1} = fullfile(listing(k).folder, listing(k).name); %#ok<AGROW>
    end
end
end

function [TR, sliceOrder] = getAcquisitionParameters(sourceDir, firstNifti, nSlices, cfg)
TR = cfg.TR;
sliceOrder = cfg.manualSliceOrder;
jsonSliceOrder = [];
[~, niftiName] = fileparts(firstNifti);
jsonFile = fullfile(fileparts(firstNifti), [niftiName '.json']);
if exist(jsonFile, 'file')
    metadata = jsondecode(fileread(jsonFile));
    if isempty(TR) && isfield(metadata, 'RepetitionTime')
        TR = double(metadata.RepetitionTime);
    end
    if isfield(metadata, 'SliceTiming')
        sliceTimes = double(metadata.SliceTiming(:)');
        if numel(unique(sliceTimes)) == numel(sliceTimes)
            [~, jsonSliceOrder] = sort(sliceTimes);
        end
    end
end
dicomFiles = findDicomCandidates(sourceDir);
if isempty(TR) || isempty(sliceOrder)
    for k = 1:min(numel(dicomFiles), 20)
        try
            info = dicominfo(dicomFiles{k});
            if isempty(TR) && isfield(info, 'RepetitionTime')
                TR = double(info.RepetitionTime) / 1000;
            end
            if ~isempty(TR)
                break;
            end
        catch exception
            fprintf('No se pudo leer metadata DICOM en %s: %s\n', ...
                dicomFiles{k}, exception.message);
        end
    end
    if isempty(sliceOrder)
        sliceOrder = getSliceOrderFromDicom(dicomFiles, nSlices, firstNifti);
    end
    if isempty(sliceOrder)
        sliceOrder = jsonSliceOrder;
    end
end
if isempty(TR) || ~isscalar(TR) || ~isfinite(TR) || TR <= 0
    error('TR no disponible. Defina cfg.TR en segundos tras revisar metadatos DICOM/JSON.');
end
if isempty(sliceOrder)
    error(['Orden de cortes no disponible. Se requiere InstanceNumber en DICOM ' ...
        'o SliceTiming en JSON; si no estan disponibles, defina cfg.manualSliceOrder.']);
end
end

function sliceOrder = getSliceOrderFromDicom(dicomFiles, nSlices, firstNifti)
sliceOrder = [];
if isempty(dicomFiles)
    return;
end
[~, order] = sort(string(dicomFiles));
dicomFiles = dicomFiles(order);
slicePositions = nan(1, nSlices);
instanceNumbers = nan(1, nSlices);
temporalPosition = [];
sliceNormal = [];
nFound = 0;
for k = 1:numel(dicomFiles)
    try
        info = dicominfo(dicomFiles{k});
    catch
        continue;
    end
    if ~isfield(info, 'InstanceNumber')
        continue;
    end
    if isfield(info, 'TemporalPositionIdentifier')
        currentPosition = double(info.TemporalPositionIdentifier);
        if isempty(temporalPosition)
            temporalPosition = currentPosition;
        elseif currentPosition ~= temporalPosition
            continue;
        end
    elseif ~isempty(temporalPosition)
        continue;
    end

    if isfield(info, 'ImagePositionPatient') && isfield(info, 'ImageOrientationPatient')
        orientation = double(info.ImageOrientationPatient(:));
        sliceNormal = cross(orientation(1:3), orientation(4:6));
        position = dot(double(info.ImagePositionPatient(:)), sliceNormal);
    elseif isfield(info, 'SliceLocation')
        position = double(info.SliceLocation);
    else
        continue;
    end
    position = position(1);
    existing = find(abs(slicePositions(1:nFound) - position) < 1e-3, 1);
    if isempty(existing)
        nFound = nFound + 1;
        if nFound > nSlices
            sliceOrder = [];
            return;
        end
        slicePositions(nFound) = position;
        instanceNumbers(nFound) = double(info.InstanceNumber);
    end
    if nFound == nSlices
        break;
    end
end
if nFound == nSlices && numel(unique(instanceNumbers)) == nSlices
    [~, instanceOrder] = sort(instanceNumbers);
    header = spm_vol(firstNifti);
    if isempty(sliceNormal)
        return;
    end
    normal = sliceNormal .* [-1; -1; 1];
    voxelSlices = zeros(1, nSlices);
    for slice = 1:nSlices
        voxelPosition = header.mat * [1; 1; slice; 1];
        voxelSlices(slice) = dot(normal, voxelPosition(1:3));
    end
    orderedPositions = slicePositions(instanceOrder);
    sliceOrder = zeros(1, nSlices);
    for slice = 1:nSlices
        [distance, sliceOrder(slice)] = min(abs(voxelSlices - orderedPositions(slice)));
        if distance > 2
            sliceOrder = [];
            return;
        end
    end
    if numel(unique(sliceOrder)) ~= nSlices
        sliceOrder = [];
    end
end
end

function files = prefixedFilePaths(inputFiles, prefix)
files = cell(size(inputFiles));
for k = 1:numel(inputFiles)
    [folder, name, ext] = fileparts(inputFiles{k});
    files{k} = fullfile(folder, [prefix name ext]);
end
end

function file = findSingleFile(folder, pattern, description)
listing = dir(folder);
keep = false(size(listing));
for k = 1:numel(listing)
    keep(k) = ~listing(k).isdir && ~isempty(regexp(listing(k).name, pattern, 'once'));
end
listing = listing(keep);
if numel(listing) ~= 1
    error('Se esperaba un unico %s en %s; se encontraron %d.', ...
        description, folder, numel(listing));
end
file = fullfile(listing(1).folder, listing(1).name);
end
