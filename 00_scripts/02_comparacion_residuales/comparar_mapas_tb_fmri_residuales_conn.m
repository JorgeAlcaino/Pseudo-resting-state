 function comparar_mapas_tb_fmri_residuales_conn
% Compara la señal BOLD de entrada al GLM con residuales SPM post-GLM.
% Requiere SPM25 en el MATLAB path y el pipeline task-based/CONN ejecutado.

fprintf('Ejecutando: %s\n', mfilename('fullpath'));
workspaceRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
rootDir = fullfile(workspaceRoot, '03_datos_pacientes');
patientDir = uigetdir(rootDir, 'Selecciona la carpeta del paciente');
if isequal(patientDir, 0)
    return;
end

glmDir = fullfile(patientDir, 'SPM25_task_based_AR1', 'GLM_1stLevel_AR1');
spmMat = fullfile(glmDir, 'SPM.mat');
taskMapFile = fullfile(glmDir, 'spmT_0001.nii');
connDenoisedFile = fullfile(patientDir, 'SPM25_task_based_AR1', ...
    'resting', 'CONN_project', 'task_residuals', 'results', ...
    'preprocessing', 'niftiDATA_Subject001_Condition000.nii');

if exist('spm_vol', 'file') ~= 2
    error('No se encuentra SPM en el MATLAB path. Agrega la carpeta de SPM25.');
end
requiredFiles = {spmMat, taskMapFile};
for k = 1:numel(requiredFiles)
    if ~exist(requiredFiles{k}, 'file')
        error('No se encontró el archivo requerido: %s', requiredFiles{k});
    end
end
loaded = load(spmMat, 'SPM');
if ~isfield(loaded, 'SPM') || ~isfield(loaded.SPM, 'xX') || ...
        ~isfield(loaded.SPM.xX, 'erdf') || ~isfield(loaded.SPM, 'xY') || ...
        ~isfield(loaded.SPM.xY, 'P')
    error('SPM.mat no contiene el diseño y las entradas esperadas del GLM.');
end
SPM = loaded.SPM;

scanPaths = cellstr(SPM.xY.P);
for k = 1:numel(scanPaths)
    scanPaths{k} = regexprep(strtrim(scanPaths{k}), ',\d+$', '');
    originalScanPath = scanPaths{k};
    scanPaths{k} = resolverRutaPaciente(scanPaths{k}, patientDir);
    if isempty(scanPaths{k})
        error('No se encuentra un volumen funcional del GLM: %s', originalScanPath);
    end
end
Vbefore = spm_vol(char(scanPaths));

residualSpmFiles = dir(fullfile(glmDir, 'Res_*.nii'));
if isempty(residualSpmFiles)
    error('No se encontraron residuales SPM Res_*.nii en %s.', glmDir);
end
residualTokens = regexp({residualSpmFiles.name}, '^Res_(\d+)\.nii$', ...
    'tokens', 'once');
if any(cellfun(@isempty, residualTokens))
    error('Hay archivos residuales SPM con nombres no reconocidos en %s.', glmDir);
end
residualNumbers = cellfun(@(token) str2double(token{1}), residualTokens);
[residualNumbers, residualOrder] = sort(residualNumbers);
residualSpmFiles = residualSpmFiles(residualOrder);
if ~isequal(residualNumbers(:), (1:numel(residualSpmFiles))')
    error('La numeración de los residuales SPM no es consecutiva en %s.', glmDir);
end
residualSpmPaths = fullfile({residualSpmFiles.folder}, {residualSpmFiles.name});
VspmResidual = spm_vol(char(residualSpmPaths(:)));
nVolumes = numel(Vbefore);
nSpmResidual = numel(VspmResidual);
nDesign = size(SPM.xX.X, 1);
if nVolumes ~= nSpmResidual || nVolumes ~= nDesign
    error(['Conteos del GLM: entradas BOLD=%d, residuales SPM=%d, ' ...
        'filas de diseño=%d. Verifica que SPM.mat y Res_*.nii pertenezcan ' ...
        'al mismo análisis.'], nVolumes, nSpmResidual, nDesign);
end

useConnDenoised = false;
Vconn = [];
if exist(connDenoisedFile, 'file')
    candidateConn = spm_vol(connDenoisedFile);
    if numel(candidateConn) == nVolumes
        Vconn = candidateConn;
        useConnDenoised = true;
    else
        warning('comparar:ConnTimepointsMismatch', ...
            ['El archivo niftiDATA de CONN tiene %d volúmenes y el GLM %d. ' ...
            'No se usará como serie temporal; se usarán los residuales SPM.'], ...
            numel(candidateConn), nVolumes);
    end
else
    warning('comparar:ConnNiftiDataMissing', ...
        ['No se encontró niftiDATA_Subject001_Condition000.nii. ' ...
        'La serie residual y su mapa usarán Res_*.nii de SPM. ' ...
        'No uses niftiNORMS_*.nii: no es una serie temporal.']);
end
nConnVolumes = numel(Vconn);
VmapResidual = VspmResidual;
residualMapSource = fullfile(glmDir, 'Res_*.nii');
nResidualMapVolumes = numel(VmapResidual);

answer = inputdlg( ...
    {'X MNI para señal task/residual (mm):', 'Y MNI para señal task/residual (mm):', ...
    'Z MNI para señal/corte (mm):', 'Umbral p sin corregir para el mapa t:'}, ...
    'Opciones de visualizacion', [1 42], {'-30', '-2', '46', '0.001'});
if isempty(answer)
    return;
end
coordinate = str2double(answer(1:3));
mni = coordinate(:);
zMNI = mni(3);
pUncorrected = str2double(answer{4});
if any(~isfinite(mni)) || ~isfinite(pUncorrected) || ...
        pUncorrected <= 0 || pUncorrected >= 1
    error('Ingresa coordenadas MNI válidas y un p entre 0 y 1.');
end
if exist('spm_invTcdf', 'file') ~= 2
    error('No se encontró spm_invTcdf. Verifica que SPM25 esté agregado al path.');
end
tThreshold = spm_invTcdf(1 - pUncorrected, SPM.xX.erdf);

Vtask = spm_vol(taskMapFile);
if numel(Vtask) ~= 1
    error('El mapa t de SPM debe ser un volumen 3D.');
end
sliceVoxel = round(Vtask.mat \ [0; 0; zMNI; 1]);
sliceIndex = sliceVoxel(3);
if sliceIndex < 1 || sliceIndex > Vtask.dim(3)
    error('El corte Z MNI %.1f queda fuera del volumen.', zMNI);
end

taskT = spm_read_vols(Vtask);
if any(~isfinite(taskT(:)))
    error('El mapa spmT contiene valores no finitos.');
end

voxelSize = VmapResidual(1).dim(1:3);
sumAbsoluteResidual = zeros(voxelSize);
if nResidualMapVolumes < 1
    error('Se requiere al menos un residual para calcular el mapa.');
end
for k = 1:nResidualMapVolumes
    if any(VmapResidual(k).dim(1:3) ~= voxelSize) || ...
            norm(VmapResidual(k).mat - VmapResidual(1).mat, 'fro') > 1e-4
        error('La geometría cambia entre volúmenes residuales.');
    end
    image = spm_read_vols(VmapResidual(k));
    if any(~isfinite(image(:)))
        error('El volumen residual %d contiene valores no finitos.', k);
    end
    sumAbsoluteResidual = sumAbsoluteResidual + abs(image);
end
residualMeanAbs = sumAbsoluteResidual / nResidualMapVolumes;

taskSlice = squeeze(taskT(:, :, sliceIndex))';
taskSlice(taskSlice < tThreshold) = NaN;
residualMeanAbsTask = resampleVolumeToReference( ...
    residualMeanAbs, VmapResidual(1).mat, Vtask);
residualSlice = squeeze(residualMeanAbsTask(:, :, sliceIndex))';
residualSlice(residualSlice <= 0) = NaN;
if ~any(isfinite(residualSlice(:)))
    error(['No hay solapamiento espacial entre spmT y los residuales. ' ...
        'Confirma que ambos archivos estén normalizados al mismo espacio MNI.']);
end
overlapPercent = 100 * nnz(isfinite(residualSlice)) / numel(residualSlice);
taskSlice(~isfinite(residualSlice)) = NaN;
maxTaskT = max(taskT(:));
maxResidualMeanAbs = max(residualMeanAbs(:));

if ~isfield(SPM.xY, 'RT') || ~isscalar(SPM.xY.RT) || SPM.xY.RT <= 0
    error('No se pudo leer un TR válido desde SPM.mat.');
end
if ~isfield(SPM, 'Sess') || isempty(SPM.Sess) || ...
        ~isfield(SPM.Sess, 'U') || isempty(SPM.Sess(1).U)
    error('No se encontró la condición de tarea en SPM.Sess.U.');
end
taskColumns = find(contains(SPM.xX.name, 'Tarea_motor_mano', ...
    'IgnoreCase', true));
if isempty(taskColumns)
    error('No se encontraron regresores Tarea_motor_mano en el diseño SPM.');
end
taskUnit = SPM.Sess(1).U(1);
onsets = taskUnit.ons(:);
durations = taskUnit.dur(:);
if isscalar(durations)
    durations = repmat(durations, size(onsets));
end
if isempty(onsets) || numel(onsets) ~= numel(durations) || ...
        any(~isfinite(onsets)) || any(~isfinite(durations)) || any(durations <= 0)
    error('Los onsets y duraciones de la tarea en SPM no son válidos.');
end

inputVoxel = Vbefore(1).mat \ [mni; 1];
spmResidualVoxel = VspmResidual(1).mat \ [mni; 1];
if any(inputVoxel(1:3) < 1) || ...
        any(inputVoxel(1:3)' > Vbefore(1).dim(1:3)) || ...
        any(spmResidualVoxel(1:3) < 1) || ...
        any(spmResidualVoxel(1:3)' > VspmResidual(1).dim(1:3))
    error('La coordenada MNI seleccionada queda fuera de los datos del GLM.');
end
connMatchesTimepoints = useConnDenoised;
if connMatchesTimepoints
    connVoxel = Vconn(1).mat \ [mni; 1];
    if any(connVoxel(1:3) < 1) || any(connVoxel(1:3)' > Vconn(1).dim(1:3))
        error('La coordenada MNI seleccionada queda fuera de la serie CONN.');
    end
end

inputSignal = zeros(nVolumes, 1);
spmResidualSignal = zeros(nVolumes, 1);
meanFunctional = zeros(Vbefore(1).dim(1:3));
if connMatchesTimepoints
    connResidualSignal = zeros(nVolumes, 1);
end
for k = 1:nVolumes
    if any(Vbefore(k).dim(1:3) ~= Vbefore(1).dim(1:3)) || ...
            norm(Vbefore(k).mat - Vbefore(1).mat, 'fro') > 1e-4
        error('La geometría cambia entre los volúmenes de entrada del GLM.');
    end
    if any(VspmResidual(k).dim(1:3) ~= VspmResidual(1).dim(1:3)) || ...
            norm(VspmResidual(k).mat - Vbefore(k).mat, 'fro') > 1e-4
        error('Los residuales SPM no comparten la geometría de entrada del GLM.');
    end
    inputImage = spm_read_vols(Vbefore(k));
    if any(~isfinite(inputImage(:)))
        error('El volumen de entrada del GLM %d contiene valores no finitos.', k);
    end
    meanFunctional = meanFunctional + (inputImage - meanFunctional) / k;
    inputSignal(k) = spm_sample_vol(Vbefore(k), ...
        inputVoxel(1), inputVoxel(2), inputVoxel(3), 1);
    spmResidualSignal(k) = spm_sample_vol(VspmResidual(k), ...
        spmResidualVoxel(1), spmResidualVoxel(2), spmResidualVoxel(3), 1);
    if connMatchesTimepoints
        connResidualSignal(k) = spm_sample_vol(Vconn(k), ...
            connVoxel(1), connVoxel(2), connVoxel(3), 1);
    end
end
if any(~isfinite(inputSignal)) || any(~isfinite(spmResidualSignal))
    error('La señal BOLD de entrada o los residuales SPM contienen valores no finitos.');
end
if connMatchesTimepoints && any(~isfinite(connResidualSignal))
    error('La señal residual CONN contiene valores no finitos en la coordenada elegida.');
end
inputBaseline = mean(inputSignal);
if abs(inputBaseline) < eps
    error('La señal BOLD promedio es cero en la coordenada seleccionada.');
end
connSignalForPlot = [];
if connMatchesTimepoints
    connSignalForPlot = connResidualSignal;
end
[inputNormalized, spmResidualNormalized, connNormalized, signalYLabel] = ...
    normalizeSignalSet(inputSignal, spmResidualSignal, ...
    connSignalForPlot, inputBaseline, 1, false);
meanFunctionalTask = resampleVolumeToReference( ...
    meanFunctional, Vbefore(1).mat, Vtask);
TR = SPM.xY.RT;
time = (0:nVolumes-1)' * TR;
blockRegressor = false(nVolumes, 1);
for k = 1:numel(onsets)
    blockRegressor = blockRegressor | ...
        (time >= onsets(k) & time < onsets(k) + durations(k));
end
hrfRegressor = SPM.xX.X(:, taskColumns(1));
hrfRange = max(hrfRegressor) - min(hrfRegressor);
if hrfRange > 0
    hrfRegressor = (hrfRegressor - min(hrfRegressor)) / hrfRange;
else
    hrfRegressor = zeros(size(hrfRegressor));
end

[~, patientName] = fileparts(patientDir);
figure('Name', sprintf('Activacion y residuales - %s', patientName), ...
    'Color', 'w', 'Position', [100 100 1200 570]);

axTask = subplot(1, 2, 1);
set(axTask, 'Color', [0.08 0.08 0.08]);
hTask = imagesc(axTask, taskSlice);
set(hTask, 'AlphaData', double(isfinite(taskSlice)));
axis(axTask, 'image');
axis(axTask, 'xy');
xlabel(axTask, 'Voxel X');
ylabel(axTask, 'Voxel Y');
title(axTask, sprintf('Activación de tarea | SPM t | p < %.3g sin corregir', ...
    pUncorrected));
colormap(axTask, hot(256));
if maxTaskT > tThreshold
    clim(axTask, [tThreshold maxTaskT]);
else
    clim(axTask, [tThreshold tThreshold + 1]);
    text(axTask, mean(xlim(axTask)), mean(ylim(axTask)), ...
        'Ningún voxel supera el umbral', 'Color', 'w', ...
        'HorizontalAlignment', 'center');
end
colorbar(axTask);

axResidual = subplot(1, 2, 2);
set(axResidual, 'Color', [0.08 0.08 0.08]);
hResidual = imagesc(axResidual, residualSlice);
set(hResidual, 'AlphaData', double(isfinite(residualSlice)));
axis(axResidual, 'image');
axis(axResidual, 'xy');
xlabel(axResidual, 'Voxel X');
ylabel(axResidual, 'Voxel Y');
title(axResidual, 'Residuales SPM post-GLM | media temporal de |residuo|');
colormap(axResidual, parula(256));
if maxResidualMeanAbs > 0
    clim(axResidual, [0 maxResidualMeanAbs]);
else
    clim(axResidual, [0 1]);
end
colorbar(axResidual);

sgtitle(sprintf('%s | corte axial Z MNI = %.1f mm | %d volúmenes residuales', ...
    patientName, zMNI, nResidualMapVolumes));

signalFigure = figure( ...
    'Name', sprintf('BOLD de entrada y residuales post-GLM - %s', patientName), ...
    'Color', 'w', 'Position', [120 80 1150 760]);
axSignal = subplot(2, 1, 1, 'Parent', signalFigure);
signalValues = [inputNormalized; spmResidualNormalized];
if connMatchesTimepoints
    signalValues = [signalValues; connNormalized];
end
signalLimits = signalAxisLimits(signalValues, 1);
hold(axSignal, 'on');
taskPatches = gobjects(numel(onsets), 1);
for k = 1:numel(onsets)
    blockStart = max(0, onsets(k));
    blockEnd = min(nVolumes * TR, onsets(k) + durations(k));
    if blockEnd > blockStart
        taskPatches(k) = patch(axSignal, ...
            [blockStart blockEnd blockEnd blockStart], ...
            [signalLimits(1) signalLimits(1) signalLimits(2) signalLimits(2)], ...
            [1.00 0.84 0.42], 'FaceAlpha', 0.22, 'EdgeColor', 'none');
    end
end
zeroLine = yline(axSignal, 0, 'k:', 'HandleVisibility', 'off');
hInput = plot(axSignal, time, inputNormalized, ...
    'Color', [0 0.45 0.74], 'LineWidth', 1.2);
hSpmResidual = plot(axSignal, time, spmResidualNormalized, ...
    'Color', [0.85 0.33 0.10], 'LineWidth', 1.2);
hBlockLegend = plot(axSignal, nan, nan, ...
    'Color', [1.00 0.84 0.42], 'LineWidth', 8);
legendHandles = [hInput hSpmResidual hBlockLegend];
legendLabels = {'BOLD de entrada', 'Residuo SPM post-GLM', 'Bloques de tarea'};
if connMatchesTimepoints
    hConnResidual = plot(axSignal, time, connNormalized, ...
        'Color', [0.49 0.18 0.56], 'LineWidth', 1.1);
    legendHandles = [hInput hSpmResidual hConnResidual hBlockLegend];
    legendLabels = {'BOLD de entrada', 'Residuo SPM post-GLM', ...
        'Residuo CONN denoised', 'Bloques de tarea'};
end
grid(axSignal, 'on');
xlim(axSignal, [0 nVolumes * TR]);
ylim(axSignal, signalLimits);
xlabel(axSignal, 'Tiempo (s)');
ylabel(axSignal, signalYLabel);
title(axSignal, sprintf('BOLD de entrada y residuales post-GLM | voxel MNI [%.1f, %.1f, %.1f] mm', ...
    mni));
legend(axSignal, legendHandles, legendLabels, 'Location', 'best');
uicontrol(signalFigure, 'Style', 'text', 'String', 'Método:', ...
    'Units', 'normalized', 'Position', [0.43 0.94 0.07 0.035], ...
    'BackgroundColor', 'w', 'HorizontalAlignment', 'right');
normalizationMenu = uicontrol(signalFigure, 'Style', 'popupmenu', ...
    'String', {'Porcentaje del BOLD medio', 'Z-score', ...
    'Z-score robusto', 'Valores originales'}, ...
    'Value', 1, 'Units', 'normalized', ...
    'Position', [0.51 0.94 0.24 0.04], ...
    'Callback', @changeMainNormalization);
normalize01Checkbox = uicontrol(signalFigure, 'Style', 'checkbox', ...
    'String', '0-1 por serie', 'Value', 0, 'Units', 'normalized', ...
    'Position', [0.77 0.94 0.20 0.04], ...
    'BackgroundColor', 'w', 'Callback', @changeMainNormalization);
normalizationState = struct( ...
    'inputSignal', inputSignal, 'spmResidualSignal', spmResidualSignal, ...
    'connSignal', connSignalForPlot, 'inputBaseline', inputBaseline, ...
    'normalizationMenu', normalizationMenu, ...
    'normalize01Checkbox', normalize01Checkbox, ...
    'inputLine', hInput, 'spmResidualLine', hSpmResidual, ...
    'connResidualLine', [], 'taskPatches', taskPatches, ...
    'signalAxes', axSignal, 'zeroLine', zeroLine);
if connMatchesTimepoints
    normalizationState.connResidualLine = hConnResidual;
end
guidata(signalFigure, normalizationState);

axTask = subplot(2, 1, 2, 'Parent', signalFigure);
stairs(axTask, time, double(blockRegressor), ...
    'Color', [0.2 0.2 0.2], 'LineWidth', 1.4);
hold(axTask, 'on');
plot(axTask, time, hrfRegressor, '--', ...
    'Color', [0.49 0.18 0.56], 'LineWidth', 1.4);
grid(axTask, 'on');
xlim(axTask, [0 nVolumes * TR]);
ylim(axTask, [-0.05 1.05]);
xlabel(axTask, 'Tiempo (s)');
ylabel(axTask, 'Regresor reescalado (0-1)');
title(axTask, 'Bloques programados y respuesta HRF del diseño SPM');
legend(axTask, {'Bloques de estímulo', 'Regresor task con HRF'}, ...
    'Location', 'best');

fprintf(['Mapa task-based: %s\nMapa de media absoluta residual: %s\n' ...
    'Cobertura residual sobre el corte task-based: %.1f %%\n' ...
    'Conteos temporales: volúmenes del GLM=%d, SPM residuales=%d, ' ...
    'CONN niftiDATA=%d, diseño=%d.\n' ...
    'BOLD de entrada: volúmenes SPM; residuo post-GLM: Res_*.nii.\n'], ...
    taskMapFile, residualMapSource, overlapPercent, nVolumes, ...
    nSpmResidual, nConnVolumes, nDesign);

initialVoxel = round(Vtask.mat \ [mni; 1]);
initialVoxel = max([1; 1; 1], min(Vtask.dim(1:3)', initialVoxel(1:3)));
explorerData = struct( ...
    'patientName', patientName, 'Vtask', Vtask, ...
    'Vbefore', Vbefore, 'VspmResidual', VspmResidual, ...
    'Vconn', Vconn, 'useConnDenoised', useConnDenoised, ...
    'taskT', taskT, 'residualMeanAbs', residualMeanAbsTask, ...
    'background', meanFunctionalTask, 'tThreshold', tThreshold, ...
    'time', time, 'onsets', onsets, 'durations', durations, ...
    'initialVoxel', initialVoxel);
launchVoxelExplorer(explorerData);
end

function target = resampleVolumeToReference(source, sourceMat, reference)
sourceSize = size(source);
sourceSize(end+1:3) = 1;
targetSize = reference.dim(1:3);
if all(sourceSize(1:3) == targetSize) && ...
        norm(sourceMat - reference.mat, 'fro') < 1e-4
    target = source;
    return;
end

[gridI, gridJ, gridK] = ndgrid(1:targetSize(1), ...
    1:targetSize(2), 1:targetSize(3));
targetVoxels = [gridI(:)'; gridJ(:)'; gridK(:)'; ones(1, numel(gridI))];
sourceVoxels = sourceMat \ (reference.mat * targetVoxels);
target = reshape(interpn(source, ...
    reshape(sourceVoxels(1, :), targetSize), ...
    reshape(sourceVoxels(2, :), targetSize), ...
    reshape(sourceVoxels(3, :), targetSize), 'linear', NaN), targetSize);
end

function launchVoxelExplorer(data)
dims = data.Vtask.dim(1:3);
voxel = data.initialVoxel(:);
fig = figure('Name', sprintf('Explorador cerebral BOLD - %s', ...
    data.patientName), 'NumberTitle', 'off', 'Color', 'w', ...
    'Position', [60 50 1450 900]);

uicontrol(fig, 'Style', 'text', 'String', 'Mapa:', ...
    'Units', 'normalized', 'Position', [0.025 0.955 0.055 0.03], ...
    'BackgroundColor', 'w', 'HorizontalAlignment', 'left');
state.mapMenu = uicontrol(fig, 'Style', 'popupmenu', ...
    'String', {'Activación task (t)', 'Media temporal de |residuo SPM|'}, ...
    'Value', 1, 'Units', 'normalized', ...
    'Position', [0.08 0.955 0.22 0.032], ...
    'Callback', @changeExplorerMap);
state.coordinateText = uicontrol(fig, 'Style', 'text', 'String', '', ...
    'Units', 'normalized', 'Position', [0.33 0.955 0.62 0.03], ...
    'BackgroundColor', 'w', 'HorizontalAlignment', 'left', ...
    'FontWeight', 'bold');
uicontrol(fig, 'Style', 'text', 'String', 'Normalización:', ...
    'Units', 'normalized', 'Position', [0.025 0.91 0.09 0.03], ...
    'BackgroundColor', 'w', 'HorizontalAlignment', 'left');
state.normalizationMenu = uicontrol(fig, 'Style', 'popupmenu', ...
    'String', {'Porcentaje del BOLD medio', 'Z-score', ...
    'Z-score robusto', 'Valores originales'}, ...
    'Value', 1, 'Units', 'normalized', ...
    'Position', [0.12 0.91 0.25 0.035], ...
    'Callback', @changeExplorerNormalization);
state.normalize01Checkbox = uicontrol(fig, 'Style', 'checkbox', ...
    'String', '0-1 por serie', 'Value', 0, 'Units', 'normalized', ...
    'Position', [0.40 0.91 0.18 0.035], ...
    'BackgroundColor', 'w', 'Callback', @changeExplorerNormalization);

state.figure = fig;
state.data = data;
state.voxel = voxel;
state.axial = axes('Parent', fig, 'Units', 'normalized', ...
    'Position', [0.035 0.535 0.29 0.385]);
state.coronal = axes('Parent', fig, 'Units', 'normalized', ...
    'Position', [0.355 0.535 0.29 0.385]);
state.sagittal = axes('Parent', fig, 'Units', 'normalized', ...
    'Position', [0.675 0.535 0.29 0.385]);

state.baseAxial = image(state.axial, zeros(dims(2), dims(1), 3));
hold(state.axial, 'on');
state.overlayAxial = imagesc(state.axial, nan(dims(2), dims(1)));
state.baseCoronal = image(state.coronal, zeros(dims(3), dims(1), 3));
hold(state.coronal, 'on');
state.overlayCoronal = imagesc(state.coronal, nan(dims(3), dims(1)));
state.baseSagittal = image(state.sagittal, zeros(dims(3), dims(2), 3));
hold(state.sagittal, 'on');
state.overlaySagittal = imagesc(state.sagittal, nan(dims(3), dims(2)));

state.crossAxialX = plot(state.axial, [voxel(1) voxel(1)], ...
    [0.5 dims(2)+0.5], 'g-', 'LineWidth', 1);
state.crossAxialY = plot(state.axial, [0.5 dims(1)+0.5], ...
    [voxel(2) voxel(2)], 'g-', 'LineWidth', 1);
state.crossCoronalX = plot(state.coronal, [voxel(1) voxel(1)], ...
    [0.5 dims(3)+0.5], 'g-', 'LineWidth', 1);
state.crossCoronalZ = plot(state.coronal, [0.5 dims(1)+0.5], ...
    [voxel(3) voxel(3)], 'g-', 'LineWidth', 1);
state.crossSagittalY = plot(state.sagittal, [voxel(2) voxel(2)], ...
    [0.5 dims(3)+0.5], 'g-', 'LineWidth', 1);
state.crossSagittalZ = plot(state.sagittal, [0.5 dims(2)+0.5], ...
    [voxel(3) voxel(3)], 'g-', 'LineWidth', 1);

set(state.axial, 'YDir', 'normal', 'ButtonDownFcn', ...
    @(source, event) pickExplorerVoxel(source, event, 'axial'));
set(state.coronal, 'YDir', 'normal', 'ButtonDownFcn', ...
    @(source, event) pickExplorerVoxel(source, event, 'coronal'));
set(state.sagittal, 'YDir', 'normal', 'ButtonDownFcn', ...
    @(source, event) pickExplorerVoxel(source, event, 'sagittal'));
set(state.baseAxial, 'HitTest', 'off');
set(state.overlayAxial, 'HitTest', 'off');
set(state.crossAxialX, 'HitTest', 'off');
set(state.crossAxialY, 'HitTest', 'off');
set(state.baseCoronal, 'HitTest', 'off');
set(state.overlayCoronal, 'HitTest', 'off');
set(state.crossCoronalX, 'HitTest', 'off');
set(state.crossCoronalZ, 'HitTest', 'off');
set(state.baseSagittal, 'HitTest', 'off');
set(state.overlaySagittal, 'HitTest', 'off');
set(state.crossSagittalY, 'HitTest', 'off');
set(state.crossSagittalZ, 'HitTest', 'off');
axis(state.axial, 'image');
axis(state.coronal, 'image');
axis(state.sagittal, 'image');
xlabel(state.axial, 'Voxel X'); ylabel(state.axial, 'Voxel Y');
xlabel(state.coronal, 'Voxel X'); ylabel(state.coronal, 'Voxel Z');
xlabel(state.sagittal, 'Voxel Y'); ylabel(state.sagittal, 'Voxel Z');
title(state.axial, 'Axial | clic para elegir X,Y');
title(state.coronal, 'Coronal | clic para elegir X,Z');
title(state.sagittal, 'Sagital | clic para elegir Y,Z');
state.colorbar = colorbar(state.axial);

sliderLabels = {'X', 'Y', 'Z'};
state.sliders = cell(1, 3);
for dimension = 1:3
    left = 0.04 + (dimension - 1) * 0.32;
    uicontrol(fig, 'Style', 'text', 'String', sliderLabels{dimension}, ...
        'Units', 'normalized', 'Position', [left 0.465 0.035 0.025], ...
        'BackgroundColor', 'w');
    state.sliders{dimension} = uicontrol(fig, 'Style', 'slider', ...
        'Min', 1, 'Max', dims(dimension), 'Value', voxel(dimension), ...
        'SliderStep', [1/(dims(dimension)-1) min(10,dims(dimension)-1)/(dims(dimension)-1)], ...
        'Units', 'normalized', ...
        'Position', [left+0.04 0.465 0.25 0.025], ...
        'UserData', dimension, 'Callback', @moveExplorerSlider);
end

state.signalAxes = axes('Parent', fig, 'Units', 'normalized', ...
    'Position', [0.08 0.095 0.85 0.30]);
hold(state.signalAxes, 'on');
state.taskPatches = gobjects(numel(data.onsets), 1);
for k = 1:numel(data.onsets)
    blockStart = max(0, data.onsets(k));
    blockEnd = min(numel(data.time) * median(diff(data.time)), ...
        data.onsets(k) + data.durations(k));
    if blockEnd > blockStart
        state.taskPatches(k) = patch(state.signalAxes, ...
            [blockStart blockEnd blockEnd blockStart], [0 0 0 0], ...
            [1.00 0.84 0.42], 'FaceAlpha', 0.22, 'EdgeColor', 'none', ...
            'HitTest', 'off');
    end
end
state.zeroLine = yline(state.signalAxes, 0, 'k:', 'HandleVisibility', 'off');
state.lineInput = plot(state.signalAxes, data.time, nan(size(data.time)), ...
    'Color', [0 0.45 0.74], 'LineWidth', 1.2);
state.lineSpmResidual = plot(state.signalAxes, data.time, nan(size(data.time)), ...
    'Color', [0.85 0.33 0.10], 'LineWidth', 1.2);
if data.useConnDenoised
    state.lineConnResidual = plot(state.signalAxes, data.time, nan(size(data.time)), ...
        'Color', [0.49 0.18 0.56], 'LineWidth', 1.1);
    state.lineTaskLegend = plot(state.signalAxes, nan, nan, ...
        'Color', [1.00 0.84 0.42], 'LineWidth', 8);
    legend(state.signalAxes, ...
        [state.lineInput state.lineSpmResidual ...
        state.lineConnResidual state.lineTaskLegend], ...
        {'BOLD de entrada', 'Residuo SPM post-GLM', ...
        'Residuo CONN denoised', 'Bloques de tarea'}, ...
        'Location', 'best');
else
    state.lineConnResidual = [];
    state.lineTaskLegend = plot(state.signalAxes, nan, nan, ...
        'Color', [1.00 0.84 0.42], 'LineWidth', 8);
    legend(state.signalAxes, ...
        [state.lineInput state.lineSpmResidual state.lineTaskLegend], ...
        {'BOLD de entrada', 'Residuo SPM post-GLM', 'Bloques de tarea'}, ...
        'Location', 'best');
end
grid(state.signalAxes, 'on');
xlim(state.signalAxes, [0 numel(data.time) * median(diff(data.time))]);
xlabel(state.signalAxes, 'Tiempo (s)');
ylabel(state.signalAxes, 'Variación centrada (% del BOLD medio de entrada)');
title(state.signalAxes, ...
    'BOLD de entrada y residuales post-GLM en el voxel seleccionado');

guidata(fig, state);
refreshVoxelExplorer(fig);
end

function pickExplorerVoxel(ax, ~, plane)
fig = ancestor(ax, 'figure');
state = guidata(fig);
point = get(ax, 'CurrentPoint');
switch plane
    case 'axial'
        state.voxel(1:2) = round(point(1, 1:2));
    case 'coronal'
        state.voxel([1 3]) = round(point(1, 1:2));
    case 'sagittal'
        state.voxel(2:3) = round(point(1, 1:2));
end
state.voxel = max([1; 1; 1], min(state.data.Vtask.dim(1:3)', state.voxel));
guidata(fig, state);
refreshVoxelExplorer(fig);
end

function moveExplorerSlider(source, ~)
fig = ancestor(source, 'figure');
state = guidata(fig);
dimension = get(source, 'UserData');
state.voxel(dimension) = round(get(source, 'Value'));
guidata(fig, state);
refreshVoxelExplorer(fig);
end

function changeExplorerNormalization(source, ~)
fig = ancestor(source, 'figure');
refreshVoxelExplorer(fig);
end

function changeExplorerMap(source, ~)
fig = ancestor(source, 'figure');
refreshVoxelExplorer(fig);
end

function changeMainNormalization(source, ~)
fig = ancestor(source, 'figure');
state = guidata(fig);
mode = get(state.normalizationMenu, 'Value');
normalizeToUnitInterval = get(state.normalize01Checkbox, 'Value') ~= 0;
[inputValues, residualValues, connValues, yLabel] = normalizeSignalSet( ...
    state.inputSignal, state.spmResidualSignal, state.connSignal, ...
    state.inputBaseline, mode, normalizeToUnitInterval);
set(state.inputLine, 'YData', inputValues);
set(state.spmResidualLine, 'YData', residualValues);
allSignals = [inputValues; residualValues];
if ~isempty(connValues)
    set(state.connResidualLine, 'YData', connValues);
    allSignals = [allSignals; connValues];
end
axisMode = mode;
if normalizeToUnitInterval
    axisMode = 5;
end
limits = signalAxisLimits(allSignals, axisMode);
ylim(state.signalAxes, limits);
ylabel(state.signalAxes, yLabel);
if mode == 4 || normalizeToUnitInterval
    set(state.zeroLine, 'Visible', 'off');
else
    set(state.zeroLine, 'Visible', 'on');
end
for k = 1:numel(state.taskPatches)
    if isgraphics(state.taskPatches(k))
        set(state.taskPatches(k), 'YData', ...
            [limits(1) limits(1) limits(2) limits(2)]);
    end
end
end

function refreshVoxelExplorer(fig)
state = guidata(fig);
data = state.data;
voxel = state.voxel;
mode = get(state.mapMenu, 'Value');
if mode == 1
    mapVolume = data.taskT;
    mapName = 'SPM t';
    mapMax = max(data.taskT(:));
    mapAlpha = @(slice) 0.72 * double(isfinite(slice) & slice >= data.tThreshold);
    mapColors = hot(256);
    mapLimits = [data.tThreshold max(mapMax, data.tThreshold + 1)];
    colorbarLabel = 'SPM t';
else
    mapVolume = data.residualMeanAbs;
    mapName = 'Media |residuo|';
    finiteValues = mapVolume(isfinite(mapVolume));
    mapMax = max(finiteValues);
    mapAlpha = @(slice) 0.72 * double(isfinite(slice) & slice > 0);
    mapColors = parula(256);
    mapLimits = [0 max(mapMax, eps)];
    colorbarLabel = 'Media temporal de |residuo|';
end

baseAxial = squeeze(data.background(:, :, voxel(3)))';
baseCoronal = squeeze(data.background(:, voxel(2), :))';
baseSagittal = squeeze(data.background(voxel(1), :, :))';
mapAxial = squeeze(mapVolume(:, :, voxel(3)))';
mapCoronal = squeeze(mapVolume(:, voxel(2), :))';
mapSagittal = squeeze(mapVolume(voxel(1), :, :))';

set(state.baseAxial, 'CData', grayRgb(baseAxial));
set(state.baseCoronal, 'CData', grayRgb(baseCoronal));
set(state.baseSagittal, 'CData', grayRgb(baseSagittal));
set(state.overlayAxial, 'CData', mapAxial, 'AlphaData', mapAlpha(mapAxial));
set(state.overlayCoronal, 'CData', mapCoronal, 'AlphaData', mapAlpha(mapCoronal));
set(state.overlaySagittal, 'CData', mapSagittal, 'AlphaData', mapAlpha(mapSagittal));

axesList = [state.axial state.coronal state.sagittal];
for k = 1:numel(axesList)
    colormap(axesList(k), mapColors);
    clim(axesList(k), mapLimits);
end
ylabel(state.colorbar, colorbarLabel);
set(state.crossAxialX, 'XData', [voxel(1) voxel(1)]);
set(state.crossAxialY, 'YData', [voxel(2) voxel(2)]);
set(state.crossCoronalX, 'XData', [voxel(1) voxel(1)]);
set(state.crossCoronalZ, 'YData', [voxel(3) voxel(3)]);
set(state.crossSagittalY, 'XData', [voxel(2) voxel(2)]);
set(state.crossSagittalZ, 'YData', [voxel(3) voxel(3)]);
for dimension = 1:3
    set(state.sliders{dimension}, 'Value', voxel(dimension));
end

world = data.Vtask.mat * [voxel; 1];
set(state.coordinateText, 'String', sprintf( ...
    'MNI [%.1f, %.1f, %.1f] mm | voxel [%d, %d, %d] | capa: %s', ...
    world(1), world(2), world(3), voxel(1), voxel(2), voxel(3), mapName));

inputVoxel = data.Vbefore(1).mat \ world;
residualVoxel = data.VspmResidual(1).mat \ world;
inputSignal = zeros(numel(data.time), 1);
residualSignal = zeros(numel(data.time), 1);
if data.useConnDenoised
    connVoxel = data.Vconn(1).mat \ world;
    connSignal = zeros(numel(data.time), 1);
end
for k = 1:numel(data.time)
    inputSignal(k) = spm_sample_vol(data.Vbefore(k), ...
        inputVoxel(1), inputVoxel(2), inputVoxel(3), 1);
    residualSignal(k) = spm_sample_vol(data.VspmResidual(k), ...
        residualVoxel(1), residualVoxel(2), residualVoxel(3), 1);
    if data.useConnDenoised
        connSignal(k) = spm_sample_vol(data.Vconn(k), ...
            connVoxel(1), connVoxel(2), connVoxel(3), 1);
    end
end
if any(~isfinite(inputSignal)) || any(~isfinite(residualSignal))
    set(state.coordinateText, 'String', ...
       'No se pudieron calcular la señal de entrada o los residuales SPM.');
    return;
end
inputBaseline = mean(inputSignal);
if abs(inputBaseline) < eps
   set(state.coordinateText, 'String', ...
       'El BOLD promedio es cero para este voxel.');
   return;
end
if data.useConnDenoised && any(~isfinite(connSignal))
   set(state.coordinateText, 'String', ...
       'La señal CONN no es finita para este voxel.');
   return;
end
connSignalForPlot = [];
if data.useConnDenoised
   connSignalForPlot = connSignal;
end
[inputValues, residualValues, connValues, yLabel] = normalizeSignalSet( ...
   inputSignal, residualSignal, connSignalForPlot, inputBaseline, ...
   get(state.normalizationMenu, 'Value'), ...
   get(state.normalize01Checkbox, 'Value') ~= 0);
normalizationMode = get(state.normalizationMenu, 'Value');
normalizeToUnitInterval = get(state.normalize01Checkbox, 'Value') ~= 0;
allSignals = [inputValues; residualValues];
set(state.lineInput, 'YData', inputValues);
set(state.lineSpmResidual, 'YData', residualValues);
if data.useConnDenoised
   set(state.lineConnResidual, 'YData', connValues);
   allSignals = [allSignals; connValues];
end
axisMode = normalizationMode;
if normalizeToUnitInterval
    axisMode = 5;
end
limits = signalAxisLimits(allSignals, axisMode);
ylim(state.signalAxes, limits);
ylabel(state.signalAxes, yLabel);
if normalizationMode == 4 || normalizeToUnitInterval
    set(state.zeroLine, 'Visible', 'off');
else
    set(state.zeroLine, 'Visible', 'on');
end
for k = 1:numel(state.taskPatches)
    if isgraphics(state.taskPatches(k))
        set(state.taskPatches(k), 'YData', ...
            [limits(1) limits(1) limits(2) limits(2)]);
    end
end
drawnow limitrate;
end

function [inputValues, residualValues, connValues, yLabel] = ...
        normalizeSignalSet(inputSignal, residualSignal, connSignal, ...
        inputBaseline, mode, normalizeToUnitInterval)
if normalizeToUnitInterval
    inputValues = scaleSignalToUnitInterval(inputSignal, 'BOLD de entrada');
    residualValues = scaleSignalToUnitInterval(residualSignal, 'residuo SPM');
    if isempty(connSignal)
        connValues = [];
    else
        connValues = scaleSignalToUnitInterval(connSignal, 'residuo CONN');
    end
    yLabel = 'Escala min-max independiente (0-1)';
    return;
end

switch mode
    case 1
        inputValues = 100 * (inputSignal - mean(inputSignal)) / inputBaseline;
        residualValues = 100 * ...
            (residualSignal - mean(residualSignal)) / inputBaseline;
        if isempty(connSignal)
            connValues = [];
        else
            connValues = 100 * ...
                (connSignal - mean(connSignal)) / inputBaseline;
        end
        yLabel = 'Variación centrada (% del BOLD medio de entrada)';
    case 2
        inputValues = standardizeSignal(inputSignal, false, 'BOLD de entrada');
        residualValues = standardizeSignal( ...
            residualSignal, false, 'residuo SPM');
        if isempty(connSignal)
            connValues = [];
        else
            connValues = standardizeSignal(connSignal, false, 'residuo CONN');
        end
        yLabel = 'Z-score por serie';
    case 3
        inputValues = standardizeSignal(inputSignal, true, 'BOLD de entrada');
        residualValues = standardizeSignal( ...
            residualSignal, true, 'residuo SPM');
        if isempty(connSignal)
            connValues = [];
        else
            connValues = standardizeSignal(connSignal, true, 'residuo CONN');
        end
        yLabel = 'Z-score robusto por serie (MAD)';
    case 4
        inputValues = inputSignal;
        residualValues = residualSignal;
        connValues = connSignal;
        yLabel = 'Intensidad original (unidades de imagen)';
    otherwise
        error('Método de normalización no reconocido: %d.', mode);
end
end

function normalized = scaleSignalToUnitInterval(values, signalName)
low = min(values);
high = max(values);
range = high - low;
if ~isfinite(range) || range <= 0
    error('No se puede escalar %s a 0-1: su rango es cero o no finito.', ...
        signalName);
end
normalized = (values - low) / range;
end

function normalized = standardizeSignal(values, useRobustScale, signalName)
if useRobustScale
    center = median(values);
    scale = 1.4826 * median(abs(values - center));
else
    center = mean(values);
    scale = std(values, 0);
end
if ~isfinite(scale) || scale <= 0
    error('No se puede normalizar %s: la escala calculada es cero o no finita.', ...
        signalName);
end
normalized = (values - center) / scale;
end

function limits = signalAxisLimits(values, mode)
if mode == 5
    limits = [0 1];
elseif mode == 4
    low = min(values);
    high = max(values);
    padding = max((high - low) * 0.05, eps(max(abs(values))));
    limits = [low - padding, high + padding];
else
    extent = max(abs(values));
    padding = max(extent * 0.1, 0.1);
    limits = [-extent - padding, extent + padding];
end
end

function rgb = grayRgb(slice)
slice = double(slice);
valid = isfinite(slice);
gray = zeros(size(slice));
if any(valid(:))
    low = min(slice(valid));
    high = max(slice(valid));
    if high > low
        gray(valid) = (slice(valid) - low) / (high - low);
    else
        gray(valid) = 0.5;
    end
end
rgb = repmat(gray, 1, 1, 3);
end

function resolved = resolverRutaPaciente(rutaOriginal, patientDir)
resolved = '';
if iscell(rutaOriginal)
    while iscell(rutaOriginal)
        rutaOriginal = rutaOriginal{1};
    end
end
if ~ischar(rutaOriginal) && ~isstring(rutaOriginal)
    return;
end

rutaOriginal = char(rutaOriginal);
if size(rutaOriginal, 1) > 1
    rutas = cellstr(rutaOriginal);
    for rutaIndex = 1:numel(rutas)
        rutas{rutaIndex} = resolverRutaPaciente(rutas{rutaIndex}, patientDir);
    end
    if any(cellfun(@isempty, rutas))
        resolved = '';
    else
        resolved = char(rutas);
    end
    return;
end

rutaOriginal = regexprep(strtrim(char(rutaOriginal)), ',\d+$', '');
if isfile(rutaOriginal)
    resolved = rutaOriginal;
end

[~, nombre, extension] = fileparts(rutaOriginal);
nombreArchivo = [nombre extension];
if isempty(nombreArchivo)
    return;
end

listing = dir(fullfile(patientDir, '**', nombreArchivo));
listing = listing(~[listing.isdir]);
if isempty(listing)
    return;
end

candidatePaths = fullfile({listing.folder}, {listing.name});
if numel(candidatePaths) == 1
    resolved = candidatePaths{1};
    return;
end

preferred = contains(candidatePaths, fullfile(patientDir, 'SPM25_task_based_AR1'), ...
    'IgnoreCase', true);
if any(preferred)
    resolved = candidatePaths{find(preferred, 1)};
else
    resolved = candidatePaths{1};
end
end
