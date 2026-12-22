function generar_promedio_resultados_pacientes(resultsRoot, outputRoot, ...
    pacientesSeleccion, modoSeleccion)
% Calcula promedios grupales de Dice, ICC y matriz cruzada.
% Al ejecutarse sin argumentos abre un dialogo para elegir los pacientes
% que se incluyen en el analisis.
% Uso:
%   generar_promedio_resultados_pacientes                          % dialogo: incluir pacientes
%   generar_promedio_resultados_pacientes('C:\ruta\05_resultados') % dialogo: incluir pacientes
%   generar_promedio_resultados_pacientes([], [], {})              % todos los pacientes
%   generar_promedio_resultados_pacientes([], [], {'Paciente_001','Paciente_002'}, 'incluir')
%   generar_promedio_resultados_pacientes([], [], {'Paciente_001','Paciente_002'}, 'excluir')
%   generar_promedio_resultados_pacientes([], [], {'Paciente_001','Paciente_002'})
%       % compatibilidad: sin 4o argumento, la lista excluye pacientes
%   generar_promedio_resultados_pacientes([], [], 'incluir')      % abre dialogo para elegir incluidos
%   generar_promedio_resultados_pacientes([], [], 'seleccionar')  % abre dialogo para excluir
%
% pacientesSeleccion:
%   - celda/string con nombres de pacientes, o
%   - 'incluir' / 'seleccionar' / 'excluir' para abrir dialogo interactivo
% modoSeleccion:
%   - 'incluir' o 'excluir'
%   - si se omite, una lista explicita se interpreta como 'excluir' (compatibilidad)
%   - si pacientesSeleccion es 'incluir', se usa modo incluir
%   - si pacientesSeleccion es 'seleccionar' o 'excluir', se usa modo excluir

if nargin < 1 || isempty(resultsRoot)
    workspaceRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    resultsRoot = fullfile(workspaceRoot, '05_resultados');
end
resultsRoot = char(resultsRoot);
useDefaultOutput = nargin < 2 || isempty(outputRoot);
if useDefaultOutput
    outputRoot = fullfile(resultsRoot, 'resumen_grupal');
end
if nargin < 3
    % Sin 3er argumento, se abre el dialogo para elegir los pacientes a incluir.
    pacientesSeleccion = 'incluir';
elseif isempty(pacientesSeleccion)
    pacientesSeleccion = {};
end
if nargin < 4 || isempty(modoSeleccion)
    modoSeleccion = '';
end
if ~isfolder(resultsRoot)
    error('No existe la carpeta de resultados: %s', resultsRoot);
end

diceFiles = findResultFiles(resultsRoot, 'resultados_dice_umbral_0p3', ...
    'dice_por_red_umbral_0p3.csv');
iccFiles = findResultFiles(resultsRoot, 'resultados_icc_rs_residuales', ...
    'icc_por_red.csv');
matrixFiles = findResultFiles(resultsRoot, 'resultados_graficos_matriz_cruzada', ...
    'matriz_cruzada_r_por_red.csv');

if isempty(diceFiles) || isempty(iccFiles) || isempty(matrixFiles)
    error(['Se requieren los tres tipos de resultados. Encontrados: ' ...
        'Dice=%d, ICC=%d, matrices=%d.'], numel(diceFiles), ...
        numel(iccFiles), numel(matrixFiles));
end

patientNames = intersectPatientNames(diceFiles, iccFiles, matrixFiles);
if isempty(patientNames)
    error('No hay pacientes con los tres tipos de resultados.');
end

[patientNames, excludedPatientNames, selectionMode] = selectPatients( ...
    patientNames, pacientesSeleccion, modoSeleccion);
if isempty(patientNames)
    error('No quedan pacientes despues de aplicar la seleccion.');
end

if useDefaultOutput
    suffix = selectionSuffix(selectionMode, patientNames, excludedPatientNames);
    if ~isempty(suffix)
        outputRoot = fullfile(resultsRoot, ['resumen_grupal_' suffix]);
    end
end
outputRoot = char(outputRoot);
if ~isfolder(outputRoot)
    mkdir(outputRoot);
end

[diceSummary, dicePatients] = aggregateByNetwork(diceFiles, patientNames, ...
    'red', 'dice');
[iccSummary, iccPatients] = aggregateByNetwork(iccFiles, patientNames, ...
    'red', 'icc_A1');

if ~isequal(dicePatients, iccPatients)
    error('Los pacientes incluidos en Dice e ICC no coinciden.');
end

[matrixMean, matrixSD, matrixN, matrixLabels] = ...
    aggregateMatrices(matrixFiles, patientNames);

writetable(diceSummary, fullfile(outputRoot, 'promedio_dice_por_red.csv'));
writetable(iccSummary, fullfile(outputRoot, 'promedio_icc_por_red.csv'));
writeMatrixCsv(fullfile(outputRoot, 'promedio_matriz_cruzada.csv'), ...
    matrixLabels, matrixMean);
writeMatrixCsv(fullfile(outputRoot, 'desviacion_matriz_cruzada.csv'), ...
    matrixLabels, matrixSD);
writeMatrixCsv(fullfile(outputRoot, 'n_matriz_cruzada.csv'), ...
    matrixLabels, matrixN);

patientTable = table(patientNames(:), 'VariableNames', {'paciente'});
writetable(patientTable, fullfile(outputRoot, 'pacientes_incluidos.csv'));

excludedTable = table(excludedPatientNames(:), ...
    'VariableNames', {'paciente'});
writetable(excludedTable, fullfile(outputRoot, 'pacientes_excluidos.csv'));

createSummaryFigures(outputRoot, diceSummary, iccSummary, ...
    matrixMean, matrixLabels);

fprintf('Promedios grupales guardados en: %s\n', outputRoot);
fprintf('Pacientes incluidos: %d\n', numel(patientNames));
end

function [patientNames, excludedPatientNames, mode] = selectPatients( ...
    patientNames, pacientesSeleccion, modoSeleccion)
allPatients = patientNames(:);

if isstring(pacientesSeleccion)
    if isscalar(pacientesSeleccion)
        pacientesSeleccion = cellstr(pacientesSeleccion);
    else
        pacientesSeleccion = cellstr(pacientesSeleccion(:));
    end
elseif ischar(pacientesSeleccion)
    pacientesSeleccion = cellstr(pacientesSeleccion);
end
if ~iscell(pacientesSeleccion)
    error('La seleccion de pacientes debe indicarse como texto o celda de textos.');
end

mode = normalizeSelectionMode(modoSeleccion, pacientesSeleccion);
pacientesSeleccion = normalizePatientList(pacientesSeleccion);

if isInteractiveSelection(pacientesSeleccion)
    [selected, ok] = listdlg('PromptString', promptForMode(mode), ...
        'Name', titleForMode(mode), 'SelectionMode', 'multiple', ...
        'ListString', cellstr(allPatients), 'ListSize', [320 340]);
    if ~ok
        error('Seleccion de pacientes cancelada por el usuario.');
    end
    if isempty(selected) && strcmp(mode, 'incluir')
        error('No se selecciono ningun paciente para incluir.');
    end
    pacientesSeleccion = cellstr(allPatients(selected));
end

pacientesSeleccion = normalizePatientList(pacientesSeleccion);
if isempty(pacientesSeleccion)
    excludedPatientNames = strings(0, 1);
    mode = 'todos';
    return;
end

selectedMask = ismember(lower(allPatients), lower(string(pacientesSeleccion)));
missing = pacientesSeleccion(~ismember(lower(string(pacientesSeleccion)), lower(allPatients)));
if ~isempty(missing)
    warning('Pacientes no encontrados y omitidos: %s', strjoin(cellstr(missing), ', '));
end

switch mode
    case 'incluir'
        patientNames = allPatients(selectedMask);
        excludedPatientNames = allPatients(~selectedMask);
    case 'excluir'
        patientNames = allPatients(~selectedMask);
        excludedPatientNames = allPatients(selectedMask);
    otherwise
        error('Modo de seleccion no valido: %s', mode);
end

if isempty(patientNames)
    excludedPatientNames = allPatients;
end
end

function mode = normalizeSelectionMode(modoSeleccion, pacientesSeleccion)
if isstring(modoSeleccion)
    modoSeleccion = char(modoSeleccion);
end
if ~isempty(modoSeleccion)
    mode = lower(strtrim(modoSeleccion));
    if strcmp(mode, 'include')
        mode = 'incluir';
    elseif strcmp(mode, 'exclude')
        mode = 'excluir';
    end
    if ~ismember(mode, {'incluir', 'excluir'})
        error('modoSeleccion debe ser ''incluir'' o ''excluir''.');
    end
    return;
end

if numel(pacientesSeleccion) == 1
    token = lower(strtrim(char(string(pacientesSeleccion{1}))));
    if strcmp(token, 'seleccionar') || strcmp(token, 'excluir')
        mode = 'excluir';
        return;
    end
    if strcmp(token, 'incluir')
        mode = 'incluir';
        return;
    end
end

% Compatibilidad: sin modo explicito, una lista se interpreta como exclusiones.
mode = 'excluir';
end

function values = normalizePatientList(values)
if isempty(values)
    values = {};
    return;
end
values = cellstr(string(values(:)));
values = strtrim(values);
values = values(~cellfun(@isempty, values));

if numel(values) == 1
    token = lower(values{1});
    if any(strcmp(token, {'seleccionar', 'incluir', 'excluir'}))
        values = {token};
        return;
    end
end
end

function tf = isInteractiveSelection(pacientesSeleccion)
tf = numel(pacientesSeleccion) == 1 && ...
    any(strcmp(lower(strtrim(pacientesSeleccion{1})), ...
    {'seleccionar', 'incluir', 'excluir'}));
end

function prompt = promptForMode(mode)
if strcmp(mode, 'incluir')
    prompt = 'Seleccione los pacientes que desea incluir en el analisis:';
else
    prompt = 'Seleccione los pacientes que desea excluir del analisis:';
end
end

function name = titleForMode(mode)
if strcmp(mode, 'incluir')
    name = 'Incluir pacientes';
else
    name = 'Excluir pacientes';
end
end

function suffix = selectionSuffix(mode, patientNames, excludedPatientNames)
switch mode
    case 'excluir'
        if isempty(excludedPatientNames)
            suffix = '';
        else
            suffix = ['sin_' sanitizeSuffix(excludedPatientNames)];
        end
    case 'incluir'
        if isempty(excludedPatientNames)
            suffix = '';
        else
            suffix = ['solo_' sanitizeSuffix(patientNames)];
        end
    otherwise
        suffix = '';
end
end

function suffix = sanitizeSuffix(names)
names = cellstr(string(names(:)));
suffix = char(strjoin(regexprep(names, '[^a-zA-Z0-9]+', '_'), '_'));
maxLen = 80;
if numel(suffix) > maxLen
    suffix = [suffix(1:maxLen) '_etc'];
end
end

function files = findResultFiles(resultsRoot, resultFolder, fileName)
listing = dir(fullfile(resultsRoot, resultFolder, '*', fileName));
files = fullfile({listing.folder}, {listing.name});
files = files(:);
end

function patientNames = intersectPatientNames(diceFiles, iccFiles, matrixFiles)
diceNames = patientNamesFromFiles(diceFiles);
iccNames = patientNamesFromFiles(iccFiles);
matrixNames = patientNamesFromFiles(matrixFiles);
patientNames = intersect(intersect(diceNames, iccNames, 'stable'), ...
    matrixNames, 'stable');
end

function patientNames = patientNamesFromFiles(files)
patientNames = strings(size(files));
for fileIndex = 1:numel(files)
    [~, patientNames(fileIndex)] = fileparts(fileparts(files{fileIndex}));
end
patientNames = unique(patientNames, 'stable');
end

function [summaryTable, patientNames] = aggregateByNetwork(files, ...
    patientNames, networkColumn, valueColumn)
patientNames = patientNames(:);
fileMap = containers.Map();
for fileIndex = 1:numel(files)
    [~, patientName] = fileparts(fileparts(files{fileIndex}));
    fileMap(patientName) = files{fileIndex};
end

networkNames = strings(0);
for patientIndex = 1:numel(patientNames)
    tableData = readtable(fileMap(patientNames{patientIndex}), ...
        'TextType', 'string');
    networkNames = union(networkNames, tableData.(networkColumn), 'stable');
end

meanValues = nan(numel(networkNames), 1);
stdValues = nan(numel(networkNames), 1);
semValues = nan(numel(networkNames), 1);
medianValues = nan(numel(networkNames), 1);
minValues = nan(numel(networkNames), 1);
maxValues = nan(numel(networkNames), 1);
nValues = zeros(numel(networkNames), 1);

for networkIndex = 1:numel(networkNames)
    values = [];
    for patientIndex = 1:numel(patientNames)
        tableData = readtable(fileMap(patientNames{patientIndex}), ...
            'TextType', 'string');
        rowIndex = find(tableData.(networkColumn) == networkNames(networkIndex), 1);
        if ~isempty(rowIndex)
            value = tableData.(valueColumn)(rowIndex);
            if isfinite(value)
                values(end + 1, 1) = value;
            end
        end
    end

    nValues(networkIndex) = numel(values);
    if ~isempty(values)
        meanValues(networkIndex) = mean(values);
        stdValues(networkIndex) = std(values, 0);
        semValues(networkIndex) = stdValues(networkIndex) / sqrt(numel(values));
        medianValues(networkIndex) = median(values);
        minValues(networkIndex) = min(values);
        maxValues(networkIndex) = max(values);
    end
end

summaryTable = table(networkNames, nValues, meanValues, stdValues, semValues, ...
    medianValues, minValues, maxValues, ...
    'VariableNames', {'red', 'n_pacientes', 'media', 'desviacion', ...
    'error_estandar', 'mediana', 'minimo', 'maximo'});
end

function [matrixMean, matrixSD, matrixN, labels] = ...
    aggregateMatrices(files, patientNames)
fileMap = containers.Map();
for fileIndex = 1:numel(files)
    [~, patientName] = fileparts(fileparts(files{fileIndex}));
    fileMap(patientName) = files{fileIndex};
end

firstFile = fileMap(patientNames{1});
contents = readcell(firstFile, 'TextType', 'string');
labels = string(contents(1, 2:end));
matrixSize = numel(labels);
matrices = nan(matrixSize, matrixSize, numel(patientNames));

for patientIndex = 1:numel(patientNames)
    matrixData = readmatrix(fileMap(patientNames{patientIndex}), ...
        'OutputType', 'double', 'Range', [2 2]);
    if isequal(size(matrixData), [matrixSize matrixSize])
        matrices(:, :, patientIndex) = matrixData;
    end
end

matrixMean = mean(matrices, 3, 'omitnan');
matrixSD = std(matrices, 0, 3, 'omitnan');
matrixN = sum(isfinite(matrices), 3);
matrixSD(matrixN < 2) = NaN;
end

function writeMatrixCsv(fileName, labels, matrixData)
fid = fopen(fileName, 'w', 'n', 'UTF-8');
if fid < 0
    error('No se pudo crear: %s', fileName);
end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, 'red_pseudoRS\\red_RS,%s\n', strjoin(labels, ','));
for rowIndex = 1:size(matrixData, 1)
    rowValues = arrayfun(@formatNumber, matrixData(rowIndex, :), ...
        'UniformOutput', false);
    fprintf(fid, '%s,%s\n', labels(rowIndex), strjoin(rowValues, ','));
end
end

function text = formatNumber(value)
if isfinite(value)
    text = sprintf('%.6f', value);
else
    text = 'NaN';
end
end

function createSummaryFigures(outputRoot, diceSummary, iccSummary, ...
    matrixMean, matrixLabels)
figDice = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1000 500]);
bar(diceSummary.media);
hold on;
errorbar(diceSummary.media, diceSummary.error_estandar, 'k.', ...
    'LineWidth', 1);
hold off;
set(gca, 'XTick', 1:height(diceSummary), 'XTickLabel', ...
    cellstr(diceSummary.red), 'XTickLabelRotation', 45, ...
    'TickLabelInterpreter', 'none');
ylabel('Dice promedio');
title('Dice por red');
ylim([0 max(1, max(diceSummary.media + diceSummary.error_estandar) + 0.12)]);
grid on;
addBarLabels(diceSummary.media, diceSummary.error_estandar, 10);
exportgraphics(figDice, fullfile(outputRoot, 'promedio_dice_por_red.png'), ...
    'Resolution', 200);
close(figDice);

figIcc = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1000 500]);
bar(iccSummary.media);
hold on;
errorbar(iccSummary.media, iccSummary.error_estandar, 'k.', ...
    'LineWidth', 1);
hold off;
set(gca, 'XTick', 1:height(iccSummary), 'XTickLabel', ...
    cellstr(iccSummary.red), 'XTickLabelRotation', 45, ...
    'TickLabelInterpreter', 'none');
ylabel('ICC(A,1) promedio');
title('ICC por red');
ylim([min(-0.2, min(iccSummary.media - iccSummary.error_estandar) - 0.1), ...
    max(1.05, max(iccSummary.media + iccSummary.error_estandar) + 0.12)]);
grid on;
addBarLabels(iccSummary.media, iccSummary.error_estandar, 10);
exportgraphics(figIcc, fullfile(outputRoot, 'promedio_icc_por_red.png'), ...
    'Resolution', 200);
close(figIcc);

figMatrix = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 950 800]);
imagesc(matrixMean);
axis equal tight;
set(gca, 'XTick', 1:numel(matrixLabels), 'XTickLabel', ...
    cellstr(matrixLabels), 'XTickLabelRotation', 45, ...
    'TickLabelInterpreter', 'none');
set(gca, 'YTick', 1:numel(matrixLabels), 'YTickLabel', ...
    cellstr(matrixLabels), 'TickLabelInterpreter', 'none');
xlabel('Redes RS');
ylabel('Redes pseudo-RS');
title('Promedio grupal de la matriz cruzada');
colormap(gca, 'jet');
caxis([-1 1]);
colorbar;
addMatrixLabels(matrixMean);
exportgraphics(figMatrix, ...
    fullfile(outputRoot, 'promedio_matriz_cruzada.png'), ...
    'Resolution', 200);
close(figMatrix);

figCombined = figure('Visible', 'off', 'Color', 'w', ...
    'Position', [100 100 1400 700]);
tiledlayout(figCombined, 2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

nexttile;
bar(diceSummary.media);
hold on;
errorbar(diceSummary.media, diceSummary.error_estandar, 'k.', ...
    'LineWidth', 1);
hold off;
set(gca, 'XTick', 1:height(diceSummary), 'XTickLabel', ...
    cellstr(diceSummary.red), 'XTickLabelRotation', 45, ...
    'TickLabelInterpreter', 'none');
ylabel('Dice promedio');
title('Dice por red');
ylim([0 max(1, max(diceSummary.media + diceSummary.error_estandar) + 0.12)]);
grid on;
addBarLabels(diceSummary.media, diceSummary.error_estandar, 10);

nexttile;
bar(iccSummary.media);
hold on;
errorbar(iccSummary.media, iccSummary.error_estandar, 'k.', ...
    'LineWidth', 1);
hold off;
set(gca, 'XTick', 1:height(iccSummary), 'XTickLabel', ...
    cellstr(iccSummary.red), 'XTickLabelRotation', 45, ...
    'TickLabelInterpreter', 'none');
ylabel('ICC(A,1) promedio');
title('ICC por red');
ylim([min(-0.2, min(iccSummary.media - iccSummary.error_estandar) - 0.1), ...
    max(1.05, max(iccSummary.media + iccSummary.error_estandar) + 0.12)]);
grid on;
addBarLabels(iccSummary.media, iccSummary.error_estandar, 10);

nexttile([1 2]);
imagesc(matrixMean);
axis equal tight;
set(gca, 'XTick', 1:numel(matrixLabels), 'XTickLabel', ...
    cellstr(matrixLabels), 'XTickLabelRotation', 45, ...
    'TickLabelInterpreter', 'none');
set(gca, 'YTick', 1:numel(matrixLabels), 'YTickLabel', ...
    cellstr(matrixLabels), 'TickLabelInterpreter', 'none');
xlabel('Redes RS');
ylabel('Redes pseudo-RS');
title('Promedio grupal de la matriz cruzada');
colormap(gca, 'jet');
caxis([-1 1]);
colorbar;
addMatrixLabels(matrixMean);

exportgraphics(figCombined, fullfile(outputRoot, 'promedio_resultados.png'), ...
    'Resolution', 200);
close(figCombined);
end

function addBarLabels(values, semValues, fontSize)
% Coloca el valor numerico por encima de la barra y de su barra de error
% para que no se solapen.
if nargin < 2 || isempty(semValues)
    semValues = zeros(size(values));
end
if nargin < 3 || isempty(fontSize)
    fontSize = 10;
end
yl = ylim();
yRange = max(yl(2) - yl(1), 0.1);
for valueIndex = 1:numel(values)
    if isfinite(values(valueIndex))
        err = 0;
        if numel(semValues) >= valueIndex && isfinite(semValues(valueIndex))
            err = semValues(valueIndex);
        end
        yPosition = values(valueIndex) + err + 0.03 * yRange;
        text(valueIndex, yPosition, sprintf('%.3f', values(valueIndex)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontSize', fontSize, 'FontWeight', 'bold');
    end
end
end

function addMatrixLabels(matrixData)
for rowIndex = 1:size(matrixData, 1)
    for columnIndex = 1:size(matrixData, 2)
        value = matrixData(rowIndex, columnIndex);
        if isfinite(value)
            text(columnIndex, rowIndex, sprintf('%.2f', value), ...
                'HorizontalAlignment', 'center', 'Color', 'k', 'FontSize', 8);
        else
            text(columnIndex, rowIndex, 'NaN', ...
                'HorizontalAlignment', 'center', 'Color', [0.35 0.35 0.35], ...
                'FontSize', 8);
        end
    end
end
end
