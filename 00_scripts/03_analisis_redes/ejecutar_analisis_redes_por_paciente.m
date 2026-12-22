function ejecutar_analisis_redes_por_paciente(pacientes, raizPacientes)
% Ejecuta Dice, ICC y matriz cruzada para uno o varios pacientes.
% Uso:
%   ejecutar_analisis_redes_por_paciente
%   ejecutar_analisis_redes_por_paciente('Paciente_002')
%   ejecutar_analisis_redes_por_paciente('C:\ruta\completa\Paciente_002')
%   ejecutar_analisis_redes_por_paciente({'Paciente_001','Paciente_002'})
%   ejecutar_analisis_redes_por_paciente({'Paciente_001','Paciente_002'}, 'D:\Pacientes')

if nargin < 1 || isempty(pacientes)
    pacientes = '';
end

workspaceRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
defaultPatientsRoot = fullfile(workspaceRoot, '03_datos_pacientes');
if nargin < 2 || isempty(raizPacientes)
    if isempty(pacientes)
        patientsRoot = uigetdir(defaultPatientsRoot, ...
            'Seleccione la carpeta que contiene los pacientes');
        if isequal(patientsRoot, 0)
            error('No se selecciono una carpeta de pacientes.');
        end
    else
        patientsRoot = defaultPatientsRoot;
    end
else
    patientsRoot = raizPacientes;
end

if ~isfolder(patientsRoot)
    error('No existe la carpeta raiz de pacientes: %s', patientsRoot);
end

if ischar(pacientes) || isstring(pacientes)
    patientDirs = resolvePatientDirectories(pacientes, patientsRoot);
else
    if ~iscell(pacientes)
        error('Los pacientes deben indicarse como texto o celda de textos.');
    end
    patientDirs = {};
    for patientIndex = 1:numel(pacientes)
        patientDirs = [patientDirs resolvePatientDirectories( ...
            pacientes{patientIndex}, patientsRoot)];
    end
end

if isempty(patientDirs)
    error('No se selecciono ningun paciente.');
end
patientDirs = unique(patientDirs, 'stable');

scriptDir = fileparts(mfilename('fullpath'));
originalPath = path;
cleanupPath = onCleanup(@() path(originalPath));
addpath(scriptDir);
rehash;

analyses = {
    'Dice por red', @analisis_dice_redes_por_paciente
    'ICC por red', @analisis_icc_redes_por_paciente
    'Matriz cruzada', @grafico_matriz_cruzada_redes_por_paciente
};

failures = {};
for patientIndex = 1:numel(patientDirs)
    patientDir = patientDirs{patientIndex};
    [~, patientName] = fileparts(patientDir);
    fprintf('\n========================================\n');
    fprintf('Paciente %d/%d: %s\n', patientIndex, numel(patientDirs), patientName);
    fprintf('========================================\n');

    for analysisIndex = 1:size(analyses, 1)
        analysisName = analyses{analysisIndex, 1};
        analysisFunction = analyses{analysisIndex, 2};
        fprintf('\n--- %s ---\n', analysisName);
        try
            analysisFunction(patientDir);
            fprintf('%s completado.\n', analysisName);
        catch errorInfo
            failures{end + 1} = sprintf('%s / %s: %s', ...
                patientName, analysisName, errorInfo.message);
            fprintf(2, '%s fallo: %s\n', analysisName, errorInfo.message);
        end
    end
end

if ~isempty(failures)
    error('Los siguientes analisis fallaron:\n%s', strjoin(failures, newline));
end

fprintf('\nTodos los analisis se completaron para %d paciente(s).\n', ...
    numel(patientDirs));
end

function patientDirs = resolvePatientDirectories(pacientes, patientsRoot)
if isstring(pacientes)
    pacientes = cellstr(pacientes);
elseif ischar(pacientes)
    pacientes = {pacientes};
else
    error('Cada paciente debe indicarse como texto.');
end

patientDirs = {};
for patientIndex = 1:numel(pacientes)
    patientValue = strtrim(pacientes{patientIndex});
    if isempty(patientValue)
        patientListing = dir(patientsRoot);
        patientNames = {patientListing([patientListing.isdir]).name};
        patientNames = patientNames(~ismember(patientNames, {'.', '..'}));
        if isempty(patientNames)
            error('No hay carpetas de pacientes en: %s', patientsRoot);
        end
        [selected, ok] = listdlg('PromptString', 'Seleccione uno o varios pacientes:', ...
            'Name', 'Pacientes', 'SelectionMode', 'multiple', ...
            'ListString', patientNames, 'ListSize', [280 300]);
        if ~ok
            continue;
        end
        for selectedIndex = 1:numel(selected)
            patientDirs{end + 1} = fullfile(patientsRoot, ...
                patientNames{selected(selectedIndex)});
        end
    elseif isfolder(patientValue)
        patientDirs{end + 1} = patientValue;
    else
        patientDirs{end + 1} = fullfile(patientsRoot, patientValue);
    end
end

for patientIndex = numel(patientDirs):-1:1
    if ~isfolder(patientDirs{patientIndex})
        error('No existe la carpeta del paciente: %s', patientDirs{patientIndex});
    end
end
end
