clear; clc;

% --- 1. Seleccionar paciente y localizar proyectos CONN ---
script_dir = fileparts(mfilename('fullpath'));
workspace_root = fileparts(fileparts(script_dir));
patients_dir = fullfile(workspace_root, '03_datos_pacientes');
patient_dir = uigetdir(patients_dir, 'Selecciona la carpeta del paciente');
if isequal(patient_dir, 0)
    return;
end

base_conn = fullfile(patient_dir, 'SPM25_task_based_AR1', ...
                     'resting', 'CONN_project');
proj_rs  = fullfile(base_conn, 'resting_state.mat');
proj_res = fullfile(base_conn, 'task_residuals.mat');

if ~exist(proj_rs, 'file') || ~exist(proj_res, 'file')
    error(['No se encontraron ambos proyectos CONN en:\n%s\n' ...
           'Se esperaba resting_state.mat y task_residuals.mat.'], base_conn);
end

[pdir_rs,  pname_rs]  = fileparts(proj_rs);
[pdir_res, pname_res] = fileparts(proj_res);
S_rs  = load(proj_rs);
S_res = load(proj_res);

TR_rs  = S_rs.CONN_x.Setup.RT(1);
TR_res = S_res.CONN_x.Setup.RT(1);

% --- 2. Localizar carpetas de 1st-Level y listas de semillas ---
fl_rs  = fullfile(pdir_rs,  pname_rs,  'results', 'firstlevel');
fl_res = fullfile(pdir_res, pname_res, 'results', 'firstlevel');

d_rs  = dir(fl_rs);
d_rs  = d_rs([d_rs.isdir] & ~startsWith({d_rs.name}, '.'));
d_res = dir(fl_res);
d_res = d_res([d_res.isdir] & ~startsWith({d_res.name}, '.'));

if isempty(d_rs) || isempty(d_res)
    error('Ejecuta primero ANALYSES (1st-level) en CONN.');
end

dir_fl_rs  = fullfile(fl_rs,  d_rs(1).name);
dir_fl_res = fullfile(fl_res, d_res(1).name);

f_src1 = fullfile(dir_fl_rs,  '_list_sources.txt');
f_src2 = fullfile(dir_fl_res, '_list_sources.txt');
if ~exist(f_src1, 'file') || ~exist(f_src2, 'file')
    error('No se encontraron las listas de semillas en los resultados first-level.');
end
txt_rs  = strtrim(splitlines(string(fileread(f_src1))));
txt_res = strtrim(splitlines(string(fileread(f_src2))));
txt_rs(txt_rs == "")   = [];
txt_res(txt_res == "") = [];

src_id_rs   = strings(numel(txt_rs), 1);
src_name_rs = strings(numel(txt_rs), 1);
for k = 1:numel(txt_rs)
    p = split(txt_rs(k), '=');
    src_id_rs(k)   = strtrim(p(1));
    src_name_rs(k) = strtrim(join(p(2:end), '='));
end

src_id_res   = strings(numel(txt_res), 1);
src_name_res = strings(numel(txt_res), 1);
for k = 1:numel(txt_res)
    p = split(txt_res(k), '=');
    src_id_res(k)   = strtrim(p(1));
    src_name_res(k) = strtrim(join(p(2:end), '='));
end

idx_ini = find(contains(src_name_rs, 'SensoriMotor', ...
               'IgnoreCase', true), 1);
if isempty(idx_ini)
    idx_ini = find(contains(src_name_rs, 'Visual', ...
                   'IgnoreCase', true), 1);
end
if isempty(idx_ini), idx_ini = 1; end

% --- 3. Cargar volúmenes 4D BOLD y fondo estructural T1 ---
dn_rs  = fullfile(pdir_rs,  pname_rs,  'results', ...
                  'preprocessing', 'niftiDATA_Subject001_Condition000.nii');
dn_res = fullfile(pdir_res, pname_res, 'results', ...
                  'preprocessing', 'niftiDATA_Subject001_Condition000.nii');

if exist(dn_rs, 'file')
    V_rs = spm_vol(dn_rs);
    etiq_rs = 'Post-Denoising';
else
    warning(['No existe la exportación post-Denoising de rs-fMRI:\n%s\n' ...
             'Se mostrarán los archivos funcionales de entrada de CONN.'], dn_rs);
    f_rs = S_rs.CONN_x.Setup.functional{1}{1}{1};
    while iscell(f_rs), f_rs = f_rs{1}; end
    f_rs = resolverRutaPaciente(char(f_rs), patient_dir);
    V_rs = spm_vol(char(f_rs));
    etiq_rs = 'Preprocesado';
end

if exist(dn_res, 'file')
    V_res = spm_vol(dn_res);
    etiq_res = 'Post-Denoising';
else
    warning(['No existe la exportación post-Denoising de residuales:\n%s\n' ...
             'Se mostrarán los residuales de entrada definidos en CONN.'], dn_res);
    f_res = S_res.CONN_x.Setup.functional{1}{1}{1};
    while iscell(f_res), f_res = f_res{1}; end
    f_res = resolverRutaPaciente(char(f_res), patient_dir);
    V_res = spm_vol(char(f_res));
    etiq_res = 'GLM SPM25';
end

fprintf('Cargando series BOLD 4D en memoria...\n');
Y_rs  = spm_read_vols(V_rs);  Y_rs(isnan(Y_rs))   = 0;
Y_res = spm_read_vols(V_res); Y_res(isnan(Y_res)) = 0;

t_rs  = (0:size(Y_rs,  4)-1)' * TR_rs;
t_res = (0:size(Y_res, 4)-1)' * TR_res;

f_t1 = S_rs.CONN_x.Setup.structural{1}{1}{1};
while iscell(f_t1), f_t1 = f_t1{1}; end
f_t1 = resolverRutaPaciente(char(f_t1), patient_dir);
if isempty(f_t1)
    f_t1 = fullfile(spm('Dir'), 'canonical', 'avg152T1.nii');
end
V_t1 = spm_vol(f_t1);
Y_t1 = spm_read_vols(V_t1);
Y_t1(isnan(Y_t1)) = 0;
vp = sort(Y_t1(Y_t1 > 0));
p_max = vp(round(0.98 * numel(vp)));
Y_t1 = min(1, max(0, Y_t1 / (p_max + eps)));

x_mni = -78:2:78;
y_mni = -112:2:76;
[Xm, Ym] = meshgrid(x_mni, y_mni);

% --- 4. Construir interfaz gráfica ---
[~, patient_name] = fileparts(patient_dir);
fig = figure('Name', sprintf('Visor Seed-to-Voxel + Señal BOLD (%s)', ...
             patient_name), ...
             'Color', 'w', 'Position', [60 50 1250 800]);

uicontrol(fig, 'Style', 'text', 'String', 'Semilla / Red:', ...
    'Units', 'normalized', 'Position', [0.04 0.945 0.08 0.025], ...
    'BackgroundColor', 'w', 'FontWeight', 'bold');
pop_seed = uicontrol(fig, 'Style', 'popupmenu', ...
    'String', cellstr(src_name_rs), 'Value', idx_ini, ...
    'Units', 'normalized', 'Position', [0.12 0.948 0.30 0.026]);

uicontrol(fig, 'Style', 'text', 'String', 'Umbral |Z|:', ...
    'Units', 'normalized', 'Position', [0.44 0.945 0.065 0.025], ...
    'BackgroundColor', 'w', 'FontWeight', 'bold');
sld_th = uicontrol(fig, 'Style', 'slider', ...
    'Min', 0.05, 'Max', 0.85, 'Value', 0.30, ...
    'SliderStep', [0.05/0.80 0.10/0.80], ...
    'Units', 'normalized', 'Position', [0.51 0.948 0.14 0.022]);
txt_th = uicontrol(fig, 'Style', 'text', 'String', '0.30', ...
    'Units', 'normalized', 'Position', [0.655 0.945 0.04 0.025], ...
    'BackgroundColor', 'w', 'FontWeight', 'bold');

uicontrol(fig, 'Style', 'text', 'String', 'Corte Z (mm):', ...
    'Units', 'normalized', 'Position', [0.71 0.945 0.075 0.025], ...
    'BackgroundColor', 'w', 'FontWeight', 'bold');
sld_z = uicontrol(fig, 'Style', 'slider', ...
    'Min', -50, 'Max', 74, 'Value', 46, ...
    'SliderStep', [2/124 10/124], ...
    'Units', 'normalized', 'Position', [0.79 0.948 0.13 0.022]);
txt_z = uicontrol(fig, 'Style', 'text', 'String', '46', ...
    'Units', 'normalized', 'Position', [0.925 0.945 0.035 0.025], ...
    'BackgroundColor', 'w', 'FontWeight', 'bold');

ax_rs = subplot(2, 2, 1);
h_img_rs = image(ax_rs, x_mni, y_mni, ...
                 zeros(size(Xm,1), size(Xm,2), 3));
set(ax_rs, 'YDir', 'normal'); axis(ax_rs, 'image');
hold(ax_rs, 'on');
h_cross_rs = plot(ax_rs, -30, -2, 'g+', ...
    'MarkerSize', 14, 'LineWidth', 2, 'PickableParts', 'none');
xlabel(ax_rs, 'X MNI (mm)'); ylabel(ax_rs, 'Y MNI (mm)');

ax_res = subplot(2, 2, 2);
h_img_res = image(ax_res, x_mni, y_mni, ...
                  zeros(size(Xm,1), size(Xm,2), 3));
set(ax_res, 'YDir', 'normal'); axis(ax_res, 'image');
hold(ax_res, 'on');
h_cross_res = plot(ax_res, -30, -2, 'g+', ...
    'MarkerSize', 14, 'LineWidth', 2, 'PickableParts', 'none');
xlabel(ax_res, 'X MNI (mm)'); ylabel(ax_res, 'Y MNI (mm)');

ax_ts_rs = subplot(2, 2, 3);
h_plot_rs = plot(ax_ts_rs, t_rs, zeros(size(t_rs)), ...
                 'Color', [0 0.45 0.74], 'LineWidth', 1.4);
xlabel(ax_ts_rs, 'Tiempo (s)');
ylabel(ax_ts_rs, 'Señal BOLD rs-fMRI (Z-score)');
ylim(ax_ts_rs, [-3.8 3.8]); xlim(ax_ts_rs, [0 max(t_rs)]);
grid(ax_ts_rs, 'on');

ax_ts_res = subplot(2, 2, 4);
h_plot_res = plot(ax_ts_res, t_res, zeros(size(t_res)), ...
                  'Color', [0.85 0.33 0.10], 'LineWidth', 1.4);
xlabel(ax_ts_res, 'Tiempo (s)');
ylabel(ax_ts_res, 'Señal BOLD Residuales (Z-score)');
ylim(ax_ts_res, [-3.8 3.8]); xlim(ax_ts_res, [0 max(t_res)]);
grid(ax_ts_res, 'on');

% --- 5. Estructura de estado y actualización sincronizada ---
ud_sbc = struct( ...
    'dir_fl_rs', dir_fl_rs, 'dir_fl_res', dir_fl_res, ...
    'src_id_rs', src_id_rs, 'src_name_rs', src_name_rs, ...
    'src_id_res', src_id_res, 'src_name_res', src_name_res, ...
    'V_rs', V_rs, 'V_res', V_res, 'Y_rs', Y_rs, 'Y_res', Y_res, ...
    't_rs', t_rs, 't_res', t_res, 'TR_rs', TR_rs, 'TR_res', TR_res, ...
    'etiq_rs', etiq_rs, 'etiq_res', etiq_res, ...
    'V_t1', V_t1, 'Y_t1', Y_t1, 'Xm', Xm, 'Ym', Ym, ...
    'pop_seed', pop_seed, 'sld_th', sld_th, 'txt_th', txt_th, ...
    'sld_z', sld_z, 'txt_z', txt_z, ...
    'ax_rs', ax_rs, 'ax_res', ax_res, ...
    'ax_ts_rs', ax_ts_rs, 'ax_ts_res', ax_ts_res, ...
    'h_img_rs', h_img_rs, 'h_img_res', h_img_res, ...
    'h_cross_rs', h_cross_rs, 'h_cross_res', h_cross_res, ...
    'h_plot_rs', h_plot_rs, 'h_plot_res', h_plot_res, ...
    'seed_idx', idx_ini, 'thresh', 0.30, 'mni', [-30, -2, 46], ...
    'force_load', true, 'V_b1', [], 'V_b2', [], ...
    'Y_b1', [], 'Y_b2', []);

ud_sbc.upd_code = strjoin([
    "if ud_sbc.force_load"
    "    s_id1 = ud_sbc.src_id_rs(ud_sbc.seed_idx);"
    "    s_nm  = ud_sbc.src_name_rs(ud_sbc.seed_idx);"
    "    idx2  = find(ud_sbc.src_name_res == s_nm, 1);"
    "    if isempty(idx2)"
    "        idx2 = min(ud_sbc.seed_idx, numel(ud_sbc.src_id_res));"
    "    end"
    "    s_id2 = ud_sbc.src_id_res(idx2);"
    "    pat1 = sprintf('BETA_Subject001_Condition*_%s.nii', s_id1);"
    "    pat2 = sprintf('BETA_Subject001_Condition*_%s.nii', s_id2);"
    "    f1 = dir(fullfile(ud_sbc.dir_fl_rs,  pat1));"
    "    f2 = dir(fullfile(ud_sbc.dir_fl_res, pat2));"
    "    ud_sbc.V_b1 = spm_vol(fullfile(ud_sbc.dir_fl_rs, f1(1).name));"
    "    ud_sbc.V_b2 = spm_vol(fullfile(ud_sbc.dir_fl_res,f2(1).name));"
    "    ud_sbc.Y_b1 = spm_read_vols(ud_sbc.V_b1);"
    "    ud_sbc.Y_b2 = spm_read_vols(ud_sbc.V_b2);"
    "    ud_sbc.Y_b1(isnan(ud_sbc.Y_b1)) = 0;"
    "    ud_sbc.Y_b2(isnan(ud_sbc.Y_b2)) = 0;"
    "    ud_sbc.force_load = false;"
    "end"
    "mni = ud_sbc.mni; th = ud_sbc.thresh;"
    "n_p = numel(ud_sbc.Xm);"
    "pts = [ud_sbc.Xm(:)'; ud_sbc.Ym(:)'; repmat(mni(3),1,n_p); ones(1,n_p)];"
    "vt = ud_sbc.V_t1.mat\pts; vb1 = ud_sbc.V_b1.mat\pts;"
    "vb2 = ud_sbc.V_b2.mat\pts;"
    "sl_t1 = reshape(interp3(ud_sbc.Y_t1,vt(2,:),vt(1,:),vt(3,:),'linear',0),size(ud_sbc.Xm));"
    "sl_b1 = reshape(interp3(ud_sbc.Y_b1,vb1(2,:),vb1(1,:),vb1(3,:),'linear',0),size(ud_sbc.Xm));"
    "sl_b2 = reshape(interp3(ud_sbc.Y_b2,vb2(2,:),vb2(1,:),vb2(3,:),'linear',0),size(ud_sbc.Xm));"
    "r1 = sl_t1; g1 = sl_t1; b1 = sl_t1;"
    "p1 = sl_b1 >= th;"
    "if any(p1(:)), gp = min(1,(sl_b1(p1)-th)/max(0.1,1.1-th)); r1(p1)=1; g1(p1)=gp; b1(p1)=0; end"
    "n1 = sl_b1 <= -th;"
    "if any(n1(:)), gn = min(1,(-sl_b1(n1)-th)/max(0.1,1.1-th)); r1(n1)=0; g1(n1)=gn; b1(n1)=1; end"
    "r2 = sl_t1; g2 = sl_t1; b2 = sl_t1;"
    "p2 = sl_b2 >= th;"
    "if any(p2(:)), gp = min(1,(sl_b2(p2)-th)/max(0.1,1.1-th)); r2(p2)=1; g2(p2)=gp; b2(p2)=0; end"
    "n2 = sl_b2 <= -th;"
    "if any(n2(:)), gn = min(1,(-sl_b2(n2)-th)/max(0.1,1.1-th)); r2(n2)=0; g2(n2)=gn; b2(n2)=1; end"
    "set(ud_sbc.h_img_rs,  'CData', cat(3, r1, g1, b1));"
    "set(ud_sbc.h_img_res, 'CData', cat(3, r2, g2, b2));"
    "set(ud_sbc.h_cross_rs,  'XData', mni(1), 'YData', mni(2));"
    "set(ud_sbc.h_cross_res, 'XData', mni(1), 'YData', mni(2));"
    "b_1 = ud_sbc.Y_b1 >= th; b_2 = ud_sbc.Y_b2 >= th;"
    "dice_val = 2*nnz(b_1 & b_2)/(nnz(b_1)+nnz(b_2)+eps);"
    "v1 = round(ud_sbc.V_b1.mat\[mni(:);1]); v2 = round(ud_sbc.V_b2.mat\[mni(:);1]);"
    "z1 = 0; z2 = 0;"
    "if all(v1(1:3)>=1) && all(v1(1:3)'<=size(ud_sbc.Y_b1)), z1 = ud_sbc.Y_b1(v1(1),v1(2),v1(3)); end"
    "if all(v2(1:3)>=1) && all(v2(1:3)'<=size(ud_sbc.Y_b2)), z2 = ud_sbc.Y_b2(v2(1),v2(2),v2(3)); end"
    "title(ud_sbc.ax_rs,  sprintf('rs-fMRI | Z_semilla = %.3f | MNI [%d,%d,%d]', z1, mni));"
    "title(ud_sbc.ax_res, sprintf('Residuales | Z_semilla = %.3f (Dice=%.2f) | MNI [%d,%d,%d]', z2, dice_val, mni));"
    "vr = round(ud_sbc.V_rs(1).mat\[mni(:);1]);"
    "[nx1,ny1,nz1,~] = size(ud_sbc.Y_rs);"
    "if vr(1)>=1 && vr(1)<=nx1 && vr(2)>=1 && vr(2)<=ny1 && vr(3)>=1 && vr(3)<=nz1"
    "    ts1 = detrend(squeeze(ud_sbc.Y_rs(vr(1),vr(2),vr(3),:)));"
    "    if std(ts1) > 0, ts1 = (ts1 - mean(ts1)) / std(ts1); end"
    "else, ts1 = zeros(size(ud_sbc.t_rs)); end"
    "ve = round(ud_sbc.V_res(1).mat\[mni(:);1]);"
    "[nx2,ny2,nz2,~] = size(ud_sbc.Y_res);"
    "if ve(1)>=1 && ve(1)<=nx2 && ve(2)>=1 && ve(2)<=ny2 && ve(3)>=1 && ve(3)<=nz2"
    "    ts2 = detrend(squeeze(ud_sbc.Y_res(ve(1),ve(2),ve(3),:)));"
    "    if std(ts2) > 0, ts2 = (ts2 - mean(ts2)) / std(ts2); end"
    "else, ts2 = zeros(size(ud_sbc.t_res)); end"
    "set(ud_sbc.h_plot_rs,  'YData', ts1);"
    "set(ud_sbc.h_plot_res, 'YData', ts2);"
    "title(ud_sbc.ax_ts_rs,  sprintf('Señal BOLD rs-fMRI (%s, TR=%gs) | MNI [%d,%d,%d]', ud_sbc.etiq_rs, ud_sbc.TR_rs, mni));"
    "title(ud_sbc.ax_ts_res, sprintf('Señal BOLD Residuales (%s, TR=%gs) | MNI [%d,%d,%d]', ud_sbc.etiq_res, ud_sbc.TR_res, mni));"
    "drawnow;"
], newline);

cb_seed = [ ...
    'ud_sbc.seed_idx = get(ud_sbc.pop_seed,''Value''); ' ...
    'ud_sbc.force_load = true; eval(ud_sbc.upd_code);'];

cb_th = [ ...
    'v = round(get(ud_sbc.sld_th,''Value''),2); ' ...
    'ud_sbc.thresh = v; set(ud_sbc.sld_th,''Value'',v); ' ...
    'set(ud_sbc.txt_th,''String'',sprintf(''%.2f'',v)); ' ...
    'eval(ud_sbc.upd_code);'];

cb_z = [ ...
    'z = round(get(ud_sbc.sld_z,''Value'')); ' ...
    'ud_sbc.mni(3) = z; set(ud_sbc.sld_z,''Value'',z); ' ...
    'set(ud_sbc.txt_z,''String'',num2str(z)); ' ...
    'eval(ud_sbc.upd_code);'];

cb_c1 = [ ...
    'pt = get(ud_sbc.ax_rs,''CurrentPoint''); ' ...
    'cx = min(78,max(-78,round(pt(1,1)))); ' ...
    'cy = min(76,max(-112,round(pt(1,2)))); ' ...
    'ud_sbc.mni(1:2) = [cx cy]; eval(ud_sbc.upd_code);'];

cb_c2 = [ ...
    'pt = get(ud_sbc.ax_res,''CurrentPoint''); ' ...
    'cx = min(78,max(-78,round(pt(1,1)))); ' ...
    'cy = min(76,max(-112,round(pt(1,2)))); ' ...
    'ud_sbc.mni(1:2) = [cx cy]; eval(ud_sbc.upd_code);'];

set(pop_seed,            'Callback',      @(~,~) evalin('base', cb_seed));
set(sld_th,              'Callback',      @(~,~) evalin('base', cb_th));
set(sld_z,               'Callback',      @(~,~) evalin('base', cb_z));
set([h_img_rs, ax_rs],   'ButtonDownFcn', @(~,~) evalin('base', cb_c1));
set([h_img_res, ax_res], 'ButtonDownFcn', @(~,~) evalin('base', cb_c2));

eval(ud_sbc.upd_code);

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