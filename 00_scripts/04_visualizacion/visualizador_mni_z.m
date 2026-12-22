% visualizador_mni_z.m
% Visualizador interactivo en espacio MNI (sin deformar T1 nativa):
% usa como fondo la plantilla single_subj_T1.nii de SPM.
% Recorre cortes Z, elige red y modo (RS / Pseudo-RS / Intersección).
%
% Uso:
%   visualizador_mni_z
%   visualizador_mni_z('Paciente_002')
%
% Requiere SPM en el path.

function visualizador_mni_z(pacienteNombre)
    if nargin < 1, pacienteNombre = ''; end
    fprintf('Ejecutando visualizador_mni_z desde: %s\n', mfilename('fullpath'));

    umbralInicial = 0.3;
    raizPacientes = fullfile(fileparts(fileparts(fileparts( ...
        mfilename('fullpath')))), '03_datos_pacientes');
    if isempty(raizPacientes), raizPacientes = pwd; end

    carpetaPaciente = elegirCarpetaPacienteVM(raizPacientes, pacienteNombre);
    [~, pacienteNombreSolo] = fileparts(carpetaPaciente);

    % Fondo: plantilla MNI (single_subj_T1.nii)
    fondoPath = fullfile(spm('Dir'), 'canonical', 'single_subj_T1.nii');
    if ~isfile(fondoPath)
        error('No se encuentra la plantilla MNI: %s', fondoPath);
    end
    fprintf('Fondo (plantilla MNI): %s\n', fondoPath);

    dirRest = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'resting', 'CONN_project', 'resting_state');
    dirRes  = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'resting', 'CONN_project', 'task_residuals');
    maskFile = fullfile(carpetaPaciente, 'SPM25_task_based_AR1', 'GLM_1stLevel_AR1', 'mask.nii');
    if ~isfolder(dirRest) || ~isfolder(dirRes), error('Faltan carpetas CONN.'); end
    if ~isfile(maskFile), error('No existe mascara.'); end

    sbcListRest = localizarSBCsVM(dirRest);
    sbcListRes  = localizarSBCsVM(dirRes);
    [nombresRest, archivosRest, dirsRest] = leerListaFuentesMultiplesVM(sbcListRest);
    [nombresRes, archivosRes, dirsRes]   = leerListaFuentesMultiplesVM(sbcListRes);
    [redes, mapaRedRest] = agruparPorRedVM(nombresRest);
    [redesRes, mapaRedRes] = agruparPorRedVM(nombresRes);
    redesComunes = intersect(redes, redesRes, 'stable');
    if isempty(redesComunes), error('No hay redes comunes.'); end

    Vfondo = spm_vol(fondoPath);
    Yfondo = spm_read_vols(Vfondo);
    Vref = spm_vol(fullfile(dirsRest{1}, archivosRest{1}));
    Vmask = spm_vol(maskFile);
    msk = remuestrearMascaraNNVM(Vmask, Vref); msk = msk > 0;
    mskFondo = remuestrearMascaraNNVM(Vmask, Vfondo) > 0.9;
    mskParenquima = mskFondo;
    fprintf('Mascara aplicada: mask.nii remuestreada a la plantilla MNI (umbral 0.9).\n');

    fig = figure('Name', sprintf('Visualizador MNI (sin deformar) - %s', pacienteNombreSolo), 'NumberTitle','off','Color','w','Position',[100 100 980 760]);
    axBg = axes('Parent',fig,'Position',[0.08 0.22 0.84 0.70]);
    axOv = axes('Parent',fig,'Position',[0.08 0.22 0.84 0.70]);

    S.redes = redesComunes;
    S.mapaRedRest = mapaRedRest;
    S.mapaRedRes = mapaRedRes;
    S.archivosRest = archivosRest; S.dirsRest = dirsRest;
    S.archivosRes = archivosRes; S.dirsRes = dirsRes;
    S.Vref = Vref; S.msk = msk; S.Vfondo = Vfondo;
    S.Yfondo = Yfondo; S.mskFondo = mskFondo;
    S.mskParenquima = mskParenquima;
    S.axBg = axBg; S.axOv = axOv;
    S.cachedRedIdx = -1;
    S.cachedAvgR_f = [];
    S.cachedAvgP_f = [];
    guidata(fig, S);

    uicontrol('Style','text','Parent',fig,'Position',[20 120 80 22],'String','Red:','HorizontalAlignment','left');
    ddRed = uicontrol('Style','popupmenu','Parent',fig,'Position',[60 120 220 25],'String',redesComunes);

    uicontrol('Style','text','Parent',fig,'Position',[300 120 90 22],'String','Modo:','HorizontalAlignment','left');
    ddModo = uicontrol('Style','popupmenu','Parent',fig,'Position',[350 120 220 25],'String',{'RS','Pseudo-RS','Intersección'});

    uicontrol('Style','text','Parent',fig,'Position',[20 70 120 22],'String','Corte Z:','HorizontalAlignment','left');
    slZ = uicontrol('Style','slider','Parent',fig,'Position',[90 70 650 22],'Min',1,'Max',size(Yfondo,3),'Value',min(43,size(Yfondo,3)),'SliderStep',[1/max(size(Yfondo,3)-1,1) 5/max(size(Yfondo,3)-1,1)]);
    txtZ = uicontrol('Style','text','Parent',fig,'Position',[750 70 120 22],'String',sprintf('z = %d', round(get(slZ,'Value'))),'HorizontalAlignment','left');

    uicontrol('Style','text','Parent',fig,'Position',[20 20 100 22],'String','Umbral RS:','HorizontalAlignment','left');
    slUmbralRS = uicontrol('Style','slider','Parent',fig,'Position',[110 20 230 22],'Min',0,'Max',1,'Value',umbralInicial,'SliderStep',[0.01 0.05]);
    txtUmbralRS = uicontrol('Style','text','Parent',fig,'Position',[345 20 55 22],'String',sprintf('%.2f', umbralInicial),'HorizontalAlignment','left');

    uicontrol('Style','text','Parent',fig,'Position',[420 20 125 22],'String','Umbral Pseudo-RS:','HorizontalAlignment','left');
    slUmbralPseudo = uicontrol('Style','slider','Parent',fig,'Position',[545 20 230 22],'Min',0,'Max',1,'Value',umbralInicial,'SliderStep',[0.01 0.05]);
    txtUmbralPseudo = uicontrol('Style','text','Parent',fig,'Position',[780 20 55 22],'String',sprintf('%.2f', umbralInicial),'HorizontalAlignment','left');

    set(ddRed,'Callback',@(src,~) actualizarVM(fig, src, ddModo, slZ, txtZ, slUmbralRS, txtUmbralRS, slUmbralPseudo, txtUmbralPseudo));
    set(ddModo,'Callback',@(src,~) actualizarVM(fig, ddRed, src, slZ, txtZ, slUmbralRS, txtUmbralRS, slUmbralPseudo, txtUmbralPseudo));
    set(slZ,'Callback',@(src,~) actualizarVM(fig, ddRed, ddModo, src, txtZ, slUmbralRS, txtUmbralRS, slUmbralPseudo, txtUmbralPseudo));
    set(slUmbralRS,'Callback',@(src,~) actualizarVM(fig, ddRed, ddModo, slZ, txtZ, src, txtUmbralRS, slUmbralPseudo, txtUmbralPseudo));
    set(slUmbralPseudo,'Callback',@(src,~) actualizarVM(fig, ddRed, ddModo, slZ, txtZ, slUmbralRS, txtUmbralRS, src, txtUmbralPseudo));

    actualizarVM(fig, ddRed, ddModo, slZ, txtZ, slUmbralRS, txtUmbralRS, slUmbralPseudo, txtUmbralPseudo);
end

function actualizarVM(fig, ddRed, ddModo, slZ, txtZ, slUmbralRS, txtUmbralRS, slUmbralPseudo, txtUmbralPseudo)
    S = guidata(fig);
    barrasColor = findall(fig, 'Tag', 'Colorbar');
    if ~isempty(barrasColor)
        delete(barrasColor);
    end
    set([S.axBg S.axOv], 'Position', [0.08 0.22 0.84 0.70]);

    redIdx = get(ddRed,'Value');
    modo = get(ddModo,'Value');
    zUse = round(get(slZ,'Value'));
    umbralRS = get(slUmbralRS,'Value');
    umbralPseudo = get(slUmbralPseudo,'Value');
    set(txtZ,'String',sprintf('z = %d', zUse));
    set(txtUmbralRS,'String',sprintf('%.2f', umbralRS));
    set(txtUmbralPseudo,'String',sprintf('%.2f', umbralPseudo));

    red = S.redes{redIdx};

    % Cachear volumenes remuestreados por red para que el slider Z sea instantaneo
    if S.cachedRedIdx ~= redIdx || isempty(S.cachedAvgR_f)
        keyR = matlab.lang.makeValidName(red);
        idxR = S.mapaRedRest(keyR);
        idxP = S.mapaRedRes(keyR);
        avgR = promedioMapasMultiplesVM(S.archivosRest, S.dirsRest, idxR, S.Vref, S.msk);
        avgP = promedioMapasMultiplesVM(S.archivosRes, S.dirsRes, idxP, S.Vref, S.msk);

        S.cachedAvgR_f = llevarAlFondoMNI(avgR, S.Vref, S.Vfondo);
        S.cachedAvgP_f = llevarAlFondoMNI(avgP, S.Vref, S.Vfondo);
        S.cachedRedIdx = redIdx;
        guidata(fig, S);
    end

    avgR_f = S.cachedAvgR_f;
    avgP_f = S.cachedAvgP_f;

    % Fondo anatómico (T1) en gris, en su propio axes
    cla(S.axBg);
    slP = flipud(rot90(squeeze(S.Yfondo(:,:,zUse))));
    if isfield(S,'mskFondo') && ~isempty(S.mskFondo)
        mskSl = flipud(rot90(squeeze(S.mskFondo(:,:,zUse))));
        slP = slP .* double(mskSl);
    end
    % Evitar mostrar el recuadro negro fuera del cerebro
    slP(slP <= 0) = NaN;
    imagesc(S.axBg, slP);
    colormap(S.axBg, gray);
    axis(S.axBg, 'image'); axis(S.axBg, 'off');
    set(S.axBg, 'XTick', [], 'YTick', []);

    % Overlay encima (axes transparente)
    cla(S.axOv);
    axis(S.axOv, 'image'); axis(S.axOv, 'off');
    set(S.axOv, 'Color', 'none', 'XTick', [], 'YTick', []);
    hold(S.axOv, 'on');
    if modo == 1 % RS (color fijo)
        Ym = avgR_f;
        Ym(~isfinite(Ym)) = 0;
        Ym(Ym <= umbralRS) = 0;
        if isfield(S,'mskParenquima') && ~isempty(S.mskParenquima)
            Ym(~S.mskParenquima) = 0;
        elseif isfield(S,'mskFondo') && ~isempty(S.mskFondo)
            Ym(~S.mskFondo) = 0;
        end
        vmax = max(Ym(:));
        if isempty(vmax) || vmax <= 0, vmax = umbralRS + eps; end
        slM = flipud(rot90(squeeze(Ym(:,:,zUse))));
        slM(slM <= 0) = NaN;
        h = imagesc(S.axOv, slM);
        set(h, 'AlphaData', ~isnan(slM) * 0.65);
        colormap(S.axOv, hot); caxis(S.axOv, [umbralRS vmax]);
        title(S.axOv, sprintf('%s | RS | z=%d (MNI)', red, zUse), 'Interpreter', 'none');
        agregarBarraColorVM(S.axBg, S.axOv);
    elseif modo == 2 % Pseudo-RS (color fijo)
        Ym = avgP_f;
        Ym(~isfinite(Ym)) = 0;
        Ym(Ym <= umbralPseudo) = 0;
        if isfield(S,'mskParenquima') && ~isempty(S.mskParenquima)
            Ym(~S.mskParenquima) = 0;
        elseif isfield(S,'mskFondo') && ~isempty(S.mskFondo)
            Ym(~S.mskFondo) = 0;
        end
        vmax = max(Ym(:));
        if isempty(vmax) || vmax <= 0, vmax = umbralPseudo + eps; end
        slM = flipud(rot90(squeeze(Ym(:,:,zUse))));
        slM(slM <= 0) = NaN;
        h = imagesc(S.axOv, slM);
        set(h, 'AlphaData', ~isnan(slM) * 0.65);
        colormap(S.axOv, winter); caxis(S.axOv, [umbralPseudo vmax]);
        title(S.axOv, sprintf('%s | Pseudo-RS | z=%d (MNI)', red, zUse), 'Interpreter', 'none');
        agregarBarraColorVM(S.axBg, S.axOv);
    else % Intersección RS/Pseudo-RS en otro color (RGB)
        Yr = avgR_f; Yr(~isfinite(Yr)) = 0; Yr(Yr <= umbralRS) = 0;
        Yp = avgP_f; Yp(~isfinite(Yp)) = 0; Yp(Yp <= umbralPseudo) = 0;
        if isfield(S,'mskParenquima') && ~isempty(S.mskParenquima)
            Yr(~S.mskParenquima) = 0; Yp(~S.mskParenquima) = 0;
        elseif isfield(S,'mskFondo') && ~isempty(S.mskFondo)
            Yr(~S.mskFondo) = 0; Yp(~S.mskFondo) = 0;
        end
        slR2d = flipud(rot90(squeeze(Yr(:,:,zUse))));
        slP2d = flipud(rot90(squeeze(Yp(:,:,zUse))));
        mR = slR2d > 0;
        mP = slP2d > 0;
        mC = mR & mP;
        mRonly = mR & ~mC;
        mPonly = mP & ~mC;

        % Colores fijos: RS rojo, Pseudo-RS azul y coincidencia amarilla.
        RGB = NaN([size(slR2d), 3]);
        RGB(repmat(mRonly, [1 1 3])) = repmat([1 0 0], [nnz(mRonly) 1]);
        RGB(repmat(mPonly, [1 1 3])) = repmat([0 0 1], [nnz(mPonly) 1]);
        RGB(repmat(mC, [1 1 3])) = repmat([1 1 0], [nnz(mC) 1]);

        % Mostrar como imagen RGB con AlphaData
        A = double(mR | mP) * 0.8;
        hImg = image(S.axOv, RGB);
        set(hImg, 'AlphaData', A);
        axis(S.axOv, 'image'); axis(S.axOv, 'off');
        set(S.axOv, 'Color', 'none');
        title(S.axOv, sprintf('%s | Intersección RS/Pseudo-RS | z=%d', red, zUse), 'Interpreter', 'none');
        % Sin colorbar numérica útil en RGB compuesto
    end
    hold(S.axOv, 'off');
    linkaxes([S.axBg S.axOv], 'xy');
end

function agregarBarraColorVM(axBg, axOv)
    cb = colorbar(axOv, 'Location', 'eastoutside');
    set([axBg axOv], 'Position', [0.08 0.22 0.70 0.70]);
    cb.Position = [0.84 0.22 0.025 0.70];
end

function mOut = erosion3DVM(mIn)
    mIn = logical(mIn);
    mOut = false(size(mIn));
    if any(size(mIn) < 3)
        mOut = mIn;
        return;
    end
    mOut(2:end-1,2:end-1,2:end-1) = ...
        mIn(2:end-1,2:end-1,2:end-1) & ...
        mIn(1:end-2,2:end-1,2:end-1) & mIn(3:end,2:end-1,2:end-1) & ...
        mIn(2:end-1,1:end-2,2:end-1) & mIn(2:end-1,3:end,2:end-1) & ...
        mIn(2:end-1,2:end-1,1:end-2) & mIn(2:end-1,2:end-1,3:end);
end

function carpetaPaciente = elegirCarpetaPacienteVM(raizPacientes, pacienteNombre)
    if isempty(pacienteNombre)
        carpetaSel = uigetdir(raizPacientes, 'Selecciona la carpeta del paciente');
        if isequal(carpetaSel,0)
            d = dir(fullfile(raizPacientes,'Paciente_*')); carpetas = {d([d.isdir]).name};
            if isempty(carpetas), error('No hay Paciente_*'); end
            carpetaPaciente = fullfile(raizPacientes, carpetas{1});
        else, carpetaPaciente = carpetaSel; end
    else
        if isfolder(pacienteNombre), carpetaPaciente = pacienteNombre; else, carpetaPaciente = fullfile(raizPacientes,pacienteNombre); end
    end
    if ~isfolder(carpetaPaciente), error('No existe: %s', carpetaPaciente); end
end
function sbcDirs = localizarSBCsVM(dirProyecto)
    dirFirst = fullfile(dirProyecto,'results','firstlevel');
    d = dir(fullfile(dirFirst,'SBC_*')); d = d([d.isdir]);
    if isempty(d), error('No SBC_*'); end
    [~,ord]=sort({d.name}); d=d(ord); sbcDirs=cell(numel(d),1);
    for k=1:numel(d), sbcDirs{k}=fullfile(dirFirst,d(k).name); end
end
function [nombres,archivos,dirsArchivos] = leerListaFuentesMultiplesVM(sbcDirs)
    nombres=strings(0,1); archivos=strings(0,1); dirsArchivos={};
    for s=1:numel(sbcDirs)
        sbcDir=sbcDirs{s}; ftxt=fullfile(sbcDir,'_list_sources.txt');
        if ~isfile(ftxt), continue; end
        lineas=readlines(ftxt);
        for i=1:numel(lineas)
            ln=strtrim(lineas(i)); if strlength(ln)==0, continue; end
            if contains(ln,'='), parts=split(ln,'=',2); else, parts=split(ln,char(9),2); if numel(parts)<2, parts=split(ln,' ',2); end, end
            if numel(parts)<2, continue; end
            srcToken=strtrim(parts(1)); nom=strtrim(parts(2));
            numStr=regexp(char(srcToken),'\d+','match','once'); if isempty(numStr), continue; end
            n=str2double(numStr); fname=sprintf('BETA_Subject001_Condition001_Source%03d.nii',n);
            nombres(end+1,1)=nom; archivos(end+1,1)=string(fname); dirsArchivos{end+1,1}=sbcDir; %#ok<AGROW>
        end
    end
    if isempty(nombres), error('No se pudieron parsear fuentes SBC.'); end
end
function [redesOrden,mapaRed] = agruparPorRedVM(nombres)
    redesOrden={}; mapaRed=containers.Map();
    for i=1:numel(nombres)
        nm=char(nombres(i)); if ~startsWith(nm,'networks.'), continue; end
        partes=split(nm,'.'); if numel(partes)>=2, red=partes{2}; else, continue; end
        key=matlab.lang.makeValidName(red); if ~isKey(mapaRed,key), mapaRed(key)=[]; redesOrden{end+1}=red; end %#ok<AGROW>
        mapaRed(key)=[mapaRed(key); i];
    end
end
function mskNN = remuestrearMascaraNNVM(Vmask,Vref)
    M=spm_read_vols(Vmask);
    if isequal(size(M),Vref.dim(1:3)) && max(abs(Vmask.mat(:) - Vref.mat(:))) < 1e-4
        mskNN=M;
        return;
    end
    tmpDir=tempname; mkdir(tmpDir); Vtmp=Vmask; Vtmp.fname=fullfile(tmpDir,'mask_tmp.nii'); spm_write_vol(Vtmp,M);
    flags.mask=0;flags.mean=0;flags.interp=0;flags.which=1;flags.wrap=[0 0 0];flags.prefix='r';
    spm_reslice({Vref.fname;Vtmp.fname},flags); Vr=spm_vol(fullfile(tmpDir,'rmask_tmp.nii')); mskNN=spm_read_vols(Vr); try,rmdir(tmpDir,'s'); end
end
function avgMap = promedioMapasMultiplesVM(archivosLista,dirsLista,indices,Vref,msk)
    suma=zeros(Vref.dim(1:3)); cuenta=0;
    for k=1:numel(indices)
        idx=indices(k); fname=archivosLista(idx); dbase=dirsLista{idx}; fpath=fullfile(dbase,char(fname));
        if ~isfile(fpath), continue; end
        V=spm_vol(fpath); Y=spm_read_vols(V); if ~isequal(size(Y),Vref.dim(1:3)), continue; end
        suma=suma+Y; cuenta=cuenta+1;
    end
    if cuenta==0, avgMap=nan(Vref.dim(1:3)); else, avgMap=suma./cuenta; end
    avgMap(~msk)=0;
end
function Yout = llevarAlFondoMNI(Ymap,VmapSpace,Vfondo)
    if isequal(size(Ymap), Vfondo.dim(1:3)) && max(abs(VmapSpace.mat(:) - Vfondo.mat(:))) < 1e-4
        Yout = Ymap;
        return;
    end
    tmpDir=tempname; mkdir(tmpDir); Vtmp=VmapSpace; Vtmp.fname=fullfile(tmpDir,'map_tmp.nii'); spm_write_vol(Vtmp,Ymap);
    flags.mask=0;flags.mean=0;flags.interp=1;flags.which=1;flags.wrap=[0 0 0];flags.prefix='r';
    spm_reslice({Vfondo.fname;Vtmp.fname},flags); Vr=spm_vol(fullfile(tmpDir,'rmap_tmp.nii')); Yout=spm_read_vols(Vr); try,rmdir(tmpDir,'s'); end
end
