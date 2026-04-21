function Multilayered_Wave_Prop_Study()
% Author: Ansh Atul Mishra
% LAYERED_WAVE_GUI_4X4
% GUI + 4x4 Thomson-Haskell transfer-matrix solver for 2D plane-strain,
% isotropic elastic multilayer response problems.
%
% Scope:
%   - Oblique or normal incidence
%   - Longitudinal or shear incidence from the top half-space
%   - Arbitrary number of interior layers
%   - Solid or fluid-like media (fluid handled by assigning a tiny cS)
%   - Single-run and sweep studies (frequency / angle / thickness scale / thickness-to-wavelength)
%
% Important note:
%   This app implements the 4x4 transfer-matrix / field-matrix response
%   formulation for isotropic elastic plane-strain media following Lowe's
%   Eq. (15)-(23)-style framework, not the reduced 2x2 normal-incidence
%   project code.
%
%   It does NOT implement every extension discussed in the paper such as:
%     - full global-matrix backend
%     - leaky-wave modal tracing
%     - viscoelastic damping / complex material constants
%     - anisotropic layers
%   Those can be added later.
%% ------------------- Code Begins Here ------------------- 

    clc;

    app = struct();
    app.materials = defaultMaterials();
    app.layers = defaultLayers();

    buildGUI();
    refreshMaterialTable();
    refreshLayerTable();
    refreshDropdowns();

    % ---------------------------------------------------------------------
    function buildGUI()
        app.fig = figure(...
            'Name', '4x4 Layered Wave Transfer Matrix Tool', ...
            'NumberTitle', 'off', ...
            'Color', [0.97 0.97 0.98], ...
            'Position', [50 40 1450 830]);

        % ------------------ Material panel --------------------------------
        app.pnlMat = uipanel(app.fig, 'Title', 'Material Database', ...
            'FontWeight', 'bold', 'Position', [0.02 0.53 0.34 0.44]);

        app.tblMat = uitable(app.pnlMat, ...
            'Units', 'normalized', ...
            'Position', [0.02 0.22 0.96 0.76], ...
            'ColumnName', {'Name','Type','rho (kg/m^3)','cL (m/s)','cS (m/s)'}, ...
            'ColumnEditable', [false false false false false], ...
            'CellSelectionCallback', @onMaterialSelect);

        uicontrol(app.pnlMat, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [0.02 0.14 0.10 0.05], 'String', 'Name', ...
            'BackgroundColor', get(app.pnlMat,'BackgroundColor'));
        app.edMatName = uicontrol(app.pnlMat, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', [0.12 0.145 0.18 0.055], 'String', '');

        uicontrol(app.pnlMat, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [0.31 0.14 0.08 0.05], 'String', 'Type', ...
            'BackgroundColor', get(app.pnlMat,'BackgroundColor'));
        app.popMatType = uicontrol(app.pnlMat, 'Style', 'popupmenu', 'Units', 'normalized', ...
            'Position', [0.39 0.145 0.12 0.055], 'String', {'solid','fluid'});

        uicontrol(app.pnlMat, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [0.52 0.14 0.08 0.05], 'String', 'rho', ...
            'BackgroundColor', get(app.pnlMat,'BackgroundColor'));
        app.edRho = uicontrol(app.pnlMat, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', [0.60 0.145 0.10 0.055], 'String', '1000');

        uicontrol(app.pnlMat, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [0.71 0.14 0.08 0.05], 'String', 'cL', ...
            'BackgroundColor', get(app.pnlMat,'BackgroundColor'));
        app.edCL = uicontrol(app.pnlMat, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', [0.79 0.145 0.08 0.055], 'String', '1483');

        uicontrol(app.pnlMat, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [0.88 0.14 0.06 0.05], 'String', 'cS', ...
            'BackgroundColor', get(app.pnlMat,'BackgroundColor'));
        app.edCS = uicontrol(app.pnlMat, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', [0.94 0.145 0.05 0.055], 'String', '1');

        app.btnAddMat = uicontrol(app.pnlMat, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.02 0.04 0.16 0.07], 'String', 'Add Material', ...
            'Callback', @addMaterialCallback);
        app.btnUpdateMat = uicontrol(app.pnlMat, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.20 0.04 0.16 0.07], 'String', 'Update Selected', ...
            'Callback', @updateMaterialCallback);
        app.btnDeleteMat = uicontrol(app.pnlMat, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.38 0.04 0.16 0.07], 'String', 'Delete Selected', ...
            'Callback', @deleteMaterialCallback);
        app.btnDefaultMat = uicontrol(app.pnlMat, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.56 0.04 0.18 0.07], 'String', 'Reset Defaults', ...
            'Callback', @resetMaterialsCallback);
        app.btnClearForm = uicontrol(app.pnlMat, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.76 0.04 0.18 0.07], 'String', 'Clear Form', ...
            'Callback', @clearMaterialForm);

        % ------------------ Layer stack panel ------------------------------
        app.pnlLay = uipanel(app.fig, 'Title', 'Layer Stack', ...
            'FontWeight', 'bold', 'Position', [0.02 0.23 0.34 0.27]);

        app.tblLay = uitable(app.pnlLay, ...
            'Units', 'normalized', ...
            'Position', [0.02 0.28 0.96 0.68], ...
            'ColumnName', {'#','Material','Thickness (mm)'}, ...
            'ColumnEditable', [false false false], ...
            'CellSelectionCallback', @onLayerSelect);

        uicontrol(app.pnlLay, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [0.02 0.13 0.14 0.08], 'String', 'Material', ...
            'BackgroundColor', get(app.pnlLay,'BackgroundColor'));
        app.popLayerMaterial = uicontrol(app.pnlLay, 'Style', 'popupmenu', 'Units', 'normalized', ...
            'Position', [0.16 0.14 0.34 0.10], 'String', {'Water'});

        uicontrol(app.pnlLay, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [0.52 0.13 0.18 0.08], 'String', 'Thickness (mm)', ...
            'BackgroundColor', get(app.pnlLay,'BackgroundColor'));
        app.edLayerThickness = uicontrol(app.pnlLay, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', [0.70 0.14 0.12 0.10], 'String', '1');

        app.btnAddLayer = uicontrol(app.pnlLay, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.02 0.02 0.18 0.08], 'String', 'Add Layer', ...
            'Callback', @addLayerCallback);
        app.btnUpdateLayer = uicontrol(app.pnlLay, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.22 0.02 0.18 0.08], 'String', 'Update', ...
            'Callback', @updateLayerCallback);
        app.btnDeleteLayer = uicontrol(app.pnlLay, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.42 0.02 0.18 0.08], 'String', 'Delete', ...
            'Callback', @deleteLayerCallback);
        app.btnMoveUpLayer = uicontrol(app.pnlLay, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.62 0.02 0.16 0.08], 'String', 'Move Up', ...
            'Callback', @moveLayerUpCallback);
        app.btnMoveDownLayer = uicontrol(app.pnlLay, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.80 0.02 0.16 0.08], 'String', 'Move Down', ...
            'Callback', @moveLayerDownCallback);

        % ------------------ Setup panel -----------------------------------
        app.pnlSetup = uipanel(app.fig, 'Title', 'Analysis Setup', ...
            'FontWeight', 'bold', 'Position', [0.38 0.53 0.28 0.44]);

        rowY = 0.88; dy = 0.08;
        labelW = 0.36; fieldW = 0.56; xLabel = 0.04; xField = 0.40;

        addLabel(app.pnlSetup, xLabel, rowY, labelW, 'Top half-space');
        app.popTop = uicontrol(app.pnlSetup, 'Style', 'popupmenu', 'Units', 'normalized', ...
            'Position', [xField rowY fieldW 0.06], 'String', {'Water'});

        rowY = rowY - dy;
        addLabel(app.pnlSetup, xLabel, rowY, labelW, 'Bottom half-space');
        app.popBottom = uicontrol(app.pnlSetup, 'Style', 'popupmenu', 'Units', 'normalized', ...
            'Position', [xField rowY fieldW 0.06], 'String', {'Water'});

        rowY = rowY - dy;
        addLabel(app.pnlSetup, xLabel, rowY, labelW, 'Incident wave');
        app.popIncident = uicontrol(app.pnlSetup, 'Style', 'popupmenu', 'Units', 'normalized', ...
            'Position', [xField rowY fieldW 0.06], ...
            'String', {'Longitudinal (P)','Shear (SV)'});

        rowY = rowY - dy;
        addLabel(app.pnlSetup, xLabel, rowY, labelW, 'Frequency (MHz)');
        app.edFreq = uicontrol(app.pnlSetup, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', [xField rowY fieldW 0.06], 'String', '1');

        rowY = rowY - dy;
        addLabel(app.pnlSetup, xLabel, rowY, labelW, 'Incident angle (deg)');
        app.edAngle = uicontrol(app.pnlSetup, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', [xField rowY fieldW 0.06], 'String', '0');

        rowY = rowY - dy;
        addLabel(app.pnlSetup, xLabel, rowY, labelW, 'Sweep type');
        app.popSweepType = uicontrol(app.pnlSetup, 'Style', 'popupmenu', 'Units', 'normalized', ...
            'Position', [xField rowY fieldW 0.06], ...
            'String', {'Single run','Frequency sweep','Angle sweep','Scale all thicknesses','Thickness / wavelength sweep'});

        rowY = rowY - dy;
        addLabel(app.pnlSetup, xLabel, rowY, labelW, 'Sweep min');
        app.edSweepMin = uicontrol(app.pnlSetup, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', [xField rowY 0.17 0.06], 'String', '0');
        addLabel(app.pnlSetup, 0.60, rowY, 0.10, 'max');
        app.edSweepMax = uicontrol(app.pnlSetup, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', [0.70 rowY 0.15 0.06], 'String', '5');
        addLabel(app.pnlSetup, 0.86, rowY, 0.05, 'N');
        app.edSweepN = uicontrol(app.pnlSetup, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', [0.91 rowY 0.07 0.06], 'String', '300');

        rowY = rowY - dy;
        addLabel(app.pnlSetup, xLabel, rowY, labelW, 'Plot quantity');
        app.popPlotQty = uicontrol(app.pnlSetup, 'Style', 'popupmenu', 'Units', 'normalized', ...
            'Position', [xField rowY fieldW 0.06], ...
            'String', {'Amplitude coefficients','Power coefficients'});

        rowY = rowY - dy;
        addLabel(app.pnlSetup, xLabel, rowY, labelW, 'Legend mode');
        app.popLegendMode = uicontrol(app.pnlSetup, 'Style', 'popupmenu', 'Units', 'normalized', ...
            'Position', [xField rowY fieldW 0.06], ...
            'String', {'Full labels','Short labels'});

        app.btnRun = uicontrol(app.pnlSetup, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.05 0.06 0.26 0.10], 'String', 'Run Analysis', ...
            'FontWeight', 'bold', 'Callback', @runAnalysisCallback);
        app.btnExample1 = uicontrol(app.pnlSetup, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.37 0.06 0.26 0.10], 'String', 'Load Example 1', ...
            'Callback', @loadExample1Callback);
        app.btnExample2 = uicontrol(app.pnlSetup, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', [0.69 0.06 0.26 0.10], 'String', 'Load Example 2', ...
            'Callback', @loadExample2Callback);

        % ------------------ Results panel ---------------------------------
        app.pnlRes = uipanel(app.fig, 'Title', 'Results / Log', ...
            'FontWeight', 'bold', 'Position', [0.38 0.23 0.28 0.27]);

        app.txtLog = uicontrol(app.pnlRes, 'Style', 'edit', 'Max', 100, 'Min', 0, ...
            'Units', 'normalized', 'Position', [0.02 0.02 0.96 0.96], ...
            'HorizontalAlignment', 'left', 'BackgroundColor', 'white', ...
            'String', sprintf('Ready.\n'));

        % ------------------ Plot axes -------------------------------------
        app.pnlPlot = uipanel(app.fig, 'Title', 'Plots', 'FontWeight', 'bold', ...
            'Position', [0.68 0.05 0.30 0.92]);

        app.ax = axes('Parent', app.pnlPlot, 'Units', 'normalized', ...
            'Position', [0.10 0.10 0.85 0.84]);
        grid(app.ax, 'on'); box(app.ax, 'on');
        xlabel(app.ax, 'x'); ylabel(app.ax, 'y');

        % ------------------ Save/export -----------------------------------
        app.pnlSave = uipanel(app.fig, 'Title', 'Export', ...
            'FontWeight', 'bold', 'Position', [0.02 0.05 0.64 0.14]);

        app.btnExportFig = uicontrol(app.pnlSave, 'Style', 'pushbutton', ...
            'Units', 'normalized', 'Position', [0.02 0.20 0.18 0.55], ...
            'String', 'Save Figure PNG', 'Callback', @saveFigureCallback);
        app.btnExportData = uicontrol(app.pnlSave, 'Style', 'pushbutton', ...
            'Units', 'normalized', 'Position', [0.22 0.20 0.18 0.55], ...
            'String', 'Save Data MAT', 'Callback', @saveDataCallback);
        app.btnExportCSV = uicontrol(app.pnlSave, 'Style', 'pushbutton', ...
            'Units', 'normalized', 'Position', [0.42 0.20 0.18 0.55], ...
            'String', 'Save Data CSV', 'Callback', @saveCSVCallback);
        app.btnShowOne = uicontrol(app.pnlSave, 'Style', 'pushbutton', ...
            'Units', 'normalized', 'Position', [0.62 0.20 0.16 0.55], ...
            'String', 'Show Single Run', 'Callback', @showSingleRunCallback);
        app.btnAbout = uicontrol(app.pnlSave, 'Style', 'pushbutton', ...
            'Units', 'normalized', 'Position', [0.80 0.20 0.16 0.55], ...
            'String', 'About Model', 'Callback', @aboutCallback);

        app.lastRun = [];
        app.selectedMaterial = [];
        app.selectedLayer = [];
    end

    % ---------------------------------------------------------------------
    function addLabel(parent, x, y, w, txt)
        uicontrol(parent, 'Style', 'text', 'Units', 'normalized', ...
            'Position', [x y w 0.055], 'String', txt, ...
            'HorizontalAlignment', 'left', ...
            'BackgroundColor', get(parent,'BackgroundColor'));
    end

    % ---------------------------------------------------------------------
    function mats = defaultMaterials()
        mats = struct('name',{},'type',{},'rho',{},'cL',{},'cS',{});
        mats(end+1) = makeMaterial('Water',     'fluid', 1000, 1483, 1); %#ok<AGROW>
        mats(end+1) = makeMaterial('Air',       'fluid', 1.2,  343,  1); %#ok<AGROW>
        mats(end+1) = makeMaterial('Steel',     'solid', 7850, 5900, 3230); %#ok<AGROW>
        mats(end+1) = makeMaterial('Aluminum',  'solid', 2700, 6320, 3080); %#ok<AGROW>
        mats(end+1) = makeMaterial('Plexiglas', 'solid', 1180, 2730, 1430); %#ok<AGROW>
        mats(end+1) = makeMaterial('Brass',     'solid', 8550, 3830, 2050); %#ok<AGROW>
        mats(end+1) = makeMaterial('Copper',    'solid', 8900, 4700, 2260); %#ok<AGROW>
        mats(end+1) = makeMaterial('Quartz',    'solid', 2200, 5930, 3750); %#ok<AGROW>
    end

    % ---------------------------------------------------------------------
    function lays = defaultLayers()
        lays = struct('materialName', {}, 'thickness_m', {});
        lays(1).materialName = 'Steel';
        lays(1).thickness_m = 1e-3;
    end

    % ---------------------------------------------------------------------
    function m = makeMaterial(name, type, rho, cL, cS)
        if strcmpi(type,'fluid')
            cS = max(cS, 1e-6);
        end
        m = struct('name',name,'type',lower(type),'rho',rho,'cL',cL,'cS',cS);
    end

    % ---------------------------------------------------------------------
    function refreshMaterialTable()
        data = cell(numel(app.materials), 5);
        for i = 1:numel(app.materials)
            data{i,1} = app.materials(i).name;
            data{i,2} = app.materials(i).type;
            data{i,3} = app.materials(i).rho;
            data{i,4} = app.materials(i).cL;
            data{i,5} = app.materials(i).cS;
        end
        set(app.tblMat, 'Data', data);
    end

    % ---------------------------------------------------------------------
    function refreshLayerTable()
        data = cell(numel(app.layers), 3);
        for i = 1:numel(app.layers)
            data{i,1} = i;
            data{i,2} = app.layers(i).materialName;
            data{i,3} = 1e3 * app.layers(i).thickness_m;
        end
        set(app.tblLay, 'Data', data);
    end

    % ---------------------------------------------------------------------
    function refreshDropdowns()
        names = {app.materials.name};
        if isempty(names), names = {'(none)'}; end
        set(app.popLayerMaterial, 'String', names);
        set(app.popTop, 'String', names);
        set(app.popBottom, 'String', names);
    end

    % ---------------------------------------------------------------------
    function onMaterialSelect(~, evt)
        if isempty(evt.Indices), return; end
        idx = evt.Indices(1);
        if idx < 1 || idx > numel(app.materials), return; end
        app.selectedMaterial = idx;
        m = app.materials(idx);
        set(app.edMatName, 'String', m.name);
        set(app.popMatType, 'Value', find(strcmp({'solid','fluid'}, m.type),1));
        set(app.edRho, 'String', num2str(m.rho));
        set(app.edCL, 'String', num2str(m.cL));
        set(app.edCS, 'String', num2str(m.cS));
    end

    % ---------------------------------------------------------------------
    function onLayerSelect(~, evt)
        if isempty(evt.Indices), return; end
        idx = evt.Indices(1);
        if idx < 1 || idx > numel(app.layers), return; end
        app.selectedLayer = idx;
        names = {app.materials.name};
        matIdx = find(strcmp(names, app.layers(idx).materialName), 1);
        if ~isempty(matIdx)
            set(app.popLayerMaterial, 'Value', matIdx);
        end
        set(app.edLayerThickness, 'String', num2str(1e3*app.layers(idx).thickness_m));
    end

    % ---------------------------------------------------------------------
    function clearMaterialForm(~,~)
        app.selectedMaterial = [];
        set(app.edMatName, 'String', '');
        set(app.popMatType, 'Value', 1);
        set(app.edRho, 'String', '');
        set(app.edCL, 'String', '');
        set(app.edCS, 'String', '');
    end

    % ---------------------------------------------------------------------
    function addMaterialCallback(~,~)
        [ok, m, msg] = readMaterialForm();
        if ~ok, logMessage(msg); return; end
        if any(strcmpi({app.materials.name}, m.name))
            logMessage('Material name already exists. Use Update Selected or choose a new name.');
            return;
        end
        app.materials(end+1) = m;
        refreshMaterialTable();
        refreshDropdowns();
        logMessage(['Added material: ', m.name]);
    end

    % ---------------------------------------------------------------------
    function updateMaterialCallback(~,~)
        if isempty(app.selectedMaterial)
            logMessage('Select a material in the table first.');
            return;
        end
        [ok, m, msg] = readMaterialForm();
        if ~ok, logMessage(msg); return; end

        oldName = app.materials(app.selectedMaterial).name;
        app.materials(app.selectedMaterial) = m;

        % Update layer references if material was renamed
        for k = 1:numel(app.layers)
            if strcmp(app.layers(k).materialName, oldName)
                app.layers(k).materialName = m.name;
            end
        end

        refreshMaterialTable();
        refreshLayerTable();
        refreshDropdowns();
        logMessage(['Updated material: ', m.name]);
    end

    % ---------------------------------------------------------------------
    function deleteMaterialCallback(~,~)
        if isempty(app.selectedMaterial)
            logMessage('Select a material in the table first.');
            return;
        end
        name = app.materials(app.selectedMaterial).name;
        if any(strcmp({app.layers.materialName}, name))
            logMessage('Cannot delete material because it is used in the current layer stack.');
            return;
        end
        app.materials(app.selectedMaterial) = [];
        app.selectedMaterial = [];
        refreshMaterialTable();
        refreshDropdowns();
        logMessage(['Deleted material: ', name]);
    end

    % ---------------------------------------------------------------------
    function resetMaterialsCallback(~,~)
        app.materials = defaultMaterials();
        app.layers = defaultLayers();
        app.selectedMaterial = [];
        app.selectedLayer = [];
        refreshMaterialTable();
        refreshLayerTable();
        refreshDropdowns();
        logMessage('Reset to default materials and default single-layer stack.');
    end

    % ---------------------------------------------------------------------
    function [ok, m, msg] = readMaterialForm()
        ok = false; msg = ''; m = [];
        name = strtrim(get(app.edMatName, 'String'));
        if isempty(name)
            msg = 'Material name cannot be empty.'; return;
        end
        types = {'solid','fluid'};
        type = types{get(app.popMatType,'Value')};
        rho = str2double(get(app.edRho, 'String'));
        cL  = str2double(get(app.edCL, 'String'));
        cS  = str2double(get(app.edCS, 'String'));
        if any(isnan([rho cL cS])) || any([rho cL cS] <= 0)
            msg = 'rho, cL, and cS must all be positive numbers.'; return;
        end
        if strcmp(type,'fluid')
            cS = max(cS, 1e-6);
        end
        m = makeMaterial(name, type, rho, cL, cS);
        ok = true;
    end

    % ---------------------------------------------------------------------
    function addLayerCallback(~,~)
        names = {app.materials.name};
        if isempty(names)
            logMessage('No materials available. Add a material first.');
            return;
        end
        idx = get(app.popLayerMaterial, 'Value');
        tmm = str2double(get(app.edLayerThickness, 'String'));
        if isnan(tmm) || tmm <= 0
            logMessage('Layer thickness must be a positive number in mm.');
            return;
        end
        app.layers(end+1).materialName = names{idx};
        app.layers(end).thickness_m = tmm * 1e-3;
        refreshLayerTable();
        logMessage(['Added layer: ', names{idx}, ', thickness = ', num2str(tmm), ' mm']);
    end

    % ---------------------------------------------------------------------
    function updateLayerCallback(~,~)
        if isempty(app.selectedLayer)
            logMessage('Select a layer in the table first.');
            return;
        end
        names = {app.materials.name};
        idx = get(app.popLayerMaterial, 'Value');
        tmm = str2double(get(app.edLayerThickness, 'String'));
        if isnan(tmm) || tmm <= 0
            logMessage('Layer thickness must be a positive number in mm.');
            return;
        end
        app.layers(app.selectedLayer).materialName = names{idx};
        app.layers(app.selectedLayer).thickness_m = tmm * 1e-3;
        refreshLayerTable();
        logMessage(sprintf('Updated layer %d.', app.selectedLayer));
    end

    % ---------------------------------------------------------------------
    function deleteLayerCallback(~,~)
        if isempty(app.selectedLayer)
            logMessage('Select a layer in the table first.');
            return;
        end
        app.layers(app.selectedLayer) = [];
        app.selectedLayer = [];
        if isempty(app.layers)
            app.layers = struct('materialName', {}, 'thickness_m', {});
        end
        refreshLayerTable();
        logMessage('Deleted selected layer.');
    end

    % ---------------------------------------------------------------------
    function moveLayerUpCallback(~,~)
        if isempty(app.selectedLayer) || app.selectedLayer == 1
            return;
        end
        k = app.selectedLayer;
        tmp = app.layers(k-1);
        app.layers(k-1) = app.layers(k);
        app.layers(k) = tmp;
        app.selectedLayer = k-1;
        refreshLayerTable();
    end

    % ---------------------------------------------------------------------
    function moveLayerDownCallback(~,~)
        if isempty(app.selectedLayer) || app.selectedLayer >= numel(app.layers)
            return;
        end
        k = app.selectedLayer;
        tmp = app.layers(k+1);
        app.layers(k+1) = app.layers(k);
        app.layers(k) = tmp;
        app.selectedLayer = k+1;
        refreshLayerTable();
    end

    % ---------------------------------------------------------------------
    function loadExample1Callback(~,~)
        % Water | Steel | Water, frequency sweep, normal P incidence
        names = {app.materials.name};
        app.layers = struct('materialName','Steel','thickness_m',1e-3);
        refreshLayerTable();
        setPopupByName(app.popTop, names, 'Water');
        setPopupByName(app.popBottom, names, 'Water');
        set(app.popIncident, 'Value', 1);
        set(app.edFreq, 'String', '1');
        set(app.edAngle, 'String', '0');
        set(app.popSweepType, 'Value', 2);
        set(app.edSweepMin, 'String', '0.01');
        set(app.edSweepMax, 'String', '5');
        set(app.edSweepN, 'String', '400');
        set(app.popPlotQty, 'Value', 1);
        logMessage('Loaded Example 1: Water | Steel(1 mm) | Water, frequency sweep, P incidence. Running analysis automatically...');
        runAnalysisCallback([],[]);
    end

    % ---------------------------------------------------------------------
    function loadExample2Callback(~,~)
        % Steel | Air | Steel crack-like layer, fd-style sweep via scaling thickness or freq
        names = {app.materials.name};
        app.layers = struct('materialName','Air','thickness_m',1e-3);
        refreshLayerTable();
        setPopupByName(app.popTop, names, 'Steel');
        setPopupByName(app.popBottom, names, 'Steel');
        set(app.popIncident, 'Value', 1);
        set(app.edFreq, 'String', '1');
        set(app.edAngle, 'String', '0');
        set(app.popSweepType, 'Value', 2);
        set(app.edSweepMin, 'String', '1e-6');
        set(app.edSweepMax, 'String', '1');
        set(app.edSweepN, 'String', '300');
        set(app.popPlotQty, 'Value', 1);
        logMessage('Loaded Example 2: Steel | Air(1 mm) | Steel, frequency sweep for crack-like layer. Running analysis automatically...');
        runAnalysisCallback([],[]);
    end

    % ---------------------------------------------------------------------
    function setPopupByName(h, names, target)
        idx = find(strcmp(names, target), 1);
        if isempty(idx), idx = 1; end
        set(h, 'Value', idx);
    end

    % ---------------------------------------------------------------------
    function runAnalysisCallback(~,~)
        try
            params = gatherParams();
            cla(app.ax);
            grid(app.ax,'on'); box(app.ax,'on'); hold(app.ax,'on');

            sweepType = get(app.popSweepType,'Value');
            plotPower = (get(app.popPlotQty,'Value') == 2);

            switch sweepType
                case 1
                    out = solveSingleCase(params, params.freqMHz, params.angleDeg, 1.0);
                    app.lastRun = out;
                    plotSingleRunBar(out, plotPower);
                    printSingleRun(out);

                case 2
                    x = buildSweepVector();
                    results = sweepCases(params, x, 'freq');
                    app.lastRun = results;
                    plotSweepResults(results, x, 'Frequency (MHz)', plotPower);

                case 3
                    x = buildSweepVector();
                    results = sweepCases(params, x, 'angle');
                    app.lastRun = results;
                    plotSweepResults(results, x, 'Incident angle (deg)', plotPower);

                case 4
                    x = buildSweepVector();
                    results = sweepCases(params, x, 'scale');
                    app.lastRun = results;
                    plotSweepResults(results, x, 'Layer thickness multiplier, d / d_0', plotPower);

                case 5
                    x = buildSweepVector();
                    results = sweepThicknessWavelengthCases(params, x);
                    app.lastRun = results;
                    plotSweepResults(results, x, 'Thickness / Wavelength, d / \lambda', plotPower);
            end

        catch ME
            logMessage(['ERROR: ', ME.message]);
            for kk = 1:numel(ME.stack)
                logMessage(sprintf('  at %s (line %d)', ME.stack(kk).name, ME.stack(kk).line));
            end
        end
    end

    % ---------------------------------------------------------------------
    function params = gatherParams()
        names = {app.materials.name};
        if isempty(names)
            error('No materials available.');
        end

        topName = names{get(app.popTop,'Value')};
        botName = names{get(app.popBottom,'Value')};
        top = getMaterialByName(topName);
        bottom = getMaterialByName(botName);

        if isempty(app.layers)
            error('Add at least one interior layer.');
        end

        layers = struct('mat', {}, 'd', {});
        for i = 1:numel(app.layers)
            layers(i).mat = getMaterialByName(app.layers(i).materialName); %#ok<AGROW>
            layers(i).d   = app.layers(i).thickness_m;
        end

        params.top = top;
        params.bottom = bottom;
        params.layers = layers;
        params.freqMHz = str2double(get(app.edFreq, 'String'));
        params.angleDeg = str2double(get(app.edAngle, 'String'));
        params.incidentType = get(app.popIncident, 'Value'); % 1=P, 2=SV

        if isnan(params.freqMHz) || params.freqMHz <= 0
            error('Frequency must be a positive number in MHz.');
        end
        if isnan(params.angleDeg)
            error('Incident angle must be numeric.');
        end

        if params.incidentType == 2 && strcmpi(params.top.type,'fluid')
            error('Cannot launch an incident shear wave from a fluid half-space.');
        end

        % Validity checks for material velocities
        allMats = [{top}, {bottom}];
        for i = 1:numel(layers)
            allMats{end+1} = layers(i).mat; %#ok<AGROW>
        end
        for i = 1:numel(allMats)
            if allMats{i}.cL <= 0 || allMats{i}.cS <= 0 || allMats{i}.rho <= 0
                error('All media must have positive rho, cL, and cS.');
            end
        end
    end

    % ---------------------------------------------------------------------
    function x = buildSweepVector()
        xmin = str2double(get(app.edSweepMin, 'String'));
        xmax = str2double(get(app.edSweepMax, 'String'));
        n    = str2double(get(app.edSweepN, 'String'));
        if any(isnan([xmin xmax n])) || n < 2 || xmax <= xmin
            error('Invalid sweep settings. Need max > min and N >= 2.');
        end
        if xmin > 0 && xmax/xmin > 1e3 && xmin < 1e-3
            % likely log-scale use case
            x = logspace(log10(xmin), log10(xmax), round(n));
        else
            x = linspace(xmin, xmax, round(n));
        end
    end

    % ---------------------------------------------------------------------
    function results = sweepCases(params, x, mode)
        n = numel(x);
        results.mode = mode;
        results.x = x(:);
        results.RL = nan(n,1);
        results.RS = nan(n,1);
        results.TL = nan(n,1);
        results.TS = nan(n,1);
        results.PR = nan(n,2); % [P-like, S-like] reflected
        results.PT = nan(n,2); % [P-like, S-like] transmitted
        results.params = params;

        wb = waitbar(0, 'Running sweep...');
        cleaner = onCleanup(@() closeWaitbarSafe(wb));

        for i = 1:n
            switch mode
                case 'freq'
                    out = solveSingleCase(params, x(i), params.angleDeg, 1.0);
                case 'angle'
                    out = solveSingleCase(params, params.freqMHz, x(i), 1.0);
                case 'scale'
                    out = solveSingleCase(params, params.freqMHz, params.angleDeg, x(i));
                otherwise
                    error('Unknown sweep mode.');
            end
            results.RL(i) = out.RL;
            results.RS(i) = out.RS;
            results.TL(i) = out.TL;
            results.TS(i) = out.TS;
            results.PR(i,:) = out.powerReflected;
            results.PT(i,:) = out.powerTransmitted;
            if mod(i, max(1,round(n/100))) == 0 || i == n
                waitbar(i/n, wb);
            end
        end
    end

    % ---------------------------------------------------------------------
    function results = sweepThicknessWavelengthCases(params, dOverLambdaVals)
        n = numel(dOverLambdaVals);
        results.mode = 'd_over_lambda';
        results.x = dOverLambdaVals(:);
        results.RL = nan(n,1);
        results.RS = nan(n,1);
        results.TL = nan(n,1);
        results.TS = nan(n,1);
        results.PR = nan(n,2);
        results.PT = nan(n,2);
        results.params = params;

        if isempty(params.layers)
            error('Add at least one interior layer for a d/lambda sweep.');
        end

        % Use the first interior layer as the wavelength reference layer.
        refMat = effectiveMaterial(params.layers(1).mat);
        if params.incidentType == 1
            cRef = refMat.cL;
        else
            cRef = refMat.cS;
        end

        if ~isfinite(cRef) || cRef <= 0
            error('Reference wave speed for d/lambda sweep is invalid.');
        end

        f = params.freqMHz * 1e6;
        if ~isfinite(f) || f <= 0
            error('Frequency must be positive for a d/lambda sweep.');
        end

        d0 = params.layers(1).d;
        dOverLambda0 = d0 * f / cRef;
        if ~isfinite(dOverLambda0) || dOverLambda0 <= 0
            error('The baseline d/lambda value is invalid. Check the first layer thickness and reference wave speed.');
        end

        wb = waitbar(0, 'Running d/lambda sweep...');
        cleaner = onCleanup(@() closeWaitbarSafe(wb)); %#ok<NASGU>

        for i = 1:n
            scale = dOverLambdaVals(i) / dOverLambda0;
            out = solveSingleCase(params, params.freqMHz, params.angleDeg, scale);
            results.RL(i) = out.RL;
            results.RS(i) = out.RS;
            results.TL(i) = out.TL;
            results.TS(i) = out.TS;
            results.PR(i,:) = out.powerReflected;
            results.PT(i,:) = out.powerTransmitted;
            if mod(i, max(1,round(n/100))) == 0 || i == n
                waitbar(i/n, wb);
            end
        end
    end

    % ---------------------------------------------------------------------
    function closeWaitbarSafe(wb)
        if ishghandle(wb)
            close(wb);
        end
    end

    % ---------------------------------------------------------------------
    function out = solveSingleCase(params, freqMHz, angleDeg, thicknessScale)
        f = freqMHz * 1e6;
        omega = 2*pi*f;

        top = effectiveMaterial(params.top);
        bottom = effectiveMaterial(params.bottom);

        layers = params.layers;
        for ii = 1:numel(layers)
            layers(ii).mat = effectiveMaterial(layers(ii).mat);
            layers(ii).d = layers(ii).d * thicknessScale;
        end

        % Incident medium horizontal wavenumber k1 from chosen incident type
        theta = deg2rad(angleDeg);
        switch params.incidentType
            case 1 % P incidence
                cInc = top.cL;
                Ainc = [1; 0]; % [L+ ; S+ incident amplitudes]
            case 2 % SV incidence
                cInc = top.cS;
                Ainc = [0; 1];
            otherwise
                error('Invalid incident wave type.');
        end

        k1 = (omega / cInc) * sin(theta);

        % Normal incidence is a degenerate special case for the full 4x4
        % system because L/S subspaces decouple exactly. Handle it with
        % the appropriate 2x2 subproblem while keeping the general 4x4
        % formulation for oblique cases.
        if abs(k1) < 1e-12 * max(1, omega/cInc)
            [RL, RS, TL, TS, topAmps, botAmps, M] = solveNormalIncidence(top, layers, bottom, omega, params.incidentType);
        else
            % Build total transfer matrix through interior stack
            M = eye(4);
            for i = 1:numel(layers)
                mat = layers(i).mat;
                Dtop = fieldMatrix4x4(mat, omega, k1, 0);
                Dbot = fieldMatrix4x4(mat, omega, k1, layers(i).d);
                Li = Dbot / Dtop;
                M = Li * M;
            end

            D1 = fieldMatrix4x4(top, omega, k1, 0);
            Dn = fieldMatrix4x4(bottom, omega, k1, 0);

            % Unknown vector x = [R_L; R_S; T_L; T_S]
            incTop = [Ainc(1); 0; Ainc(2); 0];
            rhs = M * D1 * incTop;
            A = [M*D1(:,2), M*D1(:,4), -Dn(:,1), -Dn(:,3)];

            % More robust solve near singular cases
            if rcond(A) < 1e-12 || any(~isfinite(A(:))) || any(~isfinite(rhs(:)))
                xsol = pinv(A) * (-rhs);
            else
                xsol = A \ (-rhs);
            end

            RL = xsol(1); RS = xsol(2); TL = xsol(3); TS = xsol(4);
            topAmps = [Ainc(1); RL; Ainc(2); RS];
            botAmps = [TL; 0; TS; 0];
        end

        % Power flux based on traction * velocity
        incFlux = waveFlux(top, omega, k1, +1, params.incidentType);
        refLFlux = waveFlux(top, omega, k1, -1, 1);
        refSFlux = waveFlux(top, omega, k1, -1, 2);
        trnLFlux = waveFlux(bottom, omega, k1, +1, 1);
        trnSFlux = waveFlux(bottom, omega, k1, +1, 2);

        denom = abs(incFlux);
        if denom < 1e-20 || ~isfinite(denom)
            PRL = nan; PRS = nan; PTL = nan; PTS = nan;
        else
            PRL = abs(RL)^2 * abs(refLFlux) / denom;
            PRS = abs(RS)^2 * abs(refSFlux) / denom;
            PTL = abs(TL)^2 * abs(trnLFlux) / denom;
            PTS = abs(TS)^2 * abs(trnSFlux) / denom;
            if ~isfinite(PRL), PRL = nan; end
            if ~isfinite(PRS), PRS = nan; end
            if ~isfinite(PTL), PTL = nan; end
            if ~isfinite(PTS), PTS = nan; end
        end

        out = struct();
        out.freqMHz = freqMHz;
        out.angleDeg = angleDeg;
        out.k1 = k1;
        out.omega = omega;
        out.RL = RL;
        out.RS = RS;
        out.TL = TL;
        out.TS = TS;
        out.powerReflected = [PRL, PRS];
        out.powerTransmitted = [PTL, PTS];
        out.powerTotal = safeSum([PRL PRS PTL PTS]);
        out.topAmps = topAmps;
        out.bottomAmps = botAmps;
        out.M = M;
        out.params = params;
        out.thicknessScale = thicknessScale;
    end

    % ---------------------------------------------------------------------
    function [RL, RS, TL, TS, topAmps, botAmps, M] = solveNormalIncidence(top, layers, bottom, omega, incidentType)
        % At normal incidence, P and SV waves decouple exactly.
        % Use the relevant 2x2 subproblem embedded within the 4x4 framework.

        M = eye(4);

        if incidentType == 1
            % Longitudinal subspace uses rows [2 3], cols [1 2]
            Mt = eye(2);
            for i = 1:numel(layers)
                mat = layers(i).mat;
                Dtop = fieldMatrix4x4(mat, omega, 0, 0);
                Dbot = fieldMatrix4x4(mat, omega, 0, layers(i).d);
                Li = Dbot / Dtop;
                Mt = Li([2 3],[2 3]) * Mt;
                M = Li * M;
            end

            D1 = fieldMatrix4x4(top, omega, 0, 0);
            Dn = fieldMatrix4x4(bottom, omega, 0, 0);
            D1L = D1([2 3],[1 2]);
            DnL = Dn([2 3],[1 2]);

            rhs = Mt * D1L(:,1);
            A = [Mt * D1L(:,2), -DnL(:,1)];
            if rcond(A) < 1e-12 || any(~isfinite(A(:))) || any(~isfinite(rhs(:)))
                xsol = pinv(A) * (-rhs);
            else
                xsol = A \ (-rhs);
            end

            RL = xsol(1); TL = xsol(2);
            RS = 0; TS = 0;
            topAmps = [1; RL; 0; 0];
            botAmps = [TL; 0; 0; 0];

        else
            % Shear subspace uses rows [1 4], cols [3 4]
            Mt = eye(2);
            for i = 1:numel(layers)
                mat = layers(i).mat;
                Dtop = fieldMatrix4x4(mat, omega, 0, 0);
                Dbot = fieldMatrix4x4(mat, omega, 0, layers(i).d);
                Li = Dbot / Dtop;
                Mt = Li([1 4],[1 4]) * Mt;
                M = Li * M;
            end

            D1 = fieldMatrix4x4(top, omega, 0, 0);
            Dn = fieldMatrix4x4(bottom, omega, 0, 0);
            D1S = D1([1 4],[3 4]);
            DnS = Dn([1 4],[3 4]);

            rhs = Mt * D1S(:,1);
            A = [Mt * D1S(:,2), -DnS(:,1)];
            if rcond(A) < 1e-12 || any(~isfinite(A(:))) || any(~isfinite(rhs(:)))
                xsol = pinv(A) * (-rhs);
            else
                xsol = A \ (-rhs);
            end

            RS = xsol(1); TS = xsol(2);
            RL = 0; TL = 0;
            topAmps = [0; 0; 1; RS];
            botAmps = [0; 0; TS; 0];
        end
    end

    % ---------------------------------------------------------------------
    function mat = effectiveMaterial(mat)
        % For fluids, retain cS very small but positive so the full 4x4 algebra
        % remains usable, consistent with the practical workaround mentioned by Lowe.
        if strcmpi(mat.type, 'fluid')
            mat.cS = max(mat.cS, min(mat.cL, 1.0));
        end
    end

    % ---------------------------------------------------------------------
    function D = fieldMatrix4x4(mat, omega, k1, x)
        rho = mat.rho;
        alpha = mat.cL;
        beta  = mat.cS;

        C_a = verticalWavenumber((omega/alpha)^2 - k1^2);
        C_b = verticalWavenumber((omega/beta )^2 - k1^2);
        g_a = exp(1i * C_a * x);
        g_b = exp(1i * C_b * x);
        B = omega^2 - 2*beta^2*k1^2;

        D = [ ...
            k1*g_a,            k1/conjSafe(g_a),             C_b*g_b,            C_b/conjSafe(g_b); ...
            C_a*g_a,          -C_a/conjSafe(g_a),           -k1*g_b,             k1/conjSafe(g_b); ...
            1i*rho*B*g_a,      1i*rho*B/conjSafe(g_a),   2i*rho*k1*beta^2*C_b*g_b, -2i*rho*k1*beta^2*C_b/conjSafe(g_b); ...
            2i*rho*k1*beta^2*C_a*g_a, -2i*rho*k1*beta^2*C_a/conjSafe(g_a), 1i*rho*B*g_b, 1i*rho*B/conjSafe(g_b) ...
            ];

        % Replace 1/conj(exp(iCx)) with exp(-iCx) exactly/numerically
        D(1,2) = k1*exp(-1i*C_a*x);
        D(2,2) = -C_a*exp(-1i*C_a*x);
        D(3,2) = 1i*rho*B*exp(-1i*C_a*x);
        D(4,2) = -2i*rho*k1*beta^2*C_a*exp(-1i*C_a*x);

        D(1,4) = C_b*exp(-1i*C_b*x);
        D(2,4) =  k1*exp(-1i*C_b*x);
        D(3,4) = -2i*rho*k1*beta^2*C_b*exp(-1i*C_b*x);
        D(4,4) =  1i*rho*B*exp(-1i*C_b*x);
    end

    % ---------------------------------------------------------------------
    function val = conjSafe(z)
        if abs(z) < 1e-300
            val = complex(inf,0);
        else
            val = conj(z);
        end
    end

    % ---------------------------------------------------------------------
    function kz = verticalWavenumber(q)
        kz = sqrt(complex(q,0));
        % Choose branch so Im(kz) >= 0 for decaying evanescent behavior.
        if imag(kz) < 0
            kz = -kz;
        elseif abs(imag(kz)) < 1e-14 && real(kz) < 0
            kz = -kz;
        end
    end

    % ---------------------------------------------------------------------
    function flux = waveFlux(mat, omega, k1, direction, waveType)
        % direction: +1 downward traveling, -1 upward traveling
        % waveType: 1 = L, 2 = S
        x = 0;
        D = fieldMatrix4x4(mat, omega, k1, x);
        a = [0;0;0;0];
        if waveType == 1
            if direction > 0
                a(1) = 1;
            else
                a(2) = 1;
            end
        else
            if direction > 0
                a(3) = 1;
            else
                a(4) = 1;
            end
        end
        s = D*a;
        u1 = s(1); u2 = s(2); sigma22 = s(3); sigma12 = s(4);
        v1 = -1i*omega*u1;
        v2 = -1i*omega*u2;
        flux = -0.5 * real(sigma12*conj(v1) + sigma22*conj(v2));
    end

    % ---------------------------------------------------------------------
    function plotSingleRunBar(out, plotPower)
        cla(app.ax);
        if plotPower
            vals = [out.powerReflected, out.powerTransmitted];
            names = {'R_L power','R_S power','T_L power','T_S power'};
            bar(app.ax, vals);
            ylabel(app.ax, 'Power coefficient');
        else
            vals = abs([out.RL out.RS out.TL out.TS]);
            names = {'|R_L|','|R_S|','|T_L|','|T_S|'};
            bar(app.ax, vals);
            ylabel(app.ax, 'Amplitude magnitude');
        end
        set(app.ax, 'XTick', 1:4, 'XTickLabel', names);
        title(app.ax, sprintf('Single run at %.4g MHz, %.4g deg', out.freqMHz, out.angleDeg));
        ylim(app.ax, [0 max(1, 1.1*max(vals(~isnan(vals))+eps))]);
        grid(app.ax,'on');
    end

    % ---------------------------------------------------------------------
    function plotSweepResults(results, x, xlab, plotPower)
        cla(app.ax); hold(app.ax,'on');

        if plotPower
            Y = [results.PR(:,1), results.PR(:,2), results.PT(:,1), results.PT(:,2)];
            lgd = {'R_L power','R_S power','T_L power','T_S power'};
            ylabel(app.ax, 'Power coefficient');
        else
            Y = [abs(results.RL), abs(results.RS), abs(results.TL), abs(results.TS)];
            lgd = {'|R_L|','|R_S|','|T_L|','|T_S|'};
            ylabel(app.ax, 'Amplitude magnitude');
        end

        plotted = false;
        for jj = 1:size(Y,2)
            y = Y(:,jj);
            mask = isfinite(x(:)) & isfinite(y(:));
            if any(mask)
                plot(app.ax, x(mask), y(mask), 'LineWidth', 1.8);
                plotted = true;
            end
        end

        xlabel(app.ax, xlab, 'FontWeight', 'bold');
        title(app.ax, buildPlotTitle(results));
        grid(app.ax, 'on');
        box(app.ax, 'on');

        if plotted
            legend(app.ax, lgd, 'Location', 'best');
            ymax = max(Y(isfinite(Y)));
            if isempty(ymax) || ~isfinite(ymax)
                ymax = 1;
            end
            ylim(app.ax, [0, max(1, 1.05*ymax)]);
        else
            text(app.ax, 0.5, 0.5, 'No finite values were produced for this sweep.', ...
                'Units', 'normalized', 'HorizontalAlignment', 'center', ...
                'FontWeight', 'bold');
            ylim(app.ax, [0 1]);
            logMessage('No finite values were available to plot. Try amplitude output, a smaller angle, or a narrower sweep range.');
        end

        hold(app.ax,'off');
    end

    % ---------------------------------------------------------------------
    function ttl = buildPlotTitle(results)
        p = results.params;
        incStr = 'P';
        if p.incidentType == 2, incStr = 'SV'; end

        base = sprintf('%s incidence, top=%s, bottom=%s, layers=%d', ...
            incStr, p.top.name, p.bottom.name, numel(p.layers));

        if isfield(results, 'mode')
            switch lower(results.mode)
                case 'freq'
                    ttl = sprintf('%s | Frequency sweep', base);
                case 'angle'
                    ttl = sprintf('%s | Angle sweep', base);
                case 'scale'
                    ttl = sprintf('%s | Thickness scale sweep (d / d_0)', base);
                case 'd_over_lambda'
                    ttl = sprintf('%s | Thickness / wavelength sweep (d / \lambda)', base);
                otherwise
                    ttl = base;
            end
        else
            ttl = base;
        end
    end

    % ---------------------------------------------------------------------
    function printSingleRun(out)
        lines = {};
        lines{end+1} = 'Single-run result:';
        lines{end+1} = sprintf('  frequency = %.8g MHz', out.freqMHz);
        lines{end+1} = sprintf('  angle     = %.8g deg', out.angleDeg);
        lines{end+1} = sprintf('  k1        = %.8g %+.8gi 1/m', real(out.k1), imag(out.k1));
        lines{end+1} = sprintf('  R_L       = %.8g %+.8gi', real(out.RL), imag(out.RL));
        lines{end+1} = sprintf('  R_S       = %.8g %+.8gi', real(out.RS), imag(out.RS));
        lines{end+1} = sprintf('  T_L       = %.8g %+.8gi', real(out.TL), imag(out.TL));
        lines{end+1} = sprintf('  T_S       = %.8g %+.8gi', real(out.TS), imag(out.TS));
        lines{end+1} = sprintf('  reflected power    = [L %.6g, S %.6g]', out.powerReflected(1), out.powerReflected(2));
        lines{end+1} = sprintf('  transmitted power  = [L %.6g, S %.6g]', out.powerTransmitted(1), out.powerTransmitted(2));
        lines{end+1} = sprintf('  total tracked power= %.6g', out.powerTotal);
        set(app.txtLog, 'String', strjoin(lines, sprintf('\n')));
    end

    % ---------------------------------------------------------------------
    function showSingleRunCallback(~,~)
        if isempty(app.lastRun)
            logMessage('No previous run found.');
            return;
        end
        if isfield(app.lastRun, 'RL') && isscalar(app.lastRun.RL)
            printSingleRun(app.lastRun);
        else
            logMessage('Last run is a sweep, not a single run.');
        end
    end

    % ---------------------------------------------------------------------
    function saveFigureCallback(~,~)
        [file, path] = uiputfile('figure.png', 'Save current plot as PNG');
        if isequal(file,0), return; end
        exportgraphics(app.ax, fullfile(path,file), 'Resolution', 300);
        logMessage(['Saved figure to ', fullfile(path,file)]);
    end

    % ---------------------------------------------------------------------
    function saveDataCallback(~,~)
        if isempty(app.lastRun)
            logMessage('No data to save.'); return;
        end
        [file, path] = uiputfile('results.mat', 'Save results MAT file');
        if isequal(file,0), return; end
        results = app.lastRun; %#ok<NASGU>
        save(fullfile(path,file), 'results');
        logMessage(['Saved MAT data to ', fullfile(path,file)]);
    end

    % ---------------------------------------------------------------------
    function saveCSVCallback(~,~)
        if isempty(app.lastRun)
            logMessage('No data to save.'); return;
        end
        if ~(isfield(app.lastRun,'x'))
            logMessage('CSV export is intended for sweep results.'); return;
        end
        [file, path] = uiputfile('results.csv', 'Save results CSV file');
        if isequal(file,0), return; end
        T = table(app.lastRun.x, app.lastRun.RL, app.lastRun.RS, app.lastRun.TL, app.lastRun.TS, ...
            app.lastRun.PR(:,1), app.lastRun.PR(:,2), app.lastRun.PT(:,1), app.lastRun.PT(:,2), ...
            'VariableNames', {'x','RL','RS','TL','TS','PRL','PRS','PTL','PTS'});
        writetable(T, fullfile(path,file));
        logMessage(['Saved CSV data to ', fullfile(path,file)]);
    end

    % ---------------------------------------------------------------------
    function aboutCallback(~,~)
        msg = {
            'Model summary:'
            '  - 4x4 Thomson-Haskell / Lowe-style field matrix response solver'
            '  - isotropic elastic plane-strain layered media'
            '  - longitudinal and SV mode conversion included'
            '  - multilayer stack supported'
            '  - GUI asks user for materials, layers, half-spaces, wave type, frequency, angle, and sweep settings'
            ' '
            'Important limits:'
            '  - not a full global-matrix implementation'
            '  - not anisotropic'
            '  - not yet a modal / dispersion solver'
            '  - fluid handled using a very small shear speed so the 4x4 algebra can still be used'
            '  - transfer matrices can become ill-conditioned for very large frequency-thickness products'
            };
        msgbox(msg, 'About this model', 'help');
    end

    % ---------------------------------------------------------------------
    function s = safeSum(x)
        x = x(:);
        x = x(isfinite(x));
        if isempty(x)
            s = 0;
        else
            s = sum(x);
        end
    end

    % ---------------------------------------------------------------------
    function logMessage(msg)
        old = get(app.txtLog, 'String');
        if ischar(old), old = cellstr(old); end
        old{end+1} = msg;
        set(app.txtLog, 'String', old);
        drawnow;
    end

    % ---------------------------------------------------------------------
    function m = getMaterialByName(name)
        idx = find(strcmp({app.materials.name}, name), 1);
        if isempty(idx)
            error('Material not found: %s', name);
        end
        m = app.materials(idx);
    end
end
