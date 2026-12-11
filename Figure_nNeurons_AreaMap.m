% Plot total neuron count per penetration across both animals.
% Marker size indicates the total number of recorded units, including units
% excluded from PPC analysis because of insufficient spike counts.

% load ppc data to get number of neurons
load(fullfile('data', 'poolData_ppc.mat'), ...
    "poolPPC")

% reload from svg

% load probe location data
load(fullfile('data', 'probeLocationData.mat'))

%%

% Match PPC sessions to recording locations

ppcSessID = string(poolPPC.sessID(~cellfun(@isempty,poolPPC.sessID)));
nUnitsTotal = poolPPC.nUnitsAllPerSess;

assert(numel(ppcSessID) == numel(nUnitsTotal), ...
    'Session IDs and unit-count vectors have different lengths.');

locSessID = string(sesProbeLocDataAll.sessionID);
xLoc = sesProbeLocDataAll.x_rel_mm_aligned;
yLoc = sesProbeLocDataAll.y_rel_mm_aligned;

[isMatched,locIdx] = ismember(ppcSessID,locSessID);

assert(all(isMatched), ...
    'Some PPC sessions could not be matched to recording locations.');

% Keep plotting inputs as row vectors

xData = xLoc(locIdx);
yData = yLoc(locIdx);
zData = nUnitsTotal;

xData = xData(:)';
yData = yData(:)';
zData = zData(:)';

sel_1 = contains(ppcSessID,'Candlelight');
sel_2 = contains(ppcSessID,'Coal');

sel_1 = sel_1(:)';
sel_2 = sel_2(:)';

blue_color = [65,105,225]/255;
red_color  = [220,20,60]/255;

maxMarkerSize = 130;
minMarkerSize = 5;

% Compute axis limits exactly as in plot2DsessScatter

paddingFactor = 0.08;

axCenter = mean([ ...
    minmax([xData(sel_1),xData(sel_2)]); ...
    minmax([yData(sel_1),yData(sel_2)])],2);

maxAx = max(diff([ ...
    minmax([xData(sel_1),xData(sel_2)]); ...
    minmax([yData(sel_1),yData(sel_2)])],1,2)) ...
    / 2 * (1+paddingFactor);

% Load area boundaries

load(fullfile('data', 'RecLoc_Coal_21072026_areaMapData.mat'))

nAreaOutlines = numel(areaMapData.AreaID);

% Area-label positions

shiftYco = 0;

areaMapData.AreaID_textLoc_x{1} = 1;
areaMapData.AreaID_textLoc_y{1} = 1.0 + shiftYco;

areaMapData.AreaID_textLoc_x{2} = 1.5;
areaMapData.AreaID_textLoc_y{2} = -0.5 + shiftYco;

areaMapData.AreaID_textLoc_x{3} = 2.0;
areaMapData.AreaID_textLoc_y{3} = -1.6 + shiftYco;

areaMapData.AreaID_textLoc_x{4} = 0.046;
areaMapData.AreaID_textLoc_y{4} = -0.02 + shiftYco;

areaMapData.AreaID_textLoc_x{5} = -1.1;
areaMapData.AreaID_textLoc_y{5} = 1.19 + shiftYco;

areaMapData.AreaID_textLoc_x{6} = NaN;
areaMapData.AreaID_textLoc_y{6} = NaN;

areaMapData.AreaID_textLoc_x{7} = -1;
areaMapData.AreaID_textLoc_y{7} = -0.9 + shiftYco;

areaMapData.AreaID_textLoc_x{8} = -1.88;
areaMapData.AreaID_textLoc_y{8} = 0.54;

areaMapData.AreaID_textLoc_x{9} = NaN;
areaMapData.AreaID_textLoc_y{9} = NaN;

areaMapData.AreaID_textLoc_x{10} = 0.4146;
areaMapData.AreaID_textLoc_y{10} = -1.4850 + shiftYco;

areaMapData.AreaID_textLoc_x{11} = NaN;
areaMapData.AreaID_textLoc_y{11} = NaN;

areaMapData.AreaID_textLoc_x{12} = NaN;
areaMapData.AreaID_textLoc_y{12} = NaN;

% Scale neuron counts to marker sizes exactly as before

if max(zData) == min(zData)
    error('Data has no variation. Cannot scale.')
end

zData_scaled = ...
    (zData-min(zData)) / (max(zData)-min(zData)) ...
    * (maxMarkerSize-minMarkerSize) + minMarkerSize;

nPenetrations = sum(~isnan(zData_scaled));
nNeuronsTotal = sum(zData,'omitnan');

% Three panels replace the original subplot positions 3, 4, and 5.
% Figure width is reduced proportionally so individual panel size stays similar.

figure( ...
    'Name','Total units per penetration', ...
    'Position',[100 200 750 400], ...
    'Color','w');

% Pooled-animal penetration map

subplot(1,3,1)
hold on

for iA = 1:nAreaOutlines
    plot( ...
        areaMapData.x_rel_mm{iA}, ...
        areaMapData.y_rel_mm{iA}, ...
        'Color',[0 0 0 0.1], ...
        'LineWidth',1.0, ...
        'HandleVisibility','off');
end

hCandlelight = scatter( ...
    xData(sel_1), ...
    yData(sel_1), ...
    zData_scaled(sel_1), ...
    red_color, ...
    'filled', ...
    'MarkerFaceAlpha',0.8);

hCoal = scatter( ...
    xData(sel_2), ...
    yData(sel_2), ...
    zData_scaled(sel_2), ...
    blue_color, ...
    'filled', ...
    'MarkerFaceAlpha',0.8);

axis equal
xlim(axCenter(1)+[-maxAx,maxAx])
ylim(axCenter(2)+[-maxAx,maxAx])

box on
set(gca,'TickDir','out')

xlabel('M-L coordinate (mm)')
ylabel('A-P coordinate (mm)')

title({ ...
    ['n = ' num2str(nPenetrations) ' penetrations'], ...
    ['n = ' num2str(nNeuronsTotal) ' neurons total']})

legend( ...
    [hCandlelight,hCoal], ...
    {'Marmoset A','Marmoset O'}, ...
    'Location','northoutside')

legend boxoff

ax = gca;

ax.XTick = [];
ax.YTick = [];
ax.XLabel.String = '';
ax.YLabel.String = '';

box off

xl = xlim;
yl = ylim;

rectangle( ...
    'Position',[xl(1), yl(1), diff(xl), diff(yl)], ...
    'EdgeColor','k', ...
    'LineWidth',0.1);

scaleLength = 1;  % mm
xStart = xl(1) + 0.08*diff(xl);
yStart = yl(1) + 0.08*diff(yl);

plot([xStart, xStart + scaleLength], ...
     [yStart, yStart], ...
     'k', ...
     'LineWidth',2, ...
     'HandleVisibility','off');


% Marker-size legend

subplot(1,3,2)
cla
hold on

nStepsScale = 6;

svs = round(linspace( ...
    min(zData), ...
    max(zData), ...
    nStepsScale));

svs_scaled = round(linspace( ...
    min(zData_scaled), ...
    max(zData_scaled), ...
    nStepsScale));

% Legend heading
text(0, numel(svs)+1.2, ...
    {'Number of units', ''}, ...
    'HorizontalAlignment','center', ...
    'FontSize',9);

for isc = 1:numel(svs)

    scatter( ...
        0, ...
        isc, ...
        svs_scaled(isc), ...
        'k', ...
        'filled', ...
        'MarkerFaceAlpha',0.5);

    % Show only the number beside each circle
    text(0, isc, ...
        ['    ' num2str(svs(isc))], ...
        'FontSize',7, ...
        'VerticalAlignment','middle');
end

axis padded
axis equal
axis square

ylim([-2,numel(svs)+2])

axis off


% Cortical-area map

subplot(1,3,3)
hold on

for iA = 1:nAreaOutlines

    fill( ...
        areaMapData.x_rel_mm{iA}, ...
        areaMapData.y_rel_mm{iA}, ...
        areaMapData.assignedColor{iA}, ...
        'EdgeColor','none', ...
        'FaceAlpha',0.3);
end

for iA = 1:nAreaOutlines

    plot( ...
        areaMapData.x_rel_mm{iA}, ...
        areaMapData.y_rel_mm{iA}, ...
        'Color',[0 0 0 0.1], ...
        'LineWidth',1.0);
end

for iA = 1:nAreaOutlines

    text( ...
        areaMapData.AreaID_textLoc_x{iA}, ...
        areaMapData.AreaID_textLoc_y{iA}, ...
        areaMapData.AreaID{iA}, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'FontSize',7);
end

xlabel('M-L coordinate (mm)')
ylabel('A-P coordinate (mm)')

legend off

axis equal
xlim(axCenter(1)+[-maxAx,maxAx])
ylim(axCenter(2)+[-maxAx,maxAx])

box on
set(gca,'TickDir','out')

ax = gca;

ax.XTick = [];
ax.YTick = [];
ax.XLabel.String = '';
ax.YLabel.String = '';

box off

xl = xlim;
yl = ylim;

rectangle( ...
    'Position',[xl(1), yl(1), diff(xl), diff(yl)], ...
    'EdgeColor','k', ...
    'LineWidth',0.1);


scaleLength = 1;  % mm
xStart = xl(1) + 0.08*diff(xl);
yStart = yl(1) + 0.08*diff(yl);

plot([xStart, xStart + scaleLength], ...
     [yStart, yStart], ...
     'k', ...
     'LineWidth',2, ...
     'HandleVisibility','off');


%% save figure  

figPath = 'figures';  % Figure PDF output directory.

fullFigname = ['Figure_nNeurons_AreaMap' '.pdf'];
set(gcf,'Color','w')   % ensure white background

exportgraphics(gcf, fullfile(figPath,fullFigname), ...
    'ContentType','vector', ...
    'BackgroundColor','white')


%% Count recording penetrations and recording sessions
validPen = ~isnan(zData) & strlength(ppcSessID) > 0;

penetrationID = ppcSessID(validPen);
sessionID = regexprep(penetrationID,'_imec[0-9]+$','');

nPenetrations = numel(unique(penetrationID));
nSessions = numel(unique(sessionID));
nNeuronsTotal = sum(zData(validPen),'omitnan');

% Counts separately for each animal
isA = contains(penetrationID,'Candlelight');
isO = contains(penetrationID,'Coal');

nPenetrations_A = numel(unique(penetrationID(isA)));
nPenetrations_O = numel(unique(penetrationID(isO)));

nSessions_A = numel(unique(sessionID(isA)));
nSessions_O = numel(unique(sessionID(isO)));

fprintf('\nDataset summary\n')
fprintf('Total:    %d sessions, %d penetrations, %d neurons\n', ...
    nSessions,nPenetrations,nNeuronsTotal)
fprintf('Monkey A: %d sessions, %d penetrations\n', ...
    nSessions_A,nPenetrations_A)
fprintf('Monkey O: %d sessions, %d penetrations\n', ...
    nSessions_O,nPenetrations_O)
