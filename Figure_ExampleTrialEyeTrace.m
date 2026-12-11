% code to produce figure showing example trial with eye position trace. 
% code based on getRTalphaCorr.m
% P. Jendritza


sessID = 'Candlelight_240523_imec0';

addpath(genpath('ext'))
addpath analysis_connectivity


rndSessNum = str2double(strjoin(regexp(sessID, '\d', 'match'), ''));
rng(rndSessNum); % for reproducibility 

% load the spike data
[cfg, clu, spkMeta, nidaq, bhv, tr] = loadSession(sessID, 'RFbarMapTask'); 

nTrls = numel(tr.trNr);


%% get RT data from eye trace for each trial

figure('Color','w','Position',[100 100 900 400]); hold on;


for itr = 1:nTrls

thisFixP_x = tr.fixPosXY(1,itr); 
thisFixP_y = tr.fixPosXY(2,itr);

thisEye_x = tr.eyeData{itr}(:,1);
thisEye_y = tr.eyeData{itr}(:,2);


[thisEye_x, thisEye_y, blinkMask] = removeBlinksFromEye(thisEye_x, thisEye_y); % overwrite blinks with NaN

rewartT = bhv(itr).BehavioralCodes.CodeTimes(find(bhv(itr).BehavioralCodes.CodeNumbers==1));
if isempty(rewartT)
    rewartT = NaN;
end

mk10T = tr.mk10T(itr);
eyeStartT = tr.eyeStartT(itr);      
thisFixPtOnT = mk10T - eyeStartT;
thisFixPtOn_index = round(thisFixPtOnT * 1000);

thisRewardT = rewartT - eyeStartT;
% --- Parameters ---
thresholdDeg = 0.5;
trt.thresholdDeg = thresholdDeg;
minDurationSamples = 50;
trt.minDurationSamples = minDurationSamples;
minFixStart = round(thisFixPtOnT * 1000) + 50;  % enforce start after fix onset + 50 ms

% --- Compute deviation from fixation ---
xDist = abs(thisEye_x - thisFixP_x);
yDist = abs(thisEye_y - thisFixP_y);
isInFixWindow = (xDist < thresholdDeg) & (yDist < thresholdDeg);

% --- Find runs of fixation ---
isInFixWindow = isInFixWindow(:)';  % row vector for strfind
starts = strfind([0 isInFixWindow], [0 1]);
ends   = strfind([isInFixWindow 0], [1 0]);
durations = ends - starts + 1;

% --- Find first run after threshold time ---
validRunIdx = find(durations >= minDurationSamples & starts > minFixStart, 1, 'first');

if any(starts <= minFixStart)
    trt.eyeWasOnFixP_already_preStim(itr) = true;
else
    trt.eyeWasOnFixP_already_preStim(itr) = false;
end

% --- Return result ---
if ~isempty(validRunIdx)
    firstFixIdx = starts(validRunIdx);

    % Reject fixations preceded by or coinciding with a blink.
    if any(blinkMask(1:firstFixIdx))
        firstFixIdx = NaN;
    end

else
    firstFixIdx = NaN;
end


% Compute prestimulus eye position relative to the target.


this_medXeyepreStim = median(thisEye_x(1:thisFixPtOn_index)); % median eye position before the stim onset
this_medYeyepreStim = median(thisEye_y(1:thisFixPtOn_index)); % median eye position before the stim onset

this_medXeyepreStim_rel = this_medXeyepreStim-thisFixP_x; % median eye position before the stim onset relative to stim location 
this_medYeyepreStim_rel = this_medYeyepreStim-thisFixP_y; % median eye position before the stim onset relative to stim location 


col_xEye = [0.70 0.00 0.00];
col_yEye = [0.95 0.75 0.10];

% --- Plot relative to fixation onset ---
plotOpt = true;
if  this_medXeyepreStim_rel  <0 && itr==16  % or 49 or 283


    % time axis in seconds, relative to fix onset
    t_sec = ((1:numel(thisEye_x))/1000) - thisFixPtOnT;  % assuming eyeData is at 1 kHz

    % convert important times into same scale
    rewartT_rel   = (rewartT/1000) - thisFixPtOnT;   % reward time [s]
    firstFix_rel  = (firstFixIdx/1000) - thisFixPtOnT;  % detected fixation [s]

    hold off
    plot(t_sec, thisEye_x, 'color', col_xEye, 'LineWidth',2)
    hold on
    plot(t_sec, thisEye_y, 'color', col_yEye, 'LineWidth',2)

    % fixation window shading (±fllim around fixation point position)
    fllim = 0.5;
    fill([t_sec(1) t_sec(end) t_sec(end) t_sec(1)], ...
         thisFixP_y + [-fllim -fllim fllim fllim], ...
         col_yEye, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    fill([t_sec(1) t_sec(end) t_sec(end) t_sec(1)], ...
         thisFixP_x + [-fllim -fllim fllim fllim], ...
         col_xEye, 'FaceAlpha', 0.15, 'EdgeColor', 'none');

    % add text labels to the fixation windows (on left side of plot)
    xLeft = min(t_sec) + 0.02*range(t_sec);  % a bit right of axis

    %      'Color',[0 0.6 0], 'FontSize',8, 'HorizontalAlignment','left', 'VerticalAlignment','bottom');
    %      'Color',[0 0 0.8], 'FontSize',8, 'HorizontalAlignment','left', 'VerticalAlignment','top');

    % vertical markers
    xline(0, '--k', 'Stim. onset', 'Color',[0.2 0.2 0.2],'LineWidth',1.5); 
    if ~isnan(rewartT_rel),  xline(rewartT_rel, '--', 'Reward' ,'Color',[0.2 0.2 0.2],'LineWidth',1.5); end
    if ~isnan(firstFix_rel), xline(firstFix_rel,'--','RT','Color',[0.2 0.2 0.2],'LineWidth',1.5); end

    % --- set symmetric y limits based on largest excursion ---
    maxAbsEye = max([abs(thisEye_x(:)); abs(thisEye_y(:))]);  % largest abs value
    ylim([-maxAbsEye-2, maxAbsEye+2]);  % add ±4° margin

    xlabel('Time relative to stim. onset (s)')
    ylabel('Eye position (°)')
    title(['Trial ' num2str(itr)])
    legend({'Eye X','Eye Y'}, 'Location', 'northeast')
    legend boxoff
    xlim tight
    set(gcf,'Color','w');
    box off

set(gca,'TickDir','out','FontName','Helvetica','FontSize',12,'LineWidth',1.2,'Box','off')


 if this_medXeyepreStim_rel  <0  
drawnow
% pause

 end
end

% 
% if firstFixIdx>20000 % inspect long trials
%     pause


% pause

end

xxx= xlim;

%% save figure as pdf

figPath = 'figures';  % Figure PDF output directory.
exportgraphics(gcf, fullfile(figPath,'ExampleTrialEyeTrace.pdf'), 'ContentType','vector')
