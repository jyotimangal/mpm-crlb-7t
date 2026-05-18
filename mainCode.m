% Description: Main code script that does the CRLB-based optimisation of flip angles, TR and
% TE/#TE for a multi-echo GRE protocol
%
% Jyoti Mangal

clear
setDefaults()
%%
% Set the tissue parameter grids 
% in this case white matter and gray matter tissues are considered - but
% can be changed accroding to tissue under consideration
modelType = ['invivo'];
rf_pulse = 2; % type of RF pulse used - 1: slab-selective, 2: non-selective

%%
sigma_expt = 6.05; % sigma_expt is the noise standard deviation for a fixed experimental scan
bandwidth_expt = 420; % bandwidth_expt is the bandwidth corresponding to the noise std deviation of the experimental scan
calc_eff_params = []; %calc_eff_params has values when given flip angle, TR, bandwidth, and tissue parameter, the efficiency needs to be calculated
% order of elements of calc_eff_params is [TR BWpp FAs tissue_param]
x0 = deg2rad([10,10,49]); % initial guess estimate for the fmincon function that optimised the flip angles
x0 = deg2rad([4,28]); % x0 is a 2 element grid if 2 flip angles are to be optimised etc.
TRspgr = [10:1:40].*1e-3; % grid of TR values over which the flip angle optimisation needs to be done
BWpp_input = [450:5:1000]; % grid of bandwidth values over which flip angle optimisation needs to be done
tissues = 1:4; % tissues grid corresponds to the tissues for which optimisation needs to be performed - generally 1 to 4 corresponding to T1,PD,T2* and all together 
fischer = 'T1_M0_T2s';
disp('Are you sure about running code?')
displayFlag= 0;
initpoints=10;
keyboard
tic
[efficiency, fval, flipAngles, BWpp] =  ...
    calculateParforTissues(modelType,...
    calc_eff_params, tissues, TRspgr, BWpp_input,  sigma_expt, bandwidth_expt,...
    x0,rf_pulse,fischer,displayFlag,initpoints); % function calculates the optimal flip angle for maximal efficiency
t1 = toc;
disp(['Time taken to perform optimization: ', num2str(t1/60), ' minutes'])

%% for phantom, scale fval by experimental PD values

%% save workspace in matlab
%% Plot the efficiency as a grid
contour_opt = 0;
minmax = [0.0  0.1]; % for efficiency
%minmax = [100 500]; % for fval
single_tissue_param = 4; % this sleects the tissue that corresponds to the opimal flip angles i think
plot_option = 2; % 2 plots individual cases
[efficiency_mat, flipAngles_mat, BWpp_mat] = ...
    plotMapsAndEfficiency(efficiency,...
    flipAngles,BWpp, TRspgr, plot_option, contour_opt,tissues,...
    'Efficiency (a.u.)',single_tissue_param,minmax);

%%
efficiency_fraction = {};
for idx = 1:4
    [~,efficiency_fraction{idx}] = find_max_efficiencies(efficiency_mat,TRspgr,idx);
end
[~, ~, ~] = ...
    plotMapsAndEfficiency(efficiency_fraction,...
    flipAngles,BWpp, TRspgr, plot_option, contour_opt,tissues,...
    'Normalized efficiency (a.u.)',single_tissue_param,[7 100]);
%% Plor other sequence parameters like the Bw and flip angle as a grid
plot_option = 2; % 2 plots joint estimation case;
for j = 1:numel(flipAngles)
    tempvar = rad2deg(flipAngles{j});
    FlipAngle1{j} = squeeze(tempvar(:,1,:));
    FlipAngle2{j} = squeeze(tempvar(:,2,:));
end
% 1 plots individual cases alongwith maps and histograms (max m_range allowed is 3)
plot_matrix = BWpp;super_title = 'Bandwidth (Hz/px)'; % choose this to display the bandwidth plot
%plot_matrix = FlipAngle1;super_title = '\alpha_1 (deg)'; % choose to display the FA1 plot
%plot_matrix = FlipAngle2;super_title = '\alpha_2 (deg)'; % choose to display the FA2 plot
[~, ~, ~] = ...
    plotMapsAndEfficiency(plot_matrix,...
    flipAngles,BWpp, TRspgr, plot_option, contour_opt,tissues,super_title,single_tissue_param);
%%
% plot_option = 2; % 2 plots joint estimation case;
% % 1 plots individual cases alongwith maps and histograms (max m_range allowed is 3)
% [~, ~, ~] = ...
%     plotMapsAndEfficiency(BWpp,...
%     flipAngles,BWpp, TRspgr, plot_option, contour_opt,tissues);
% hold on
% title('Bandwidth Hz/Px')
%% THIS OR...
numspgr = length(x0);
clear sorted_pos_perc
displayFlag= 0;
pos_perc = find_max_efficiencies(efficiency_mat,TRspgr,single_tissue_param);
eff_to_calc = flipud(pos_perc(:,3))';
for v = 1:length(eff_to_calc)
clear TE_at_optim_mat
[efficiency_at_optim(v,:), FA_at_optim(v,:), BW_at_optim(v),...
    TRspgr_at_optim(v), efficiency_all_at_optim(v), TE_at_optim_mat(v,:,:)] = ...
    calculateOptimMatrix(efficiency_mat,eff_to_calc(v),flipAngles_mat,...
    BWpp_mat, modelType,TRspgr,sigma_expt,bandwidth_expt,single_tissue_param,x0,rf_pulse,fischer,displayFlag);
disp(['FA = ',num2str(rad2deg(FA_at_optim(v,1:numspgr))),...
    ': BW per pixel = ', num2str(BW_at_optim(v)), ...
    ': No. of TEs = ', num2str(length(TE_at_optim_mat(v,1,:))),...
    ': TR = ', num2str(TRspgr_at_optim(v)), ...
    ': joint efficiency is ',...
    num2str(efficiency_all_at_optim(v))]);
disp(['TEs = ', num2str(round(squeeze(TE_at_optim_mat(v,1,:).*1e+3)',2)), 'ms']);
disp(['Efficiency of T1, PD and T2*: ', num2str(efficiency_at_optim(v,1)),...
    ', ', num2str(efficiency_at_optim(v,2)), ' and ', num2str(efficiency_at_optim(v,3))]);
disp(' ')
CoV_at_optim(v,:) = EfficiencyToCoV(efficiency_at_optim(v,:),numspgr,TRspgr(v));
CoV_all_at_optim(v) = EfficiencyToCoV(efficiency_all_at_optim(v),numspgr,TRspgr(v));
end
%%
figure
end_TR = length(TRspgr);
%end_TR = 60e-3;
fracJoinPlot1 = 3;
IncremPlot1 = 2;
fracJoinPlot2 = 1;
IncremPlot2 = 5;
IncremPlot3 = 10;
%normalisedFlag = 1;ylims = [0 110];
normalisedFlag = 0;ylims = [0 700];
plot_idx = [1:IncremPlot1:round(end_TR/fracJoinPlot1) ...
    round(end_TR/fracJoinPlot1)+IncremPlot1:IncremPlot2:round(end_TR/fracJoinPlot2) ...
    round(end_TR/fracJoinPlot2):IncremPlot3:end_TR];
plot_idx = 1:3:end_TR;
xlims = [TRspgr(1) TRspgr(end)].*1e+3;
TRspgr_temp = TRspgr(plot_idx);
efficiency_mat_temp = efficiency_mat(plot_idx,:,:);
single_tissue_param = 1:4;
for i = length(single_tissue_param):-1:1
pos_perc_temp = find_max_efficiencies(efficiency_mat_temp,TRspgr_temp,single_tissue_param(i));
lineplot_efficiency(pos_perc_temp,single_tissue_param(i),normalisedFlag,ylims,xlims), hold on
end
%%
single_tissue_param = 1:4;
figure
idxTemp= find(TRspgr == 0.020);
for i =1:length(single_tissue_param)
    [effValues, bwValues] = lineplot_efficiency_TEs(efficiency_mat,BWpp,idxTemp,...
    single_tissue_param(i));
end
%%
single_tissue_param = 4;
eff_to_calc = effValues(effValues>0);
for v = 1:length(eff_to_calc)
clear TE_at_optim_mat
[efficiency_at_optim(v,:), FA_at_optim(v,:), BW_at_optim(v),...
    TRspgr_at_optim(v), efficiency_all_at_optim(v), TE_at_optim_mat(v,:,:)] = ...
    calculateOptimMatrix(efficiency_mat,eff_to_calc(v),flipAngles_mat,...
    BWpp_mat, modelType,TRspgr,sigma_expt,bandwidth_expt,single_tissue_param,x0,rf_pulse,fischer,displayFlag);
disp(['FA= ',num2str(rad2deg(FA_at_optim(v,1:numspgr))),...
    ': BW per pixel = ', num2str(BW_at_optim(v)), ...
    ': No. of TEs = ', num2str(length(TE_at_optim_mat(v,:,:))),...
    ': TR = ', num2str(TRspgr_at_optim(v)), ...
    ': joint efficiency is ',...
    num2str(efficiency_all_at_optim(v))]);
disp(['TEs = ', num2str(round(squeeze(TE_at_optim_mat(v,1,:).*1e+3)',2)), 'ms'])
disp(['Efficiency of T1, PD and T2*: ', num2str(efficiency_at_optim(v,1)),...
    ', ', num2str(efficiency_at_optim(v,2)), ' and ', num2str(efficiency_at_optim(v,3))])
disp(' ')
CoV_at_optim(v,:) = EfficiencyToCoV(efficiency_at_optim(v,:),numspgr,TRspgr(v));
CoV_all_at_optim(v) = EfficiencyToCoV(efficiency_all_at_optim(v),numspgr,TRspgr(v));
end
%%

% plot_idx = [1:IncremPlot1:round(end_TR/fracJoinPlot1) ...
%     round(end_TR/fracJoinPlot1)+IncremPlot1:IncremPlot2:round(end_TR/fracJoinPlot2) ...
%     round(end_TR/fracJoinPlot2):IncremPlot3:end_TR];
plot_idx = 1:1:end_TR;
efficiency123 = efficiency_at_optim(plot_idx,:);
CoV123 = CoV_at_optim(plot_idx,:);
efficiency4 = efficiency_all_at_optim(plot_idx);
CoV4 = CoV_all_at_optim(plot_idx);
TR1234 = TRspgr_at_optim(plot_idx);

mapping = brewermap(4, 'Dark2');
linewidth = 1.2;
markersize = 30;
linestyle = '.';
figure
subplot(1,2,1)
for i = 1:3
    [param_string{i},  param_marker{i}, param_size{i}, param_color{i}] = ...
        selectPlotParams(i,mapping);
    plot((TR1234)*1e+3, CoV123(:,i),linestyle ,...
        'MarkerSize',param_size{i}, 'Color', [0 0 0],'Marker',param_marker{i},...
        'LineWidth', linewidth,'DisplayName',[': Tissue = ', param_string{i}]), hold on
end
[param_string{4},  param_marker{4}, param_size{4}, param_color{4}] = ...
        selectPlotParams(4,mapping);
plot((TR1234)*1e+3, CoV4, linestyle ,...
    'MarkerSize',param_size{4}, 'Color', [0 0 0],'Marker',param_marker{4},...
        'LineWidth', linewidth,'DisplayName',...
    [': Tissue = ', 'All']), hold on
legend show
xlabel('TR (ms)')
ylabel('Coefficient of Variation (CoV) (unit)')
title('Coefficiency of Variation')
grid on
subplot(1,2,2)
for i = 1:3
    [param_string{i}, ~, ~, ~] = ...
        selectPlotParams(i,mapping);
    plot((TR1234')*1e+3, efficiency123(:,i),linestyle ,...
            'MarkerSize',param_size{i}, 'Color', [0 0 0],'Marker',param_marker{i},...
        'LineWidth', linewidth,...
        'DisplayName',...
        [': Tissue = ', param_string{i}]), hold on
end
plot((TR1234)*1e+3, efficiency4, linestyle ,...
        'MarkerSize',param_size{4}, 'Color', [0 0 0],'Marker',param_marker{4},...
        'LineWidth', linewidth,...
    'DisplayName',...
    [': Tissue = ', 'All']), hold on
legend show
xlabel('TR (ms)')
ylabel('Efficiency (unit)')
title('Efficiency ')
grid on

