function [efficiency_at_optim, FA_at_optim, BW_at_optim, TRspgr_at_optim,...
    efficiency_all_at_optim, TE_at_optim] = ...
    calculateOptimMatrix(efficiency_all,eff_to_calc,FA,...
    BWpp_all, modelType,TRspgr,sigma_expt,bandwidth_expt,tissue_all,x0,rf_pulse,fischer,displayFlag)
% dimensions: TR, #echoes, flipAngles,t2* ranges, tissue_parameter
%tissue_all = 4; % tissue from whose optimal point, parameters need to be used
numspgr = length(x0);
mapping = brewermap(10,"Set1");
[param_string{tissue_all}, param_marker{tissue_all}, ...
    param_size{tissue_all}, param_color{tissue_all}] = ...
    selectPlotParams(tissue_all,mapping);
abs_eff = abs(efficiency_all(:,:,tissue_all) - eff_to_calc);
[min_val, idx_min] = min(abs_eff(:));
[s1,s2] = ind2sub(size(efficiency_all(:,:,tissue_all)),idx_min); 
BW_at_optim= BWpp_all(s1,s2,tissue_all);
FA_at_optim = FA(s1,:,s2,tissue_all);
TRspgr_at_optim = TRspgr(s1);

%TRspgr_at_optim = TRspgr(s2);

efficiency_all_at_optim = efficiency_all(s1,s2,tissue_all);
for tissue_calc = [1 2 3 4]
    calc_eff = [TRspgr(s1) BWpp_all(s1,s2,tissue_all)...
        FA(s1,:,s2,tissue_all) tissue_calc];
    [efficiency_at_optim(tissue_calc), ~, ~, TE_at_optim(tissue_calc,:), ~] = ...
        calculatePreCostFunction(modelType,tissue_calc,...
    calc_eff, [], [], sigma_expt, bandwidth_expt,x0,rf_pulse,fischer,displayFlag,[]);
    %TE_at_optim_mat(tissue_calc,:) = cell2mat(TE_at_optim);
end