% Description: Function mainly to run the parfor loop over tissue parameters that need
% to be estimated - usually more than 1 - so to ultimately speed up
% computation.
% Output: Returns the efficiency, cov, optimal flip angles and bandwidth for each
% tissue type being estimated
%
% Jyoti Mangal

function [efficiency, fval, flipAngles, BWpp] =  ...
    calculateParforTissues(modelType, ...
   calc_eff_params, tissues, TRspgr, BWpp_input, sigma_expt, bandwidth_expt,x0,rf_pulse,fischer,displayFlag,initpoints)

for tissue_param = tissues % parfors over all tissue types to calculate efficiency of each tissue - usually grid of 1 to 4 corresponding to T1,PD,T2*and all the tissues
    disp(['------------tissue = ',num2str(tissue_param), '-------------'])
    [efficiency_cell,fval_cell,...
        flipAngles_cell,~, BWpp_cell]...
        = calculatePreCostFunction(modelType, tissue_param, ...
        calc_eff_params, TRspgr, BWpp_input,sigma_expt, bandwidth_expt, x0,rf_pulse,fischer,displayFlag,initpoints); % function that set up parameters before the cost function-builder function
    efficiency{:,tissue_param} = efficiency_cell; 
    fval{:,tissue_param} = fval_cell;
    flipAngles{:,tissue_param} = flipAngles_cell;
    BWpp{:,tissue_param} = BWpp_cell;
end
