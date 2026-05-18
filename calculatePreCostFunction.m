% Description: Function that set up parameters before the cost function-builder function
% Returns: the efficiency, cov, flip angles given tissue parameter that
% needs to be estimated
%
% Jyoti Mangal

function [efficiency_out, fval_out, flipAngles_out, TEspgr_out, BWpp_out] = ...
    calculatePreCostFunction(modelType,tissue_param,...
    calc_eff_params, TRspgr, BWpp_input, sigma_expt, bandwidth_expt,x0,rf_pulse,fischer,displayFlag,initpoints)

load('C:/PhantomValidation/SPGR_signal_handles.mat')
mapping = brewermap(10,"Set1");
% sets the function handles for signal g and its derivates w.r.t. T1,T2 and M0
signal= @(t,s) func_signal(t(4),s(1),t(2),t(1),t(3),s(3),s(2));
dgdT1 = @(t,s) func_dgdT1(t(4),s(1),t(2),t(1),t(3),s(3),s(2));
dgdM0 = @(t,s) func_dgdM0(t(4),s(1),t(1),t(3),s(3),s(2));
dgdT2 = @(t,s) func_dgdT2(t(4),s(1),t(2),t(1),t(3),s(3),s(2));
numspgr = length(x0);
a = linspace(deg2rad(10), deg2rad(10), numspgr);
b = linspace(deg2rad(49), deg2rad(49),numspgr);
lb = 0 * ones(numspgr, 1); % lower bound of flip angle range
ub = deg2rad(60) * ones(numspgr, 1); % upper bound of the flip angle range
x = cell(numspgr, 1);  % Initialize cell array to store x variables
for i = 1:numspgr
    x{i} = a(i) + (b(i) - a(i)) * rand(initpoints, 1);  % Generate random values for each x variable
end
x0r = horzcat(x{:});  % Concatenate x variables into a single array
options = optimoptions('fmincon',...
    'SpecifyConstraintGradient',false,...
    'MaxFunctionEvaluations',Inf,...
    'Algorithm', 'sqp',...
    'Display','off',...
    'OptimalityTolerance',1e-6,...
    'StepTolerance',1e-6,...
    'MaxIterations',1e6,...
    'Useparallel',false);
[P, B1grid, histpeaksratio, Resolution, ~,~, ~]= ReturnTissueValues(modelType); % function returns tissue parameter values concatenated in 'P' depending on modeltype (invivo or phantom)
[param_string{tissue_param}, ~, ~, ~] = selectPlotParams(tissue_param,mapping); % returns the string of tissue param given the number val
if ~isempty(calc_eff_params) 
    % enter if calc_eff_params is non-empty - calc_eff_params has values when given flip angle, TR, bandwidth, and tissue parameter, the efficiency needs to be calculated
    TRspgr = calc_eff_params(1);
    BWpp_out = calc_eff_params(2);
    flipAngles_out= calc_eff_params(3:3+numspgr-1);
    tissue_param = calc_eff_params(3+numspgr);
    [TEspgr_out,~,~,~,~,~] = makeTEarray(BWpp_out,TRspgr,Resolution,rf_pulse);   
    new_cost_function = @(x) newCostFunctionInvivo(P,[x TRspgr ...
        TEspgr_out],numspgr,sigma_expt,BWpp_out,bandwidth_expt,...
        param_string{tissue_param},signal,dgdT1,dgdT2,dgdM0,B1grid,...
        histpeaksratio, fischer,displayFlag);
    fval_out = new_cost_function(flipAngles_out);
    efficiency_out = covToEfficiency(fval_out, TRspgr, numspgr);
else
    % enter if flip angle optimisation needs to be done
    for jj = 1:length(TRspgr)
        nb = 1;
        for kk = 1:length(BWpp_input)
            [TEspgr,~,~,~,~,~] = makeTEarray(BWpp_input(kk),...
                TRspgr(jj),Resolution,rf_pulse);
            if length(TEspgr) <2
                continue; % dont execute optimisation if less than 2 echoes
            end
            nbechoes(jj,kk) = length(TEspgr);
            if kk>1
                if nbechoes(jj,kk) <= nbechoes(jj,kk-1) 
                    % if the #echoes as the bandwidth increases (for a given TR) stays the same/or reduces, skip the iteration. keep looping till the number of echoes increases
                    % This is done to always pick the minimum bandwidth possible keeping TR and #echoes constant
                    continue
                end
            end
            % store #echo values in 2D matrix that have index handles jj and nb
            nbechoes_idx(jj,nb) =  nbechoes(jj,kk);
            TEspgr_out{jj,:,nbechoes_idx(jj,nb)} = TEspgr;
            BWpp_out(jj,nbechoes_idx(jj,nb)) = BWpp_input(kk);
            new_cost_function = @(x) newCostFunctionInvivo(P,[x TRspgr(jj) ...
                TEspgr],numspgr,sigma_expt,BWpp_input(kk),...
                bandwidth_expt,param_string{tissue_param},signal,...
                dgdT1,dgdT2,dgdM0, B1grid, histpeaksratio, fischer,displayFlag);
            for nn = 1:length(x0r)
                [flipAngles_out(jj,:,nbechoes_idx(jj,nb)),fval_out(jj,nbechoes_idx(jj,nb))] = ...
                    fmincon(new_cost_function,x0r(nn,:), [], [], [],[], lb, ub,...
                    [], options);
                efficiency_out(jj,nbechoes_idx(jj,nb))= ...
                    covToEfficiency(fval_out(jj,nbechoes_idx(jj,nb)),TRspgr(jj),numspgr);
                if efficiency_out(jj,nbechoes_idx(jj,nb))==Inf
                    continue
                else
                    break
                end
            end
        end
    end
end
