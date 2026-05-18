% Descrition: Function takes input argument efficiency lets say as a 3D
% grid with dimensions nTR x Echs x Tissueparam and calculates the
% maximum efficiency in the grid. Returns effeiciency grid as a perfecntage
% fraction (of the maximum) grid and the indices in the efficiency grid
% corresponding to each TR.
%
% Jyoti Mangal

function [position_maximum,percentage_efficiency] = find_max_efficiencies(efficiency_mat, TRspgr,tissue_all)
efficiency_all = squeeze(efficiency_mat(:,:,tissue_all));
max_efficiency = max(efficiency_all,[],'all');
percentage_efficiency = (efficiency_all.*100)./max_efficiency;

% added by Jm temporairily on 20/12/23
% percentage_efficiency = max_efficiency;

for i = 1:size(efficiency_all,1) %loop over TR dimension
    [max_1(i), idx_1(i)] = max(efficiency_all(i,:));
end
position_maximum = [TRspgr(1:1:end)'.*1e+3, idx_1(1:1:end)', max_1(1:1:end)'];