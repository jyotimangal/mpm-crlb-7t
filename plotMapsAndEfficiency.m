function [efficiency_mat, flipAngles_mat, BWpp_mat] = ...
    plotMapsAndEfficiency(cell_matrix,...
    flipAngles,BWpp, TRspgr, plot_option, contour_opt, ...
    tissues,super_title,single_tissue_param,minmaxscale)
mapping = brewermap(10,"Dark2");
titlestring = [];
eff_opt = 0;
for tissue_param = tissues
    efficiency_mat(:,:,tissue_param) = cell2mat(cell_matrix(tissue_param));
    flipAngles_mat(:,:,:,tissue_param) = cell2mat(flipAngles(tissue_param));
    BWpp_mat(:,:,tissue_param) = cell2mat(BWpp(tissue_param));
end
nb_scale = 1:1:size(efficiency_mat,2);
figure
if plot_option == 1
    rows = 2; cols = 2;
    for tissue_param = tissues
        [param_string{tissue_param}, param_marker{tissue_param}, ...
            param_size{tissue_param}, param_color{tissue_param}] = ...
            selectPlotParams(tissue_param,mapping);
        titlestring =param_string{tissue_param};
        nx=1;
        subplot(rows,cols,tissue_param)
        sgtitle(super_title);
        col_mat = (col((efficiency_mat(:,:,tissue_param))));
        
        if nargin<10
            min_scale = min(col_mat(col_mat~=0));
            max_scale = max(col(efficiency_mat(:,:,tissue_param)));
        else
            min_scale = minmaxscale(1);
            max_scale = minmaxscale(2);
        end
        EfficiencyHeatmap((efficiency_mat(:,:,tissue_param)),...
            TRspgr(1,:),nb_scale,min_scale,max_scale,...
            titlestring,contour_opt,eff_opt);
    end

elseif plot_option ==2
    rows = 1;
    cols = 1;
    nx = 1;
    subplot(rows,cols,nx)
    col_mat = (col((efficiency_mat(:,:,single_tissue_param))));
   
    if nargin<10
        min_scale = min(col_mat(col_mat~=0));
        max_scale = max(col(efficiency_mat(:,:,tissue_param)));
    else
         min_scale = minmaxscale(1);
        max_scale = minmaxscale(2);
    end
    EfficiencyHeatmap((efficiency_mat(:,:,single_tissue_param)),...
        TRspgr(1,:),nb_scale,min_scale,max_scale,...
        titlestring,contour_opt,eff_opt);
end
end