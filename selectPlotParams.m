function [param_string, param_marker, param_size, param_color] =...
    selectPlotParams(tissue_param,mapping)
paramsize1 = 8;
paramsize2 = 8;
if tissue_param==1
    param_string = 'T1';
    param_marker = 'pentagram';
    param_size = paramsize2;
    param_color = mapping(1,:);
elseif tissue_param ==2
    param_string = 'M0';
     param_marker = '^';
     param_size = paramsize2;
     param_color = mapping(2,:);
elseif tissue_param == 3
    param_string = 'T2*';
    param_marker = 'square';
    param_size =paramsize1;
    param_color = mapping(3,:);
elseif tissue_param == 4
    param_string = 'Overall';
    param_marker = 'o';
    param_size = paramsize2;
    param_color = mapping(4,:);
end