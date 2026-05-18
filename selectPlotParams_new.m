function [param_string, param_marker, param_size, param_color] =...
    selectPlotParams_new(tissue_param,mapping)
paramsize2 = 24;
Blue=[0, 0.4470, 0.7410];
Red=[0.8500, 0.3250, 0.0980];
Purple=[0.4940, 0.1840, 0.5560];
Green=[0.4660, 0.6740, 0.1880];
if tissue_param==1
    param_string = 'T1 estimate';
    param_marker = '.--';
    param_size = paramsize2;
    param_color = Red;
elseif tissue_param ==2
    param_string = 'M0 estimate';
     param_marker = '.--';
     param_size = paramsize2;
     param_color = Green;
elseif tissue_param == 3
    param_string = 'T2* estimate';
    param_marker = '.--';
    param_size =paramsize2;
    param_color = Blue;
elseif tissue_param == 4
    param_string = 'All estimate';
    param_marker = '.--';
    param_size = paramsize2;
    param_color = [0 0 0];
end