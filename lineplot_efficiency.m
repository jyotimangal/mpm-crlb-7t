function [y_axis, bw_axis] = lineplot_efficiency(pos_perc_temp,tissue_for_percentage_diff,perc_on,ylims,xlims)

mapping = brewermap(4, 'Greys');
mapping = mapping(4,:).*ones(4,3);
TR = pos_perc_temp(:,1);
perc_on_string = [];
yplot = pos_perc_temp(:,3);
if perc_on
    ymax = max(yplot);
    yplot_ax = yplot.*100./ymax;
    perc_on_string= 'Normalised';
else
    yplot_ax = yplot;
end
[paramstring, parammarker,paramsize, paramcolor] =...
    selectPlotParams_new(tissue_for_percentage_diff,mapping);
plot(TR, yplot_ax, parammarker,...
     'MarkerSize', paramsize,...
    'LineWidth',1.2, ...
    'Color', paramcolor,...
    'MarkerEdgeColor',paramcolor,...
    'MarkerFaceColor','none',...
    'DisplayName',[num2str(paramstring)])
ylim([ylims])
xlim([xlims])
ylabel([perc_on_string,' Efficiency '])
xlabel('TR (ms)')
legend show
legend('Location','best')
hold on
grid on