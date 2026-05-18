% Description: Function takes the model types and returns tissue parameter
% values, B1grid values etc depending on the type. 
% Two options: invivo and phantom
%
% Jyoti Mangal

function [P, B1grid, histpeaksratio, Resolution, T1grid, T2grid, PDgrid]...
    = ReturnTissueValues(modelType)
if strcmp(modelType,'invivo')
    T1grid = [1220 2132].*1e-3; % s
    T2grid = [10.8 48.9].*1e-3; % s
    
    % same /copied as phantom scaling
    scaling = 3300;
    PDgrid = [0.69 0.82].*scaling; % au
    
    % b1 values calculated over 5 subjects +1 repeat  = 6 sessions in total
    B1grid = [0.3948     0.57505     0.75529     0.93554      1.1158];
    % frequency of the b1 values appearing in the 6 B1+ maps
    histpeaksratio = [0.12188     0.35066           1     0.30637     0.12548];
    histpeaksratio = histpeaksratio./sum(histpeaksratio); % normalise the frequency (weights of B1+ factors)
    Resolution =  0.6e-3; %m

elseif strcmp(modelType,'invivo_uniformB1')
    T1grid = [1220 2132].*1e-3;
    T2grid = [10.8 48.9].*1e-3;
    scaling = 3300;
    PDgrid = [0.69 0.82].*scaling;
    B1grid = [1];
    histpeaksratio = [1];
    histpeaksratio = histpeaksratio./sum(histpeaksratio);
    Resolution = 0.6e-3;
elseif strcmp(modelType,'phantom')
    T1grid = [766, 567, 440].*1e-3; % s
    T2grid = [39, 27, 20].*1e-3; % s
    PDgrid = [1.0 1.0 1.0]; % au

    % scaled by experimental value. taking average of PD value in PD map
    % from each test tube for TR=35ms in dataset2
    scaling = 3300;
    PDgrid = [1.0 1.0 1.0].*scaling; % au

    B1grid = [1 1 1 1 1];
    histpeaksratio = [1 1 1 1 1]; 
    %normalise histpeaksratio
    histpeaksratio = histpeaksratio./sum(histpeaksratio);
    Resolution =  0.6e-3; %m
elseif strcmp(modelType,'potassium_muscle')
    T1grid = [5.3 5.7 6.1].*1e-3; % s
    T2grid = [1.4 1.45 1.5].*1e-3; % s
    PDgrid = [1.0 1.0 1.0]; % au
    B1grid = [1];
    % frequency of the b1 values appearing in the 6 B1+ maps
    histpeaksratio = [1];
    Resolution = [];
end
P = cat(1,T1grid,PDgrid,T2grid,ones(size(T1grid)));
