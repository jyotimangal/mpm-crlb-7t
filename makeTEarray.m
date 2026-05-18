% Function returns the TE grid given bandwidth per pixel, TR, resolution
% and the type of RF pulse, RF pulse = 2 corresponds to non-selective
%
% Jyoti Mangal
function [TEspgr,halfBW,ROgradient,Tacq,delTE,ROramp] = makeTEarray(BWpp,TRspgr,Resolution,rf_pulse)

%load('PrephaseDuraFromBWfit.mat') % loads the fitting object PrephaseDuraFromBWfit
load('FirstTEFromBWfit.mat') % loads the fitting object PrephaseDuraFromBWfit
load('FirstTEFromBWfit_ss.mat') % loads the fitting object PrephaseDuraFromBWfit
load('TRminusLastTEfromBWfit_ss.mat') % loads the fitting object PrephaseDuraFromBWfit

 % loads the fitting object for slice selective fitting
%RFPulseDur = 100/2; % in us - 50us assuming normal RF pulse
%prephaseDura = PrephaseDuraFromBWfit(BWpp); % in us - calculates the duration of the prephaser gradient applied right after the pulse given the bandwidth - is usually 1 flat top + ramp OR half of the whole gradient
%prephaseRamp = 210; % us - assuming ramp duration of the prephaser
Lx = 0.256; % in m as FOV is usually 256 mm
ROpoints = Lx/Resolution; % number of readout data points
gamma = 42.58*1e+6; %Hz/T for gyromagnetic ratio
halfBW = (BWpp*ROpoints)/2; % half BW calculation in Hz
Tacq = ROpoints/(2*halfBW); % time of acqusition i.e. readout flat-top in s
ROgradient = (2*halfBW)/(gamma*Lx); % in T/m - readout gradient amplitude value
SRmax = 100; %in T/m/s - slew rate of the gradient
ROramp = ROgradient/SRmax; % in s - ramp duration of the readout gradient
%TE1 = RFPulseDur*1e-6 + prephaseDura*1e-6 + prephaseRamp*1e-6 + ROramp + Tacq/2; % calculation of 1st echo time TE1


% /\_______________________________/\_______ RF pulse
%
%    __                                __
% __/  \______________________________/  \___ Prephase gradient
%
%        ____        ____
%_______/    \      /    \____________________ Readout gradient
%             \____/
%                              ____
%_____________________________/    \__________ Rewinder at the end
%

delTE = Tacq + 2*ROramp; % calculate delta TE 
if rf_pulse == 1
    TE1 = FirstTEFromBWfit_ss(BWpp).*1e-3;
    %TEspgr = TE1:delTE:TRspgr-(Tacq/2)+ROramp-(3e-3);
    TEspgr = TE1:delTE:(TRspgr-2.85e-3-Tacq/2);
elseif rf_pulse == 2
    TE1 = FirstTEFromBWfit(BWpp).*1e-3;
    TEspgr = TE1:delTE:(TRspgr-2.85e-3-Tacq/2);
end

