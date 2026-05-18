function [efficiency] = covToEfficiency(cov, TRspgr,numspgr)%, bandwidth, noisestd)
% Calculate the efficiency from the coefficient of variation
param2noise = 1./cov;
efficiency = param2noise./sqrt(numspgr*TRspgr);

