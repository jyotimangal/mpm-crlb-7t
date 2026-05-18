function [Cov_at_optim] = EfficiencyToCoV(efficiency_at_optim,numspgr,TRspgr)

param2noise = efficiency_at_optim.*sqrt(numspgr*TRspgr);

Cov_at_optim = 1./param2noise;
