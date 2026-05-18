function [worstCoV,g_eval] = newCostFunctionInvivo(t,s,numspgr,sigma_expt,...
    bandwidth,bandwidth_expt,parameterString,signal,dgdT1,dgdT2,dgdM0,...
    B1grid,histpeaksratio,fischer,displayFlag)
TRspgr = s(numspgr+1);
TEspgr = s(numspgr+2:end);
% calculating the elements of the fischer information matrix
for G = 1:size(t,2) % loop over all tissue parameters
    for k = 1:length(B1grid) % loop over all B1+ values
        m = 1;
        for j = 1:length(TEspgr)  % loop over all echo readouts
            for i = 1:numspgr % loop over all flip angles
                % columns are signal values for all TEs at all flip angles for
                % tissue 1 and B1grid row number for eg. row 1 is b1grid
                % value 1, row is b1grid value 2
                % 3rd dimension is the tissue
                g_eval(k,m,G) = signal(t(:,G)', [B1grid(k)*s(i) TRspgr TEspgr(j)]);
                dgdT1_eval(k,m,G) = dgdT1(t(:,G)', [B1grid(k)*s(i) TRspgr TEspgr(j)]);
                dgdM0_eval(k,m,G) = dgdM0(t(:,G)', [B1grid(k)*s(i) TRspgr TEspgr(j)]);
                dgdT2_eval(k,m,G) = dgdT2(t(:,G)', [B1grid(k)*s(i) TRspgr TEspgr(j)]);
                m = m+1;
            end
        end
    end
end
%%
if displayFlag
figure
mkr = {'x','^','o'};
for j = 1:length(B1grid)
    k = 1;
    for i = 1:numspgr
        sigs = k:numspgr:length(TEspgr)*numspgr;
        for p = 1:size(t,2)
        subplot(1,size(t,2),p)
        plot(g_eval(j,sigs,p),'x','DisplayName',['B1=',num2str(B1grid(j)), '; FA=',num2str(rad2deg(s(i)))],'Marker',mkr{i})
        title(['Tissue # ',num2str(p)])
        hold on
        axis square
        end
        k = k+1;
    end
end
legend show
end
%%
if strcmp(fischer,'T1')
    %building the fischer matrix
    % sum(f11,2) implies summing all the signals across flip angles and TEs
    f11 = dgdT1_eval.*dgdT1_eval;
    F(1,1,:,:) = permute(squeeze(sum(f11,2)), [2 1]);
elseif strcmp(fischer,'M0')
    %building the fischer matrix
    f11 =  dgdM0_eval.*dgdM0_eval;
    F(1,1,:,:) = permute(squeeze(sum(f11,2)), [2 1]);
elseif strcmp(fischer,'T2s')
    %building the fischer matrix
    f11 = dgdT2_eval.*dgdT2_eval;
    F(1,1,:,:) = permute(squeeze(sum(f11,2)), [2 1]);
elseif strcmp(fischer,'T1_M0')
    %building the fischer matrix
    f11 = dgdT1_eval.*dgdT1_eval;
    f22 = dgdM0_eval.*dgdM0_eval;
    f12 = dgdT1_eval.*dgdM0_eval;
    F(1,1,:,:) = permute(squeeze(sum(f11,2)), [2 1]);
    F(1,2,:,:) = permute(squeeze(sum(f12,2)), [2 1]);
    F(2,2,:,:) = permute(squeeze(sum(f22,2)), [2 1]);
    F(2,1,:,:) = F(1,2,:,:);
elseif strcmp(fischer,'T1_T2s')
    f11 = dgdT1_eval.*dgdT1_eval;
    f22 = dgdT2_eval.*dgdT2_eval;
    f12 = dgdT1_eval.*dgdT2_eval;
    F(1,1,:,:) = permute(squeeze(sum(f11,2)), [2 1]);
    F(1,2,:,:) = permute(squeeze(sum(f12,2)), [2 1]);
    F(2,2,:,:) = permute(squeeze(sum(f22,2)), [2 1]);
    F(2,1,:,:) = F(1,2,:,:);
elseif strcmp(fischer,'M0_T2s')
    f11 = dgdM0_eval.*dgdM0_eval;
    f22 = dgdT2_eval.*dgdT2_eval;
    f12 = dgdM0_eval.*dgdT2_eval;
    F(1,1,:,:) = permute(squeeze(sum(f11,2)), [2 1]);
    F(1,2,:,:) = permute(squeeze(sum(f12,2)), [2 1]);
    F(2,2,:,:) = permute(squeeze(sum(f22,2)), [2 1]);
    F(2,1,:,:) = F(1,2,:,:);

elseif strcmp(fischer,'T1_M0_T2s')
    f11 = dgdT1_eval.*dgdT1_eval;
    f22 = dgdM0_eval.*dgdM0_eval;
    f33 = dgdT2_eval.*dgdT2_eval;
    f12 = dgdT1_eval.*dgdM0_eval;
    f23 = dgdM0_eval.*dgdT2_eval;
    f13 = dgdT1_eval.*dgdT2_eval;
    % F(1,1,:,:) has in rows- summed up signal across B1 grid values and
    % across columns - tissues
    F(1,1,:,:) = permute(squeeze(sum(f11,2)), [2 1]);
    F(1,2,:,:) = permute(squeeze(sum(f12,2)), [2 1]);
    F(2,2,:,:) = permute(squeeze(sum(f22,2)), [2 1]);
    F(2,1,:,:) = F(1,2,:,:);
    F(1,3,:,:) = permute(squeeze(sum(f13,2)), [2 1]);
    F(2,3,:,:) = permute(squeeze(sum(f23,2)), [2 1]);
    F(3,3,:,:) = permute(squeeze(sum(f33,2)), [2 1]);
    F(3,1,:,:) = F(1,3,:,:);
    F(3,2,:,:) = F(2,3,:,:);
end
%%
%calculating the theoretical noise standard deviation from experimental noise standard deviation and bandwidth
sigma = sigma_expt*sqrt(bandwidth)/sqrt(bandwidth_expt);

%dividing Fischer matrix by noise standard deviation theoretical
F = F/(sigma.^2);

%taking the inverse of fischer matrix to obtain the covariance matrix
CRLB_allB1factors = mult_pinv(F);

%calculating the weighted sum of covariance matrix for all B1+ bias factors
CRLB = (zeros([size(F,1) size(F,2) size(F,3)]));

for i = 1:length(B1grid)
    CRLB = CRLB + histpeaksratio(i).*CRLB_allB1factors(:,:,:,i);
end

% calculating the coefficient of variations from CRLB
for G = 1:size(F,3)
    if strcmp(fischer,'T1')
        CRLB_T1 = sqrt(squeeze(CRLB(1,1,G)));
    elseif strcmp(fischer,'M0')
        CRLB_M0 = sqrt(squeeze(CRLB(1,1,G)));
    elseif strcmp(fischer,'T2s')
        CRLB_T2s = sqrt(squeeze(CRLB(1,1,G)));
    elseif strcmp(fischer,'T1_M0')
        CRLB_T1 = sqrt(CRLB(1,1,G));
        CRLB_M0 = sqrt(CRLB(2,2,G));
    elseif strcmp(fischer,'T1_T2s')
        CRLB_T1 = sqrt(CRLB(1,1,G));
        CRLB_T2s = sqrt(CRLB(2,2,G));
    elseif strcmp(fischer,'M0_T2s')
        CRLB_M0 = sqrt(CRLB(1,1,G));
        CRLB_T2s = sqrt(CRLB(2,2,G));
    elseif strcmp(fischer,'T1_M0_T2s')
        CRLB_T1 = sqrt(CRLB(1,1,G));
        CRLB_M0 = sqrt(CRLB(2,2,G));
        CRLB_T2s = sqrt(CRLB(3,3,G));
    end

    if strcmp(parameterString,'T1')
        if strcmp(fischer,'T1') | strcmp(fischer,'T1_M0') | strcmp(fischer,'T1_T2s') | strcmp(fischer,'T1_M0_T2s')
            coeffOfVariation(G) = CRLB_T1/t(1,G);
        else
            error('No T1 in the CRLB matrix')
            break
        end
    elseif strcmp(parameterString,'M0')
        if strcmp(fischer,'M0') | strcmp(fischer,'T1_M0') | strcmp(fischer,'M0_T2s') | strcmp(fischer,'T1_M0_T2s')
            coeffOfVariation(G) = CRLB_M0/t(2,G);
        else
            error('No M0 in the CRLB matrix')
            break
        end
    elseif strcmp(parameterString,'T2*')
        if strcmp(fischer,'T2s') | strcmp(fischer,'T1_T2s') | strcmp(fischer,'M0_T2s') | strcmp(fischer,'T1_M0_T2s')
            coeffOfVariation(G) = CRLB_T2s/t(3,G);
        else
            error('No T2s in the CRLB matrix')
            break
        end
    elseif strcmp(parameterString,'Overall')
        if strcmp(fischer,'T1_M0')
            coeffOfVariation(G) = ((CRLB_T1/t(1,G))+(CRLB_M0/t(2,G)))/2;
        elseif strcmp(fischer,'M0_T2s')
            coeffOfVariation(G) = ((CRLB_M0/t(2,G))+(CRLB_T2s/t(3,G)))/2;
        elseif strcmp(fischer,'T1_T2s')
            coeffOfVariation(G) = ((CRLB_T1/t(1,G))+(CRLB_T2s/t(3,G)))/2;
        elseif strcmp(fischer,'T1_M0_T2s')
            coeffOfVariation(G) = ((CRLB_T1/t(1,G))+(CRLB_M0/t(2,G))+(CRLB_T2s/t(3,G)))/3;
        else
            error('No T1_M0_T2s in the CRLB matrix')
            break
        end
    end
end
%%
%taking the worst case 1/efficiency across all tissue types
%worstEfficiency = max(inv_efficiency);
worstCoV = max(coeffOfVariation);

%worstCoV = mean(coeffOfVariation);