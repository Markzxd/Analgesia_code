%-----------------------------------------------------------------------
% Xiaodong Zhang; Weihua Zhao
% 2026.08.13
%-----------------------------------------------------------------------
clear,clc
load('TimeSeries_data');
mask_ROI = dir(fullfile(['Mask\'],'*.nii'));
load('Treatment');
AllR = cat(4, Overall_R1, Overall_R2, Overall_R3, Overall_R4, Overall_R5); % 40x10x116x5
Overall_Rating = -nanmean(AllR, 4);  
Overall_R_sel = Overall_Rating();
baseline = mean(Overall_R_sel(:, 1:2, :), 2); 
Overall_R_sel = Overall_R_sel - baseline;
Overall_R_sel(:, 1:2, :) = 0;

numSubs = size(Overall_R_sel,3);
lag = 1;  
ROIs = ['The brain regions that have been identified as being of interest'];
for i = 1:length(ROIs)
    for j = 1:length(ROIs)
        if i == j, continue; end
        roi1 = ROIs(i);
        roi2 = ROIs(j);
        tmpRes = zeros(numSubs,2);
        for sub =1:numSubs
            x = Overall_R_sel(roi1,:,sub)';
            y = Overall_R_sel(roi2,:,sub)';
            x_lag = x(1:end-lag);
            y_lag = y(1:end-lag);
            x_now = x(1+lag:end);
            y_now = y(1+lag:end);
            r21 = partialcorr(y_now, x_lag, y_lag); % roi1 -> roi2
            r12 = partialcorr(x_now, y_lag, x_lag); % roi2 -> roi1
            tmpRes(sub,:) = [r21, r12];
        end
        results(:,i,j,:) = tmpRes;
        [~,p,~,stat] = ttest(tmpRes(:,1), tmpRes(:,2));
        pvals(i,j) = p;
        tvals(i,j) = stat.tstat;
    end
end

sig_matrix = pvals*length(ROIs)*length(ROIs) < 0.05;
tvals_top10 = tvals .* sig_matrix
mask_ROI(ROIs)


