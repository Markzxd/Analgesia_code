%-----------------------------------------------------------------------
% Xiaodong Zhang; Weihua Zhao
% 2026.08.13
%-----------------------------------------------------------------------
%% OXT
clear,clc
load('Data\Plecebo_combine_dataset_V4.mat');
Plecebo_combine_dataset = Plecebo_combine_dataset_V4;
[label_idx,data_idx] = BinaryData(Plecebo_combine_dataset.Y(:,1));label_idx = logical(label_idx);
Rating = Reshape((Plecebo_combine_dataset.Y(:,1)),label_idx,data_idx);
Analgesic_effect = nanmean(Reshape((Plecebo_combine_dataset.Y(:,3)),label_idx,data_idx),2);
Treatment = nanmean(Reshape((Plecebo_combine_dataset.Y(:,2)),label_idx,data_idx),2);
R_new = compute_weighted_scores(Rating, Analgesic_effect, Treatment);
Rating_new = reshape(R_new', 1, []);
Plecebo_combine_dataset.Y = Rating_new(label_idx)';
bs_b=bootstrp(10000,@bootpls20dim,Plecebo_combine_dataset.dat',Plecebo_combine_dataset.Y(:,1)); 
bs_b_OT = bs_b;
r_bs_b=bs_b_OT(:,2:end,:);
b_mean_coeff = (mean(r_bs_b));
b_ste_coeff = (std(r_bs_b));
b_ste_coeff(b_ste_coeff == 0) = Inf;
b_Z_coeff = b_mean_coeff ./ b_ste_coeff;
b_P_coeff = 2*normcdf(-1*abs(b_Z_coeff),0,1);
bs_stat=statistic_image;
bs_stat.dat=b_Z_coeff'; 
bs_stat.p=b_P_coeff';
bs_stat.volInfo=Plecebo_combine_dataset.volInfo; % pulled from the original dat.volInfo
bs_stat.removed_voxels=0;  %pulled from the original dat.removed_voxels 
