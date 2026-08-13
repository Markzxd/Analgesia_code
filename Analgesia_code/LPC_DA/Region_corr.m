%-----------------------------------------------------------------------
% Xiaodong Zhang; Weihua Zhao
% 2026.08.13
%-----------------------------------------------------------------------
%% Region_Spearman_Corrlation
clear,clc
load('Subj_rating_region_corr_data');
load('Plecebo_combine_dataset_V4.mat');
mask = dir(fullfile(['Mask\'],'*.nii'));
clear r p
for i = 1:size(Subj_rating_region_corr_data,2)
   region_data =  Subj_rating_region_corr_data(:,i);
   idx = find(Plecebo_combine_dataset_V4.Y(:,2) == 3);
   [r(i,1),p(i,1)] = corr(region_data(idx,1),Plecebo_combine_dataset_V4.Y(idx,1), 'Type','Spearman'); %  Spearman 
end
q_values = mafdr(p, 'BHFDR','T');
significant_indices = find(q_values <= 0.05)
