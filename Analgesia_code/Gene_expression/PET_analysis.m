%-----------------------------------------------------------------------
% Xiaodong Zhang; Weihua Zhao
% 2026.08.13
%-----------------------------------------------------------------------
clear,clc
atlas_path = 'BN_Atlas_246_2mm.nii';
output_path = '...';
PET_DIR = 'PET_nifti_images';
neurotransmitter_files = {
    'D1_SCH23390_hc13_kaller.nii';
    'D2_fallypride_hc49_jaworska.nii';
    'DAT_fpcit_hc174_dukart_spect.nii';
    'NAT_MRB_hc77_ding.nii';
    '5HT1a_way_hc36_savli.nii';
    '5HT1b_p943_hc65_gallezot.nii';
    '5HT2a_cimbi_hc29_beliveau.nii';
    '5HT4_sb20_hc59_beliveau.nii';
    '5HT6_gsk_hc30_radhakrishnan.nii';
    '5HTT_dasb_hc100_beliveau.nii';
    'a4b2_flubatine_hc30_hillmer.nii';
    'M1_lsn_hc24_naganawa.nii';
    'VAChT_feobv_hc18_aghourian_sum.nii';
    'mGluR5_abp_hc73_smart.nii';
    'NMDAR_mean.nii';
    'GABAa-bz_flumazenil_hc16_norgaard.nii';
    'H3_cban_hc8_gallezot.nii';
    'CB1_omar_hc77_normandin.nii';
    'MU_carfentanil_hc204_kantonen.nii';
};
atlas_img = load_nii(atlas_path);
atlas_data = atlas_img.img;  
unique_labels = unique(atlas_data(atlas_data > 0));
n_regions = length(unique_labels);
n_nt = length(neurotransmitter_files);
expression_matrix = nan(n_regions, n_nt);
for j = 1:n_nt
    nt_file = fullfile(PET_DIR, neurotransmitter_files{j});
    
    if ~isfile(nt_file)
        warning('File not found: %s', nt_file);
        continue;
    end
    pet_img = load_nii(nt_file);
    pet_data = pet_img.img;
    if size(pet_data) ~= size(atlas_data)
        pet_data = imresize3(pet_data, size(atlas_data), 'linear'); 
    end
    for i = 1:n_regions
        region_mask = (atlas_data == unique_labels(i));
        region_values = pet_data(region_mask);
        expression_matrix(i, j) = mean(region_values(region_values > 0), 'omitnan');
    end
end
expression_table = array2table(expression_matrix, 'VariableNames', neurotransmitter_files, 'RowNames', string(unique_labels));
writetable(expression_table, output_path, 'WriteRowNames', true);
save('PET_expression_neurotransmitter','expression_matrix');

%%
clear; clc;
load('perm_id_246');
load('PET_expression_placebo.mat');
load('PET_expression_neurotransmitter.mat');
activation = Placebo_rating_model_regional_expression'; 
nt_systems = expression_matrix;
NT_names = {'D1', 'D2', 'DAT', 'NET', '5HT1a', '5HT1b', '5HT2a', '5HT4', '5HT6', '5HTT', ...
            'a4b2', 'M1', 'VAChT', 'mGluR5', 'NMDA', 'GABAa', 'H3', 'CB1', 'MOR'}';
for j = 1:size(nt_systems, 2)
    nan_mask = isnan(nt_systems(:, j));
    if any(nan_mask)
        m_val = mean(nt_systems(~nan_mask, j)); 
        nt_systems(nan_mask, j) = m_val;
    end
end
if any(isnan(activation))
    activation(isnan(activation)) = mean(activation(~isnan(activation)));
end
real_rho = corr(activation, nt_systems(:,1:19), 'type', 'Pearson')
%%
n_perm = 10000;
n_nt = size(nt_systems, 2);
null_rho = zeros(n_perm, n_nt);
tic;
for i = 1:n_perm
    rotated_activation = activation(perm_id(:, i));
    null_rho(i, :) = corr(rotated_activation, nt_systems(:,19), 'type', 'Pearson');
end
toc;
p_spin = zeros(1, n_nt);
for j = 1:n_nt
    p_spin(j) = mean(abs(null_rho(:, j)) >= abs(real_rho(j)));
end
p_adj_fdr = mafdr(p_spin, 'BHFDR', true);


