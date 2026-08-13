%-----------------------------------------------------------------------
% Xiaodong Zhang; Weihua Zhao
% 2026.08.13
%-----------------------------------------------------------------------
function matlabbatch = Pain_1stlevel_job(ID,outputdir,prefix,onsetdir)
       
            clear matlabbatch
            run01=[prefix 's8_sub-' ID '_task-phy'  '_run-01' '_space-MNI152NLin2009cAsym_res-2_desc-preproc_bold.nii'];
            run02=[prefix 's8_sub-' ID '_task-phy'  '_run-02' '_space-MNI152NLin2009cAsym_res-2_desc-preproc_bold.nii'];
            run03=[prefix 's8_sub-' ID '_task-phy'  '_run-03' '_space-MNI152NLin2009cAsym_res-2_desc-preproc_bold.nii'];
            run04=[prefix 's8_sub-' ID '_task-soc'  '_run-01' '_space-MNI152NLin2009cAsym_res-2_desc-preproc_bold.nii'];
            run05=[prefix 's8_sub-' ID '_task-soc'  '_run-02' '_space-MNI152NLin2009cAsym_res-2_desc-preproc_bold.nii'];
            run06=[prefix 's8_sub-' ID '_task-soc'  '_run-03' '_space-MNI152NLin2009cAsym_res-2_desc-preproc_bold.nii'];
            
            onset{1} = [onsetdir 'sub' ID '_phy'  '1.mat'];
            onset{2} = [onsetdir 'sub' ID '_phy'  '2.mat'];
            onset{3} = [onsetdir 'sub' ID '_phy'  '3.mat'];
            onset{4} = [onsetdir 'sub' ID '_soc'  '1.mat'];
            onset{5} = [onsetdir 'sub' ID '_soc'  '2.mat'];
            onset{6} = [onsetdir 'sub' ID '_soc'  '3.mat'];
            covfiles{1} = [prefix 'sub-' ID '_task-task-phy'  '_run-01_nuis_matrix.mat'];
            covfiles{2} = [prefix 'sub-' ID '_task-task-phy'  '_run-02_nuis_matrix.mat'];
            covfiles{3} = [prefix 'sub-' ID '_task-task-phy'  '_run-03_nuis_matrix.mat'];
            covfiles{4} = [prefix 'sub-' ID '_task-task-soc'  '_run-01_nuis_matrix.mat'];
            covfiles{5} = [prefix 'sub-' ID '_task-task-soc'  '_run-02_nuis_matrix.mat'];
            covfiles{6} = [prefix 'sub-' ID '_task-task-soc'  '_run-03_nuis_matrix.mat'];
            A1 = load(cell2mat(onset(1)));doubleArray1 = cellfun(@double, A1.names)-48;[label_idx1,~] = BinaryData(doubleArray1); idx1 = one_zero(label_idx1);
            A2 = load(cell2mat(onset(2)));doubleArray2 = cellfun(@double, A2.names)-48;[label_idx2,~] = BinaryData(doubleArray2); idx2 = one_zero(label_idx2);
            A3 = load(cell2mat(onset(3)));doubleArray3 = cellfun(@double, A3.names)-48;[label_idx3,~] = BinaryData(doubleArray3); idx3 = one_zero(label_idx3);
            A4 = load(cell2mat(onset(4)));doubleArray4 = cellfun(@double, A4.names)-48;[label_idx4,~] = BinaryData(doubleArray4); idx4 = one_zero(label_idx4);
            A5 = load(cell2mat(onset(5)));doubleArray5 = cellfun(@double, A5.names)-48;[label_idx5,~] = BinaryData(doubleArray5); idx5 = one_zero(label_idx5);
            A6 = load(cell2mat(onset(6)));doubleArray6 = cellfun(@double, A6.names)-48;[label_idx6,~] = BinaryData(doubleArray6); idx6 = one_zero(label_idx6);
            all_values = ([A1.names A2.names A3.names A4.names A5.names A6.names]); %
            unique_values = unique([all_values{:}]);
            
            
            matlabbatch{1}.cfg_basicio.file_dir.file_ops.cfg_named_file.name = 'raw';
            matlabbatch{1}.cfg_basicio.file_dir.file_ops.cfg_named_file.files = {
                                                                                 {run01}%%%%%%%%%%%%%%
                                                                                 {run02}%%%%%%%%%%%%%%%%%%
                                                                                 {run03}%%%%%%%%%%%%%%
                                                                                 {run04}%%%%%%%%%%%%%%
                                                                                 {run05}%%%%%%%%%%%%%%%%%%
                                                                                 {run06}%%%%%%%%%%%%%%
                                                                                 }';
            matlabbatch{2}.spm.stats.fmri_spec.dir = {outputdir};
            matlabbatch{2}.spm.stats.fmri_spec.timing.units = 'secs';
            matlabbatch{2}.spm.stats.fmri_spec.timing.RT = 2;
            matlabbatch{2}.spm.stats.fmri_spec.timing.fmri_t = 36;%%%%%%%%%%%%%%
            matlabbatch{2}.spm.stats.fmri_spec.timing.fmri_t0 = 18;%%%%%%%%%%%%%
            
            matlabbatch{2}.spm.stats.fmri_spec.sess(1).scans = cfg_dep('Named File Selector: raw(1) - Files', substruct('.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}), substruct('.','files', '{}',{1}));
            matlabbatch{2}.spm.stats.fmri_spec.sess(1).cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(1).multi = {cell2mat(onset(1))};%%%%%%%%%%%%%%%%
            matlabbatch{2}.spm.stats.fmri_spec.sess(1).regress = struct('name', {}, 'val', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(1).multi_reg = {cell2mat(covfiles(1))};%%%%%%%%%%%%%%%%
            matlabbatch{2}.spm.stats.fmri_spec.sess(1).hpf = 128;% high-pass filter 
            
            matlabbatch{2}.spm.stats.fmri_spec.sess(2).scans = cfg_dep('Named File Selector: raw(2) - Files', substruct('.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}), substruct('.','files', '{}',{2}));
            matlabbatch{2}.spm.stats.fmri_spec.sess(2).cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(2).multi = {cell2mat(onset(2))};%%%%%%%%%%%%%%%%%%%%%%
            matlabbatch{2}.spm.stats.fmri_spec.sess(2).regress = struct('name', {}, 'val', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(2).multi_reg = {cell2mat(covfiles(2))};
            matlabbatch{2}.spm.stats.fmri_spec.sess(2).hpf = 128;
            
            matlabbatch{2}.spm.stats.fmri_spec.sess(3).scans = cfg_dep('Named File Selector: raw(3) - Files', substruct('.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}), substruct('.','files', '{}',{3}));
            matlabbatch{2}.spm.stats.fmri_spec.sess(3).cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(3).multi = {cell2mat(onset(3))};%%%%%%%%%%%%%%%%%%%%%
            matlabbatch{2}.spm.stats.fmri_spec.sess(3).regress = struct('name', {}, 'val', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(3).multi_reg = {cell2mat(covfiles(3))};
            matlabbatch{2}.spm.stats.fmri_spec.sess(3).hpf = 128;
            
            matlabbatch{2}.spm.stats.fmri_spec.sess(4).scans = cfg_dep('Named File Selector: raw(4) - Files', substruct('.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}), substruct('.','files', '{}',{4}));
            matlabbatch{2}.spm.stats.fmri_spec.sess(4).cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(4).multi = {cell2mat(onset(4))};%%%%%%%%%%%%%%%%
            matlabbatch{2}.spm.stats.fmri_spec.sess(4).regress = struct('name', {}, 'val', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(4).multi_reg = {cell2mat(covfiles(4))};%%%%%%%%%%%%%%%
            matlabbatch{2}.spm.stats.fmri_spec.sess(4).hpf = 128;% high-pass filter 
            
            matlabbatch{2}.spm.stats.fmri_spec.sess(5).scans = cfg_dep('Named File Selector: raw(5) - Files', substruct('.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}), substruct('.','files', '{}',{5}));
            matlabbatch{2}.spm.stats.fmri_spec.sess(5).cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(5).multi = {cell2mat(onset(5))};%%%%%%%%%%%%%%%%%%%%%%
            matlabbatch{2}.spm.stats.fmri_spec.sess(5).regress = struct('name', {}, 'val', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(5).multi_reg = {cell2mat(covfiles(5))};
            matlabbatch{2}.spm.stats.fmri_spec.sess(5).hpf = 128;
            
            matlabbatch{2}.spm.stats.fmri_spec.sess(6).scans = cfg_dep('Named File Selector: raw(6) - Files', substruct('.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}, '.','val', '{}',{1}), substruct('.','files', '{}',{6}));
            matlabbatch{2}.spm.stats.fmri_spec.sess(6).cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(6).multi = {cell2mat(onset(6))};%%%%%%%%%%%%%%%%%%%%%
            matlabbatch{2}.spm.stats.fmri_spec.sess(6).regress = struct('name', {}, 'val', {});
            matlabbatch{2}.spm.stats.fmri_spec.sess(6).multi_reg = {cell2mat(covfiles(6))};
            matlabbatch{2}.spm.stats.fmri_spec.sess(6).hpf = 128;
            
            matlabbatch{2}.spm.stats.fmri_spec.fact = struct('name', {}, 'levels', {});
            matlabbatch{2}.spm.stats.fmri_spec.bases.hrf.derivs = [0 0];% HRF derivatives
            matlabbatch{2}.spm.stats.fmri_spec.volt = 1;
            matlabbatch{2}.spm.stats.fmri_spec.global = 'None';
            matlabbatch{2}.spm.stats.fmri_spec.mthresh = 0;%%%%%%%%%%%%%%%%%%%%%%0.8
            matlabbatch{2}.spm.stats.fmri_spec.mask = {'E:\PAIN\Control_group_artical\VIES\Data\rGM_mask(2mm).nii'};%%%%%%%%%mask
            matlabbatch{2}.spm.stats.fmri_spec.cvi = 'AR(1)';
            matlabbatch{3}.spm.stats.fmri_est.spmmat(1) = cfg_dep('fMRI model specification: SPM.mat File', substruct('.','val', '{}',{2}, '.','val', '{}',{1}, '.','val', '{}',{1}), substruct('.','spmmat'));
            matlabbatch{3}.spm.stats.fmri_est.write_residuals = 0;
            matlabbatch{3}.spm.stats.fmri_est.method.Classical = 1;
            matlabbatch{4}.spm.stats.con.spmmat(1) = cfg_dep('Model estimation: SPM.mat File', substruct('.','val', '{}',{3}, '.','val', '{}',{1}, '.','val', '{}',{1}), substruct('.','spmmat'));
            
            if length(unique_values) == 6
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.name = (unique_values(1));
                weight = [idx1(str2num(unique_values(1)),:) zeros(1,24) idx2(str2num(unique_values(1)),:) zeros(1,24) idx3(str2num(unique_values(1)),:) zeros(1,24) idx4(str2num(unique_values(1)),:) zeros(1,24) idx5(str2num(unique_values(1)),:) zeros(1,24) idx6(str2num(unique_values(1)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.weights = weight;%weight/a
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.name = (unique_values(2));
                weight = [idx1(str2num(unique_values(2)),:) zeros(1,24) idx2(str2num(unique_values(2)),:) zeros(1,24) idx3(str2num(unique_values(2)),:) zeros(1,24) idx4(str2num(unique_values(2)),:) zeros(1,24) idx5(str2num(unique_values(2)),:) zeros(1,24) idx6(str2num(unique_values(2)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.name = (unique_values(3));
                weight = [idx1(str2num(unique_values(3)),:) zeros(1,24) idx2(str2num(unique_values(3)),:) zeros(1,24) idx3(str2num(unique_values(3)),:) zeros(1,24) idx4(str2num(unique_values(3)),:) zeros(1,24) idx5(str2num(unique_values(3)),:) zeros(1,24) idx6(str2num(unique_values(3)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{4}.tcon.name = (unique_values(4));
                weight = [idx1(str2num(unique_values(4)),:) zeros(1,24) idx2(str2num(unique_values(4)),:) zeros(1,24) idx3(str2num(unique_values(4)),:) zeros(1,24) idx4(str2num(unique_values(4)),:) zeros(1,24) idx5(str2num(unique_values(4)),:) zeros(1,24) idx6(str2num(unique_values(4)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{4}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{4}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{5}.tcon.name = (unique_values(5));
                weight = [idx1(str2num(unique_values(5)),:) zeros(1,24) idx2(str2num(unique_values(5)),:) zeros(1,24) idx3(str2num(unique_values(5)),:) zeros(1,24) idx4(str2num(unique_values(5)),:) zeros(1,24) idx5(str2num(unique_values(5)),:) zeros(1,24) idx6(str2num(unique_values(5)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{5}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{5}.tcon.sessrep = 'none';%replsc   none
                matlabbatch{4}.spm.stats.con.consess{6}.tcon.name = (unique_values(6));
                weight = [idx1(str2num(unique_values(6)),:) zeros(1,24) idx2(str2num(unique_values(6)),:) zeros(1,24) idx3(str2num(unique_values(6)),:) zeros(1,24) idx4(str2num(unique_values(6)),:) zeros(1,24) idx5(str2num(unique_values(6)),:) zeros(1,24) idx6(str2num(unique_values(6)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{6}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{6}.tcon.sessrep = 'none';%replsc   none
            elseif length(unique_values) == 5 
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.name = (unique_values(1));
                weight = [idx1(str2num(unique_values(1)),:) zeros(1,24) idx2(str2num(unique_values(1)),:) zeros(1,24) idx3(str2num(unique_values(1)),:) zeros(1,24) idx4(str2num(unique_values(1)),:) zeros(1,24) idx5(str2num(unique_values(1)),:) zeros(1,24) idx6(str2num(unique_values(1)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.weights = weight;%weight/a
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.name = (unique_values(2));
                weight = [idx1(str2num(unique_values(2)),:) zeros(1,24) idx2(str2num(unique_values(2)),:) zeros(1,24) idx3(str2num(unique_values(2)),:) zeros(1,24) idx4(str2num(unique_values(2)),:) zeros(1,24) idx5(str2num(unique_values(2)),:) zeros(1,24) idx6(str2num(unique_values(2)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.name = (unique_values(3));
                weight = [idx1(str2num(unique_values(3)),:) zeros(1,24) idx2(str2num(unique_values(3)),:) zeros(1,24) idx3(str2num(unique_values(3)),:) zeros(1,24) idx4(str2num(unique_values(3)),:) zeros(1,24) idx5(str2num(unique_values(3)),:) zeros(1,24) idx6(str2num(unique_values(3)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{4}.tcon.name = (unique_values(4));
                weight = [idx1(str2num(unique_values(4)),:) zeros(1,24) idx2(str2num(unique_values(4)),:) zeros(1,24) idx3(str2num(unique_values(4)),:) zeros(1,24) idx4(str2num(unique_values(4)),:) zeros(1,24) idx5(str2num(unique_values(4)),:) zeros(1,24) idx6(str2num(unique_values(4)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{4}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{4}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{5}.tcon.name = (unique_values(5));
                weight = [idx1(str2num(unique_values(5)),:) zeros(1,24) idx2(str2num(unique_values(5)),:) zeros(1,24) idx3(str2num(unique_values(5)),:) zeros(1,24) idx4(str2num(unique_values(5)),:) zeros(1,24) idx5(str2num(unique_values(5)),:) zeros(1,24) idx6(str2num(unique_values(5)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{5}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{5}.tcon.sessrep = 'none';%replsc   none
            elseif length(unique_values) == 4
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.name = (unique_values(1));
                weight = [idx1(str2num(unique_values(1)),:) zeros(1,24) idx2(str2num(unique_values(1)),:) zeros(1,24) idx3(str2num(unique_values(1)),:) zeros(1,24) idx4(str2num(unique_values(1)),:) zeros(1,24) idx5(str2num(unique_values(1)),:) zeros(1,24) idx6(str2num(unique_values(1)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.weights = weight;%weight/a
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.name = (unique_values(2));
                weight = [idx1(str2num(unique_values(2)),:) zeros(1,24) idx2(str2num(unique_values(2)),:) zeros(1,24) idx3(str2num(unique_values(2)),:) zeros(1,24) idx4(str2num(unique_values(2)),:) zeros(1,24) idx5(str2num(unique_values(2)),:) zeros(1,24) idx6(str2num(unique_values(2)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.name = (unique_values(3));
                weight = [idx1(str2num(unique_values(3)),:) zeros(1,24) idx2(str2num(unique_values(3)),:) zeros(1,24) idx3(str2num(unique_values(3)),:) zeros(1,24) idx4(str2num(unique_values(3)),:) zeros(1,24) idx5(str2num(unique_values(3)),:) zeros(1,24) idx6(str2num(unique_values(3)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{4}.tcon.name = (unique_values(4));
                weight = [idx1(str2num(unique_values(4)),:) zeros(1,24) idx2(str2num(unique_values(4)),:) zeros(1,24) idx3(str2num(unique_values(4)),:) zeros(1,24) idx4(str2num(unique_values(4)),:) zeros(1,24) idx5(str2num(unique_values(4)),:) zeros(1,24) idx6(str2num(unique_values(4)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{4}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{4}.tcon.sessrep = 'none';
            elseif length(unique_values) == 3
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.name = (unique_values(1));
                weight = [idx1(str2num(unique_values(1)),:) zeros(1,24) idx2(str2num(unique_values(1)),:) zeros(1,24) idx3(str2num(unique_values(1)),:) zeros(1,24) idx4(str2num(unique_values(1)),:) zeros(1,24) idx5(str2num(unique_values(1)),:) zeros(1,24) idx6(str2num(unique_values(1)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.weights = weight;%weight/a
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.name = (unique_values(2));
                weight = [idx1(str2num(unique_values(2)),:) zeros(1,24) idx2(str2num(unique_values(2)),:) zeros(1,24) idx3(str2num(unique_values(2)),:) zeros(1,24) idx4(str2num(unique_values(2)),:) zeros(1,24) idx5(str2num(unique_values(2)),:) zeros(1,24) idx6(str2num(unique_values(2)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.name = (unique_values(3));
                weight = [idx1(str2num(unique_values(3)),:) zeros(1,24) idx2(str2num(unique_values(3)),:) zeros(1,24) idx3(str2num(unique_values(3)),:) zeros(1,24) idx4(str2num(unique_values(3)),:) zeros(1,24) idx5(str2num(unique_values(3)),:) zeros(1,24) idx6(str2num(unique_values(3)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{3}.tcon.sessrep = 'none';
            elseif length(unique_values) == 2
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.name = (unique_values(1));
                weight = [idx1(str2num(unique_values(1)),:) zeros(1,24) idx2(str2num(unique_values(1)),:) zeros(1,24) idx3(str2num(unique_values(1)),:) zeros(1,24) idx4(str2num(unique_values(1)),:) zeros(1,24) idx5(str2num(unique_values(1)),:) zeros(1,24) idx6(str2num(unique_values(1)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.weights = weight;%weight/a
                matlabbatch{4}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.name = (unique_values(2));
                weight = [idx1(str2num(unique_values(2)),:) zeros(1,24) idx2(str2num(unique_values(2)),:) zeros(1,24) idx3(str2num(unique_values(2)),:) zeros(1,24) idx4(str2num(unique_values(2)),:) zeros(1,24) idx5(str2num(unique_values(2)),:) zeros(1,24) idx6(str2num(unique_values(2)),:) zeros(1,30)];a=length(find(weight ==1));
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.weights = weight;
                matlabbatch{4}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
            end             
            matlabbatch{4}.spm.stats.con.delete = 0;      
end