%-----------------------------------------------------------------------
% Xiaodong Zhang; Weihua Zhao
% 2026.08.13
%-----------------------------------------------------------------------
clear,clc
spm('defaults', 'FMRI');
subdirs = dir(fullfile('Data_NIfti_all_Output\','sub-*'));%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%2\data_Output

for i = 1:length(subdirs)   
    name = subdirs(i).name; 
    if length(name) == 7 && i ~= 125
        ID = name(5:7);Treatment = name(6:7);
                if ~exist(['output'  '\sub' ID])% num2str(run)
                     mkdir(['output'  '\sub' ID])
                end
                outputdir = ['output'  '\sub' ID];
                disp(name);
                prefix = ['Data_NIfti_all_Output\sub-' ID '\func\'];%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%2\data_Output
                onsetdir = ['onset\'];%%%%%%%%%%%%%%%%%%%%%%%%%%%%

                matlabbatch = Pain_1stlevel_job(ID,outputdir,prefix,onsetdir);
                spm_jobman('run', matlabbatch);
    end
end
