%-----------------------------------------------------------------------
% Xiaodong Zhang; Weihua Zhao
% 2026.08.13
%-----------------------------------------------------------------------
clear,clc
load('Data\Plecebo_combine_dataset_V4.mat');
Plecebo_combine_dataset = Plecebo_combine_dataset_V2;
clear Plecebo_combine_dataset_V4
[label_idx,data] = BinaryData(Plecebo_combine_dataset.Y(:,1));label_idx = logical(label_idx);
%% 
clear yhat
nsub = data(end);
nrepeat = 10;
nlevel = 5;
yhat = zeros(length(Plecebo_combine_dataset.Y),nrepeat);
for repeat =1:nrepeat
    CVindex = GenerateCV(nsub, nlevel, repeat); 
    CVindex = CVindex(label_idx);
    for i =1:10
        sub_ind=find(CVindex==i);
        xtrain=Plecebo_combine_dataset.dat(:,CVindex~=i);
        ytrain= Plecebo_combine_dataset.Y(CVindex~=i);
        xtest=Plecebo_combine_dataset.dat(:,sub_ind);
        [xl,yl,xs,ys,b_pls,pctvar] = plsregress([xtrain'], ytrain, 20);
        PE = [ones(length(find(sub_ind)),1) xtest'] * b_pls;
        yhat(sub_ind,repeat) = PE;
    end
end
%% prediction-outcome corrs
true_ratings = Plecebo_combine_dataset.Y;
subject = repmat(1:nsub, nlevel,1);subject = subject(:);subject = subject(label_idx);
within_subj_corrs = zeros(nsub, 2);
within_subj_rmse = zeros(nsub, 1);
for i = 1:nsub
    subY = true_ratings(subject==i);
    subyfit = yhat(subject==i);
    [within_subj_corrs(i, 1)] = corr(subY, subyfit, 'Type', 'Pearson');
    err = subY - subyfit;
    mse = (err' * err)/length(err);
    within_subj_rmse(i, 1) = sqrt(mse);
end
    %% classifications
    Accuracy_per_level = zeros(nrepeat, 4);
    Accuracy_se_per_level = zeros(nrepeat, 4);
    Accuracy_p_per_level = zeros(nrepeat, 4);
    Accuracy_low_medium_high = zeros(nrepeat, 3);
    Accuracy_se_low_medium_high = zeros(nrepeat, 3);
    Accuracy_p_low_medium_high = zeros(nrepeat, 3);
    for n =1:nrepeat
        PEE = yhat(:, n);
        num_1 = 0;PE_new = zeros(length(label_idx_OXT), 1);
        for xx = 1:length(label_idx_OXT)
            if label_idx_PLC(xx) == 1
                num_1 = num_1+1;
                PE_new(xx,1) = PEE(num_1,1);
            else
                PE_new(xx,1) = NaN;
            end
        end

        PE_new = reshape(PE_new, [5, nsub])';
        PE_low = nanmean(PE_new(:, 1:2), 2);
        PE_medium = PE_new(:, 3);
        PE_high = nanmean(PE_new(:, 4:5), 2);
        % level 2 vs. 1
        ROC = roc_plot([PE_new(:, 2);PE_new(:,1)], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_per_level(n, 1) = ROC.accuracy;
        Accuracy_se_per_level(n, 1) = ROC.accuracy_se;
        Accuracy_p_per_level(n, 1) = ROC.accuracy_p;
        % level 3 vs. 2
        ROC = roc_plot([PE_new(:, 3);PE_new(:,2)], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_per_level(n, 2) = ROC.accuracy;
        Accuracy_se_per_level(n, 2) = ROC.accuracy_se;
        Accuracy_p_per_level(n, 2) = ROC.accuracy_p;
        % level 4 vs. 3
        ROC = roc_plot([PE_new(:, 4);PE_new(:,3)], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_per_level(n, 3) = ROC.accuracy;
        Accuracy_se_per_level(n, 3) = ROC.accuracy_se;
        Accuracy_p_per_level(n, 3) = ROC.accuracy_p;
        % level 5 vs. 4
        ROC = roc_plot([PE_new(:, 5);PE_new(:,4)], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');  
        Accuracy_per_level(n, 4) = ROC.accuracy;
        Accuracy_se_per_level(n, 4) = ROC.accuracy_se;
        Accuracy_p_per_level(n, 4) = ROC.accuracy_p;
        % low vs. medium
        ROC = roc_plot([PE_medium;PE_low], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_low_medium_high(n,1) = ROC.accuracy;
        Accuracy_se_low_medium_high(n,1) = ROC.accuracy_se;
        Accuracy_p_low_medium_high(n,1) = ROC.accuracy_p;
        % medium vs. high
        ROC = roc_plot([PE_high;PE_medium], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_low_medium_high(n,2) = ROC.accuracy;
        Accuracy_se_low_medium_high(n,2) = ROC.accuracy_se;
        Accuracy_p_low_medium_high(n,2) = ROC.accuracy_p;
        % low vs. high
        ROC = roc_plot([PE_high;PE_low], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_low_medium_high(n,3) = ROC.accuracy;
        Accuracy_se_low_medium_high(n,3) = ROC.accuracy_se;
        Accuracy_p_low_medium_high(n,3) = ROC.accuracy_p;
    end
    mean(Accuracy_per_level) 
    mean(Accuracy_p_per_level)
    mean(Accuracy_low_medium_high) 
    mean(Accuracy_p_low_medium_high)
    ddddd = [0.0000    0.0031         0];
    mafdr(ddddd, 'BHFDR','T')
    %%
    n = 1;
    Accuracy_per_level = zeros(n, 4);
    Accuracy_se_per_level = zeros(n, 4);
    Accuracy_p_per_level = zeros(n, 4);
    Accuracy_low_medium_high = zeros(n, 3);
    Accuracy_se_low_medium_high = zeros(n, 3);
    Accuracy_p_low_medium_high = zeros(n, 3);
    PE_new = Reshape(mean(yhat,2),label_idx,data);
        PE_low = nanmean(PE_new(:, 1:2), 2);
        PE_medium = PE_new(:, 3);
        PE_high = nanmean(PE_new(:, 4:5), 2);
        % level 2 vs. 1
        
        ROC = roc_plot([PE_new(:, 2);PE_new(:,1)], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_per_level(n, 1) = ROC.accuracy;
        Accuracy_se_per_level(n, 1) = ROC.accuracy_se;
        Accuracy_p_per_level(n, 1) = ROC.accuracy_p;
        % level 3 vs. 2
        ROC = roc_plot([PE_new(:, 3);PE_new(:,2)], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_per_level(n, 2) = ROC.accuracy;
        Accuracy_se_per_level(n, 2) = ROC.accuracy_se;
        Accuracy_p_per_level(n, 2) = ROC.accuracy_p;
        % level 4 vs. 3
        ROC = roc_plot([PE_new(:, 4);PE_new(:,3)], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_per_level(n, 3) = ROC.accuracy;
        Accuracy_se_per_level(n, 3) = ROC.accuracy_se;
        Accuracy_p_per_level(n, 3) = ROC.accuracy_p;
        % level 5 vs. 4
        ROC = roc_plot([PE_new(:, 5);PE_new(:,4)], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');  
        Accuracy_per_level(n, 4) = ROC.accuracy;
        Accuracy_se_per_level(n, 4) = ROC.accuracy_se;
        Accuracy_p_per_level(n, 4) = ROC.accuracy_p;
        % low vs. medium
        ROC = roc_plot([PE_medium;PE_low], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_low_medium_high(n,1) = ROC.accuracy;
        Accuracy_se_low_medium_high(n,1) = ROC.accuracy_se;
        Accuracy_p_low_medium_high(n,1) = ROC.accuracy_p;
        % medium vs. high
        ROC = roc_plot([PE_high;PE_medium], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_low_medium_high(n,2) = ROC.accuracy;
        Accuracy_se_low_medium_high(n,2) = ROC.accuracy_se;
        Accuracy_p_low_medium_high(n,2) = ROC.accuracy_p;
        % low vs. high
        ROC = roc_plot([PE_high;PE_low], [ones(nsub,1);zeros(nsub,1)], 'twochoice','noplot','nooutput');
        Accuracy_low_medium_high(n,3) = ROC.accuracy;
        Accuracy_se_low_medium_high(n,3) = ROC.accuracy_se;
        Accuracy_p_low_medium_high(n,3) = ROC.accuracy_p;
    mean(Accuracy_per_level) 
    mean(Accuracy_p_per_level)
    mafdr(Accuracy_p_per_level, 'BHFDR','T')
    mean(Accuracy_low_medium_high) 
    mean(Accuracy_p_low_medium_high)
    %% plot
    
    create_figure('Whole-brain Prediction');
    prediction_outcome = Reshape(mean(yhat,2),label_idx,data);
    lineplot_columns(prediction_outcome, 'color', [50 79 78]/255, 'markerfacecolor', [50 79 78]/255,'w',2);
    xlabel('True Rating');ylabel('Averaged prediction')
    set(gca,'FontSize',20);set(gca,'linewidth', 2);set(gca, 'XTick', 1:5)
    xlim([0.8 5.2])
    ylim([0.8 5])
    set(gcf, 'Color', 'w');
